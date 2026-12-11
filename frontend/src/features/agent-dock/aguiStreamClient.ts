import { EventType, type AGUIEvent, type RunAgentInput } from '@ag-ui/core';
import type { AgentSlotDescriptor } from '../../api/generated/models';
import { csrfHeader } from '../../api/authClient';
import { isPlainObject } from '../../contracts/jsonSafety';

const eventTypes = new Set<string>(Object.values(EventType));
const MAX_FRAME_BYTES = 262_144;

export function endpointForSlot(slot: AgentSlotDescriptor): string | null {
  const path = `/api/v1/agent-slots/${slot.slot_id}/runs`;
  if (slot.protocol !== 'ag-ui-v1') return null;
  if (slot.transport === 'same_origin_relay') return slot.endpoint_url === path ? path : null;
  try {
    const url = new URL(slot.endpoint_url);
    const loopback = url.hostname === '127.0.0.1' || url.hostname === '[::1]';
    return url.protocol === 'http:' && loopback && url.pathname === path && !url.search && !url.username && !url.password ? url.href : null;
  } catch {
    return null;
  }
}

export function createAguiParser(onEvent: (event: AGUIEvent) => void) {
  let buffer = '';
  let started = false;
  let finished = false;
  const parse = (frame: string) => {
    if (new TextEncoder().encode(frame).byteLength > MAX_FRAME_BYTES) throw new Error('AG-UI frame limit exceeded.');
    const data = frame.split(/\r?\n/).filter((line) => line.startsWith('data:')).map((line) => line.slice(5).trimStart()).join('\n');
    if (!data) return;
    const value: unknown = JSON.parse(data);
    if (!isPlainObject(value) || typeof value.type !== 'string' || !eventTypes.has(value.type)) throw new Error('Unknown AG-UI event.');
    if (finished || (!started && value.type !== EventType.RUN_STARTED)) throw new Error('Invalid AG-UI event order.');
    if (value.type === EventType.RUN_STARTED) started = true;
    if (value.type === EventType.RUN_FINISHED || value.type === EventType.RUN_ERROR) finished = true;
    onEvent(value as AGUIEvent);
  };
  return {
    feed(chunk: string) {
      buffer += chunk;
      const frames = buffer.split(/\r?\n\r?\n/);
      buffer = frames.pop() ?? '';
      if (new TextEncoder().encode(buffer).byteLength > MAX_FRAME_BYTES) throw new Error('AG-UI frame limit exceeded.');
      for (const frame of frames) parse(frame);
    },
    end() {
      if (buffer.trim()) parse(buffer);
      if (!finished) throw new Error('AG-UI stream ended before a terminal event.');
    },
  };
}

export async function runAguiStream({ slot, input, signal, onEvent }: {
  slot: AgentSlotDescriptor;
  input: RunAgentInput;
  signal: AbortSignal;
  onEvent: (event: AGUIEvent) => void;
}) {
  const endpoint = endpointForSlot(slot);
  if (!endpoint) throw new Error('Agent endpoint failed the exact topology allowlist.');
  const response = await fetch(endpoint, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json', Accept: 'text/event-stream', ...(slot.transport === 'same_origin_relay' ? csrfHeader() : {}) },
    credentials: slot.transport === 'same_origin_relay' ? 'same-origin' : 'omit',
    body: JSON.stringify(input),
    signal,
    redirect: 'error',
  });
  if (!response.ok || !response.headers.get('content-type')?.toLowerCase().startsWith('text/event-stream') || !response.body) {
    throw new Error('Agent did not return an AG-UI SSE stream.');
  }
  const reader = response.body.pipeThrough(new TextDecoderStream()).getReader();
  const parser = createAguiParser(onEvent);
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    parser.feed(value);
  }
  parser.end();
}
