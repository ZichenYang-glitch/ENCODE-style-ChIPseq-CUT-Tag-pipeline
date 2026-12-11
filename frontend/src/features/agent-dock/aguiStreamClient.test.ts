import { describe, expect, it, vi } from 'vitest';
import { createAguiParser, endpointForSlot } from './aguiStreamClient';
import type { AgentSlotDescriptor } from '../../api/generated/models';

const slot: AgentSlotDescriptor = {
  slot_id: 'local', display_name: 'Local', protocol: 'ag-ui-v1', transport: 'same_origin_relay',
  endpoint_url: '/api/v1/agent-slots/local/runs',
  capabilities: { intake_patch: true, evidence_explain: true, handoff_guide: true },
};

describe('AG-UI bounded stream parser', () => {
  it('handles split frames and cross-chunk CRLF in event order', () => {
    const events: string[] = [];
    const parser = createAguiParser((event) => events.push(event.type));
    parser.feed('data: {"type":"RUN_STARTED"}\r');
    parser.feed('\n\r');
    parser.feed('\ndata: {"type":"TEXT_MESSAGE_CONTENT","delta":"ok"}\n\ndata: {"type":"RUN_FINISHED"}\n\n');
    parser.end();
    expect(events).toEqual(['RUN_STARTED', 'TEXT_MESSAGE_CONTENT', 'RUN_FINISHED']);
  });

  it('rejects events before RUN_STARTED and after a terminal event', () => {
    const parser = createAguiParser(vi.fn());
    expect(() => parser.feed('data: {"type":"TEXT_MESSAGE_CONTENT"}\n\n')).toThrow('order');
    const terminal = createAguiParser(vi.fn());
    terminal.feed('data: {"type":"RUN_STARTED"}\n\ndata: {"type":"RUN_FINISHED"}\n\n');
    expect(() => terminal.feed('data: {"type":"CUSTOM"}\n\n')).toThrow('order');
  });

  it('fails closed for an oversized frame and a premature EOF', () => {
    const parser = createAguiParser(vi.fn());
    expect(() => parser.feed(`data: {"type":"RUN_STARTED","payload":"${'x'.repeat(262_144)}"}`)).toThrow('limit');
    const eof = createAguiParser(vi.fn());
    eof.feed('data: {"type":"RUN_STARTED"}\n\n');
    expect(() => eof.end()).toThrow('terminal');
  });
});

describe('Agent endpoint allowlist', () => {
  it('accepts only the exact same-origin path or exact loopback topology', () => {
    expect(endpointForSlot(slot)).toBe('/api/v1/agent-slots/local/runs');
    expect(endpointForSlot({ ...slot, endpoint_url: '/api/v1/agent-slots/other/runs' })).toBeNull();
    expect(endpointForSlot({ ...slot, transport: 'browser_direct', endpoint_url: 'http://127.0.0.1:8123/api/v1/agent-slots/local/runs' })).toContain('127.0.0.1');
    expect(endpointForSlot({ ...slot, transport: 'browser_direct', endpoint_url: 'http://192.168.1.2:8123/api/v1/agent-slots/local/runs' })).toBeNull();
    expect(endpointForSlot({ ...slot, transport: 'browser_direct', endpoint_url: 'https://127.0.0.1:8123/api/v1/agent-slots/local/runs' })).toBeNull();
  });
});
