import { useEffect, useRef, useState } from 'react';
import type { AGUIEvent, RunAgentInput } from '@ag-ui/core';
import { Send, Square, X } from 'lucide-react';
import type { AgentSlotDescriptor } from '../../api/generated/models';
import type { AgentContextGrant } from '../../app/agent-context';
import { isPlainObject } from '../../contracts/jsonSafety';
import { Button } from '../../components/ui/button';
import { runAguiStream } from './aguiStreamClient';
import { DraftPatchCard } from './DraftPatchCard';

interface Diagnosis { evidence: string[]; suggestions: string[]; task_key?: string }
interface Guide { text: string; generation_id: string; manifest_sha256: string }

function diagnosis(value: unknown): Diagnosis | null {
  if (!isPlainObject(value) || !Array.isArray(value.evidence) || !Array.isArray(value.suggestions)) return null;
  if (!value.evidence.every((item) => typeof item === 'string') || !value.suggestions.every((item) => typeof item === 'string')) return null;
  return { evidence: value.evidence, suggestions: value.suggestions, task_key: typeof value.task_key === 'string' ? value.task_key : undefined };
}

function guide(value: unknown): Guide | null {
  if (!isPlainObject(value) || typeof value.text !== 'string' || typeof value.generation_id !== 'string' || typeof value.manifest_sha256 !== 'string') return null;
  return { text: value.text, generation_id: value.generation_id, manifest_sha256: value.manifest_sha256 };
}

export default function AgentDock({ slots, grant, onClose }: { slots: AgentSlotDescriptor[]; grant: AgentContextGrant | null; onClose: () => void }) {
  const [slotId, setSlotId] = useState(slots[0]?.slot_id ?? '');
  const [prompt, setPrompt] = useState('');
  const [text, setText] = useState('');
  const [patch, setPatch] = useState<unknown>(null);
  const [diagnosisCard, setDiagnosisCard] = useState<Diagnosis | null>(null);
  const [guideCard, setGuideCard] = useState<Guide | null>(null);
  const [status, setStatus] = useState<'idle' | 'streaming' | 'error' | 'done'>('idle');
  const [error, setError] = useState<string | null>(null);
  const abort = useRef<AbortController | null>(null);
  const closeRef = useRef<HTMLButtonElement>(null);
  const dockRef = useRef<HTMLElement>(null);
  const [width, setWidth] = useState(400);
  const slot = slots.find((item) => item.slot_id === slotId) ?? slots[0];
  useEffect(() => {
    const previous = document.activeElement instanceof HTMLElement ? document.activeElement : null;
    const dock = dockRef.current;
    closeRef.current?.focus();
    const trap = (event: KeyboardEvent) => {
      if (event.key !== 'Tab' || !dock) return;
      const selector = 'button:not(:disabled), a[href], input:not(:disabled), select:not(:disabled), textarea:not(:disabled), [tabindex]:not([tabindex="-1"])';
      const focusable = Array.from(dock.querySelectorAll<HTMLElement>(selector));
      const first = focusable[0];
      const last = focusable[focusable.length - 1];
      if (event.shiftKey && document.activeElement === first) { event.preventDefault(); last?.focus(); }
      else if (!event.shiftKey && document.activeElement === last) { event.preventDefault(); first?.focus(); }
    };
    dock?.addEventListener('keydown', trap);
    return () => { dock?.removeEventListener('keydown', trap); previous?.focus(); };
  }, []);
  useEffect(() => () => abort.current?.abort(), []);

  const onEvent = (event: AGUIEvent) => {
    const value = event as unknown as Record<string, unknown>;
    if (event.type === 'TEXT_MESSAGE_CONTENT' && typeof value.delta === 'string') setText((current) => current + value.delta);
    if (event.type === 'CUSTOM' && value.name === 'helixweave.intake_patch') setPatch(value.value);
    if (event.type === 'CUSTOM' && value.name === 'helixweave.failure_diagnosis') setDiagnosisCard(diagnosis(value.value));
    if (event.type === 'CUSTOM' && value.name === 'helixweave.bundle_handoff_guide') setGuideCard(guide(value.value));
    if (event.type === 'STATE_DELTA') {
      if (isPlainObject(value.delta) && 'intake_patch' in value.delta) setPatch(value.delta.intake_patch);
      else setError('STATE_DELTA stayed in the isolation pool and was not applied to live state.');
    }
  };
  const send = async () => {
    if (!slot || !prompt.trim() || status === 'streaming') return;
    abort.current?.abort();
    const controller = new AbortController();
    abort.current = controller;
    setStatus('streaming');
    setError(null);
    setText('');
    setPatch(null);
    setDiagnosisCard(null);
    setGuideCard(null);
    const context = grant ? [{ description: `${grant.kind} metadata only · 0 FASTQ bytes · no credentials`, value: JSON.stringify(grant.kind === 'draft' ? { draft_id: grant.draft_id, revision: grant.revision, contract_sha256: grant.contract_sha256, selected_row_ids: grant.rows.slice(0, 96).map((row) => row.row_id) } : grant) }] : [];
    const input: RunAgentInput = {
      threadId: crypto.randomUUID(), runId: crypto.randomUUID(), messages: [{ id: crypto.randomUUID(), role: 'user', content: prompt }],
      context, tools: [], forwardedProps: {}, state: {},
    };
    try {
      await runAguiStream({ slot, input, signal: controller.signal, onEvent });
      setStatus('done');
    } catch (cause) {
      if (!controller.signal.aborted) {
        setStatus('error');
        setError(cause instanceof Error ? cause.message : 'Agent stream failed; zero draft writes were made.');
      } else setStatus('idle');
    }
  };
  const resize = (event: React.PointerEvent<HTMLDivElement>) => {
    event.currentTarget.setPointerCapture(event.pointerId);
    const move = (next: PointerEvent) => setWidth(Math.max(320, Math.min(680, window.innerWidth - next.clientX)));
    const up = () => {
      window.removeEventListener('pointermove', move);
      window.removeEventListener('pointerup', up);
    };
    window.addEventListener('pointermove', move);
    window.addEventListener('pointerup', up, { once: true });
  };
  return (
    <aside ref={dockRef} role="dialog" aria-modal="false" aria-label="AgentDock" className="fixed bottom-0 right-0 top-0 z-30 flex flex-col border-l border-border-strong bg-surface text-ink shadow-xl" style={{ width: `min(${width}px, 100vw)` }} onKeyDown={(event) => { if (event.key === 'Escape') onClose(); }}>
      <div role="separator" aria-label="Resize AgentDock" aria-orientation="vertical" tabIndex={0} className="absolute bottom-0 left-0 top-0 w-1 cursor-col-resize bg-border-strong" onPointerDown={resize} onKeyDown={(event) => { if (event.key === 'ArrowLeft') setWidth((value) => Math.min(680, value + 16)); if (event.key === 'ArrowRight') setWidth((value) => Math.max(320, value - 16)); }} />
      <header className="flex items-start justify-between gap-2 border-b border-border-hairline p-3"><div><h2 className="m-0 text-sm font-semibold">AgentDock · {slot?.display_name}</h2><p className="m-0 text-xs text-ink-muted">AG-UI v1.0 · Read + Draft Patch Only · memory-only conversation</p></div><Button ref={closeRef} variant="ghost" size="icon" onClick={onClose} aria-label="Close AgentDock"><X aria-hidden="true" size={16} /></Button></header>
      <div className="border-b border-border-hairline p-3"><label className="label" htmlFor="agent-slot">Approved slot</label><select id="agent-slot" className="input" value={slotId} onChange={(event) => setSlotId(event.target.value)}>{slots.map((item) => <option value={item.slot_id} key={item.slot_id}>{item.display_name} · {item.transport}</option>)}</select><div className="notice mt-2 text-xs"><strong>Explicit ContextGrant</strong><br />{grant ? `${grant.kind} · metadata only · 0 FASTQ bytes` : 'No context granted'}<br />{grant?.kind === 'draft' ? `Draft ${grant.draft_id} · revision ${grant.revision} · ${grant.rows.length} stable rows` : grant?.kind === 'evidence' ? `Run ${grant.run_id} · Attempt ${grant.attempt_id ?? '—'} · Task ${grant.task_key ?? '—'}` : grant?.kind === 'bundle' ? `Run ${grant.run_id} · Generation ${grant.generation_id}` : ''}<br />No Cookie, Bearer, API key, private file content, or complete private logs.</div></div>
      <div className="min-h-0 flex-1 space-y-3 overflow-auto p-3">
        {text && <article className="rounded-md border border-border-hairline p-3"><h3 className="mt-0 text-xs">Agent text</h3><p className="mb-0 whitespace-pre-wrap text-sm">{text}</p></article>}
        {patch !== null && <DraftPatchCard input={patch} grant={grant?.kind === 'draft' ? grant : null} onReject={() => setPatch(null)} />}
        {diagnosisCard && <article className="rounded-md border border-border-strong p-3" aria-label="Failure Diagnosis Card"><h3 className="mt-0 text-sm">FailureDiagnosisCard</h3><h4 className="text-xs">实证摘录 · {diagnosisCard.task_key ?? 'task not identified'}</h4><ul className="code-box list-inside list-disc">{diagnosisCard.evidence.map((item, index) => <li key={index}>{item}</li>)}</ul><h4 className="text-xs">排查建议 · not log facts</h4><ul className="list-inside list-disc text-sm text-ink-muted">{diagnosisCard.suggestions.map((item, index) => <li key={index}>{item}</li>)}</ul></article>}
        {guideCard && <article className="rounded-md border border-border-strong p-3" aria-label="Bundle Handoff Guide Card"><h3 className="mt-0 text-sm">BundleHandoffGuideCard · read only</h3><p className="text-sm">{guideCard.text}</p><p className="metric break-all text-xs text-ink-muted">{guideCard.generation_id}<br />{guideCard.manifest_sha256}</p></article>}
        {error && <p role="alert" className="notice notice-error">{error}</p>}
        {!text && !patch && !diagnosisCard && !guideCard && status === 'idle' && <p className="text-sm text-ink-muted">Ask for an intake patch, failure explanation, or Bundle guide. Every mutation remains a human-approved isolated proposal.</p>}
      </div>
      <footer className="border-t border-border-hairline p-3"><label className="label" htmlFor="agent-prompt">Request</label><textarea id="agent-prompt" className="input min-h-20" value={prompt} onChange={(event) => setPrompt(event.target.value)} placeholder="Explain this task evidence without guessing sample identity…" /><div className="mt-2 flex justify-end gap-2">{status === 'streaming' && <Button variant="danger" onClick={() => { abort.current?.abort(); setStatus('idle'); }}><Square aria-hidden="true" size={13} /> Stop stream</Button>}<Button variant="primary" disabled={!prompt.trim() || status === 'streaming' || !slot} onClick={() => void send()}><Send aria-hidden="true" size={13} /> Send metadata-only request</Button></div></footer>
    </aside>
  );
}
