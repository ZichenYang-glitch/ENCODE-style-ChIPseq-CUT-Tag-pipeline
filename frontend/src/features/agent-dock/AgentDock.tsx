import { useEffect, useRef, useState } from 'react';
import type { AGUIEvent, RunAgentInput } from '@ag-ui/core';
import { Send, ShieldCheck, Square, X } from 'lucide-react';
import type { AgentSlotDescriptor } from '../../api/generated/models';
import type { AgentContextGrant } from '../../app/agent-context';
import { isPlainObject } from '../../contracts/jsonSafety';
import { Button } from '../../components/ui/button';
import { StatusPill } from '../../components/scientific/StatusPill';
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
  const [width, setWidth] = useState(396);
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
    const context = grant
      ? [{
        description: grant.kind,
        value: JSON.stringify(
          grant.kind === 'draft'
            ? { draft_id: grant.draft_id, revision: grant.revision, contract_sha256: grant.contract_sha256, selected_row_ids: grant.rows.slice(0, 96).map((row) => row.row_id) }
            : grant,
        ),
      }]
      : [];
    const input: RunAgentInput = {
      threadId: crypto.randomUUID(),
      runId: crypto.randomUUID(),
      messages: [{ id: crypto.randomUUID(), role: 'user', content: prompt }],
      context,
      tools: [],
      forwardedProps: {},
      state: {},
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
    const move = (next: PointerEvent) => setWidth(Math.max(320, Math.min(600, window.innerWidth - next.clientX)));
    const up = () => {
      window.removeEventListener('pointermove', move);
      window.removeEventListener('pointerup', up);
    };
    window.addEventListener('pointermove', move);
    window.addEventListener('pointerup', up, { once: true });
  };

  const grantSummary = grant?.kind === 'draft'
    ? `draft · rev ${grant.revision} · ${grant.rows.length} rows`
    : grant?.kind === 'evidence'
      ? `evidence · ${grant.attempt_id ?? 'no attempt'}`
      : grant?.kind === 'bundle'
        ? `bundle · ${grant.generation_id}`
        : 'No context granted';

  return (
    <aside
      ref={dockRef}
      role="dialog"
      aria-modal="false"
      aria-label="AgentDock"
      className="fixed bottom-0 right-0 top-14 z-30 flex flex-col border-l border-border-strong bg-surface text-ink shadow-xl xl:sticky xl:top-14 xl:h-[calc(100vh-3.5rem)] xl:shrink-0 xl:shadow-none"
      style={{ width: `min(${width}px, 100vw)` }}
      onKeyDown={(event) => { if (event.key === 'Escape') onClose(); }}
    >
      <div
        role="separator"
        aria-label="Resize AgentDock"
        aria-orientation="vertical"
        tabIndex={0}
        className="absolute bottom-0 left-0 top-0 w-1.5 cursor-col-resize bg-transparent transition-colors hover:bg-accent/50 focus-visible:bg-focus-ring"
        onPointerDown={resize}
        onKeyDown={(event) => {
          if (event.key === 'ArrowLeft') setWidth((value) => Math.min(600, value + 16));
          if (event.key === 'ArrowRight') setWidth((value) => Math.max(320, value - 16));
        }}
      />

      <header className="flex items-start justify-between gap-2 border-b border-border-hairline bg-surface-inset/50 px-3.5 py-2.5">
        <div className="min-w-0">
          <div className="flex items-center gap-2">
            <h2 className="m-0 truncate text-sm font-semibold text-ink">AgentDock · {slot?.display_name}</h2>
            {status === 'streaming' && <StatusPill status="RUNNING" label="Streaming" />}
          </div>
          <p className="m-0 mt-0.5 text-[11px] text-ink-muted">AG-UI v1.0 · Read + Draft Patch Only · memory-only</p>
        </div>
        <Button ref={closeRef} variant="ghost" size="icon" className="size-7 min-h-7" onClick={onClose} aria-label="Close AgentDock">
          <X aria-hidden="true" size={16} />
        </Button>
      </header>

      <div className="space-y-2 border-b border-border-hairline bg-surface-inset/20 px-3.5 py-2.5">
        <div>
          <label className="label" htmlFor="agent-slot">Approved slot</label>
          <select id="agent-slot" className="input text-xs" value={slotId} onChange={(event) => setSlotId(event.target.value)}>
            {slots.map((item) => (
              <option value={item.slot_id} key={item.slot_id}>{item.display_name} · {item.transport}</option>
            ))}
          </select>
        </div>

        <details className="rounded-md border border-border-hairline bg-surface px-2.5 py-1.5 text-xs">
          <summary className="flex cursor-pointer list-none items-center justify-between gap-2 font-medium text-ink">
            <span className="inline-flex items-center gap-1.5">
              <ShieldCheck aria-hidden="true" size={13} className="shrink-0 text-accent" />
              <span>Explicit ContextGrant</span>
            </span>
            <span className="metric text-[11px] text-ink-muted">{grantSummary}</span>
          </summary>
          <div className="mt-2 space-y-1 border-t border-border-hairline pt-2 text-[11px] text-ink-muted">
            <p className="m-0 font-mono text-ink">{grant ? `${grant.kind} · metadata only · 0 FASTQ bytes` : 'No context granted'}</p>
            {grant?.kind === 'draft' && (
              <p className="m-0 font-mono">Draft {grant.draft_id} · rev {grant.revision} · {grant.rows.length} stable rows</p>
            )}
            {grant?.kind === 'evidence' && (
              <p className="m-0 font-mono">Run {grant.run_id} · Attempt {grant.attempt_id ?? '—'} · Task {grant.task_key ?? '—'}</p>
            )}
            {grant?.kind === 'bundle' && (
              <p className="m-0 font-mono">Run {grant.run_id} · Generation {grant.generation_id}</p>
            )}
            <p className="m-0">No Cookie, Bearer, API key, private file content, or complete private logs.</p>
          </div>
        </details>
      </div>

      <div className="min-h-0 flex-1 space-y-3 overflow-auto p-3.5">
        {text && (
          <article className="rounded-md border border-border-hairline bg-surface-inset/35 p-3">
            <h3 className="mb-1 mt-0 text-[11px] font-semibold uppercase tracking-wider text-ink-muted">Agent response</h3>
            <p className="m-0 whitespace-pre-wrap text-xs leading-5 text-ink">{text}</p>
          </article>
        )}
        {patch !== null && <DraftPatchCard input={patch} grant={grant?.kind === 'draft' ? grant : null} onReject={() => setPatch(null)} />}
        {diagnosisCard && (
          <article className="panel overflow-hidden" aria-label="Failure Diagnosis Card">
            <div className="panel-header">
              <h3 className="panel-title">FailureDiagnosisCard</h3>
              <code className="metric-chip">{diagnosisCard.task_key ?? 'unattributed'}</code>
            </div>
            <div className="space-y-2.5 p-3">
              <div>
                <h4 className="mb-1 mt-0 text-[11px] font-semibold uppercase tracking-wider text-ink-muted">实证摘录 · server evidence</h4>
                <ul className="code-box m-0 list-inside list-disc">
                  {diagnosisCard.evidence.map((item, index) => <li key={index}>{item}</li>)}
                </ul>
              </div>
              <div>
                <h4 className="mb-1 mt-0 text-[11px] font-semibold uppercase tracking-wider text-ink-muted">排查建议 · not log facts</h4>
                <ul className="m-0 list-inside list-disc space-y-1 text-xs text-ink-muted">
                  {diagnosisCard.suggestions.map((item, index) => <li key={index}>{item}</li>)}
                </ul>
              </div>
            </div>
          </article>
        )}
        {guideCard && (
          <article className="panel overflow-hidden" aria-label="Bundle Handoff Guide Card">
            <div className="panel-header">
              <h3 className="panel-title">BundleHandoffGuideCard · read only</h3>
            </div>
            <div className="space-y-2 p-3">
              <p className="m-0 text-xs leading-5 text-ink">{guideCard.text}</p>
              <p className="m-0 metric break-all text-[11px] text-ink-muted">
                {guideCard.generation_id}<br />{guideCard.manifest_sha256}
              </p>
            </div>
          </article>
        )}
        {error && <p role="alert" className="notice notice-error m-0">{error}</p>}
        {!text && !patch && !diagnosisCard && !guideCard && status === 'idle' && (
          <div className="empty-state">
            <p className="m-0 text-xs font-medium text-ink">Metadata-only assistant ready</p>
            <p className="m-0 text-xs">Ask for an intake patch, failure explanation, or Bundle guide. Every mutation stays isolated until human approval.</p>
          </div>
        )}
      </div>

      <footer className="border-t border-border-hairline bg-surface-inset/35 p-3">
        <label className="label" htmlFor="agent-prompt">Request</label>
        <textarea
          id="agent-prompt"
          className="input min-h-20 text-xs"
          value={prompt}
          onChange={(event) => setPrompt(event.target.value)}
          onKeyDown={(event) => {
            if ((event.metaKey || event.ctrlKey) && event.key === 'Enter') {
              event.preventDefault();
              void send();
            }
          }}
          placeholder="Explain this task evidence without guessing sample identity…"
        />
        <div className="mt-2 flex items-center justify-between gap-2">
          <span className="font-mono text-[10px] text-ink-muted">⌘/Ctrl+Enter</span>
          <div className="flex gap-2">
            {status === 'streaming' && (
              <Button size="sm" variant="danger" onClick={() => { abort.current?.abort(); setStatus('idle'); }}>
                <Square aria-hidden="true" size={12} /> Stop stream
              </Button>
            )}
            <Button size="sm" variant="primary" disabled={!prompt.trim() || status === 'streaming' || !slot} onClick={() => void send()}>
              <Send aria-hidden="true" size={13} /> Send metadata-only request
            </Button>
          </div>
        </div>
      </footer>
    </aside>
  );
}
