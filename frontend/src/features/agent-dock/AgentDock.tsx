import { useEffect, useRef, useState } from 'react';
import type { AGUIEvent, RunAgentInput } from '@ag-ui/core';
import { ArrowUp, ChevronDown, ShieldCheck, Sparkles, Square, X } from 'lucide-react';
import type { AgentSlotDescriptor } from '../../api/generated/models';
import type { AgentContextGrant } from '../../app/agent-context';
import { isPlainObject } from '../../contracts/jsonSafety';
import { Button } from '../../components/ui/button';
import { Dialog, DialogContent, DialogTitle } from '../../components/ui/dialog';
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
  const [question, setQuestion] = useState('');
  const [showContext, setShowContext] = useState(false);
  const [inspecting, setInspecting] = useState(false);
  const [text, setText] = useState('');
  const [patch, setPatch] = useState<unknown>(null);
  const [diagnosisCard, setDiagnosisCard] = useState<Diagnosis | null>(null);
  const [guideCard, setGuideCard] = useState<Guide | null>(null);
  const [status, setStatus] = useState<'idle' | 'streaming' | 'error' | 'done' | 'applied'>('idle');
  const [error, setError] = useState<string | null>(null);
  const abort = useRef<AbortController | null>(null);
  const closeRef = useRef<HTMLButtonElement>(null);
  const requestRef = useRef<HTMLTextAreaElement>(null);
  const dockRef = useRef<HTMLElement>(null);
  const [width, setWidth] = useState(384);
  const slot = slots.find((item) => item.slot_id === slotId) ?? slots[0];

  // Desktop is a resizable pane. Smaller windows get a modal sheet.
  useEffect(() => {
    const previous = document.activeElement instanceof HTMLElement ? document.activeElement : null;
    const dock = dockRef.current;
    if (!dock || inspecting) return;
    const small = window.matchMedia('(max-width: 1119px)');
    const background = Array.from(document.querySelectorAll<HTMLElement>('.work-rail, .work-header, .work-body > main'));
    const sync = () => {
      background.forEach(node => { node.inert = small.matches; });
      dock.setAttribute('aria-modal', String(small.matches));
      if (small.matches && !dock.contains(document.activeElement)) closeRef.current?.focus();
    };
    sync();
    small.addEventListener('change', sync);
    closeRef.current?.focus({ preventScroll: true });
    return () => {
      small.removeEventListener('change', sync);
      background.forEach(node => { node.inert = false; });
      previous?.focus({ preventScroll: true });
    };
  }, [inspecting]);
  useEffect(() => () => abort.current?.abort(), []);

  const onEvent = (event: AGUIEvent) => {
    const value = event as unknown as Record<string, unknown>;
    if (event.type === 'RUN_ERROR') throw new Error('The agent could not complete this request.');
    if (event.type === 'TEXT_MESSAGE_CONTENT' && typeof value.delta === 'string') setText((current) => current + value.delta);
    if (event.type === 'CUSTOM' && value.name === 'helixweave.intake_patch') setPatch(value.value);
    if (event.type === 'CUSTOM' && value.name === 'helixweave.failure_diagnosis') {
      const card = diagnosis(value.value);
      if (grant?.kind === 'evidence' && card && (!card.task_key || card.task_key === grant.task_key)) setDiagnosisCard(card);
      else setError('Diagnosis does not match this task.');
    }
    if (event.type === 'CUSTOM' && value.name === 'helixweave.bundle_handoff_guide') {
      const card = guide(value.value);
      if (grant?.kind === 'bundle' && card && card.generation_id === grant.generation_id && card.manifest_sha256 === grant.manifest_sha256) setGuideCard(card);
      else setError('Guide does not match this generation.');
    }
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
    setQuestion(prompt);
    setPrompt('');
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
      await runAguiStream({ slot, input, signal: controller.signal, onEvent: event => {
        if (!controller.signal.aborted) onEvent(event);
      } });
      if (!controller.signal.aborted) setStatus('done');
    } catch (cause) {
      if (!controller.signal.aborted) {
        setStatus('error');
        setError(cause instanceof Error ? cause.message : 'Agent stream failed; zero draft writes were made.');
      }
    }
  };

  const grantSummary = grant?.kind === 'draft'
    ? `Draft · rev ${grant.revision}`
    : grant?.kind === 'evidence'
      ? `evidence · ${grant.attempt_id ?? 'no attempt'}`
      : grant?.kind === 'bundle'
        ? `bundle · ${grant.generation_id}`
        : 'No context granted';

  // Let a reviewer check a cell behind a narrow sheet without discarding the patch.
  if (inspecting) return (
    <Button className="fixed right-4 bottom-4 z-20 shadow-lg" variant="primary" onClick={() => setInspecting(false)}>
      <Sparkles aria-hidden size={16} /> Back to review
    </Button>
  );

  const busy = status === 'streaming';
  const reviewing = status === 'done' && patch !== null;
  const finishReview = (result: 'applied' | 'idle') => {
    setPatch(null);
    setStatus(result);
    requestAnimationFrame(() => requestRef.current?.focus({ preventScroll: true }));
  };
  const placeholder = grant?.kind === 'draft' ? 'Ask about these inputs…' :
    grant?.kind === 'bundle' ? 'Ask about these files…' : grant?.kind === 'evidence' ? 'Ask about this attempt…' : 'Ask the agent…';
  return (
    <aside
      ref={dockRef}
      role="dialog"
      aria-label="AgentDock"
      className="agent-pane"
      style={{ width }}
      onKeyDown={event => {
        if (event.nativeEvent.isComposing) return;
        if (event.key === 'Escape' && !showContext) onClose();
        if (event.key === 'Tab' && event.currentTarget.getAttribute('aria-modal') === 'true' && !showContext) {
          const controls = Array.from(event.currentTarget.querySelectorAll<HTMLElement>(
            'button:enabled, textarea:enabled, select:enabled, summary, a[href]',
          )).filter(element => element.getClientRects().length);
          const first = controls[0], last = controls.at(-1);
          if (event.shiftKey && first && last && document.activeElement === first) { event.preventDefault(); last.focus(); }
          if (!event.shiftKey && first && last && document.activeElement === last) { event.preventDefault(); first.focus(); }
        }
      }}
    >
      <div role="separator" aria-label="Resize AgentDock" aria-orientation="vertical"
        aria-valuemin={320} aria-valuemax={600} aria-valuenow={width} tabIndex={0}
        className="absolute inset-y-0 -left-1 z-10 w-2 cursor-col-resize touch-none hover:bg-accent/10 focus-visible:bg-focus-ring max-[1119px]:hidden"
        onPointerDown={event => event.currentTarget.setPointerCapture(event.pointerId)}
        onPointerMove={event => {
          if (event.currentTarget.hasPointerCapture(event.pointerId)) setWidth(Math.max(320, Math.min(600, window.innerWidth - event.clientX)));
        }}
        onKeyDown={event => {
          if (event.key === 'ArrowLeft') setWidth(value => Math.min(600, value + 16));
          if (event.key === 'ArrowRight') setWidth(value => Math.max(320, value - 16));
          if (event.key === 'Home') setWidth(320);
          if (event.key === 'End') setWidth(600);
        }}
      />
      <header className="flex items-center gap-2 border-b border-border-hairline py-2.5 pr-3 pl-5">
        <Sparkles aria-hidden size={16} />
        <h2 className="min-w-0 flex-1 truncate text-sm font-semibold">
          {slots.length === 1 ? slot?.display_name : 'Agent'}
        </h2>
        {slots.length > 1 && (
          <select aria-label="Approved slot" className="input w-40 text-xs" value={slotId} disabled={busy}
            onChange={event => {
              setSlotId(event.target.value);
              setText(''); setQuestion(''); setPatch(null); setDiagnosisCard(null); setGuideCard(null);
              setStatus('idle'); setError(null);
            }}>
            {slots.map(item => <option value={item.slot_id} key={item.slot_id}>{item.display_name}</option>)}
          </select>
        )}
        <Button ref={closeRef} variant="ghost" size="icon" aria-label="Close AgentDock" onClick={onClose}>
          <X aria-hidden size={17} />
        </Button>
      </header>

      <div className={`min-h-0 overflow-auto overscroll-contain px-4 text-[13px] leading-relaxed [overflow-wrap:anywhere] ${reviewing
        ? 'max-h-[22%] shrink-0 space-y-2 pt-3' : 'flex-1 space-y-4 py-4'}`}>
        {question && <p className="ml-auto w-fit max-w-[92%] rounded-2xl rounded-br-sm bg-surface-inset px-4 py-2.5 whitespace-pre-wrap">{question}</p>}
        {busy && <p role="status" className="text-ink-muted">Receiving response…</p>}
        {text && <p className="whitespace-pre-wrap">{text}</p>}
        {diagnosisCard && (
          <section aria-label="Failure Diagnosis Card" className="space-y-2">
            <h3 className="font-semibold">Evidence · {diagnosisCard.task_key || 'Unassigned'}</h3>
            <ul className="code-box">{diagnosisCard.evidence.map((item, index) => <li key={index}>{item}</li>)}</ul>
            <h3 className="font-semibold">Suggestions</h3>
            <ul className="list-disc pl-4">{diagnosisCard.suggestions.map((item, index) => <li key={index}>{item}</li>)}</ul>
          </section>
        )}
        {guideCard && (
          <section aria-label="Bundle Handoff Guide Card" className="space-y-2">
            <h3 className="font-semibold">Handoff guide</h3>
            <p>{guideCard.text}</p><code className="metric text-ink-muted">{guideCard.generation_id}<br />{guideCard.manifest_sha256}</code>
          </section>
        )}
        {error && <p role="alert" className="notice notice-error">{error}</p>}
        {!question && (
          <p className="px-2 text-ink-muted">
            {grant?.kind === 'draft' ? 'Review proposed edits before applying them. Only the draft can change.' :
              grant ? 'Ask for an explanation. This view is read-only.' : 'Open a draft, task or result to attach its context.'}
          </p>
        )}
      </div>

      {reviewing && (
        <DraftPatchCard input={patch} grant={grant?.kind === 'draft' ? grant : null}
          onLocate={() => { if (window.matchMedia('(max-width: 1119px)').matches) setInspecting(true); }}
          onApplied={() => finishReview('applied')}
          onReject={() => finishReview('idle')} />
      )}

      <footer hidden={reviewing} className="p-4 pt-1">
        {status === 'applied' && (
          <p role="status" className="notice notice-success mb-3">Draft updated. Previous snapshots are now stale. No run started.</p>
        )}
        <div className="composer rounded-[22px] border border-border-hairline bg-surface-elevated p-3">
          <textarea ref={requestRef} id="agent-prompt" aria-label="Request" rows={2} className="block max-h-36 min-h-12 w-full resize-y bg-transparent px-1 text-sm placeholder:text-ink-muted focus:outline-none"
            value={prompt} onChange={event => setPrompt(event.target.value)}
            onKeyDown={event => {
              if ((event.metaKey || event.ctrlKey) && event.key === 'Enter' && !event.nativeEvent.isComposing) {
                event.preventDefault();
                void send();
              }
            }}
            placeholder={placeholder} />
          <div className="mt-1.5 flex items-center justify-between gap-2">
            <Button size="sm" className="min-w-0 rounded-full text-xs" onClick={() => setShowContext(true)} title="Review shared context">
              <ShieldCheck aria-hidden size={14} /><span className="truncate">{grantSummary}</span><ChevronDown aria-hidden size={13} />
            </Button>
            {busy ? (
              <Button size="icon" className="shrink-0 rounded-full" aria-label="Stop stream" title="Stop stream"
                onClick={() => { abort.current?.abort(); setPatch(null); setStatus('idle'); setError('Request stopped.'); }}>
                <Square aria-hidden size={14} />
              </Button>
            ) : (
              <Button size="icon" className="shrink-0 rounded-full" variant="primary" disabled={!prompt.trim() || !slot}
                aria-label="Send metadata-only request" title="Send metadata-only request (Ctrl / ⌘ Enter)" onClick={() => void send()}>
                <ArrowUp aria-hidden size={17} />
              </Button>
            )}
          </div>
        </div>
      </footer>

      <Dialog open={showContext} onOpenChange={setShowContext}>
        <DialogContent>
          <DialogTitle>Shared context</DialogTitle>
          <p className="my-3 text-[13px]">{slot?.display_name} · {slot?.transport} · {grant?.kind === 'draft' ? 'Read and propose edits' : 'Read only'}</p>
          <p className="text-sm">Your message and the metadata below are sent. No raw files or private logs are attached.</p>
          <div className="code-box mt-3">
            {grantSummary}
            {grant?.kind === 'draft' && <>
              <br />Draft {grant.draft_id}<br />Schema {grant.contract_sha256}<br />
              {Math.min(96, grant.rows.length)} of {grant.rows.length} row IDs<br />
              {grant.rows.slice(0, 96).map(row => row.row_id).join(', ')}
            </>}
            {grant && grant.kind !== 'draft' && <>
              <br />Run {grant.run_id}
              {grant.task_key && <><br />Task {grant.task_key}</>}
              {grant.manifest_sha256 && <><br />Manifest {grant.manifest_sha256}</>}
            </>}
          </div>
        </DialogContent>
      </Dialog>
    </aside>
  );
}
