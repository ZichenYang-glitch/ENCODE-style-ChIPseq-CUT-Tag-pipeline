import { useEffect, useRef, useState } from 'react';
import { useParams } from 'react-router-dom';
import { Download, Upload } from 'lucide-react';
import { ConfigEditor } from '../../features/authoring/config/ConfigEditor';
import { OptionsEditor } from '../../features/authoring/config/OptionsEditor';
import { SampleTable, type SampleFocusTarget } from '../../features/authoring/samples/SampleTable';
import { PairingReconciliation } from '../../features/authoring/pairing/PairingReconciliation';
import { ReviewPanel } from '../../features/authoring/review/ReviewPanel';
import { useIntakeWorkbench } from '../../features/authoring/model/useIntakeWorkbench';
import { createEmptySampleRow, parseSampleTsv } from '../../domain/samples/sampleTsv';
import { collectVisibleConfigPaths } from '../../contracts/sectionSwitches';
import { focusConfigIssue } from '../../contracts/validationFeedback';
import { Button } from '../../components/ui/button';
import { StatusPill } from '../../components/scientific/StatusPill';
import { useAgentContext } from '../../app/agent-context';

const steps = ['config', 'samples', 'options', 'review'] as const;
type Step = typeof steps[number];

export function NewRunPage() {
  const { workflowId = '' } = useParams();
  const workbench = useIntakeWorkbench(workflowId);
  const { schema, draft, state } = workbench;
  const [step, setStep] = useState<Step>('config');
  const [tsv, setTsv] = useState('');
  const [importIssue, setImportIssue] = useState<string | null>(null);
  const [focusTarget, setFocusTarget] = useState<SampleFocusTarget | null>(null);
  const focusNonce = useRef(0);
  const configRef = useRef<HTMLDivElement>(null);
  const { setGrant } = useAgentContext();

  useEffect(() => {
    if (!schema || !draft || !workbench.ready) return;
    setGrant({
      kind: 'draft', draft_id: draft.draft_id, revision: draft.revision,
      contract_sha256: draft.contract_sha256, frozen: workbench.saveState === 'conflict',
      rows: state.rows, config: state.config,
      columns: schema.sampleColumns.map((column) => column.key),
      visible_config_paths: collectVisibleConfigPaths(schema.configSchema, state.config),
      applyPatch: workbench.applyAgentPatch,
    });
  }, [schema, draft, state, workbench.ready, workbench.saveState, workbench.applyAgentPatch, setGrant]);
  useEffect(() => () => setGrant(null), [setGrant]);

  if (workbench.loading) return <p role="status" className="panel p-4">Loading both Schema and server draft before initializing…</p>;
  if (workbench.loadError || !schema || !draft) return <p role="alert" className="notice notice-error">{workbench.loadError ?? 'Authoring contract unavailable.'}</p>;

  const importTsv = () => {
    const parsed = parseSampleTsv(tsv, schema);
    if (!parsed.ok) {
      setImportIssue(parsed.issue.message);
      return;
    }
    setImportIssue(null);
    workbench.update({ type: 'add_rows', rows: parsed.rows });
    setTsv('');
  };
  const focusIssue = (path: string) => {
    const sample = /^samples\[(\d+)]\.(.+)$/.exec(path);
    if (sample) {
      const row = state.rows[Number(sample[1])];
      if (row) {
        setFocusTarget({ row_id: row.row_id, column: sample[2], nonce: ++focusNonce.current });
        setStep('samples');
      }
      return;
    }
    if (path.startsWith('config')) {
      setStep('config');
      window.setTimeout(() => { if (configRef.current) focusConfigIssue(configRef.current, schema.configSchema, path); }, 0);
    }
  };
  const reviewSamples = workbench.review?.ok ? workbench.review.payload.samples : [];
  return (
    <div className="space-y-3" data-testid="author-workbench">
      <section className="panel flex flex-wrap items-center justify-between gap-2 px-3 py-2">
        <div><h2 className="panel-title">{draft.pack_id}</h2><p className="m-0 font-mono text-xs text-ink-muted">{draft.draft_id} · contract {draft.contract_sha256.slice(0, 12)}…</p></div>
        <div className="flex items-center gap-3"><StatusPill status={workbench.saveState === 'conflict' || workbench.saveState === 'error' ? 'FAILED' : workbench.saveState === 'saving' ? 'RUNNING' : workbench.saveState === 'saved' ? 'SUCCEEDED' : 'PENDING'} label={`Draft ${workbench.saveState} · revision ${draft.revision}`} /><Button size="sm" onClick={workbench.exportLocalCopy}><Download aria-hidden="true" size={13} /> Export local copy</Button></div>
      </section>
      {workbench.saveState === 'conflict' && <section role="alert" className="notice notice-error sticky top-0 z-20 flex flex-wrap items-center justify-between gap-2"><span>409 REVISION/CONTRACT CONFLICT · autosave and submission are frozen; no last-write-wins overwrite.</span><span className="flex gap-2"><Button size="sm" onClick={workbench.exportLocalCopy}>Export local JSON</Button><Button size="sm" variant="primary" onClick={() => void workbench.loadServerDraft()}>Load server draft</Button></span></section>}
      <nav aria-label="Authoring steps" className="grid grid-cols-2 gap-1 rounded-md border border-border-hairline bg-surface p-1 sm:grid-cols-4">{steps.map((item, index) => <button key={item} className={`min-h-9 rounded-md px-3 text-left text-sm ${step === item ? 'bg-surface-selected font-semibold text-ink' : 'text-ink-muted'}`} aria-current={step === item ? 'step' : undefined} onClick={() => setStep(item)}><span className="metric mr-2">{index + 1}</span>{item[0].toUpperCase() + item.slice(1)}</button>)}</nav>
      {step === 'config' && <div ref={configRef}><ConfigEditor schema={schema.configSchema} value={state.config} onChange={workbench.updateConfig} /></div>}
      {step === 'options' && <OptionsEditor schema={schema.optionSchema} value={state.options} onChange={workbench.updateOptions} />}
      {step === 'samples' && <div className="space-y-3">
        <SampleTable rows={state.rows} columns={schema.sampleColumns} focusTarget={focusTarget} onFocusHandled={() => setFocusTarget(null)} onEdit={(edit) => workbench.update({ type: 'set_cell', ...edit })} onAdd={() => workbench.update({ type: 'add_rows', rows: [createEmptySampleRow(schema)] })} onRemove={(rowIds) => workbench.update({ type: 'remove_rows', row_ids: rowIds })} onFillDown={(rowIds, column, value) => { for (const rowId of rowIds) workbench.update({ type: 'set_cell', row_id: rowId, column, value }); }} />
        <section className="panel p-3"><label className="label" htmlFor="tsv-import">TSV paste / import · header required</label><textarea id="tsv-import" className="input min-h-28 font-mono text-xs" value={tsv} onChange={(event) => setTsv(event.target.value)} placeholder={'sample\tfastq_1\tlayout\tfastq_2\nS1\t…\tPE\t…'} /><div className="mt-2 flex items-center gap-2"><Button size="sm" disabled={!tsv} onClick={importTsv}><Upload aria-hidden="true" size={13} /> Validate & append TSV</Button><span className="text-xs text-ink-muted">Atomic parse: existing rows are untouched on any error.</span></div>{importIssue && <p role="alert" className="notice notice-error mt-2">{importIssue}</p>}</section>
        <PairingReconciliation workflowId={workflowId} draftId={draft.draft_id} revision={draft.revision} contractSha256={draft.contract_sha256} frozen={workbench.saveState === 'conflict'} onApply={workbench.applyPairing} />
      </div>}
      {step === 'review' && <ReviewPanel samples={reviewSamples} issues={workbench.issues} validation={workbench.validation} pending={workbench.validating} frozen={workbench.saveState === 'conflict'} onValidate={(mode) => void workbench.validate(mode)} onCreate={() => void workbench.create()} creating={workbench.creating} onFocusIssue={focusIssue} />}
    </div>
  );
}
