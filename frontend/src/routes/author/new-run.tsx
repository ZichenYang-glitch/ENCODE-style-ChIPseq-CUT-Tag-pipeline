import { useEffect, useMemo, useRef, useState } from 'react';
import { useParams } from 'react-router-dom';
import { Download, Upload } from 'lucide-react';
import { ConfigEditor } from '../../features/authoring/config/ConfigEditor';
import { OptionsEditor } from '../../features/authoring/config/OptionsEditor';
import { SampleTable, type SampleCellIssue, type SampleFocusTarget } from '../../features/authoring/samples/SampleTable';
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

  const cellIssues = useMemo(() => {
    const map = new Map<string, SampleCellIssue>();
    for (const issue of workbench.issues) {
      if (!issue.path) continue;
      const match = /^samples\[(\d+)]\.(.+)$/.exec(issue.path);
      if (!match) continue;
      const row = state.rows[Number(match[1])];
      if (!row) continue;
      const key = `${row.row_id}:${match[2]}`;
      const existing = map.get(key);
      const severity = issue.severity === 'error' ? 'error' : 'warning';
      if (!existing || severity === 'error') {
        map.set(key, { severity, message: issue.message, code: issue.code });
      }
    }
    return map;
  }, [workbench.issues, state.rows]);

  if (workbench.loading) {
    return (
      <div role="status" className="panel space-y-2.5 p-4">
        <div className="skeleton-bar w-56" />
        <div className="skeleton-bar h-32 w-full" />
        <p className="m-0 text-xs text-ink-muted">Loading both Schema and server draft before initializing…</p>
      </div>
    );
  }
  if (workbench.loadError || !schema || !draft) {
    return <p role="alert" className="notice notice-error">{workbench.loadError ?? 'Authoring contract unavailable.'}</p>;
  }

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
      window.setTimeout(() => {
        if (configRef.current) focusConfigIssue(configRef.current, schema.configSchema, path);
      }, 0);
    }
  };

  const reviewSamples = workbench.review?.ok ? workbench.review.payload.samples : [];
  const errorCount = workbench.issues.filter((item) => item.severity === 'error').length;

  return (
    <div className="space-y-3" data-testid="author-workbench">
      <section className="panel flex flex-wrap items-center justify-between gap-2 px-3.5 py-2.5">
        <div className="min-w-0">
          <h2 className="panel-title">{draft.pack_id}</h2>
          <p className="m-0 mt-0.5 flex flex-wrap items-center gap-1.5 font-mono text-xs text-ink-muted">
            <code className="metric-chip">{draft.draft_id}</code>
            <span aria-hidden="true">·</span>
            <span>contract <span className="text-ink">{draft.contract_sha256.slice(0, 12)}…</span></span>
          </p>
        </div>
        <div className="flex flex-wrap items-center gap-2.5">
          <span className={`inline-flex items-center rounded border px-2 py-0.5 ${
            workbench.saveState === 'conflict' || workbench.saveState === 'error'
              ? 'tone-failed'
              : workbench.saveState === 'saving'
                ? 'tone-running'
                : workbench.saveState === 'saved'
                  ? 'tone-published'
                  : 'border-border-hairline bg-surface-inset'
          }`}>
            <StatusPill
              status={
                workbench.saveState === 'conflict' || workbench.saveState === 'error'
                  ? 'FAILED'
                  : workbench.saveState === 'saving'
                    ? 'RUNNING'
                    : workbench.saveState === 'saved'
                      ? 'SUCCEEDED'
                      : 'PENDING'
              }
              label={`Draft ${workbench.saveState} · revision ${draft.revision}`}
            />
          </span>
          <Button size="sm" onClick={workbench.exportLocalCopy}>
            <Download aria-hidden="true" size={13} /> Export local copy
          </Button>
        </div>
      </section>

      {workbench.saveState === 'conflict' && (
        <section role="alert" className="notice notice-error sticky top-14 z-20 flex flex-wrap items-center justify-between gap-2 shadow-sm">
          <span className="font-medium">
            409 REVISION/CONTRACT CONFLICT · autosave and submission are frozen; no last-write-wins overwrite.
          </span>
          <span className="flex gap-2">
            <Button size="sm" onClick={workbench.exportLocalCopy}>Export local JSON</Button>
            <Button size="sm" variant="primary" onClick={() => void workbench.loadServerDraft()}>Load server draft</Button>
          </span>
        </section>
      )}

      <nav aria-label="Authoring steps" className="panel grid grid-cols-2 gap-1 p-1 sm:grid-cols-4">
        {steps.map((item, index) => {
          const active = step === item;
          return (
            <button
              key={item}
              type="button"
              className={`flex min-h-9 items-center justify-between gap-2 rounded-md border px-3 text-left text-sm transition-colors ${
                active
                  ? 'border-accent/40 bg-surface-selected font-semibold text-ink'
                  : 'border-transparent text-ink-muted hover:bg-surface-inset hover:text-ink'
              }`}
              aria-current={active ? 'step' : undefined}
              onClick={() => setStep(item)}
            >
              <span className="flex items-center gap-2">
                <span className={`inline-flex size-5 items-center justify-center rounded font-mono text-[11px] tnum ${
                  active ? 'bg-accent text-accent-ink' : 'bg-surface-inset text-ink-muted'
                }`}>
                  {index + 1}
                </span>
                <span>{item[0].toUpperCase() + item.slice(1)}</span>
              </span>
              {item === 'samples' && (
                <span className="metric-chip">{state.rows.length}</span>
              )}
              {item === 'review' && errorCount > 0 && (
                <span className="rounded border px-1.5 py-px font-mono text-[10px] font-semibold tone-failed text-status-failed tnum">
                  {errorCount}
                </span>
              )}
            </button>
          );
        })}
      </nav>

      {step === 'config' && (
        <div ref={configRef}>
          <ConfigEditor schema={schema.configSchema} value={state.config} onChange={workbench.updateConfig} />
        </div>
      )}
      {step === 'options' && (
        <OptionsEditor schema={schema.optionSchema} value={state.options} onChange={workbench.updateOptions} />
      )}
      {step === 'samples' && (
        <div className="space-y-3">
          <SampleTable
            rows={state.rows}
            columns={schema.sampleColumns}
            focusTarget={focusTarget}
            onFocusHandled={() => setFocusTarget(null)}
            cellIssues={cellIssues}
            onEdit={(edit) => workbench.update({ type: 'set_cell', ...edit })}
            onAdd={() => workbench.update({ type: 'add_rows', rows: [createEmptySampleRow(schema)] })}
            onRemove={(rowIds) => workbench.update({ type: 'remove_rows', row_ids: rowIds })}
            onFillDown={(rowIds, column, value) =>
              workbench.updateMany(rowIds.map((row_id) => ({ type: 'set_cell' as const, row_id, column, value })))
            }
          />
          <div className="grid gap-3 xl:grid-cols-[minmax(0,1fr)_minmax(0,1.35fr)]">
            <section className="panel flex h-full flex-col overflow-hidden">
              <div className="panel-header">
                <div>
                  <h2 className="panel-title">TSV Paste / Import</h2>
                  <p className="m-0 text-xs text-ink-muted">Header required · atomic parse leaves existing rows untouched on error</p>
                </div>
              </div>
              <div className="flex flex-1 flex-col p-3">
                <label className="label sr-only" htmlFor="tsv-import">TSV paste / import · header required</label>
                <textarea
                  id="tsv-import"
                  className="input min-h-28 flex-1 font-mono text-xs"
                  value={tsv}
                  onChange={(event) => setTsv(event.target.value)}
                  placeholder={'sample\tfastq_1\tlayout\tfastq_2\nS1\t…\tPE\t…'}
                />
                <div className="mt-2.5 flex flex-wrap items-center gap-2">
                  <Button size="sm" disabled={!tsv} onClick={importTsv}>
                    <Upload aria-hidden="true" size={13} /> Validate &amp; append TSV
                  </Button>
                  <span className="text-xs text-ink-muted">Leading zeros &amp; empty strings preserved.</span>
                </div>
                {importIssue && <p role="alert" className="notice notice-error mt-2">{importIssue}</p>}
              </div>
            </section>
            <PairingReconciliation
              workflowId={workflowId}
              draftId={draft.draft_id}
              revision={draft.revision}
              contractSha256={draft.contract_sha256}
              frozen={workbench.saveState === 'conflict'}
              onApply={workbench.applyPairing}
            />
          </div>
        </div>
      )}
      {step === 'review' && (
        <ReviewPanel
          samples={reviewSamples}
          issues={workbench.issues}
          validation={workbench.validation}
          pending={workbench.validating}
          frozen={workbench.saveState === 'conflict'}
          onValidate={(mode) => void workbench.validate(mode)}
          onCreate={() => void workbench.create()}
          creating={workbench.creating}
          onFocusIssue={focusIssue}
        />
      )}
    </div>
  );
}
