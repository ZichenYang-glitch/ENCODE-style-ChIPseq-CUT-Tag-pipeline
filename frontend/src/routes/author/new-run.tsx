import { lazy, Suspense, useCallback, useLayoutEffect, useMemo, useRef, useState } from 'react';
import { Link, useParams } from 'react-router-dom';
import { deepEquals, getDefaultFormState, mergeSchemas, type RJSFSchema } from '@rjsf/utils';
import { Download, ScanSearch, SlidersHorizontal } from 'lucide-react';
import { OptionsEditor } from '../../features/authoring/config/OptionsEditor';
import { SampleTable, type SampleCellIssue, type SampleFocusTarget } from '../../features/authoring/samples/SampleTable';
import { ImportRecords } from '../../features/authoring/samples/ImportRecords';
import { describeRecord, displayColumns, recordSummary, sampleIdentity } from '../../features/authoring/samples/recordSummary';
import { PairingReconciliation } from '../../features/authoring/pairing/PairingReconciliation';
import { ReviewPanel } from '../../features/authoring/review/ReviewPanel';
import { useIntakeWorkbench } from '../../features/authoring/model/useIntakeWorkbench';
import { changedSettings, draftFeedback, intakeFeedback, reviewAgentPatch } from '../../features/authoring/model/draftFeedback';
import { createEmptySampleRow } from '../../domain/samples/sampleTsv';
import { isJsonObject, isPlainObject } from '../../contracts/jsonSafety';
import { readParameterCatalog } from '../../contracts/parameterCatalog';
import { rjsfValidator } from '../../contracts/schemaContract';
import type { JsonObject } from '../../contracts/types';
import type { ConfigFocusRequest } from '../../contracts/validationFeedback';
import { Button } from '../../components/ui/button';
import { DraftInputContext } from '../../components/rjsf';
import { IssueLink } from '../../components/scientific/IssueLink';
import { useAgentContext } from '../../app/agent-context';
import { DraftPackConfirmation } from './DraftPackConfirmation';
import { DraftNavigationGuard } from './DraftNavigationGuard';

const ImportProposal = lazy(() => import('../../features/agent-dock/ImportProposal'));
const ConfigEditor = lazy(() => import('../../features/authoring/config/ConfigEditor').then(({ ConfigEditor }) => ({ default: ConfigEditor })));

// Match ConfigEditor's closed sections on every pass. A missing field in
// one of them must not activate a default elsewhere on the next pass.
function retainClosedSections(saved: JsonObject, populated: JsonObject): JsonObject | undefined {
  if (saved.enabled === false) return saved;
  let result: JsonObject | undefined;
  for (const [key, child] of Object.entries(saved)) {
    const field = populated[key];
    if (!isPlainObject(child) || !isPlainObject(field)) continue;
    const retained = retainClosedSections(child, field);
    if (retained) {
      result ??= { ...populated };
      result[key] = retained;
    }
  }
  return result;
}

// A later pass can add a field or change its default (e.g. an enum).
// Only keys absent from the draft are eligible for display defaults.
function displayDefaults(saved: JsonObject, resolved: JsonObject): RJSFSchema {
  const properties: Record<string, RJSFSchema> = {};
  for (const [key, value] of Object.entries(resolved)) {
    const original = saved[key];
    if (isPlainObject(value) && (original === undefined || isPlainObject(original))) {
      const nested = displayDefaults(original ?? {}, value);
      if (nested.properties) properties[key] = nested;
    } else if (original === undefined) properties[key] = { default: value };
  }
  return Object.keys(properties).length ? { properties } : {};
}

// RJSF emits onChange on mount when it supplies missing defaults. Seed only
// the form's display so viewing settings leaves the saved draft and retry intact.
function formProps(schema: RJSFSchema, saved: JsonObject, kind: 'config' | 'options') {
  let value = saved;
  for (let pass = 0; pass < 64; pass++) {
    const populated = getDefaultFormState(rjsfValidator, schema, value, schema);
    if (!isJsonObject(populated)) return null;
    const retained = kind === 'config' ? retainClosedSections(saved, populated) : undefined;
    const next = retained ?? populated;
    if (deepEquals(next, value)) {
      if (!retained) return { schema, value };
      // ConfigEditor fills open fields once. Seed that pass without changing
      // the draft used for YAML, clear confirmation and undo.
      const displaySchema = pass > 1 ? mergeSchemas(schema, displayDefaults(saved, value)) : schema;
      return { schema: displaySchema, value: saved };
    }
    value = next;
  }
  return null;
}

export function NewRunPage() {
  const { workflowId = '' } = useParams();
  return <WorkflowDraft key={workflowId} workflowId={workflowId} />;
}

function WorkflowDraft({ workflowId }: { workflowId: string }) {
  const workbench = useIntakeWorkbench(workflowId);
  const { schema, draft, state, configEdited, optionsEdited, saveState, proposalUnconfirmed, revisionCheck, review,
    invalidInputs, setInvalidInput, cancelCheck } = workbench;
  const [step, setStep] = useState<'Inputs' | 'Review'>('Inputs');
  const [detailsOpen, setDetailsOpen] = useState(false);
  const [settingsOpen, setSettingsOpen] = useState(false);
  const [pairingOpen, setPairingOpen] = useState(false);
  const [proposedRevision, setProposedRevision] = useState<number | null>(null);
  const pairingPending = proposedRevision === draft?.revision;
  const pairingRef = useRef<HTMLDivElement>(null);
  const [proposalOpen, setProposalOpen] = useState(false);
  const [importOpen, setImportOpen] = useState(false);
  const invalidYaml = invalidInputs.has('yaml');
  const invalidNumbers = [...invalidInputs.keys()].some((id) => id !== 'yaml');
  const showConfig = settingsOpen || invalidInputs.size > 0;
  const showOptions = settingsOpen || invalidNumbers;
  // Pass edits through as entered and keep parameter catalogs sparse.
  const configForm = useMemo(() => {
    if (!schema) return null;
    const { configSchema } = schema;
    const value = state.config;
    if (!showConfig || configEdited || readParameterCatalog(configSchema)) return { schema: configSchema, value };
    return formProps(configSchema, value, 'config');
  }, [showConfig, schema, state.config, configEdited]);
  const optionsValue = useMemo(() =>
    showOptions && schema && !optionsEdited
      ? formProps(schema.optionSchema, state.options, 'options')?.value : state.options, [showOptions, schema, state.options, optionsEdited]);
  const [focusTarget, setFocusTarget] = useState<SampleFocusTarget | null>(null);
  const [settingFocus, setSettingFocus] = useState<ConfigFocusRequest | null>(null);
  const focusNonce = useRef(0);
  const optionsRef = useRef<HTMLDivElement>(null);
  const { setGrant } = useAgentContext();
  const locked = saveState === 'conflict' || workbench.creating;
  const unconfirmed = saveState === 'unconfirmed';
  const pendingChanges = saveState !== 'saved' || workbench.creating || Boolean(revisionCheck);
  // Manual edits can turn an in-flight save back to dirty. A replacement
  // can repair rejected rows once the previous save has actually failed.
  const importPaused = pendingChanges && saveState !== 'error';
  const focusCell = useCallback((rowId: string, column: string) => {
    setStep('Inputs');
    setFocusTarget({ row_id: rowId, column, nonce: ++focusNonce.current });
  }, []);

  useLayoutEffect(() => {
    if (step === 'Inputs' || pairingPending) cancelCheck();
  }, [step, pairingPending, cancelCheck]);

  // Dismiss the review so the user sees the recovery action for an interrupted proposal.
  useLayoutEffect(() => {
    if (unconfirmed) setProposalOpen(false);
  }, [unconfirmed]);

  useLayoutEffect(() => {
    if (!schema || !draft || !workbench.ready) return;
    setGrant({
      kind: 'draft', draft_id: draft.draft_id, revision: draft.revision,
      contract_sha256: draft.contract_sha256, frozen: pendingChanges,
      rows: state.rows,
      previewPatch: (input) => reviewAgentPatch(input, draft, state, schema),
      applyPatch: workbench.applyAgentPatch, focusCell,
    });
    return () => setGrant(null);
  }, [schema, draft, state, workbench.ready, pendingChanges, workbench.applyAgentPatch, setGrant, focusCell]);

  useLayoutEffect(() => {
    if (!settingFocus?.path.startsWith('options') || !optionsRef.current) return;
    const id = settingFocus.path.replace(/\./g, '_');
    const element = Array.from(optionsRef.current.querySelectorAll<HTMLElement>('[id]')).find((node) => node.id === id);
    const target = element ?? optionsRef.current;
    target.focus();
    target.scrollIntoView?.({ block: 'center' });
    setSettingFocus(null);
  }, [settingFocus]);

  const columns = useMemo(() => schema ? displayColumns(schema.sampleColumns) : [], [schema]);
  const changes = useMemo(() => schema ? [
    ...changedSettings('config', schema.configSchema, state.config, invalidInputs),
    ...changedSettings('options', schema.optionSchema, state.options, invalidInputs),
  ] : [], [schema, state.config, state.options, invalidInputs]);
  const localIssues = useMemo(() => schema && review && draft ? draftFeedback(schema, state, review, draft) : [], [schema, state, review, draft]);
  const projected = draft && state.rows === draft.sample_rows ? draft : null;
  const intakeIssues = useMemo(() => projected ? intakeFeedback(projected) : [], [projected]);
  const issues = useMemo(() => [...intakeIssues, ...localIssues, ...workbench.issues], [intakeIssues, localIssues, workbench.issues]);
  const cellIssues = useMemo(() => {
    const map = new Map<string, SampleCellIssue>();
    for (const issue of issues) {
      const match = /^samples\[(\d+)]\.(.+)$/.exec(issue.path ?? '');
      if (!match) continue;
      const row = state.rows[Number(match[1])];
      if (!row) continue;
      const key = `${row.row_id}:${match[2]}`;
      const severity = issue.severity === 'error' ? 'error' : 'warning';
      if (!map.has(key) || severity === 'error') map.set(key, { severity, message: issue.message, code: issue.code });
    }
    return map;
  }, [issues, state.rows]);

  if (workbench.loading) {
    return (
      <div role="status" className="space-y-3">
        <div className="skeleton-bar w-56" />
        <div className="skeleton-bar h-32 w-full" />
        <p className="m-0 text-sm text-ink-muted">Loading workflow inputs…</p>
      </div>
    );
  }
  if (workbench.loadError || !schema || !draft) {
    return <p role="alert" className="notice notice-error">{workbench.loadError ?? 'Workflow inputs unavailable.'}</p>;
  }

  const checkError = revisionCheck === 'failed' && (
    <section role="alert" className="notice notice-error flex flex-wrap items-center justify-between gap-2">
      <span>Could not verify the draft revision. Saving and submission are paused.</span>
      <Button size="sm" onClick={() => void workbench.checkRevision()}>Retry check</Button>
    </section>
  );
  if (workbench.needsConfirmation) {
    return <>
      {checkError}
      <DraftPackConfirmation draft={draft} newReference={workbench.newReference} saveState={saveState} confirm={workbench.confirmPack}
        checking={Boolean(revisionCheck)} reload={workbench.loadServerDraft} error={workbench.issues[0]?.message} />
    </>;
  }

  const identity = sampleIdentity(columns);
  const invalidIdentity = identity && issues.some((item) => item.severity === 'error' && item.path?.endsWith(`].${identity}`));
  const { text: summary, samples } = recordSummary(state.rows, invalidIdentity ? null : identity, projected?.intake.rows);
  const maxRows = Math.min(schema.limits.max_sample_rows, schema.sampleSchema.maxItems ?? Infinity);
  const hasConfig = Boolean(Object.keys(schema.configSchema.properties ?? {}).length || Object.keys(state.config).length ||
    readParameterCatalog(schema.configSchema));
  const hasOptions = Boolean(Object.keys(schema.optionSchema.properties ?? {}).length || Object.keys(state.options).length);
  const needsPairing = issues.some((issue) => issue.code === 'PAIRING_CONFIRMATION_REQUIRED');
  const hasPairing = columns.some((column) => column.key === 'fastq_1') || needsPairing || Boolean(state.pairing_confirmation);
  const showPairing = () => {
    setStep('Inputs');
    setPairingOpen(true);
    requestAnimationFrame(() => pairingRef.current?.scrollIntoView?.({ block: 'center' }));
  };
  const reviewBlock = pairingPending || needsPairing
    ? 'Review and confirm the file pairs in Inputs before preparing a run.'
    : !review?.ok || [...intakeIssues, ...localIssues].some((issue) => issue.severity === 'error')
    ? 'Resolve the input issues above before checking.'
    : !state.rows.length ? 'Add records in Inputs to continue.'
    : proposalUnconfirmed ? 'Preparation is paused until the draft revision is verified.'
    : pendingChanges ? 'The draft must be saved and up to date to continue.' : null;

  const focusIssue = (path: string) => {
    setStep('Inputs');
    if (path.startsWith('config') || path.startsWith('options')) {
      setSettingsOpen(true);
      setSettingFocus({ path, sequence: ++focusNonce.current });
      return;
    }
    const sample = /^samples\[(\d+)](?:\.(.+))?$/.exec(path);
    const row = state.rows[sample ? Number(sample[1]) : 0];
    const column = columns.find((item) => item.key === sample?.[2]) ?? columns[0];
    if (row) focusCell(row.row_id, column.key);
    if (needsPairing && path === 'samples') showPairing();
  };

  return (
    <div className="flex min-w-0 flex-col gap-5" data-testid="author-workbench">
      <DraftNavigationGuard saveState={saveState} revisionCheck={revisionCheck} invalidYaml={invalidYaml} exportCopy={workbench.exportLocalCopy} />
      <header className="flex flex-wrap items-center justify-between gap-3">
        <div className="min-w-0">
          <h1 className="m-0 break-words text-[28px] font-semibold tracking-tight">Input draft</h1>
          <p className="mb-0 mt-1 break-all text-sm text-ink-muted">
            {workflowId} · <span role="status">Draft {unconfirmed ? 'save unconfirmed · last known revision' : `${saveState} · revision`} {draft.revision}
              {revisionCheck === 'paused' && ' · Saving paused'}
              {revisionCheck === 'checking' && ' · Checking revision…'}
            </span>
          </p>
        </div>
        <div className="flex flex-wrap items-center gap-2">
          <Button variant="ghost" size="sm" aria-expanded={detailsOpen} aria-controls="draft-details" onClick={() => setDetailsOpen(!detailsOpen)}>
            Draft details
          </Button>
          <Button variant="ghost" size="sm" disabled={pendingChanges || !workbench.ready} onClick={() => setProposalOpen(true)}>
            Import proposal
          </Button>
          <Button variant="ghost" size="sm" onClick={workbench.exportLocalCopy}>
            <Download aria-hidden="true" size={14} /> Export local copy
          </Button>
          {(hasConfig || hasOptions) && (
            <Button size="sm" aria-expanded={settingsOpen && step === 'Inputs'} aria-controls="workflow-settings"
              onClick={() => { setSettingsOpen(step !== 'Inputs' || !settingsOpen); setStep('Inputs'); }}>
              <SlidersHorizontal aria-hidden="true" size={14} /> Workflow settings
            </Button>
          )}
        </div>
      </header>
      {proposalOpen && (
        <Suspense fallback={<p role="status">Opening proposal review…</p>}>
          <ImportProposal close={() => setProposalOpen(false)} />
        </Suspense>
      )}
      <dl id="draft-details" hidden={!detailsOpen} className="m-0 grid grid-cols-[auto_minmax(0,1fr)] gap-x-4 gap-y-1 rounded-xl bg-surface-inset p-3 text-xs text-ink-muted">
        <dt>Draft ID</dt><dd className="m-0 font-mono">{draft.draft_id}</dd>
        <dt>Contract SHA-256</dt><dd className="m-0 font-mono">{draft.contract_sha256}</dd>
      </dl>
      <nav aria-label="Authoring steps" className="step-tabs">
        {(['Inputs', 'Review'] as const).map((item) => (
          <button key={item} type="button" aria-current={step === item ? 'page' : undefined} onClick={() => setStep(item)}>
            {item}
          </button>
        ))}
      </nav>

      {saveState === 'conflict' && (
        <section role="alert" className="notice notice-error flex flex-wrap items-center justify-between gap-2">
          <span>409 REVISION/CONTRACT CONFLICT · Editing and submission paused. Export a copy before replacing local changes.</span>
          <Button size="sm" variant="primary" onClick={() => void workbench.loadServerDraft()}>Load server draft</Button>
        </section>
      )}
      {checkError}
      {proposalUnconfirmed ? (
        <section role="alert" className="notice notice-error flex flex-wrap items-center justify-between gap-2">
          <span>We could not confirm whether the proposal was applied.{' '}
            <Link className="font-medium underline" to="/runs" target="_blank" rel="noopener noreferrer" title="Open Runs in a new tab">Check Runs first</Link>,
            then check the draft revision.</span>
          {!revisionCheck && <Button size="sm" onClick={() => void workbench.checkRevision()}>Check draft revision</Button>}
        </section>
      ) : (saveState === 'error' || unconfirmed) && !revisionCheck && (
        <section role="alert" className="notice notice-error flex flex-wrap items-center justify-between gap-2">
          <span>{unconfirmed
            ? 'We could not confirm whether your draft was saved. Export a local copy or retry the save.'
            : 'Draft not saved. Your edits are still available here.'}</span>
          <Button size="sm" disabled={invalidInputs.size > 0} onClick={() => void workbench.saveNow().catch(() => undefined)}>Retry save</Button>
        </section>
      )}
      {issues.length > 0 && (
        <section aria-label="Input issues" className="border-l-2 border-status-filtered pl-3">
          <h2 className="panel-title" role="status">{issues.length} {issues.length === 1 ? 'item needs' : 'items need'} attention</h2>
          <ul className="m-0 max-h-44 list-none divide-y divide-border-hairline overflow-y-auto p-0 [overflow-wrap:anywhere]">
            {issues.map((issue, index) => (
              <IssueLink key={`${issue.code}-${issue.path}-${index}`} issue={issue} onFocus={focusIssue} />
            ))}
          </ul>
        </section>
      )}
      {pairingPending && (
        <section className="notice notice-warning flex flex-wrap items-center justify-between gap-2">
          <span>Proposed pairs are waiting for confirmation. They are excluded from the draft until applied.</span>
          <Button size="sm" onClick={showPairing}>Check pairs</Button>
        </section>
      )}
      {invalidYaml && <p role="alert" className="notice notice-error">Correct the YAML in Workflow settings before continuing.</p>}
      {invalidNumbers && <p role="alert" className="notice notice-error">Correct the numbers in Workflow settings before saving.</p>}
      {changes.length > 0 && (
        <section className="flex flex-wrap items-center gap-2 text-sm" aria-label="Changed settings">
          <span className="text-ink-muted">Changed settings</span>
          {changes.map((change) => (
            <Button key={change.path} size="sm" title={change.path} onClick={() => focusIssue(change.path)}>
              <span className="break-all text-left">{change.label} = {change.value}</span>
            </Button>
          ))}
        </section>
      )}

      <fieldset disabled={locked} hidden={step !== 'Inputs'} className="m-0 min-w-0 space-y-5 border-0 p-0">
        <DraftInputContext.Provider value={{ invalidInputs, setInvalidInput }}>
          <div id="workflow-settings" hidden={!settingsOpen} className="space-y-2 rounded-xl border border-border-hairline">
            {(!configForm || !optionsValue) && (
              <p role="alert" className="notice notice-error">Could not resolve workflow defaults. Your draft is unchanged.</p>
            )}
            {showConfig && hasConfig && configForm && (
              <Suspense fallback={<p role="status" className="p-4 text-sm">Loading parameters…</p>}>
                <ConfigEditor {...configForm} onChange={workbench.updateConfig} locked={locked}
                  focus={settingFocus?.path.startsWith('config') ? settingFocus : null} onFocusHandled={() => setSettingFocus(null)} />
              </Suspense>
            )}
            {showOptions && hasOptions && optionsValue && (
              <div ref={optionsRef} tabIndex={-1}>
                <OptionsEditor schema={schema.optionSchema} value={optionsValue} onChange={workbench.updateOptions} />
              </div>
            )}
          </div>
        </DraftInputContext.Provider>
        <SampleTable
          referenceSource={{ workflow_id: workflowId, version: draft.pack_lock_sha256 ?? draft.contract_sha256 }}
          rows={state.rows}
          columns={columns}
          description={describeRecord(schema)}
          summary={summary}
          maxRows={maxRows}
          focusTarget={focusTarget}
          onFocusHandled={() => setFocusTarget(null)}
          cellIssues={cellIssues}
          onImport={() => setImportOpen(true)}
          onEdit={(edit) => workbench.update({ type: 'set_cell', ...edit })}
          onAdd={() => {
            const row = createEmptySampleRow(schema);
            workbench.update({ type: 'add_rows', rows: [row] });
            focusCell(row.row_id, (columns.find((column) => !column.readOnly) ?? columns[0]).key);
          }}
          onRemove={(rowIds) => workbench.update({ type: 'remove_rows', row_ids: rowIds })}
          onFillDown={(rowIds, column, value) =>
            workbench.updateMany(rowIds.map((row_id) => ({ type: 'set_cell' as const, row_id, column, value })))
          }
        />
        {importOpen && (
          <ImportRecords key={draft.contract_sha256} schema={schema} state={state} samples={samples} bindings={draft.intake.bindings} maxRows={maxRows}
            appendIssue={saveState === 'error' && review && !review.ok ? review.message : undefined}
            disabled={importPaused} onClose={() => setImportOpen(false)}
            onImport={(rows, replace) => {
              if (replace) {
                workbench.replaceState({ ...state, rows, pairing_confirmation: null });
                setPairingOpen(false);
                setProposedRevision(null);
              } else {
                workbench.update({ type: 'add_rows', rows });
              }
              setImportOpen(false);
              focusCell(rows[0].row_id, columns[0].key);
            }} />
        )}
        {hasPairing && (
          <div ref={pairingRef} className="space-y-2">
            <Button size="sm" aria-expanded={pairingOpen} onClick={() => setPairingOpen(!pairingOpen)}>
              <ScanSearch aria-hidden="true" size={14} /> Scan files &amp; confirm pairs
            </Button>
            {state.pairing_confirmation && <span className="ml-2 text-xs text-ink-muted">Pairing confirmed · {state.pairing_confirmation.confirmed_at}</span>}
            {(pairingOpen || pairingPending) && (
              <div hidden={!pairingOpen}>
                <PairingReconciliation key={draft.revision} workflowId={workflowId} draftId={draft.draft_id}
                  revision={draft.revision} contractSha256={draft.contract_sha256} frozen={pendingChanges}
                  onProposal={setProposedRevision} onApply={workbench.applyPairing} />
              </div>
            )}
          </div>
        )}
      </fieldset>
      {step === 'Review' && (
        <ReviewPanel
          samples={review?.ok ? review.payload.samples : []}
          columns={columns}
          summary={summary}
          validation={workbench.validation}
          pending={workbench.validating}
          blockedReason={reviewBlock}
          pendingStep={workbench.pendingStep}
          onSubmit={workbench.submitReview}
          creating={workbench.creating}
          onEdit={() => setStep('Inputs')}
        />
      )}
    </div>
  );
}
