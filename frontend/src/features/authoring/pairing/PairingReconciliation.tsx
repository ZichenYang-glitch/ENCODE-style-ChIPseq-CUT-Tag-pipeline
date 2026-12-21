import { useMemo, useState } from 'react';
import { useMutation, useQuery } from '@tanstack/react-query';
import type { RJSFSchema } from '@rjsf/utils';
import { Check, ScanSearch } from 'lucide-react';
import { createIntakeScan, listIntakeScanRoots } from '../../../api/generated/intake/intake';
import type { PairingProposal } from '../../../api/generated/models';
import { PLATFORM_AUTHORING_LIMITS, type SampleColumn } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';
import { Button } from '../../../components/ui/button';
import { DigestCopy } from '../../../components/scientific/DigestCopy';
import { StatusPill } from '../../../components/scientific/StatusPill';
import { isWriteRejection } from '../model/useIntakeWorkbench';
import {
  buildPairingCompletionPlan,
  fetchCompatibleReferenceSummary,
  needsReferenceResolution,
  validateCompletionCell,
  type CompletionField,
  type ReferenceLookupState,
} from './pairingCompletion';

function isCompletionFieldSkipped(
  field: CompletionField,
  skipAll: boolean,
  skipped: Record<string, boolean>,
): boolean {
  if (Object.prototype.hasOwnProperty.call(skipped, field.key)) {
    return Boolean(skipped[field.key]);
  }
  return skipAll && field.suggestedValue !== null;
}

function formatBytes(bytes: number): string {
  if (bytes < 1024) return `${bytes} B`;
  const units = ['KiB', 'MiB', 'GiB', 'TiB'];
  let val = bytes / 1024;
  let idx = 0;
  while (val >= 1024 && idx < units.length - 1) {
    val /= 1024;
    idx += 1;
  }
  return `${val.toFixed(1)} ${units[idx]}`;
}

export function PairingReconciliation({
  workflowId,
  draftId,
  revision,
  contractSha256,
  frozen = false,
  fileColumn,
  sampleColumns,
  sampleSchema,
  existingRows,
  maxCellLength = PLATFORM_AUTHORING_LIMITS.max_sample_cell_length,
  onApply,
  onProposal,
}: {
  workflowId: string;
  draftId: string;
  revision: number;
  contractSha256: string;
  frozen?: boolean;
  fileColumn?: string;
  sampleColumns?: SampleColumn[];
  sampleSchema?: RJSFSchema;
  existingRows?: DraftSampleRow[];
  maxCellLength?: number;
  onApply: (proposal: PairingProposal, completions?: Record<string, string>) => Promise<void>;
  onProposal: (revision: number | null) => void;
}) {
  const roots = useQuery({ queryKey: ['intake-roots', workflowId], queryFn: ({ signal }) => listIntakeScanRoots({ signal }) });
  const [rootId, setRootId] = useState('');
  const [prefix, setPrefix] = useState('');
  const [applyError, setApplyError] = useState(false);
  const [edits, setEdits] = useState<Record<string, string>>({});
  const [skipped, setSkipped] = useState<Record<string, boolean>>({});
  const [skipAll, setSkipAll] = useState(false);
  const root = roots.data?.roots.find((item) => item.root_id === rootId);
  const invalidPrefix = prefix !== '' && (!prefix.trim() || prefix.includes('\\') ||
    prefix.split('/').some((part) => !part || part === '.' || part === '..'));
  const scan = useMutation({
    mutationFn: async () => {
      const request = {
        root_id: rootId, ...(prefix && { prefix }),
        draft_id: draftId, base_revision: revision, contract_sha256: contractSha256,
      };
      const response = await createIntakeScan(request);
      const item = response.pairing_proposal;
      if (item && (response.scan_id !== item.scan_id || item.draft_id !== draftId ||
          item.base_revision !== revision || item.contract_sha256 !== contractSha256)) {
        throw new Error('Stale pairing proposal');
      }
      if (!fileColumn || !item?.entries.length) return response;

      // Proposals cover the entire scan. Resolve just their files, even when
      // unrelated entries fill the first page. Never confirm an opaque ID.
      const needed = new Set(item.entries.map(entry => entry.cells[fileColumn]));
      const files = response.files.filter(file => needed.delete(file.file_ref));
      const cursors = new Set<string>();
      let cursor = response.next_cursor;
      while (needed.size) {
        if (!cursor || cursors.has(cursor)) throw new Error('Missing file paths');
        cursors.add(cursor);
        const page = await createIntakeScan({ ...request, cursor });
        if (page.scan_id !== response.scan_id || page.pairing_proposal?.proposal_digest !== item.proposal_digest) {
          throw new Error('Stale file selection');
        }
        files.push(...page.files.filter(file => needed.delete(file.file_ref)));
        cursor = page.next_cursor;
      }
      return { ...response, files };
    },
  });
  const clear = () => {
    // Detach the observer so a late scan cannot publish its result or notify the draft.
    scan.reset();
    onProposal(null);
    setApplyError(false);
    setEdits({});
    setSkipped({});
    setSkipAll(false);
  };
  const result = scan.data;
  const proposal = result?.pairing_proposal;
  const displayPaths = useMemo(() => new Map(
    fileColumn ? result?.files.map((file) => [file.file_ref, file.display_path] as const) : [],
  ), [fileColumn, result]);
  const blocking = proposal?.issues.some((issue) => issue.severity === 'error') ?? false;
  const canScan = root && !invalidPrefix && !scan.isPending && !frozen;
  const shouldLookupReferences = useMemo(
    () => needsReferenceResolution(proposal ?? undefined, sampleColumns, existingRows),
    [proposal, sampleColumns, existingRows],
  );
  const referenceQuery = useQuery({
    queryKey: ['pairing-compatible-references', workflowId, contractSha256],
    queryFn: ({ signal }) => fetchCompatibleReferenceSummary(workflowId, signal),
    enabled: shouldLookupReferences,
    staleTime: 0,
    gcTime: 0,
    retry: false,
  });
  const referenceState: ReferenceLookupState = !shouldLookupReferences
    ? { status: 'idle' }
    : referenceQuery.isPending || referenceQuery.isFetching
      ? { status: 'loading' }
      : referenceQuery.isError
        ? { status: 'error' }
        : (referenceQuery.data ?? { status: 'error' });

  const completionPlan = useMemo(
    () => buildPairingCompletionPlan({
      proposal: proposal ?? undefined,
      sampleColumns,
      sampleSchema,
      existingRows,
      referenceState,
      maxCellLength,
    }),
    [proposal, sampleColumns, sampleSchema, existingRows, referenceState, maxCellLength],
  );

  const isFieldSkipped = (field: CompletionField) => isCompletionFieldSkipped(field, skipAll, skipped);

  const fieldValue = (field: CompletionField) => {
    if (isFieldSkipped(field)) return '';
    if (Object.prototype.hasOwnProperty.call(edits, field.key)) return edits[field.key];
    return field.suggestedValue ?? '';
  };

  const completionValidation = useMemo(() => {
    const errors = new Map<string, { message: string; details?: string }>();
    const accepted: Record<string, string> = {};
    for (const field of completionPlan.fields) {
      if (field.inputMode === 'readonly_note') continue;
      const isSkipped = isCompletionFieldSkipped(field, skipAll, skipped);
      const value = isSkipped
        ? ''
        : Object.prototype.hasOwnProperty.call(edits, field.key)
          ? edits[field.key]
          : (field.suggestedValue ?? '');
      if (value === '') continue;
      const check = validateCompletionCell(field.column, sampleSchema, value, maxCellLength);
      if (!check.ok) {
        errors.set(field.key, { message: check.message, details: check.details });
      } else {
        accepted[field.key] = value;
      }
    }
    return { errors, accepted };
  }, [completionPlan.fields, edits, skipped, skipAll, sampleSchema, maxCellLength]);

  const suggestedFields = completionPlan.fields.filter((field) => field.suggestedValue !== null);
  const anySuggestedActive = suggestedFields.some((field) => fieldValue(field) !== '');
  const anySuggestedModifiedOrSkipped =
    skipAll ||
    suggestedFields.some(
      (field) => isFieldSkipped(field) || Object.prototype.hasOwnProperty.call(edits, field.key),
    );
  const hasCompletionErrors = completionValidation.errors.size > 0;

  return (
    <section className="panel flex h-full flex-col overflow-hidden">
      <header className="panel-header">
        <div>
          <h2 className="panel-title">{fileColumn ? 'Select input files' : 'File pairing'}</h2>
          <p className="m-0 text-xs text-ink-muted">{fileColumn ? 'Check the file for each sample before adding it to the draft.' : 'Scan a folder and its subfolders. Only confirmed pairs enter this draft.'}</p>
        </div>
        {proposal && (
          <StatusPill
            status={blocking ? 'FAILED' : 'READY'}
            label={blocking ? (fileColumn ? 'Check files' : 'Pairing Blocked') : `${proposal.entries.length} proposed ${proposal.entries.length === 1 ? 'change' : 'changes'}`}
          />
        )}
      </header>
      <form className="flex flex-wrap items-end gap-3 border-b border-border-hairline bg-surface-inset/25 p-3"
        onSubmit={(event) => {
          event.preventDefault();
          if (!canScan) return;
          clear();
          scan.mutate(undefined, { onSuccess: (response) => {
            onProposal(response.pairing_proposal ? revision : null);
          } });
        }}>
        <div className="min-w-0 grow basis-48">
          <label className="label" htmlFor="scan-root">Controlled intake root</label>
          <select id="scan-root" className="input" value={rootId} disabled={frozen} onChange={(event) => { clear(); setRootId(event.target.value); }}>
            <option value="">Select a root…</option>
            {roots.data?.roots.map((root) => (
              <option key={root.root_id} value={root.root_id}>{root.display_name}</option>
            ))}
          </select>
        </div>
        <div className="min-w-0 grow basis-64">
          <label className="label" htmlFor="scan-prefix">Subfolder (optional)</label>
          <input id="scan-prefix" className="input" value={prefix} disabled={!root || frozen}
            autoComplete="off" autoCapitalize="none" spellCheck={false} placeholder="project-a/batch-01"
            aria-describedby="scan-scope" aria-invalid={invalidPrefix}
            onChange={(event) => { clear(); setPrefix(event.target.value); }} />
        </div>
        <Button type="submit" variant="primary" disabled={!canScan}>
          <ScanSearch aria-hidden="true" size={14} />
          {scan.isPending ? 'Scanning…' : fileColumn ? 'Scan folder' : 'Scan & Propose Pairs'}
        </Button>
        <p id="scan-scope" className="m-0 min-w-0 basis-full text-xs text-ink-muted [overflow-wrap:anywhere]">
          {!root ? 'Select a root, then enter a relative subfolder or leave it blank to scan the entire root.'
            : invalidPrefix ? <span role="alert" className="text-status-failed">Enter folder names separated by a single /, like project-a/batch-01. Leave blank to scan the entire root.</span>
            : <>Scan scope · <strong className="text-ink">{root.display_name}</strong> / {prefix
              ? <code className="whitespace-pre-wrap text-ink">{prefix}</code> : 'Entire root'}</>}
        </p>
      </form>
      {roots.isError && <p role="alert" className="notice notice-error m-3">Unable to load the available scan roots.</p>}
      {roots.data?.roots.length === 0 && <p role="status" className="notice m-3">No controlled scan roots are available.</p>}
      {scan.isError && <p role="alert" className="notice notice-error m-3">Scan failed. {fileColumn ? 'Check the folder or scan a smaller subfolder to see all file paths.' : 'Check the selected root and relative subfolder, then try again.'}</p>}
      {applyError && <p role="alert" className="notice notice-error m-3">{fileColumn ? 'Files' : 'Pairing'} could not be confirmed. Check the saved draft and scan again.</p>}
      {result && (
        <div className="grid gap-3 p-3 2xl:grid-cols-[minmax(0,1fr)_minmax(0,1fr)]">
          <div className="min-w-0">
            <h3 className="mb-1.5 mt-0 text-xs font-semibold text-ink">{fileColumn && proposal?.entries.length ? 'Selected files' : 'Scanned files'} · root-relative only ({result.files.length})</h3>
            <div className="max-h-56 overflow-auto rounded-md border border-border-hairline">
              <table className="data-table">
                <thead>
                  <tr>
                    <th>Display path</th>
                    <th className="whitespace-nowrap text-right">Size</th>
                    <th>Modified</th>
                  </tr>
                </thead>
                <tbody>
                  {result.files.map((file) => (
                    <tr key={file.file_ref}>
                      <td>
                        <span className="font-mono text-xs text-ink">{file.display_path}</span>
                        {!fileColumn && <span className="block font-mono text-[10px] text-ink-muted">{file.file_ref}</span>}
                      </td>
                      <td className="metric whitespace-nowrap text-right" title={`${file.size_bytes} bytes`}>{formatBytes(file.size_bytes)}</td>
                      <td className="metric text-ink-muted">{file.mtime}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>

          <div className="min-w-0">
            <h3 className="mb-1.5 mt-0 text-xs font-semibold text-ink">Proposed changes · human confirmation required</h3>
            {proposal ? (
              <div className="grid grid-cols-1 gap-2.5">
                <div className="flex flex-wrap items-center gap-2 rounded-md border border-border-hairline bg-surface-inset/50 px-2.5 py-1.5 text-xs text-ink-muted">
                  <span>Proposal <code className="metric-chip">{proposal.proposal_id}</code></span>
                  <span aria-hidden="true">·</span>
                  <span>expires <span className="metric text-ink">{proposal.expires_at}</span></span>
                </div>
                <DigestCopy value={proposal.proposal_digest} label="Proposal SHA-256" showLabel />
                <ul className="m-0 max-h-40 list-none space-y-1.5 overflow-auto p-0">
                  {proposal.entries.map((entry, index) => (
                    <li className="rounded-md border border-border-hairline bg-surface-inset/30 p-2 text-xs" key={`${entry.row_id}-${index}`}>
                      <div className="flex items-center gap-2">
                        <span className={`rounded border px-1.5 py-px font-mono text-[10px] font-semibold uppercase ${entry.operation === 'add' ? 'tone-published text-status-published' : 'tone-cached text-status-cached'}`}>
                          {entry.operation === 'add' ? 'Add' : 'Modify'}
                        </span>
                        <span className="font-mono text-ink">{entry.row_id ?? 'new stable row'}</span>
                      </div>
                      <span className="mt-1 block font-mono text-[11px] text-ink-muted">
                        {Object.entries(entry.cells).map(([key, value]) => {
                          const label = key === fileColumn && value ? displayPaths.get(value) : undefined;
                          return `${key}=${label ?? (value || '<"">')}`;
                        }).join(' · ')}
                      </span>
                    </li>
                  ))}
                </ul>
                {!blocking && completionPlan.reason && (
                  <p role="status" className="notice m-0 text-xs">{completionPlan.reason}</p>
                )}
                {!blocking && completionPlan.eligible && completionPlan.fields.length > 0 && (
                  <section aria-label="Suggested draft completions" className="rounded-md border border-border-hairline bg-surface-inset/30 p-2.5 text-xs">
                    <div className="flex flex-wrap items-center justify-between gap-2">
                      <div className="min-w-0">
                        <h4 className="m-0 text-xs font-semibold text-ink">Suggested draft completions · review before applying</h4>
                        <p className="m-0 mt-0.5 text-[11px] text-ink-muted">
                          {fileColumn ? 'Fills empty fields on this new record.' : 'Fills empty fields on this new paired record after confirming pairs.'} Existing records and confirmed files stay unchanged.
                        </p>
                      </div>
                      {(suggestedFields.length > 0 || anySuggestedModifiedOrSkipped) && (
                        <div className="flex flex-wrap gap-1.5">
                          {anySuggestedActive && (
                            <Button
                              type="button"
                              size="sm"
                              variant="ghost"
                              disabled={frozen}
                              onClick={() => {
                                setSkipAll(true);
                                setSkipped((prev) => {
                                  const next = { ...prev };
                                  for (const field of suggestedFields) delete next[field.key];
                                  return next;
                                });
                              }}
                            >
                              Skip all suggestions
                            </Button>
                          )}
                          {anySuggestedModifiedOrSkipped && (
                            <Button
                              type="button"
                              size="sm"
                              variant="ghost"
                              disabled={frozen}
                              onClick={() => {
                                setSkipAll(false);
                                setEdits((prev) => {
                                  const next = { ...prev };
                                  for (const field of suggestedFields) delete next[field.key];
                                  return next;
                                });
                                setSkipped((prev) => {
                                  const next = { ...prev };
                                  for (const field of suggestedFields) delete next[field.key];
                                  return next;
                                });
                              }}
                            >
                              Restore suggestions
                            </Button>
                          )}
                        </div>
                      )}
                    </div>
                    <ul className="m-0 mt-2.5 list-none space-y-2 p-0">
                      {completionPlan.fields.map((field) => {
                        const value = fieldValue(field);
                        const isSkipped = isFieldSkipped(field);
                        const issue = completionValidation.errors.get(field.key);
                        const inputId = `pairing-completion-${field.key}`;
                        const hintId = `pairing-completion-hint-${field.key}`;
                        const canSkipOrToggle = field.inputMode !== 'readonly_note' && (field.suggestedValue !== null || value !== '' || isSkipped);

                        return (
                          <li key={field.key} className="rounded border border-border-hairline bg-surface p-2">
                            <div className="flex flex-wrap items-center justify-between gap-2">
                              <div className="flex min-w-0 flex-wrap items-center gap-1.5">
                                <label htmlFor={field.inputMode !== 'readonly_note' ? inputId : undefined} className="font-medium text-ink">
                                  {field.label}
                                  {field.required && <span aria-label="required"> *</span>}
                                </label>
                                <span className="metric-chip">{field.badge}</span>
                              </div>
                              {canSkipOrToggle && (
                                <label className="flex cursor-pointer items-center gap-1.5 text-[11px] text-ink-muted">
                                  <input
                                    type="checkbox"
                                    className="size-4 shrink-0 appearance-auto p-0 accent-accent before:hidden"
                                    aria-label={`Include ${field.key}`}
                                    disabled={frozen}
                                    checked={!isSkipped && value !== ''}
                                    onChange={(event) => {
                                      const checked = event.target.checked;
                                      setSkipped((prev) => ({ ...prev, [field.key]: !checked }));
                                      if (checked && edits[field.key] === '' && field.suggestedValue !== null) {
                                        setEdits((prev) => {
                                          const copy = { ...prev };
                                          delete copy[field.key];
                                          return copy;
                                        });
                                      }
                                    }}
                                  />
                                  <span>{isSkipped || value === '' ? 'Skipped' : 'Include'}</span>
                                </label>
                              )}
                            </div>

                            {field.inputMode === 'select' && field.options && (
                              <select
                                id={inputId}
                                className="input mt-1.5 font-mono text-xs"
                                disabled={frozen || isSkipped}
                                value={value}
                                aria-describedby={hintId}
                                aria-invalid={issue ? true : undefined}
                                onChange={(event) => {
                                  const next = event.target.value;
                                  setSkipped((prev) => ({ ...prev, [field.key]: false }));
                                  setEdits((prev) => ({ ...prev, [field.key]: next }));
                                }}
                              >
                                <option value="">Leave blank for now</option>
                                {field.options.map((option) => (
                                  <option key={option} value={option}>
                                    {field.optionLabels?.[option] ?? (field.key === 'strandedness' && option === 'auto' ? 'auto (auto-detect)' : option)}
                                  </option>
                                ))}
                              </select>
                            )}

                            {field.inputMode === 'text' && (
                              <input
                                id={inputId}
                                type="text"
                                className="input mt-1.5 font-mono text-xs"
                                disabled={frozen || isSkipped}
                                value={value}
                                placeholder={isSkipped ? 'Skipped — leave blank for sample table' : 'Leave blank or enter value'}
                                autoComplete="off"
                                autoCapitalize="none"
                                spellCheck={false}
                                aria-describedby={hintId}
                                aria-invalid={issue ? true : undefined}
                                onChange={(event) => {
                                  const next = event.target.value;
                                  setSkipped((prev) => ({ ...prev, [field.key]: false }));
                                  setEdits((prev) => ({ ...prev, [field.key]: next }));
                                }}
                              />
                            )}

                            <p id={hintId} className="m-0 mt-1 text-[11px] text-ink-muted [overflow-wrap:anywhere]">
                              {field.hint}
                            </p>

                            {issue && (
                              <div role="alert" className="mt-1.5 text-[11px] text-status-failed">
                                <p className="m-0 font-medium">{issue.message}</p>
                                {issue.details && (
                                  <details className="mt-1 text-ink-muted">
                                    <summary className="cursor-pointer select-none hover:text-ink">Technical details</summary>
                                    <code className="mt-0.5 block break-all rounded bg-surface-inset px-1.5 py-0.5 font-mono text-[11px]">
                                      {issue.details}
                                    </code>
                                  </details>
                                )}
                              </div>
                            )}
                          </li>
                        );
                      })}
                    </ul>
                  </section>
                )}
                {proposal.issues.length > 0 && (
                  <ul className="notice notice-warning mb-0 mt-2 pl-5 text-xs">
                    {proposal.issues.map((issue, index) => (
                      <li key={`${issue.code}-${index}`}><strong className="font-mono">{issue.code}</strong> · {issue.message}</li>
                    ))}
                  </ul>
                )}
                <Button className="justify-self-start" variant="primary" disabled={blocking || frozen || hasCompletionErrors} onClick={() => {
                  setApplyError(false);
                  const accepted = Object.keys(completionValidation.accepted).length > 0
                    ? completionValidation.accepted
                    : undefined;
                  const promise = accepted ? onApply(proposal, accepted) : onApply(proposal);
                  void promise.catch((error) => {
                    // Revision recovery can keep this panel mounted at the same revision.
                    // Retire only the submitted proposal and let the workbench show recovery.
                    if (!isWriteRejection(error)) return clear();
                    if (error.status === 422) clear();
                    setApplyError(true);
                  });
                }}>
                  <Check aria-hidden="true" size={14} /> {fileColumn ? 'Add files to draft' : 'Apply Confirmed Pairs'}
                </Button>
                {hasCompletionErrors && (
                  <p role="alert" className="m-0 text-xs text-status-failed">Fix or clear the highlighted completion value before {fileColumn ? 'adding files' : 'applying pairs'}.</p>
                )}
                {blocking && (
                  <p className="m-0 text-xs text-status-failed">{fileColumn ? 'Resolve file conflicts' : 'Resolve pairing conflicts'} before confirmation. Draft remains unchanged.</p>
                )}
              </div>
            ) : (
              <p className="notice m-0">{fileColumn ? 'No matching files found.' : 'No pairing proposal was issued.'} Unmatched or ambiguous files remain outside the draft.</p>
            )}
          </div>
        </div>
      )}
    </section>
  );
}
