import { deepEquals } from '@rjsf/utils';
import { useEffect, useState } from 'react';
import { createIntakeScan } from '../../../api/generated/intake/intake';
import type { IntakeDraftWorkbenchV1, IntakeScanResponse, PairingProposal, SavedSample } from '../../../api/generated/models';
import { Button } from '../../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../../components/ui/dialog';
import type { WorkbenchSchema } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';
import { detailKeys, detailLabels, validAnnotations } from '../../../domain/samples/sampleDetails';
import { duplicateHints } from '../../packs/listHints';
import { draftSizeIssue, recordImportIssue } from '../model/draftFeedback';
import type { IntakeState } from '../model/intakeReducer';
import { displayColumns, sampleIdentity } from './recordSummary';

const sourceKey = (hit: SavedSample) => hit.record + ':' + (hit.run_id ?? 'draft');

// HTML collapses spaces. Keep otherwise indistinguishable sample labels visible.
function displayValue(value: string) {
  return value.trim() !== value || /\s{2}/.test(value) ? JSON.stringify(value) : value;
}

export function ReuseSamples({ draft, schema, state, maxRows, paused, onClose, onAppend, onPair }: {
  draft: IntakeDraftWorkbenchV1;
  schema: WorkbenchSchema;
  state: IntakeState;
  maxRows: number;
  paused: boolean;
  onClose: () => void;
  onAppend: (rows: DraftSampleRow[]) => void;
  onPair: (proposal: PairingProposal) => Promise<void>;
}) {
  const { draft_id, revision: base_revision, contract_sha256 } = draft;
  const [query, setQuery] = useState('');
  const [cursor, setCursor] = useState('');
  const [page, setPage] = useState<IntakeScanResponse>();
  const [selected, setSelected] = useState<SavedSample[]>([]);
  const [preview, setPreview] = useState<DraftSampleRow[] | PairingProposal>();
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState('');
  const columns = displayColumns(schema.sampleColumns);
  const identity = sampleIdentity(columns);

  useEffect(() => {
    const controller = new AbortController();
    const timer = window.setTimeout(async () => {
      try {
        const result = await createIntakeScan({
          draft_id, base_revision, contract_sha256, sample_query: query, ...(cursor && { cursor }),
        }, { signal: controller.signal });
        if (!result.saved_samples || result.saved_samples.some(hit => hit.annotations !== undefined && !validAnnotations(hit.annotations))) throw new Error();
        if (!controller.signal.aborted) setPage(result);
      } catch {
        if (!controller.signal.aborted) setError('Could not search saved samples. Check the draft revision and try again.');
      }
    }, query ? 250 : 0);
    return () => { window.clearTimeout(timer); controller.abort(); };
  }, [draft_id, base_revision, contract_sha256, query, cursor]);

  function search(text: string, next = '') {
    setCursor(next);
    setQuery(text);
    setPage(undefined);
    setError('');
  }

  // Pairing sends a short command, but the next autosave must fit the expanded rows.
  function appendSizeIssue(rows: DraftSampleRow[]) {
    return draftSizeIssue(draft, { ...state, rows: [...state.rows, ...rows] }, schema.limits.max_request_bytes);
  }

  async function review() {
    setError('');
    const first = selected[0];
    if (!first.has_files) {
      const rows = selected.map(hit => ({
        row_id: crypto.randomUUID(),
        cells: Object.fromEntries(columns.map(({ key }) => [key, hit.cells[key] ?? ''])),
        ...(hit.annotations && { annotations: hit.annotations }),
      }));
      const issue = recordImportIssue(schema, state, rows, false, draft.intake.bindings) ?? appendSizeIssue(rows);
      if (issue) setError(issue);
      else setPreview(rows);
      return;
    }
    if (!first.run_id) return;
    setBusy(true);
    try {
      const { pairing_proposal: proposal } = await createIntakeScan({
        draft_id, base_revision, contract_sha256, sample_run_id: first.run_id, records: selected.map(hit => hit.record),
      });
      if (!proposal || proposal.draft_id !== draft_id || proposal.base_revision !== base_revision ||
          proposal.contract_sha256 !== contract_sha256 || proposal.issues.length || proposal.entries.length !== selected.length ||
          proposal.entries.some((entry, i) => entry.operation !== 'add' ||
            !deepEquals(entry.annotations ?? {}, selected[i].annotations ?? {}) ||
            Object.entries(selected[i].cells).some(([key, value]) => entry.cells[key] !== value))) throw new Error();
      const issue = appendSizeIssue(proposal.entries.map(({ cells, annotations }, index) => ({
        row_id: `scan-${proposal.proposal_id}-${index}`, cells, ...(annotations && { annotations }),
      })));
      if (issue) setError(issue);
      else setPreview(proposal);
    } catch {
      setError('Could not verify these records. Check the draft and use Scan files & confirm pairs to pair files again.');
    } finally { setBusy(false); }
  }

  async function append() {
    if (!preview) return;
    if (Array.isArray(preview)) return onAppend(preview);
    setBusy(true);
    try {
      await onPair(preview);
      onClose();
    } catch {
      setPreview(undefined);
      setError('Could not confirm the file pairs. Check the saved revision and pair the files again.');
    } finally { setBusy(false); }
  }

  const full = state.rows.length + selected.length > maxRows;
  const items = preview ? selected : page?.saved_samples;
  const sources = items?.map(hit => ({
    hit, name: identity && hit.cells[identity], time: new Date(hit.created_at).toLocaleString(),
  }));
  const hints = duplicateHints((sources ?? []).flatMap(({ hit, name, time }) => hit.run_id ? [{
    id: sourceKey(hit), label: JSON.stringify([name, time, hit.record]),
  }] : []));
  return (
    <Dialog open onOpenChange={() => { if (!busy) onClose(); }}>
      <DialogContent className="w-[min(44rem,calc(100vw-2rem))] space-y-3 text-sm">
        <DialogTitle>{preview ? 'Review samples' : 'Reuse samples'}</DialogTitle>
        <DialogDescription className="text-ink-muted">
          {preview ? `Append ${selected.length} to the draft. Keep ${state.rows.length} existing record${state.rows.length === 1 ? '' : 's'}. The source stays unchanged.`
            : 'Search your runs from this workflow version and the latest saved draft. Saving the draft makes its rows searchable.'}
        </DialogDescription>
        {!preview && <input type="search" className="input" placeholder="Sample name or field value"
          aria-label="Search saved samples" value={query} maxLength={256} disabled={busy} onChange={e => search(e.target.value)} />}
        {!items && !error && <p role="status">Searching…</p>}
        {!preview && page && !page.has_runs && <p className="text-ink-muted">No previous runs yet. Only your saved draft is available.</p>}
        {!preview && page?.incompatible_runs && <p className="notice notice-warning">Other workflow versions are excluded. Check their columns and file pairs before entering those samples.</p>}
        {items?.length === 0 && <p role="status">No matching saved records.</p>}
        <ul className="m-0 max-h-[40vh] list-none divide-y divide-border-hairline overflow-auto p-0">
          {sources?.map(({ hit, name, time }) => {
            const checked = selected.some(other => sourceKey(other) === sourceKey(hit));
            const incompatible = selected.length > 0 && (hit.has_files !== selected[0].has_files ||
              (hit.has_files && hit.run_id !== selected[0].run_id));
            const hint = hints.get(sourceKey(hit));
            const duplicate = identity && name && state.rows.some(row => row.cells[identity] === name);
            const details = detailKeys.flatMap(key => {
              const value = hit.annotations?.[key];
              return key !== 'display_name' && value ? [detailLabels[key] + ' = ' + displayValue(value)] : [];
            });
            return (
              <li key={sourceKey(hit)} className="py-3 [overflow-wrap:anywhere]">
                <label className="flex items-start gap-3">
                  {!preview && <input type="checkbox" className="mt-1 size-4 shrink-0 appearance-auto p-0 accent-accent before:hidden" checked={checked}
                    disabled={busy || (!checked && (hit.needs_pairing || hit.already_bound || incompatible || (hit.has_files && selected.length >= 20)))}
                    onChange={() => { setError(''); setSelected(checked ? selected.filter(other => sourceKey(other) !== sourceKey(hit)) : [...selected, hit]); }} />}
                  <span className="min-w-0 space-y-1">
                    {hit.annotations?.display_name && <span className="whitespace-pre-wrap font-medium">{displayValue(hit.annotations.display_name)} · </span>}
                    <strong className="whitespace-pre-wrap font-medium">{name ? displayValue(name) : 'Record ' + hit.record}</strong>
                    {duplicate && <span className="ml-2 text-xs text-ink-muted">Name already in draft</span>}
                    <span className="block text-xs text-ink-muted">
                      {hit.run_id ? time : 'Current draft'} · Row {hit.record}{!hit.run_id && ' · ' + time}
                      {hint && ' · ' + hint}
                    </span>
                    <span className="block whitespace-pre-wrap">{columns.filter(c => c.key !== identity && hit.cells[c.key])
                      .map(c => c.label + ' = ' + displayValue(hit.cells[c.key])).join(' · ')}</span>
                    {details.length > 0 && <span className="block whitespace-pre-wrap text-xs text-ink-muted">{details.join(' · ')}</span>}
                    {hit.needs_pairing ? <span className="block text-status-failed">File unavailable or changed. Scan files and confirm pairs again.</span>
                      : hit.has_files && <span className="block text-xs">{hit.already_bound ? 'File already paired in this draft' :
                        preview ? 'Confirm new file bindings with this append.' : 'File pairs will be rechecked.'}</span>}
                  </span>
                </label>
                {hit.run_id && <details className={`mt-1 text-xs text-ink-muted ${preview ? '' : 'ml-7'}`}>
                  <summary className="w-fit cursor-pointer">Run ID</summary>
                  <code>{hit.run_id}</code>
                </details>}
              </li>
            );
          })}
        </ul>
        {!preview && (cursor || page?.next_cursor) && <div className="flex gap-2">
          {cursor && <Button size="sm" disabled={busy} onClick={() => search(query)}>First page</Button>}
          {page?.next_cursor && <Button size="sm" disabled={busy} onClick={() => search(query, page.next_cursor!)}>Next page</Button>}
        </div>}
        {!preview && items?.some(hit => hit.has_files) && <p className="text-xs text-ink-muted">Select up to 20 paired records from one run at a time.</p>}
        {full && <p role="alert" className="notice notice-warning">This draft accepts up to {maxRows} records.</p>}
        {paused && !busy && <p role="status">Save and verify the draft before reusing samples.</p>}
        {error && <p role="alert" className="notice notice-error">{error}</p>}
        <div className="flex flex-wrap items-center justify-end gap-2">
          <span className="mr-auto text-ink-muted">{selected.length} selected</span>
          {!preview && selected.length > 0 && <Button variant="ghost" disabled={busy} onClick={() => { setSelected([]); setError(''); }}>Clear selection</Button>}
          <Button disabled={busy} onClick={() => preview ? setPreview(undefined) : onClose()}>{preview ? 'Back' : 'Cancel'}</Button>
          <Button variant="primary" disabled={busy || paused || !selected.length || full} onClick={preview ? append : review}>
            {busy ? 'Checking…' : preview ? 'Confirm and append' : 'Review selection'}
          </Button>
        </div>
      </DialogContent>
    </Dialog>
  );
}
