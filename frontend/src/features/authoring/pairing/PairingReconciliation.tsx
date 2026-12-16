import { useState } from 'react';
import { useMutation, useQuery } from '@tanstack/react-query';
import { Check, ScanSearch } from 'lucide-react';
import { createIntakeScan, listIntakeScanRoots } from '../../../api/generated/intake/intake';
import type { IntakeScanResponse, PairingProposal } from '../../../api/generated/models';
import { Button } from '../../../components/ui/button';
import { DigestCopy } from '../../../components/scientific/DigestCopy';
import { StatusPill } from '../../../components/scientific/StatusPill';
import { isWriteRejection } from '../model/useIntakeWorkbench';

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
  onApply,
  onProposal,
}: {
  workflowId: string;
  draftId: string;
  revision: number;
  contractSha256: string;
  frozen?: boolean;
  onApply: (proposal: PairingProposal) => Promise<void>;
  onProposal: (revision: number | null) => void;
}) {
  const roots = useQuery({ queryKey: ['intake-roots', workflowId], queryFn: ({ signal }) => listIntakeScanRoots({ signal }) });
  const [rootId, setRootId] = useState('');
  const [result, setResult] = useState<IntakeScanResponse | null>(null);
  const [applyError, setApplyError] = useState(false);
  const clear = () => {
    onProposal(null);
    setResult(null);
    setApplyError(false);
  };
  const scan = useMutation({
    mutationFn: async () => {
      const response = await createIntakeScan({ root_id: rootId, draft_id: draftId, base_revision: revision, contract_sha256: contractSha256 });
      const item = response.pairing_proposal;
      if (item && (response.scan_id !== item.scan_id || item.draft_id !== draftId ||
          item.base_revision !== revision || item.contract_sha256 !== contractSha256)) {
        throw new Error('Stale pairing proposal');
      }
      return response;
    },
  });
  const proposal = result?.pairing_proposal;
  const blocking = proposal?.issues.some((issue) => issue.severity === 'error') ?? false;

  return (
    <section className="panel flex h-full flex-col overflow-hidden">
      <header className="panel-header">
        <div>
          <h2 className="panel-title">File pairing</h2>
          <p className="m-0 text-xs text-ink-muted">Check proposed changes before applying them to this draft.</p>
        </div>
        {proposal && (
          <StatusPill
            status={blocking ? 'FAILED' : 'READY'}
            label={blocking ? 'Pairing Blocked' : `${proposal.entries.length} Proposal(s)`}
          />
        )}
      </header>
      <div className="flex flex-wrap items-end gap-2 border-b border-border-hairline bg-surface-inset/25 p-3">
        <div className="min-w-48 flex-1">
          <label className="label" htmlFor="scan-root">Controlled intake root</label>
          <select id="scan-root" className="input" value={rootId} disabled={scan.isPending} onChange={(event) => { clear(); setRootId(event.target.value); }}>
            <option value="">Select a root…</option>
            {roots.data?.roots.map((root) => (
              <option key={root.root_id} value={root.root_id}>{root.display_name}</option>
            ))}
          </select>
        </div>
        <Button variant="primary" disabled={!rootId || scan.isPending || frozen} onClick={() => {
          clear();
          // Per-call callbacks only run while this revision is still mounted.
          scan.mutate(undefined, { onSuccess: (response) => {
            setResult(response);
            onProposal(response.pairing_proposal ? revision : null);
          } });
        }}>
          <ScanSearch aria-hidden="true" size={14} />
          {scan.isPending ? 'Scanning…' : 'Scan & Propose Pairs'}
        </Button>
      </div>
      {roots.isError && <p role="alert" className="notice notice-error m-3">Unable to load the available scan roots.</p>}
      {roots.data?.roots.length === 0 && <p role="status" className="notice m-3">No controlled scan roots are available.</p>}
      {scan.isError && <p role="alert" className="notice notice-error m-3">No current proposal was returned. Try scanning again.</p>}
      {applyError && <p role="alert" className="notice notice-error m-3">Pairing could not be confirmed. Check the saved draft and scan again.</p>}
      {!result && !scan.isError && (
        <div className="empty-state m-3 flex-1">
          <p className="m-0 text-xs font-medium text-ink">Select a controlled intake root to scan root-relative FASTQ assets.</p>
          <p className="m-0 text-[11px]">Proposed pairs enter the draft only after clicking Apply Confirmed Pairs.</p>
        </div>
      )}
      {result && (
        <div className="grid gap-3 p-3 2xl:grid-cols-[minmax(0,1fr)_minmax(0,1fr)]">
          <div className="min-w-0">
            <h3 className="mb-1.5 mt-0 text-xs font-semibold text-ink">Scanned files · root-relative only ({result.files.length})</h3>
            <div className="max-h-56 overflow-auto rounded-md border border-border-hairline">
              <table className="data-table">
                <thead>
                  <tr>
                    <th>Display path</th>
                    <th className="text-right">Size</th>
                    <th>Modified</th>
                  </tr>
                </thead>
                <tbody>
                  {result.files.map((file) => (
                    <tr key={file.file_ref}>
                      <td>
                        <span className="font-mono text-xs text-ink">{file.display_path}</span>
                        <span className="block font-mono text-[10px] text-ink-muted">{file.file_ref}</span>
                      </td>
                      <td className="metric text-right" title={`${file.size_bytes} bytes`}>{formatBytes(file.size_bytes)}</td>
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
              <div className="space-y-2.5">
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
                        {Object.entries(entry.cells).map(([key, value]) => `${key}=${value || '<"">'}`).join(' · ')}
                      </span>
                    </li>
                  ))}
                </ul>
                {proposal.issues.length > 0 && (
                  <ul className="notice notice-warning mb-0 mt-2 pl-5 text-xs">
                    {proposal.issues.map((issue, index) => (
                      <li key={`${issue.code}-${index}`}><strong className="font-mono">{issue.code}</strong> · {issue.message}</li>
                    ))}
                  </ul>
                )}
                <Button variant="primary" disabled={blocking || frozen} onClick={() => {
                  setApplyError(false);
                  void onApply(proposal).catch((error) => {
                    // Revision recovery can keep this panel mounted at the same revision.
                    // Retire only the submitted proposal and let the workbench show recovery.
                    if (!isWriteRejection(error)) return clear();
                    if (error.status === 422) clear();
                    setApplyError(true);
                  });
                }}>
                  <Check aria-hidden="true" size={14} /> Apply Confirmed Pairs
                </Button>
                {blocking && (
                  <p className="m-0 text-xs text-status-failed">Resolve pairing conflicts before confirmation. Draft remains unchanged.</p>
                )}
              </div>
            ) : (
              <p className="notice m-0">No pairing proposal was issued. Unmatched or ambiguous files remain outside the draft.</p>
            )}
          </div>
        </div>
      )}
    </section>
  );
}
