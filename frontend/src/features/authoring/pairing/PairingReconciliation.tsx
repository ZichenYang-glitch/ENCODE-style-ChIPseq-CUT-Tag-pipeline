import { useState } from 'react';
import { useMutation, useQuery } from '@tanstack/react-query';
import { Check, ScanSearch } from 'lucide-react';
import { createIntakeScan, listIntakeScanRoots } from '../../../api/generated/intake/intake';
import type { PairingProposal } from '../../../api/generated/models';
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
  const [prefix, setPrefix] = useState('');
  const [applyError, setApplyError] = useState(false);
  const root = roots.data?.roots.find((item) => item.root_id === rootId);
  const invalidPrefix = prefix !== '' && (!prefix.trim() || prefix.includes('\\') ||
    prefix.split('/').some((part) => !part || part === '.' || part === '..'));
  const scan = useMutation({
    mutationFn: async () => {
      const response = await createIntakeScan({
        root_id: rootId, ...(prefix && { prefix }),
        draft_id: draftId, base_revision: revision, contract_sha256: contractSha256,
      });
      const item = response.pairing_proposal;
      if (item && (response.scan_id !== item.scan_id || item.draft_id !== draftId ||
          item.base_revision !== revision || item.contract_sha256 !== contractSha256)) {
        throw new Error('Stale pairing proposal');
      }
      return response;
    },
  });
  const clear = () => {
    // Detach the observer so a late scan cannot publish its result or notify the draft.
    scan.reset();
    onProposal(null);
    setApplyError(false);
  };
  const result = scan.data;
  const proposal = result?.pairing_proposal;
  const blocking = proposal?.issues.some((issue) => issue.severity === 'error') ?? false;
  const canScan = root && !invalidPrefix && !scan.isPending && !frozen;

  return (
    <section className="panel flex h-full flex-col overflow-hidden">
      <header className="panel-header">
        <div>
          <h2 className="panel-title">File pairing</h2>
          <p className="m-0 text-xs text-ink-muted">Scan a folder and its subfolders. Only confirmed pairs enter this draft.</p>
        </div>
        {proposal && (
          <StatusPill
            status={blocking ? 'FAILED' : 'READY'}
            label={blocking ? 'Pairing Blocked' : `${proposal.entries.length} proposed ${proposal.entries.length === 1 ? 'change' : 'changes'}`}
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
          {scan.isPending ? 'Scanning…' : 'Scan & Propose Pairs'}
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
      {scan.isError && <p role="alert" className="notice notice-error m-3">Scan failed. Check the selected root and relative subfolder, then try again.</p>}
      {applyError && <p role="alert" className="notice notice-error m-3">Pairing could not be confirmed. Check the saved draft and scan again.</p>}
      {result && (
        <div className="grid gap-3 p-3 2xl:grid-cols-[minmax(0,1fr)_minmax(0,1fr)]">
          <div className="min-w-0">
            <h3 className="mb-1.5 mt-0 text-xs font-semibold text-ink">Scanned files · root-relative only ({result.files.length})</h3>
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
                        <span className="block font-mono text-[10px] text-ink-muted">{file.file_ref}</span>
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
                <Button className="justify-self-start" variant="primary" disabled={blocking || frozen} onClick={() => {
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
