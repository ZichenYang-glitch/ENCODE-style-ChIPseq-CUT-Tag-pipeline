import { useState } from 'react';
import { useMutation, useQuery } from '@tanstack/react-query';
import { Check, ScanSearch } from 'lucide-react';
import { createIntakeScan, listIntakeScanRoots } from '../../../api/generated/intake/intake';
import type { IntakeScanResponse, PairingProposal } from '../../../api/generated/models';
import { Button } from '../../../components/ui/button';
import { DigestCopy } from '../../../components/scientific/DigestCopy';

export function PairingReconciliation({
  workflowId: _workflowId,
  draftId,
  revision,
  contractSha256,
  frozen = false,
  onApply,
}: {
  workflowId: string;
  draftId: string;
  revision: number;
  contractSha256: string;
  frozen?: boolean;
  onApply: (proposal: PairingProposal) => Promise<void>;
}) {
  const roots = useQuery({ queryKey: ['intake-roots'], queryFn: () => listIntakeScanRoots() });
  const [rootId, setRootId] = useState('');
  const [result, setResult] = useState<IntakeScanResponse | null>(null);
  const scan = useMutation({
    mutationFn: () => createIntakeScan({ root_id: rootId, draft_id: draftId, base_revision: revision, contract_sha256: contractSha256 }),
    onSuccess: setResult,
  });
  const proposal = result?.pairing_proposal;
  const blocking = proposal?.issues.some((issue) => issue.severity === 'error') ?? false;
  return (
    <section className="panel">
      <header className="panel-header"><div><h2 className="panel-title">Pairing Reconciliation Sheet</h2><p className="m-0 text-xs text-ink-muted">Server-sealed proposals only · no filename-based silent lane merge</p></div></header>
      <div className="flex flex-wrap items-end gap-2 border-b border-border-hairline p-3">
        <div className="min-w-52 flex-1"><label className="label" htmlFor="scan-root">Controlled intake root</label><select id="scan-root" className="input" value={rootId} onChange={(event) => setRootId(event.target.value)}><option value="">Select a root…</option>{roots.data?.roots.map((root) => <option key={root.root_id} value={root.root_id}>{root.display_name}</option>)}</select></div>
        <Button variant="primary" disabled={!rootId || scan.isPending} onClick={() => scan.mutate()}><ScanSearch aria-hidden="true" size={14} />{scan.isPending ? 'Scanning…' : 'Scan & Propose Pairs'}</Button>
      </div>
      {scan.isError && <p role="alert" className="notice notice-error m-3">Scan failed closed. No proposal or draft write was created.</p>}
      {result && <div className="grid gap-3 p-3 xl:grid-cols-[minmax(0,1fr)_minmax(0,1fr)]">
        <div><h3 className="mt-0 text-xs font-semibold">Scanned files · root-relative only</h3><div className="max-h-56 overflow-auto rounded-md border border-border-hairline"><table className="data-table"><thead><tr><th>Display path</th><th>Bytes</th><th>Modified</th></tr></thead><tbody>{result.files.map((file) => <tr key={file.file_ref}><td>{file.display_path}<span className="block font-mono text-[10px] text-ink-muted">{file.file_ref}</span></td><td className="metric text-right">{file.size_bytes}</td><td className="metric">{file.mtime}</td></tr>)}</tbody></table></div></div>
        <div><h3 className="mt-0 text-xs font-semibold">Proposed changes · human confirmation required</h3>{proposal ? <div className="space-y-2"><div className="text-xs text-ink-muted">Proposal <code className="metric">{proposal.proposal_id}</code> · expires {proposal.expires_at}</div><DigestCopy value={proposal.proposal_digest} label="Proposal SHA-256" /><ul className="m-0 max-h-40 list-none space-y-1 overflow-auto p-0">{proposal.entries.map((entry, index) => <li className="rounded-md border border-border-hairline p-2 text-xs" key={`${entry.row_id}-${index}`}><strong>{entry.operation === 'add' ? 'Add' : 'Modify'}</strong> · {entry.row_id ?? 'new stable row'}<span className="block font-mono text-ink-muted">{Object.entries(entry.cells).map(([key, value]) => `${key}=${value || '<"">'}`).join(' · ')}</span></li>)}</ul>{proposal.issues.length > 0 && <ul className="notice notice-warning mb-0 mt-2 pl-5 text-xs">{proposal.issues.map((issue, index) => <li key={`${issue.code}-${index}`}>{issue.code} · {issue.message}</li>)}</ul>}<Button variant="primary" disabled={blocking || frozen} onClick={() => void onApply(proposal)}><Check aria-hidden="true" size={14} /> Apply Confirmed Pairs</Button>{blocking && <p className="text-xs text-status-failed">Resolve pairing conflicts before confirmation. Draft remains unchanged.</p>}</div> : <p className="notice">No pairing proposal was issued. Unmatched or ambiguous files remain outside the draft.</p>}</div>
      </div>}
    </section>
  );
}
