import { useMemo, useState } from 'react';
import { Check, X } from 'lucide-react';
import type { DraftAgentContext } from '../../app/agent-context';
import { Button } from '../../components/ui/button';
import { buildPatchDiff, validateIntakePatch, type IntakePatchV1 } from '../authoring/model/intakePatch';

export function DraftPatchCard({ input, grant, onReject }: { input: unknown; grant: DraftAgentContext | null; onReject: () => void }) {
  const [state, setState] = useState<'previewed' | 'applying' | 'applied' | 'rejected' | 'invalid'>('previewed');
  const checked = useMemo(() => validateIntakePatch(input, grant ? {
    draft_id: grant.draft_id, revision: grant.revision, contract_sha256: grant.contract_sha256,
    rows: grant.rows, columns: grant.columns, visible_config_paths: grant.visible_config_paths, allow_patch: !grant.frozen,
  } : { draft_id: '', revision: -1, contract_sha256: '', rows: [], columns: [], allow_patch: false }), [input, grant]);
  const diff = useMemo(() => checked.ok && grant ? buildPatchDiff(checked.value.commands, { config: grant.config, options: {}, rows: grant.rows, pairing_confirmation: null }) : [], [checked, grant]);
  const apply = async () => {
    if (!checked.ok || !grant || grant.frozen) return;
    setState('applying');
    try {
      await grant.applyPatch(checked.value as IntakePatchV1);
      setState('applied');
    } catch {
      setState('invalid');
    }
  };
  return (
    <article className="rounded-md border border-border-strong bg-surface p-3" aria-label="Draft Patch Card">
      <div className="flex items-start justify-between gap-2"><div><h3 className="m-0 text-sm font-semibold">DraftPatchCard · human Diff</h3><p className="m-0 text-xs text-ink-muted">Ajv2020 shadow projection · whole-package approval · no auto Validate/Create/Start</p></div><span className="metric text-xs">{state}</span></div>
      {!checked.ok && <p role="alert" className="notice notice-error mt-2">{checked.code} · {checked.message}</p>}
      {checked.ok && <><div className="my-2 text-xs text-ink-muted">base_revision={grant?.revision} · {diff.length} command(s) · stable row_id targets</div><div className="max-h-64 overflow-auto"><table className="data-table"><thead><tr><th>Target</th><th>Before</th><th>After</th></tr></thead><tbody>{diff.map((row) => <tr key={row.id}><td className="metric">{row.target}</td><td className="metric">{row.before}</td><td className="metric">{row.after}</td></tr>)}</tbody></table></div><div className="mt-3 flex justify-end gap-2"><Button disabled={state !== 'previewed'} onClick={() => { setState('rejected'); onReject(); }}><X aria-hidden="true" size={13} /> Reject all</Button><Button variant="primary" disabled={state !== 'previewed' || Boolean(grant?.frozen)} onClick={() => void apply()}><Check aria-hidden="true" size={13} /> Apply whole patch via CAS</Button></div></>}
      {state === 'applied' && <p className="notice mt-2">One conditional draft PUT completed. Any old snapshot is stale; no run action was started.</p>}
      {state === 'rejected' && <p className="notice mt-2">Rejected with zero draft writes.</p>}
    </article>
  );
}
