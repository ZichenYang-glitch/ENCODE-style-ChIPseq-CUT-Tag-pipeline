import { useMemo, useState } from 'react';
import { Check, X } from 'lucide-react';
import type { DraftAgentContext } from '../../app/agent-context';
import { Button } from '../../components/ui/button';
import { StatusPill } from '../../components/scientific/StatusPill';
import { buildPatchDiff, validateIntakePatch, type IntakePatchV1 } from '../authoring/model/intakePatch';

export function DraftPatchCard({ input, grant, onReject }: { input: unknown; grant: DraftAgentContext | null; onReject: () => void }) {
  const [state, setState] = useState<'previewed' | 'applying' | 'applied' | 'rejected' | 'invalid'>('previewed');
  const checked = useMemo(
    () =>
      validateIntakePatch(
        input,
        grant
          ? {
            draft_id: grant.draft_id,
            revision: grant.revision,
            contract_sha256: grant.contract_sha256,
            rows: grant.rows,
            columns: grant.columns,
            visible_config_paths: grant.visible_config_paths,
            allow_patch: !grant.frozen,
          }
          : { draft_id: '', revision: -1, contract_sha256: '', rows: [], columns: [], allow_patch: false },
      ),
    [input, grant],
  );
  const diff = useMemo(
    () =>
      checked.ok && grant
        ? buildPatchDiff(checked.value.commands, { config: grant.config, options: {}, rows: grant.rows, pairing_confirmation: null })
        : [],
    [checked, grant],
  );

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
    <article className="panel overflow-hidden border-border-strong" aria-label="Draft Patch Card">
      <div className="panel-header">
        <div className="min-w-0">
          <h3 className="panel-title">DraftPatchCard · human Diff</h3>
          <p className="m-0 text-[11px] text-ink-muted">Draft 2020-12 shadow projection · whole-package CAS approval</p>
        </div>
        <StatusPill
          status={state === 'applied' ? 'SUCCEEDED' : state === 'invalid' ? 'FAILED' : state === 'applying' ? 'RUNNING' : 'PENDING'}
          label={state}
        />
      </div>

      <div className="p-3">
        {!checked.ok && <p role="alert" className="notice notice-error m-0">{checked.code} · {checked.message}</p>}
        {checked.ok && (
          <>
            <div className="mb-2 flex flex-wrap items-center justify-between gap-2 text-[11px] text-ink-muted">
              <span className="metric">base_revision={grant?.revision} · {diff.length} command(s)</span>
              <span>stable row_id targets</span>
            </div>
            <div className="max-h-64 overflow-auto rounded-md border border-border-hairline">
              <table className="data-table">
                <thead>
                  <tr>
                    <th>Target</th>
                    <th>Before</th>
                    <th>After</th>
                  </tr>
                </thead>
                <tbody>
                  {diff.map((row) => (
                    <tr key={row.id}>
                      <td className="metric font-medium text-ink">{row.target}</td>
                      <td className="metric bg-[var(--hw-tint-failed)] text-status-failed">
                        <span aria-hidden="true" className="mr-1 select-none font-semibold">−</span>
                        {row.before}
                      </td>
                      <td className="metric bg-[var(--hw-tint-published)] text-status-published">
                        <span aria-hidden="true" className="mr-1 select-none font-semibold">+</span>
                        {row.after}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
            <div className="mt-3 flex flex-wrap justify-end gap-2">
              <Button size="sm" disabled={state !== 'previewed'} onClick={() => { setState('rejected'); onReject(); }}>
                <X aria-hidden="true" size={13} /> Reject all
              </Button>
              <Button size="sm" variant="primary" disabled={state !== 'previewed' || Boolean(grant?.frozen)} onClick={() => void apply()}>
                <Check aria-hidden="true" size={13} /> Apply whole patch via CAS
              </Button>
            </div>
          </>
        )}
        {state === 'applied' && (
          <p className="notice notice-success mb-0 mt-2.5">
            One conditional draft PUT completed. Any old snapshot is stale; no run action was started.
          </p>
        )}
        {state === 'rejected' && <p className="notice mb-0 mt-2.5">Rejected with zero draft writes.</p>}
      </div>
    </article>
  );
}
