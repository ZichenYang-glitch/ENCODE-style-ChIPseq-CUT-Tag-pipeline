import { useMemo, useState } from 'react';
import { ArrowUpRight, Check, FileDiff, ShieldCheck } from 'lucide-react';
import type { DraftAgentContext } from '../../app/agent-context';
import { Button } from '../../components/ui/button';
import { buildPatchDiff, type PatchValidation } from '../authoring/model/intakePatch';

export function DraftPatchCard({ input, grant, onReject, onLocate }: {
  input: unknown; grant: DraftAgentContext | null; onReject: () => void; onLocate: () => void;
}) {
  const [state, setState] = useState<'previewed' | 'applying' | 'applied' | 'invalid'>('previewed');
  const checked = useMemo<PatchValidation>(
    () => grant && !grant.frozen
      ? grant.previewPatch(input)
      : { ok: false, code: 'PATCH_CONTEXT_FORBIDDEN', message: 'This surface is read-only.' },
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
      await grant.applyPatch(checked.value);
      setState('applied');
    } catch {
      setState('invalid');
    }
  };

  return (
    <article className="rounded-xl border border-border-hairline" aria-label="Draft Patch Card">
      <header className="flex items-center gap-2 rounded-t-xl bg-surface-inset/70 px-3.5 py-3">
        <FileDiff size={16} aria-hidden /><h3 className="flex-1 font-semibold">Draft patch</h3>
        {state === 'previewed' && checked.ok && <span className="text-xs text-ink-muted">{diff.length} {diff.length === 1 ? 'change' : 'changes'}</span>}
      </header>
      {state === 'applied' ? (
        <p role="status" className="notice notice-success m-3">One conditional draft PUT completed. Any old snapshot is stale; no run action was started.</p>
      ) : state === 'applying' ? (
        <p role="status" className="p-3">Applying the whole patch…</p>
      ) : (
        <div className="p-3">
          {!checked.ok && <p role="alert" className="notice notice-error">{checked.code} · {checked.message}</p>}
          {state === 'invalid' && <p role="alert" className="notice notice-error">Could not apply this patch. Check the draft revision and request a new proposal.</p>}
          {checked.ok && (
            <table className="block w-full text-left font-mono text-xs">
              <thead className="sr-only"><tr><th>Target</th><th>Before</th><th>After</th></tr></thead>
              <tbody className="block">
                {diff.map((row) => {
                  const cell = row.cell;
                  return (
                    <tr key={row.id} className="mb-3 grid min-w-0 grid-cols-[minmax(0,1fr)]">
                      <td className="mb-1.5 text-ink">
                        {grant?.focusCell && cell ? (
                          <button className="flex w-full items-center justify-between gap-2 rounded-md px-1 py-1 text-left hover:bg-surface-inset"
                            onClick={() => { onLocate(); grant.focusCell?.(cell.row_id, cell.column); }}>
                            <span>{row.target}</span><ArrowUpRight size={14} aria-hidden className="shrink-0 text-ink-muted" />
                          </button>
                        ) : row.target}
                      </td>
                      {row.before === undefined ? <td className="sr-only">Absent</td> : (
                        <td className={`bg-[var(--hw-tint-failed)] px-2.5 py-2 whitespace-pre-wrap text-status-failed ${row.after === undefined ? 'rounded-md' : 'rounded-t-md'}`}>
                          <span aria-hidden className="mr-2 select-none">−</span>{row.before || '""'}
                        </td>
                      )}
                      {row.after === undefined ? <td className="sr-only">Absent</td> : (
                        <td className={`bg-[var(--hw-tint-published)] px-2.5 py-2 whitespace-pre-wrap text-status-published ${row.before === undefined ? 'rounded-md' : 'rounded-b-md'}`}>
                          <span aria-hidden className="mr-2 select-none">+</span>{row.after || '""'}
                        </td>
                      )}
                    </tr>
                  );
                })}
              </tbody>
            </table>
          )}
          {checked.ok && <p className="flex items-center gap-1.5 text-xs text-ink-muted"><ShieldCheck size={14} aria-hidden /> One update to draft rev {checked.value.base_revision} only.</p>}
          <div className="mt-3 flex gap-2">
            <Button className="flex-1" onClick={onReject}>Reject all</Button>
            <Button className="flex-1" variant="primary" aria-label="Apply whole patch via CAS" disabled={!checked.ok || state !== 'previewed' || grant?.frozen}
              onClick={() => void apply()}>
              <Check aria-hidden size={15} /> Apply all
            </Button>
          </div>
        </div>
      )}
    </article>
  );
}
