import { useMemo, useState } from 'react';
import { useQueryClient } from '@tanstack/react-query';
import { AlertOctagon, Scissors, ShieldAlert, Trash2 } from 'lucide-react';
import type { GenerationSummary, RunRecord } from '../../api/generated/models';
import { csrfHeader } from '../../api/authClient';
import { Button } from '../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../components/ui/dialog';

export function GenerationActions({ run, generation }: { run: RunRecord; generation: GenerationSummary }) {
  const [lifecycle, setLifecycle] = useState<'prune' | 'delete' | null>(null);
  const [confirmation, setConfirmation] = useState('');
  const [roles, setRoles] = useState('intermediate_cache');
  const [lifecycleMessage, setLifecycleMessage] = useState<string | null>(null);
  const [lifecyclePending, setLifecyclePending] = useState(false);

  const queryClient = useQueryClient();
  const parsedRoles = useMemo(() => roles.split(',').map((role) => role.trim()).filter(Boolean), [roles]);

  const submitLifecycle = async () => {
    if (!lifecycle || lifecyclePending || confirmation !== generation.generation_id) return;
    const isDelete = lifecycle === 'delete';
    if (!isDelete && parsedRoles.length === 0) return;
    setLifecyclePending(true);
    setLifecycleMessage(null);
    try {
      const response = await fetch(`/api/v1/runs/${encodeURIComponent(run.run_id)}/generations`, {
        method: 'DELETE',
        credentials: 'same-origin',
        headers: { 'Content-Type': 'application/json', ...csrfHeader() },
        body: JSON.stringify(
          isDelete
            ? {
              mode: 'generation',
              generation_id: generation.generation_id,
              manifest_sha256: generation.manifest_sha256,
              expected_revision: run.revision,
              operation_key: crypto.randomUUID(),
            }
            : {
              mode: 'artifacts',
              generation_id: generation.generation_id,
              manifest_sha256: generation.manifest_sha256,
              artifact_roles: parsedRoles,
              expected_revision: run.revision,
              operation_key: crypto.randomUUID(),
            },
        ),
      });
      if (!response.ok) throw new Error(`Request declined (${response.status}). Review this generation and its permissions.`);
      setLifecycleMessage(
        isDelete
          ? 'Generation deletion accepted.'
          : 'Role pruning accepted.',
      );
      setLifecycle(null);
      setConfirmation('');
      await Promise.all([
        queryClient.invalidateQueries({ queryKey: ['generations', run.run_id] }),
        queryClient.invalidateQueries({ queryKey: ['run', run.run_id] }),
        queryClient.invalidateQueries({ queryKey: ['result-files', run.run_id, generation.generation_id] }),
        queryClient.invalidateQueries({ queryKey: ['bundle-handoff', run.run_id, generation.generation_id] }),
      ]);
    } catch (error) {
      setLifecycleMessage(error instanceof Error ? error.message : 'Lifecycle request failed.');
    } finally {
      setLifecyclePending(false);
    }
  };

  const confirm = (action: 'prune' | 'delete') => {
    setConfirmation('');
    setLifecycleMessage(null);
    setLifecycle(action);
  };

  return (
    <section aria-label="Generation actions" className="space-y-2 border-t border-border-hairline pt-4">
      <details>
        <summary className="w-fit py-1 text-sm font-medium">Manage this version</summary>
        <div className="mt-2 flex flex-wrap items-center gap-2">
          <Button size="sm" disabled={lifecyclePending} onClick={() => confirm('prune')}>
            <Scissors aria-hidden="true" size={13} /> Prune by role…
          </Button>
          <Button size="sm" variant="danger" disabled={lifecyclePending} onClick={() => confirm('delete')}>
            <Trash2 aria-hidden="true" size={13} /> Explicit delete…
          </Button>
        </div>
      </details>
      {lifecycleMessage && !lifecycle && <p role="status" className="notice">{lifecycleMessage}</p>}

      <Dialog open={lifecycle !== null} onOpenChange={(open) => { if (!open && !lifecyclePending) setLifecycle(null); }}>
        <DialogContent className="p-0 overflow-auto [overflow-wrap:anywhere]">
          <div
            className={`border-b px-5 py-3.5 ${
              lifecycle === 'delete'
                ? 'border-status-failed/40 bg-[var(--hw-tint-failed)]'
                : 'border-status-filtered/40 bg-[var(--hw-tint-filtered)]'
            }`}
          >
            <div className="mb-1 flex items-center gap-2 pr-6">
              {lifecycle === 'delete' ? (
                <AlertOctagon aria-hidden="true" size={16} className="shrink-0 text-status-failed" />
              ) : (
                <ShieldAlert aria-hidden="true" size={16} className="shrink-0 text-status-filtered" />
              )}
              <span
                className={`font-mono text-[11px] font-semibold uppercase tracking-wider ${
                  lifecycle === 'delete' ? 'text-status-failed' : 'text-status-filtered'
                }`}
              >
                Permanent removal{generation.current ? ' · Target is CURRENT' : ''}
              </span>
            </div>
            <DialogTitle>
              {lifecycle === 'delete' ? 'Delete this generation' : 'Prune selected artifact roles'}
            </DialogTitle>
          </div>

          <div className="space-y-3.5 p-5">
            <DialogDescription className="text-sm text-ink-muted">
              {lifecycle === 'delete'
                ? 'This removes the entire generation. Deletion requires explicit authorization, cleared pins and an audit record.'
                : 'Only files matching the approved roles will be removed. The original manifest stays unchanged and the removal is recorded permanently.'}
            </DialogDescription>

            <div className="flex flex-wrap items-center gap-2 rounded-md border border-border-hairline bg-surface-inset/50 px-3 py-2 text-xs">
              <span className="text-ink-muted">Target</span>
              <code className="metric-chip">{generation.generation_id}</code>
              <span className="metric-chip">{generation.current ? 'CURRENT' : 'Historical'}</span>
              <span className="metric-chip">{generation.retention_policy}</span>
            </div>

            {lifecycle === 'prune' && (
              <div>
                <label className="label" htmlFor="prune-roles">Comma-separated approved roles</label>
                <input
                  id="prune-roles"
                  className="input font-mono"
                  value={roles}
                  onChange={(event) => setRoles(event.target.value)}
                />
              </div>
            )}

            <div>
              <label className="label" htmlFor="generation-confirmation">Type exact generation ID to authorize</label>
              <input
                id="generation-confirmation"
                className="input font-mono"
                value={confirmation}
                onChange={(event) => setConfirmation(event.target.value)}
                placeholder={generation.generation_id}
              />
            </div>

            {lifecycleMessage && <p role="alert" className="notice notice-error">{lifecycleMessage}</p>}
            <div className="flex flex-wrap justify-end gap-2 border-t border-border-hairline pt-3">
              <Button disabled={lifecyclePending} onClick={() => setLifecycle(null)}>Cancel</Button>
              <Button
                variant={lifecycle === 'delete' ? 'dangerSolid' : 'danger'}
                disabled={confirmation !== generation.generation_id || (lifecycle === 'prune' && parsedRoles.length === 0) || lifecyclePending}
                onClick={() => void submitLifecycle()}
              >
                {lifecycle === 'delete' ? 'Authorize exact delete' : 'Authorize role prune'}
              </Button>
            </div>
          </div>
        </DialogContent>
      </Dialog>
    </section>
  );
}
