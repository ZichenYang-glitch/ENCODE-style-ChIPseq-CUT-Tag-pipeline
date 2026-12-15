import { useMutation, useMutationState, useQueryClient } from '@tanstack/react-query';
import type { RunRecord } from '../../api/generated/models';
import { triggerPreflight } from '../../api/generated/runs/runs';

const key = ['run-preflight'];

// Preparation starts on Review and can finish after navigation. Observe that
// same request on the run page without issuing a write on mount or reload.
export function usePreflight() {
  const client = useQueryClient();
  return useMutation({
    mutationKey: key,
    networkMode: 'always',
    mutationFn: (run: RunRecord) => triggerPreflight(run.run_id, { expected_run_revision: run.revision }),
    // A rejected check can leave the run either created or failed.
    onSettled: (_data, _error, run) => client.invalidateQueries({ queryKey: ['run', run.run_id] }),
  });
}

export function useLatestPreflight(runId: string) {
  const checks = useMutationState({
    filters: {
      mutationKey: key,
      predicate: ({ state }) => (state.variables as RunRecord | undefined)?.run_id === runId,
    },
  });
  return checks[checks.length - 1];
}
