import type { HandoffResponse, MatrixMembership, RunArtifact, RunQcMetricsResponse } from '../../api/generated/models';

const nonempty = (value: unknown): value is string => typeof value === 'string' && value.length > 0;
const strings = (value: unknown): value is string[] => Array.isArray(value) && value.every(nonempty);

// Results carry additional, generation-scoped fields beyond the generated
// client types. Read them only after the caller has checked every pin.
export function prunedArtifacts(files: RunArtifact[], ...responses: object[]) {
  const pruned = new Set<string>();
  for (const response of responses) {
    if ('pruned_artifact_ids' in response && Array.isArray(response.pruned_artifact_ids)) {
      for (const id of response.pruned_artifact_ids) if (nonempty(id)) pruned.add(id);
    }
  }
  for (const file of files) {
    if ('availability' in file && file.availability === 'pruned') pruned.add(file.artifact_id);
  }
  return pruned;
}

// Compare sample IDs, not matrix column labels. A sample can legitimately
// belong to different partitions in different matrices.
function matrixEvidence(qc: RunQcMetricsResponse): MatrixMembership[] | null {
  const matrices = qc.matrix_membership;
  if (matrices === undefined) return [];
  if (!Array.isArray(matrices)) return null;
  const roles = new Set<string>();
  let samples: Set<string> | undefined;
  for (const matrix of matrices) {
    if (!nonempty(matrix?.role) || roles.has(matrix.role) || !strings(matrix.published) ||
        !strings(matrix.unknown) || !Array.isArray(matrix.excluded_trim) || !Array.isArray(matrix.excluded_mapping) ||
        (matrix.published.length > 0 && !nonempty(matrix.artifact_id))) return null;
    roles.add(matrix.role);
    const excluded = [...matrix.excluded_trim, ...matrix.excluded_mapping];
    if (excluded.some((item) => !nonempty(item?.sample_id) || !strings(item.evidence_ids) || !item.evidence_ids.length)) return null;
    const ids = [...matrix.published, ...matrix.unknown, ...excluded.map((item) => item.sample_id)];
    const members = new Set(ids);
    if (!ids.length || members.size !== ids.length) return null;
    if (samples) {
      if (members.size !== samples.size) return null;
      for (const id of ids) if (!samples.has(id)) return null;
    } else {
      if (qc.metrics.some((metric) => metric.sample_id && !members.has(metric.sample_id))) return null;
      samples = members;
    }
  }
  return matrices;
}

export function currentHandoff(
  handoff: HandoffResponse, qc: RunQcMetricsResponse, pruned: ReadonlySet<string>, inventory: ReadonlySet<string> | undefined,
) {
  const matrices = matrixEvidence(qc);
  // Explicitly empty partitions and columns mean no matrices are enabled.
  // Only fall back to the legacy summary when partition evidence is missing.
  const partitions = qc.matrix_membership;
  const useSummary = !Array.isArray(partitions) || (partitions.length === 0 && qc.matrix_columns.length > 0);
  const unknown = useSummary
    ? qc.metrics.some((metric) => metric.membership === 'unknown')
    : partitions.some((matrix) => Array.isArray(matrix?.unknown) && matrix.unknown.length > 0);
  const profiles: unknown[] = 'handoffs' in handoff && Array.isArray(handoff.handoffs) ? handoff.handoffs : [];
  const candidates: string[] = [];
  const blocked: { profile: string; reasons: string[] }[] = [];
  for (const item of profiles) {
    if (!item || typeof item !== 'object' || !('profile' in item) || !nonempty(item.profile) || !('status' in item)) continue;
    if (item.status === 'blocked') {
      const reasons = 'reason_codes' in item && strings(item.reason_codes) ? item.reason_codes : [];
      blocked.push({ profile: item.profile, reasons });
    } else if (item.status === 'ready' && 'member_artifact_ids' in item) {
      const ids = item.member_artifact_ids;
      // Missing IDs are conclusive only after the final inventory page.
      if (strings(ids) && ids.length && new Set(ids).size === ids.length &&
          ids.every((id) => !pruned.has(id) && (!inventory || inventory.has(id)))) {
        candidates.push(item.profile);
      }
    }
  }
  const denied = unknown || qc.ready_handoff === false || handoff.issues.some((issue) => issue.severity === 'error') ||
    (profiles.length > 0 && blocked.length === profiles.length);
  const complete = matrices && (matrices.length > 0 || !qc.matrix_columns.length);
  const ready = !denied && complete && qc.ready_handoff === true ? candidates : [];
  return { matrices, unknown, ready, blocked, status: ready.length ? 'Ready' : denied ? 'Blocked' : 'Unconfirmed' };
}
