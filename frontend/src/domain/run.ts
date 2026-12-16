import type { RunRecord } from '../api/generated/models';

export type ResumeTarget = RunRecord & { parent_attempt_id: string; cache_envelope_sha256: string };

export const publicId = /^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$/;

// Eligibility belongs to the server. Only offer a complete start request.
export function hasResumeTarget(run: RunRecord): run is ResumeTarget {
  return run.resume_eligible && Number.isSafeInteger(run.revision) && run.revision > 0 &&
    typeof run.parent_attempt_id === 'string' && publicId.test(run.parent_attempt_id) &&
    typeof run.cache_envelope_sha256 === 'string' && /^[a-f0-9]{64}$/.test(run.cache_envelope_sha256);
}
