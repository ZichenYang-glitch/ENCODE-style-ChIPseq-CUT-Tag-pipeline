import type { SampleColumn } from './schemaContract';
import { compareJsonKeys, isJsonObject, isJsonValue } from './jsonSafety';
import { normalizeSampleRows, type SampleTransportIssue } from '../domain/samples/sampleValidation';
import type { DraftSampleRow, JsonObject, JsonValue, ValidationRequest } from './types';

// Incomplete editor text is local only. It never enters the typed draft.
export interface InvalidInput {
  text: string;
  message: string;
  editor?: 'text' | 'badInput';
}

export type DraftReviewResult =
  | { ok: true; payload: ValidationRequest; serialized: string; byteSize: number }
  | { ok: false; code: 'DRAFT_SAMPLE_INVALID'; message: string; issue: SampleTransportIssue }
  | { ok: false; code: 'DRAFT_NOT_JSON_SAFE' | 'DRAFT_TOO_LARGE'; message: string };

function stableJsonValue(value: JsonValue): JsonValue {
  if (Array.isArray(value)) return value.map(stableJsonValue);
  if (value !== null && typeof value === 'object') {
    return Object.fromEntries(Object.keys(value).sort(compareJsonKeys).map((key) => [
      key,
      stableJsonValue(value[key]),
    ]));
  }
  return value;
}

export function buildDraftReview(
  config: JsonObject,
  rows: DraftSampleRow[],
  options: JsonObject,
  sampleColumns: SampleColumn[],
  maxRequestBytes: number,
  maxSampleCellLength: number,
  mode: ValidationRequest['mode'] = 'shadow',
): DraftReviewResult {
  if (!isJsonObject(config) || !isJsonObject(options)) {
    return { ok: false, code: 'DRAFT_NOT_JSON_SAFE', message: 'The draft contains a value that cannot be sent as JSON.' };
  }
  const normalized = normalizeSampleRows(rows, sampleColumns, maxSampleCellLength);
  if (!normalized.ok) {
    const { row, message } = normalized.issue;
    return { ok: false, code: 'DRAFT_SAMPLE_INVALID', issue: normalized.issue, message: `Record ${row} · ${message}` };
  }
  const payload: ValidationRequest = {
    mode,
    config: stableJsonValue(config) as JsonObject,
    samples: normalized.samples,
    options: stableJsonValue(options) as JsonObject,
  };
  if (!isJsonValue(payload)) {
    return { ok: false, code: 'DRAFT_NOT_JSON_SAFE', message: 'The draft contains a value that cannot be sent as JSON.' };
  }
  const serialized = JSON.stringify(payload, null, 2);
  const byteSize = new TextEncoder().encode(serialized).byteLength;
  if (byteSize > maxRequestBytes) {
    return { ok: false, code: 'DRAFT_TOO_LARGE', message: 'The draft is larger than the workflow authoring limit.' };
  }
  return { ok: true, payload, serialized, byteSize };
}
