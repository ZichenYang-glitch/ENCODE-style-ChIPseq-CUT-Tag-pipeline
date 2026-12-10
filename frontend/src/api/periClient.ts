import { fetcher } from './fetcher';
import type {
  AuthoringSessionResponse,
  CatalogProposalResponse,
  AuthoringTurnResponse,
} from './generated/models';

export interface AuthoringQuestionRequest {
  intent: 'suggest' | 'explain_issues';
  field_tokens: string[];
  preferences?: { field_token: string; value: number }[];
}

export interface AuthoringTurnCreateRequest {
  client_turn_id: string;
  expected_revision: number;
  question: AuthoringQuestionRequest;
}

function sessionRoot(sid: string): string {
  return `/api/v1/agent/authoring-sessions/${encodeURIComponent(sid)}`;
}

export async function authoringOpenConnection(
  sid: string,
): Promise<AuthoringSessionResponse> {
  return fetcher(`${sessionRoot(sid)}/connection`, { method: 'POST' });
}

export async function authoringCloseConnection(
  sid: string,
): Promise<AuthoringSessionResponse> {
  return fetcher(`${sessionRoot(sid)}/connection`, { method: 'DELETE' });
}

export async function authoringCreateTurn(
  sid: string,
  body: AuthoringTurnCreateRequest,
): Promise<AuthoringTurnResponse> {
  return fetcher(`${sessionRoot(sid)}/turns`, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify(body),
  });
}

export async function authoringGetTurn(
  sid: string,
  turnId: string,
): Promise<AuthoringTurnResponse> {
  return fetcher(
    `${sessionRoot(sid)}/turns/${encodeURIComponent(turnId)}`,
  );
}

interface ClassificationSuggestionRequest {
  experiment_revision_id: string;
  field: 'target';
  reason_code: 'TARGET_TERM_MATCH';
  clue: string;
  vocabulary_term_revision_id?: string;
}

interface ClassificationSuggestion {
  outcome: 'proposal' | 'insufficient_evidence';
  experiment_id: string;
  experiment_revision_id: string;
  proposal?: CatalogProposalResponse | null;
}

export function catalogGenerateClassificationSuggestion(
  projectId: string,
  experimentId: string,
  body: ClassificationSuggestionRequest,
  headers: { 'Idempotency-Key': string },
): Promise<ClassificationSuggestion> {
  const project = encodeURIComponent(projectId);
  const experiment = encodeURIComponent(experimentId);
  return fetcher(`/api/v1/catalog/projects/${project}/experiments/${experiment}/classification-suggestions`, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json', ...headers },
    body: JSON.stringify(body),
  });
}
