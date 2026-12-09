import { fetcher } from './fetcher';
import type {
  AuthoringSessionResponse,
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
