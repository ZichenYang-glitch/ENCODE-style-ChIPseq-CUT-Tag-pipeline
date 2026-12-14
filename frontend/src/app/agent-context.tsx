import { createContext, useCallback, useContext, useMemo, useState, type ReactNode } from 'react';
import type { DraftSampleRow } from '../contracts/types';
import type { PatchReview } from '../features/authoring/model/draftFeedback';
import type { IntakePatchV1 } from '../features/authoring/model/intakePatch';

export interface DraftAgentContext {
  kind: 'draft';
  draft_id: string;
  revision: number;
  contract_sha256: string;
  frozen?: boolean;
  rows: DraftSampleRow[];
  previewPatch: (input: unknown) => PatchReview;
  focusCell?: (rowId: string, column: string) => void;
  applyPatch: (patch: IntakePatchV1) => Promise<void>;
}

export interface EvidenceAgentContext {
  kind: 'evidence' | 'bundle';
  run_id: string;
  attempt_id?: string;
  task_key?: string;
  generation_id?: string;
  manifest_sha256?: string;
}

export type AgentContextGrant = DraftAgentContext | EvidenceAgentContext;

interface AgentContextValue {
  open: boolean;
  setOpen: (open: boolean) => void;
  grant: AgentContextGrant | null;
  setGrant: (grant: AgentContextGrant | null) => void;
}

const AgentContext = createContext<AgentContextValue | null>(null);

export function AgentProvider({ children }: { children: ReactNode }) {
  const [open, setOpen] = useState(false);
  const [grant, setGrantState] = useState<AgentContextGrant | null>(null);
  const setGrant = useCallback((grant: AgentContextGrant | null) => setGrantState(grant), []);
  const value = useMemo(() => ({ open, setOpen, grant, setGrant }), [open, grant, setGrant]);
  return <AgentContext.Provider value={value}>{children}</AgentContext.Provider>;
}

export function useAgentContext() {
  const value = useContext(AgentContext);
  if (!value) throw new Error('useAgentContext must be used inside AgentProvider');
  return value;
}
