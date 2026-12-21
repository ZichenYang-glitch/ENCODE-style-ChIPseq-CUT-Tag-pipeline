import { useCallback, useEffect, useLayoutEffect, useMemo, useRef, useState } from 'react';
import { useQuery, useQueryClient } from '@tanstack/react-query';
import { useNavigate } from 'react-router-dom';
import { usePreflight } from '../../evidence/usePreflight';
import { createRun, getIntakeDraft, getWorkflowSchema, putIntakeDraft, validateWorkflow } from '../../../api/generated/workflows/workflows';
import type { ConfirmDraftPackV1, IntakeCommand as ApiIntakeCommand, IntakeDraftWorkbenchV1, IntakePatchV1 as ApiIntakePatchV1, Issue, PairingProposal, PutIntakeDraftRequestV1, RunCreateRequestV1, ValidationRequestV1, ValidationResponseV1 } from '../../../api/generated/models';
import { ApiError } from '../../../api/fetcher';
import { buildDraftReview, type InvalidInput } from '../../../contracts/draft';
import { isJsonObject } from '../../../contracts/jsonSafety';
import { readParameterCatalog } from '../../../contracts/parameterCatalog';
import { createDefaultObject, readWorkbenchSchema, type WorkbenchSchema } from '../../../contracts/schemaContract';
import { stringifyConfigYaml } from '../../../contracts/yamlDraft';
import type { JsonObject, ValidationRequest } from '../../../contracts/types';
import { applyIntakeCommand, type IntakeCommand, type IntakeState } from './intakeReducer';
import type { IntakePatchV1 } from './intakePatch';
import { localDraftCopy, reviewAgentPatch } from './draftFeedback';

export type SaveState = 'saved' | 'dirty' | 'saving' | 'invalid' | 'error' | 'unconfirmed' | 'conflict';
type DraftSaveState = SaveState | 'proposal-unconfirmed';

interface LoggedEdit {
  version: number;
  apply: (state: IntakeState) => IntakeState;
}

interface PendingRun {
  step: 'confirm' | 'retry';
  request: RunCreateRequestV1;
}

const incompatibleDraft = 'The draft and workflow schema do not match. Switch back to the original pack to edit this draft. Your saved inputs are unchanged.';

function belongsToWorkflow(data: IntakeDraftWorkbenchV1, workflowId: string, contract: string) {
  return data.workflow_id === workflowId && data.pack_id === workflowId && data.contract_sha256 === contract;
}

function sameRevision(current: IntakeDraftWorkbenchV1, fresh: IntakeDraftWorkbenchV1) {
  return belongsToWorkflow(fresh, current.workflow_id, current.contract_sha256) &&
    fresh.draft_id === current.draft_id && fresh.revision === current.revision &&
    fresh.pack_lock_sha256 === current.pack_lock_sha256 &&
    Boolean(fresh.requires_pack_confirmation) === Boolean(current.requires_pack_confirmation) &&
    fresh.reference_profile_revision_id === current.reference_profile_revision_id;
}

function requestIssues(error: unknown, fallback: string): Issue[] {
  if (!(error instanceof ApiError)) return [{ severity: 'error', code: 'REQUEST_FAILED', message: fallback }];
  return error.issues.length ? error.issues.map((item) => ({ ...item, severity: item.severity ?? 'error' })) :
    [{ severity: 'error', code: error.code, message: error.message || fallback }];
}

function proposalNotice(message: string): Issue {
  return { severity: 'warning', code: 'PROPOSAL_NOT_APPLIED', message };
}

// A timeout, gateway failure or unreadable reply can follow a committed write.
export function isWriteRejection(error: unknown): error is ApiError {
  return error instanceof ApiError && error.status !== 408 && error.status < 500;
}

export function useIntakeWorkbench(workflowId: string) {
  const queryClient = useQueryClient();
  const navigate = useNavigate();
  const { mutate: checkReadiness } = usePreflight();
  // Initialize from a fresh, matched pair. A background refetch must never swap
  // the schema underneath an edited draft or restore a previous session's grant.
  const queryOptions = {
    enabled: Boolean(workflowId), staleTime: 0, refetchOnMount: 'always' as const,
    // An offline event must not queue the initial load or an explicit reload indefinitely.
    networkMode: 'always' as const,
    refetchOnWindowFocus: false, refetchOnReconnect: false,
  };
  const schemaQuery = useQuery({
    ...queryOptions, queryKey: ['workflow-schema', workflowId],
    queryFn: ({ signal }) => getWorkflowSchema(workflowId, { signal }),
  });
  const draftQuery = useQuery({
    ...queryOptions, queryKey: ['intake-draft', workflowId],
    queryFn: ({ signal }) => getIntakeDraft(workflowId, { signal }),
  });
  const [schema, setSchema] = useState<WorkbenchSchema | null>(null);
  const [schemaError, setSchemaError] = useState<string | null>(null);
  // Keep the server identity intact. The editable baseline can include first-pass
  // defaults for empty settings, and precedes any replay of pending edits.
  const [saved, setSaved] = useState<{ draft: IntakeDraftWorkbenchV1; base: IntakeState } | null>(null);
  const draft = saved?.draft ?? null;
  const [state, setState] = useState<IntakeState>({ config: {}, options: {}, rows: [], pairing_confirmation: null });
  const [saveState, setSaveState] = useState<DraftSaveState>('saved');
  const [revisionCheck, setRevisionCheck] = useState<'paused' | 'checking' | 'failed' | null>(null);
  const revisionBlocked = useRef(false);
  const revisionRequest = useRef<AbortController | null>(null);
  const pauseCount = useRef(0);
  const [invalidInputs, setInvalidInputs] = useState<ReadonlyMap<string, InvalidInput>>(new Map());
  const invalidInputsRef = useRef(invalidInputs);
  const [invalidInputPaths, setInvalidInputPaths] = useState<ReadonlyMap<string, readonly string[]>>(new Map());
  const invalidInputPathsRef = useRef(invalidInputPaths);
  const [issues, setIssues] = useState<Issue[]>([]);
  const [validation, setValidation] = useState<ValidationResponseV1 | null>(null);
  const [pendingRun, setPendingRun] = useState<PendingRun | null>(null);
  const [validating, setValidating] = useState(false);
  const [creating, setCreating] = useState(false);
  const initialized = draft?.workflow_id === workflowId;
  const boundReference = schemaQuery.data?.bound_reference_profile_revision_id;
  const referenceChanged = draft && draft.revision > 0 && boundReference !== undefined &&
    boundReference !== (draft.reference_profile_revision_id ?? null);
  const needsConfirmation = Boolean(draft?.requires_pack_confirmation || referenceChanged);
  const stateRef = useRef(state);
  const draftRef = useRef(draft);
  const pathColumnsRef = useRef<readonly string[]>([]);
  const saveStateRef = useRef<DraftSaveState>('saved');
  const editVersion = useRef(0);
  const stateVersion = useRef(0);
  const editLogRef = useRef<LoggedEdit[]>([]);
  const inFlightPutRef = useRef<Promise<IntakeDraftWorkbenchV1> | null>(null);
  const checkRequest = useRef<ValidationRequest | null>(null);
  const creatingRef = useRef(false);
  const active = useRef(false);
  useLayoutEffect(() => {
    active.current = true;
    return () => {
      active.current = false;
      checkRequest.current = null;
    };
  }, []);

  const cancelCheck = useCallback(() => {
    if (!checkRequest.current) return;
    checkRequest.current = null;
    setValidating(false);
  }, []);

  const clearValidation = useCallback(() => {
    cancelCheck();
    setPendingRun(null);
    setValidation(null);
    setIssues([]);
  }, [cancelCheck]);

  const resetRevisionCheck = useCallback((next: 'paused' | null) => {
    // Stop queued callbacks synchronously, before React cleans up the debounce.
    revisionBlocked.current = next !== null;
    revisionRequest.current?.abort();
    revisionRequest.current = null;
    setRevisionCheck(next);
  }, []);

  const setSaveStateSynced = useCallback((next: DraftSaveState) => {
    // Further edits stay local until the user retries the conditional PUT.
    if (next === 'dirty' && (saveStateRef.current === 'unconfirmed' || saveStateRef.current === 'proposal-unconfirmed')) {
      next = 'unconfirmed';
    }
    // A late PUT still advances the server revision, but cannot acknowledge
    // text that never made it into its request. Conflicts always take priority.
    if (next !== 'conflict' && next !== 'unconfirmed' && invalidInputsRef.current.size) next = 'invalid';
    if (next === 'conflict') resetRevisionCheck(null);
    saveStateRef.current = next;
    setSaveState(next);
  }, [resetRevisionCheck]);

  const setInvalidInput = useCallback((id: string, input?: InvalidInput, path?: readonly string[]) => {
    if (!active.current || creatingRef.current || saveStateRef.current === 'conflict') return;
    let targetId = id;
    if (path?.length) {
      let matchedId: string | undefined;
      for (const [existingId, existingPath] of invalidInputPathsRef.current) {
        if (existingPath.length === path.length && existingPath.every((part, i) => part === path[i])) {
          matchedId = existingId;
          break;
        }
      }
      if (matchedId) {
        targetId = matchedId;
      } else {
        if (!input) return;
        if (invalidInputsRef.current.has(id)) {
          let index = 1;
          while (invalidInputsRef.current.has(`${id}_#${index}`)) index += 1;
          targetId = `${id}_#${index}`;
        }
      }
    }
    if (!input && !invalidInputsRef.current.has(targetId)) return;
    const next = new Map(invalidInputsRef.current);
    const nextPaths = new Map(invalidInputPathsRef.current);
    if (input) {
      next.set(targetId, input);
      if (path?.length) nextPaths.set(targetId, path);
      else nextPaths.delete(targetId);
    } else {
      next.delete(targetId);
      nextPaths.delete(targetId);
    }
    invalidInputsRef.current = next;
    invalidInputPathsRef.current = nextPaths;
    setInvalidInputs(next);
    setInvalidInputPaths(nextPaths);
    clearValidation();
    setSaveStateSynced('dirty');
  }, [clearValidation, setSaveStateSynced]);

  const installDraft = useCallback((serverDraft: IntakeDraftWorkbenchV1, parsedSchema: WorkbenchSchema) => {
    // A saved empty config can mean the user cleared the last parameter.
    const seedConfig = serverDraft.revision === 0 && !Object.keys(serverDraft.config).length &&
      !readParameterCatalog(parsedSchema.configSchema);
    const next: IntakeState = {
      config: seedConfig ? createDefaultObject(parsedSchema.configSchema) : serverDraft.config,
      options: Object.keys(serverDraft.options).length > 0 ? serverDraft.options : createDefaultObject(parsedSchema.optionSchema),
      rows: serverDraft.sample_rows,
      pairing_confirmation: serverDraft.pairing_confirmation,
    };
    editLogRef.current = [];
    invalidInputsRef.current = new Map();
    invalidInputPathsRef.current = new Map();
    setInvalidInputs(invalidInputsRef.current);
    setInvalidInputPaths(invalidInputPathsRef.current);
    clearValidation();
    stateRef.current = next;
    draftRef.current = serverDraft;
    pathColumnsRef.current = parsedSchema.pathColumns;
    setState(next);
    setSaved({ draft: serverDraft, base: next });
    setSchema(parsedSchema);
    setSchemaError(null);
    setSaveStateSynced('saved');
  }, [clearValidation, setSaveStateSynced]);

  useEffect(() => {
    if (initialized || schemaQuery.isFetching || draftQuery.isFetching ||
        !schemaQuery.isSuccess || !draftQuery.isSuccess) return;
    if (!belongsToWorkflow(draftQuery.data, workflowId, schemaQuery.data.contract_sha256)) {
      return setSchemaError(incompatibleDraft);
    }
    const parsed = readWorkbenchSchema(schemaQuery.data);
    if (!parsed.ok) return setSchemaError(parsed.message);
    installDraft(draftQuery.data, parsed.value);
  }, [initialized, workflowId, schemaQuery.data, schemaQuery.isSuccess, schemaQuery.isFetching,
    draftQuery.data, draftQuery.isSuccess, draftQuery.isFetching, installDraft]);

  const applyLocalMutation = useCallback((apply: (prev: IntakeState) => IntakeState) => {
    if (!active.current || creatingRef.current || saveStateRef.current === 'conflict') return;
    const next = apply(stateRef.current);
    const version = ++editVersion.current;
    stateVersion.current = version;
    editLogRef.current.push({ version, apply });
    clearValidation();
    stateRef.current = next;
    setState(next);
    setSaveStateSynced('dirty');
  }, [clearValidation, setSaveStateSynced]);

  const update = useCallback((command: IntakeCommand) => {
    const pathCols = pathColumnsRef.current;
    applyLocalMutation((prev) => applyIntakeCommand(prev, command, pathCols));
  }, [applyLocalMutation]);

  const updateMany = useCallback((commands: IntakeCommand[]) => {
    if (commands.length === 0) return;
    const pathCols = pathColumnsRef.current;
    applyLocalMutation((prev) => commands.reduce((acc, command) => applyIntakeCommand(acc, command, pathCols), prev));
  }, [applyLocalMutation]);

  const updateConfig = useCallback((config: JsonObject) => {
    applyLocalMutation((prev) => ({ ...prev, config }));
  }, [applyLocalMutation]);

  const updateOptions = useCallback((options: JsonObject) => {
    applyLocalMutation((prev) => ({ ...prev, options }));
  }, [applyLocalMutation]);

  const replaceState = useCallback((next: IntakeState) => {
    const prev = stateRef.current;
    const configChanged = next.config !== prev.config;
    const optionsChanged = next.options !== prev.options;
    const rowsChanged = next.rows !== prev.rows;
    const pairingChanged = next.pairing_confirmation !== prev.pairing_confirmation;
    applyLocalMutation((current) => ({
      config: configChanged ? next.config : current.config,
      options: optionsChanged ? next.options : current.options,
      rows: rowsChanged ? next.rows : current.rows,
      pairing_confirmation: pairingChanged ? next.pairing_confirmation : current.pairing_confirmation,
    }));
  }, [applyLocalMutation]);

  const awaitInFlightPut = useCallback(async () => {
    while (inFlightPutRef.current) {
      try {
        await inFlightPutRef.current;
      } catch {
        // Ignore error from prior request here; its caller handles it.
      }
    }
  }, []);

  const checkRevision = useCallback(async () => {
    if (!active.current || revisionRequest.current || document.visibilityState === 'hidden') return;
    if (!revisionBlocked.current && saveStateRef.current !== 'proposal-unconfirmed') return;
    revisionBlocked.current = true;
    const controller = new AbortController();
    revisionRequest.current = controller;
    setRevisionCheck('checking');
    // A write dispatched before suspension may have advanced our own revision.
    await awaitInFlightPut();
    const current = draftRef.current;
    if (!current || controller.signal.aborted || !active.current) return;
    try {
      // Compare only. Installing this read would discard edits made before or during recovery.
      const fresh = await getIntakeDraft(workflowId, { signal: controller.signal, cache: 'no-store' });
      if (controller.signal.aborted || !active.current) return;
      if (sameRevision(current, fresh)) {
        // A proposal has no local payload to save. A manual edit during this read
        // has already invalidated the run request and still needs an explicit save.
        if (saveStateRef.current === 'proposal-unconfirmed') {
          setSaveStateSynced('saved');
          setIssues(previous => [
            proposalNotice(`The server draft is still at revision ${current.revision} without the proposed changes.`),
            ...previous,
          ]);
        }
        revisionBlocked.current = false;
        return setRevisionCheck(null);
      }
    } catch (error) {
      if (controller.signal.aborted || !active.current) return;
      if (!(error instanceof ApiError && error.status === 409)) return setRevisionCheck('failed');
    } finally {
      if (revisionRequest.current === controller) revisionRequest.current = null;
    }
    clearValidation();
    setSaveStateSynced('conflict');
  }, [awaitInFlightPut, workflowId, clearValidation, setSaveStateSynced]);

  useEffect(() => {
    const pause = () => {
      // A conflict already blocks writes, but its explicit reload may still be in flight.
      pauseCount.current += 1;
      cancelCheck();
      if (saveStateRef.current !== 'conflict') resetRevisionCheck('paused');
    };
    // Observe pauses during the first load too. Wait for a draft to compare against.
    const resume = () => { if (initialized) void checkRevision(); };
    const visibility = () => document.visibilityState === 'hidden' ? pause() : resume();
    // A local server can still be reachable without an external network interface.
    const offline = () => { pause(); resume(); };
    if (!navigator.onLine) offline();
    else visibility();
    document.addEventListener('visibilitychange', visibility);
    document.addEventListener('freeze', pause);
    document.addEventListener('resume', resume);
    window.addEventListener('offline', offline);
    window.addEventListener('online', resume);
    return () => {
      document.removeEventListener('visibilitychange', visibility);
      document.removeEventListener('freeze', pause);
      document.removeEventListener('resume', resume);
      window.removeEventListener('offline', offline);
      window.removeEventListener('online', resume);
      revisionRequest.current?.abort();
    };
  }, [initialized, checkRevision, resetRevisionCheck, cancelCheck]);

  const assertWritable = useCallback(() => {
    if (!active.current) throw new Error('The draft has been closed.');
    if (saveStateRef.current === 'conflict') {
      throw new ApiError(409, 'REVISION_CONFLICT', 'Draft conflict must be resolved by loading the server draft.');
    }
    if (revisionBlocked.current || saveStateRef.current === 'proposal-unconfirmed') {
      throw new Error('Check the draft revision before saving.');
    }
  }, []);

  const submitDraftPut = useCallback(async (
    body: PutIntakeDraftRequestV1 | ApiIntakePatchV1 | ConfirmDraftPackV1,
    requestVersion: number,
  ) => {
    assertWritable();
    if (creatingRef.current || inFlightPutRef.current || draftRef.current?.workflow_id !== workflowId) {
      throw new Error('This draft is no longer available for writing.');
    }
    const confirming = 'confirm_pack_lock_sha256' in body;
    if (needsConfirmation && !confirming) {
      throw new Error('Confirm the current pack before editing this draft.');
    }
    // Patches and pairings leave the saved draft intact until accepted.
    // Hold the original create request until we know whether the revision changed.
    const patch = 'proposal_id' in body;
    const pairing = 'sample_rows' in body && body.commands?.length === 1 && body.commands[0].type === 'apply_pairing';
    const proposal = patch || pairing;
    if (proposal) {
      cancelCheck();
      setIssues(previous => previous.filter(issue => issue.code !== 'PROPOSAL_NOT_APPLIED'));
    } else clearValidation();
    setSaveStateSynced('saving');
    const requestPromise = putIntakeDraft(workflowId, body);
    inFlightPutRef.current = requestPromise;
    try {
      const response = await requestPromise;
      if (!active.current) return response;
      if (!belongsToWorkflow(response, workflowId, body.contract_sha256) || response.draft_id !== body.draft_id ||
          response.requires_pack_confirmation || response.revision <= body.base_revision ||
          (confirming && (response.revision !== body.base_revision + 1 ||
            response.pack_lock_sha256 !== body.confirm_pack_lock_sha256 ||
            ('reference_profile_revision_id' in body && response.reference_profile_revision_id !== body.reference_profile_revision_id)))) {
        throw new ApiError(409, 'REVISION_CONFLICT', 'The server returned a different draft, pack or revision.');
      }
      if (proposal) clearValidation();
      queryClient.setQueryData(['intake-draft', workflowId], response);
      if (confirming && schema) {
        installDraft(response, schema);
        return response;
      }
      draftRef.current = response;
      const baseFromServer: IntakeState = {
        config: response.config,
        options: response.options,
        rows: response.sample_rows,
        pairing_confirmation: response.pairing_confirmation,
      };
      setSaved({ draft: response, base: baseFromServer });
      if (stateVersion.current === requestVersion) {
        editLogRef.current = [];
        stateRef.current = baseFromServer;
        setState(baseFromServer);
        stateVersion.current = editVersion.current;
        setSaveStateSynced('saved');
      } else {
        const pendingEdits = editLogRef.current.filter((entry) => entry.version > requestVersion);
        editLogRef.current = pendingEdits;
        const merged = pendingEdits.reduce((acc, entry) => entry.apply(acc), baseFromServer);
        stateRef.current = merged;
        setState(merged);
        setSaveStateSynced('dirty');
      }
      return response;
    } catch (error) {
      if (!active.current) throw error;
      const unchanged = proposal && stateVersion.current === requestVersion && !invalidInputsRef.current.size;
      const interruptedProposal = proposal && !isWriteRejection(error);
      if (unchanged && error instanceof ApiError && error.status === 422) {
        setSaveStateSynced('saved');
        // The user may have closed the review before the rejection arrived.
        if (patch) setIssues(previous => [
          proposalNotice('The proposal was rejected. Your saved draft is unchanged.'),
          ...previous,
        ]);
      } else if (unchanged && interruptedProposal) {
        setSaveStateSynced('proposal-unconfirmed');
      } else {
        if (proposal) clearValidation();
        if (error instanceof ApiError && error.status === 409) setSaveStateSynced('conflict');
        else if (interruptedProposal || (!(error instanceof ApiError) && 'sample_rows' in body && !body.commands?.length)) {
          // A lost or unreadable response can follow a committed draft save.
          setSaveStateSynced('unconfirmed');
        } else {
          setSaveStateSynced('error');
          setIssues(requestIssues(error, 'Could not save this draft.'));
        }
      }
      throw error;
    } finally {
      if (inFlightPutRef.current === requestPromise) inFlightPutRef.current = null;
    }
  }, [workflowId, queryClient, schema, installDraft, cancelCheck, clearValidation, setSaveStateSynced, needsConfirmation, assertWritable]);

  const confirmPack = useCallback(() => {
    if (!needsConfirmation || !draft?.pack_lock_sha256 || saveStateRef.current !== 'saved') return;
    void submitDraftPut({
      draft_id: draft.draft_id,
      base_revision: draft.revision,
      contract_sha256: draft.contract_sha256,
      confirm_pack_lock_sha256: draft.pack_lock_sha256,
      ...(referenceChanged ? { reference_profile_revision_id: boundReference } : {}),
    }, editVersion.current).catch(() => undefined);
  }, [draft, submitDraftPut, needsConfirmation, referenceChanged, boundReference]);

  const saveNow = useCallback(async (requested?: IntakeState, commands: IntakeCommand[] = []) => {
    await awaitInFlightPut();
    assertWritable();
    if (commands.length && (saveStateRef.current !== 'saved' || requested !== stateRef.current)) {
      throw new Error('The draft changed. Review a new proposal before confirming.');
    }
    const currentDraft = draftRef.current;
    const next = requested ?? stateRef.current;
    if (!currentDraft) throw new Error('Draft is not loaded.');
    // Recheck after awaiting a previous write, including manual retries.
    if (invalidInputsRef.current.size || !isJsonObject(next.config) || !isJsonObject(next.options)) {
      setSaveStateSynced('invalid');
      throw new Error('Correct the workflow settings before saving.');
    }
    let requestVersion = editVersion.current;
    if (requested) {
      requestVersion = ++editVersion.current;
      stateVersion.current = requestVersion;
    }
    return submitDraftPut({
      draft_id: currentDraft.draft_id,
      base_revision: currentDraft.revision,
      contract_sha256: currentDraft.contract_sha256,
      config: next.config,
      options: next.options,
      sample_rows: next.rows,
      yaml_text: stringifyConfigYaml(next.config),
      reference_profile_revision_id: currentDraft.reference_profile_revision_id,
      ...(commands.length > 0 ? { commands: commands as unknown as ApiIntakeCommand[] } : {}),
    }, requestVersion);
  }, [awaitInFlightPut, submitDraftPut, setSaveStateSynced, assertWritable]);

  useEffect(() => {
    if (!initialized || revisionCheck || saveState !== 'dirty' || inFlightPutRef.current) return;
    const timer = window.setTimeout(() => { void saveNow().catch(() => undefined); }, 650);
    return () => window.clearTimeout(timer);
  }, [state, initialized, revisionCheck, saveState, saveNow]);

  const review = useMemo(() => schema ? buildDraftReview(
    state.config,
    state.rows,
    state.options,
    schema.sampleColumns,
    schema.limits.max_request_bytes,
    schema.limits.max_sample_cell_length,
  ) : null, [schema, state]);

  const submitReview = useCallback(async (action: 'preview' | 'prepare') => {
    const current = () => active.current && saveStateRef.current === 'saved' &&
      draftRef.current === draft && stateRef.current === state;
    if (!current() || revisionBlocked.current || !draft || needsConfirmation || !review?.ok || creatingRef.current) return;
    if (action === 'prepare' && checkRequest.current) return;
    if (action === 'preview' && pendingRun?.step === 'confirm') return;

    // A read-only check must never send or replace an outstanding create request.
    let request = action === 'prepare' ? pendingRun?.request : undefined;
    if (!request) {
      // A local edit invalidates this exact check before the autosave timer fires.
      const check: ValidationRequest = {
        ...review.payload,
        mode: action === 'preview' ? 'shadow' : 'issue_snapshot',
        draft_id: draft.draft_id,
        base_revision: draft.revision,
        contract_sha256: draft.contract_sha256,
      };
      checkRequest.current = check;
      setValidation(null);
      setIssues([]);
      setValidating(true);
      try {
        const response = await validateWorkflow(workflowId, check as ValidationRequestV1);
        if (checkRequest.current !== check || !current() || revisionBlocked.current) return;
        setIssues(response.issues);
        const valid = response.valid && !response.issues.some(issue =>
          issue.severity === 'error' || issue.code === 'PAIRING_CONFIRMATION_REQUIRED');
        if (action === 'preview' || !valid) {
          setValidation({ ...response, valid, snapshot_id: null, snapshot_sha256: null });
          return;
        }
        const { snapshot_id, snapshot_sha256 } = response;
        if (!snapshot_id || !snapshot_sha256) {
          setIssues(requestIssues(null, 'No input snapshot was returned. Try preparing the run again.'));
          return;
        }
        setValidation(response);
        request = { snapshot_id, snapshot_sha256, create_key: crypto.randomUUID() };
        if (response.issues.length) {
          setPendingRun({ step: 'confirm', request });
          return;
        }
      } catch (error) {
        if (checkRequest.current !== check) return;
        if (error instanceof ApiError && error.status === 409 && error.code !== 'PAIRING_CONFIRMATION_REQUIRED') {
          setSaveStateSynced('conflict');
        }
        setIssues(requestIssues(error, 'Validation failed. Try again.'));
        return;
      } finally {
        if (checkRequest.current === check) {
          checkRequest.current = null;
          setValidating(false);
        }
      }
    }

    creatingRef.current = true;
    setCreating(true);
    try {
      const response = await createRun(workflowId, request);
      if (!current()) return;
      if (!response.run.run_id || response.run.workflow_id !== workflowId) throw new Error('Unconfirmed run receipt.');
      if (response.run.state === 'created') {
        queryClient.setQueryData(['run', response.run.run_id], response);
        checkReadiness(response.run);
      }
      await navigate(`/runs/${encodeURIComponent(response.run.run_id)}?view=evidence`);
    } catch (error) {
      if (!current()) return;
      if (!isWriteRejection(error)) {
        setPendingRun({ step: 'retry', request });
      } else {
        // A denied retry tells us nothing about the original write. Only a
        // conflict (e.g. SNAPSHOT_STALE) invalidates that outstanding request.
        if (pendingRun?.step !== 'retry' || error.status === 409) setPendingRun(null);
        setValidation(null);
        if (error.code === 'REVISION_CONFLICT' || error.code === 'CONTRACT_CONFLICT') setSaveStateSynced('conflict');
      }
      const feedback = requestIssues(error, 'Unable to confirm run creation.');
      if (error instanceof ApiError && error.code === 'SCOPE_INSUFFICIENT') {
        feedback[0].hint ??= 'Creating a run requires execution permission. You can still use Check only.';
      }
      setIssues(feedback);
    } finally {
      creatingRef.current = false;
      if (active.current) setCreating(false);
    }
  }, [workflowId, draft, state, needsConfirmation, review, pendingRun, setSaveStateSynced, queryClient, checkReadiness, navigate]);

  const applyAgentPatch = useCallback(async (patch: IntakePatchV1) => {
    await awaitInFlightPut();
    assertWritable();
    if (saveStateRef.current !== 'saved') throw new Error('Save the current draft before applying a patch.');
    const currentDraft = draftRef.current;
    if (!currentDraft || !schema) throw new Error('Draft is not loaded.');
    const checked = reviewAgentPatch(patch, currentDraft, stateRef.current, schema, 'apply');
    if (!checked.ok) throw new Error(checked.message);
    const requestVersion = ++editVersion.current;
    stateVersion.current = requestVersion;
    await submitDraftPut(checked.value as unknown as ApiIntakePatchV1, requestVersion);
  }, [awaitInFlightPut, schema, submitDraftPut, assertWritable]);

  const applyPairing = useCallback(async (
    proposal: Pick<PairingProposal, 'proposal_id' | 'proposal_digest'> &
      Partial<Pick<PairingProposal, 'draft_id' | 'contract_sha256' | 'base_revision' | 'entries'>>,
    completions?: Record<string, string>,
  ) => {
    const current = draftRef.current;
    if (!active.current || saveStateRef.current !== 'saved' || !current ||
        proposal.draft_id !== current.draft_id || proposal.contract_sha256 !== current.contract_sha256 ||
        proposal.base_revision !== current.revision) {
      throw new ApiError(409, 'REVISION_CONFLICT', 'Review a new proposal for the saved draft.');
    }
    const previousRowIds = new Set(stateRef.current.rows.map((row) => row.row_id));
    const pairedDraft = await saveNow(stateRef.current, [{
      type: 'apply_pairing',
      pairing_proposal_id: proposal.proposal_id,
      proposal_digest: proposal.proposal_digest,
    }]);
    if (!active.current || !completions) return;
    const pending = Object.entries(completions).filter(([, value]) => value !== '');
    if (pending.length === 0) return;

    const entry = proposal.entries?.length === 1 ? proposal.entries[0] : undefined;
    const expectedRowId = entry?.operation === 'replace' && entry.row_id
      ? entry.row_id
      : `scan-${proposal.proposal_id}-0`;
    const targetRow =
      pairedDraft.sample_rows.find((row) => row.row_id === expectedRowId) ??
      (() => {
        const added = pairedDraft.sample_rows.filter((row) => !previousRowIds.has(row.row_id));
        return added.length === 1 ? added[0] : undefined;
      })();
    if (!targetRow) return;

    const readOnlyKeys = new Set((schema?.sampleColumns ?? []).filter((column) => column.readOnly).map((column) => column.key));
    const declaredKeys = new Set((schema?.sampleColumns ?? []).map((column) => column.key));
    const commands: IntakeCommand[] = [];
    for (const [column, value] of pending) {
      if (!declaredKeys.has(column) || readOnlyKeys.has(column)) continue;
      if ((targetRow.cells[column] ?? '') !== '') continue;
      commands.push({ type: 'set_cell', row_id: targetRow.row_id, column, value });
    }
    if (commands.length === 0) return;
    updateMany(commands);
    await saveNow().catch(() => undefined);
  }, [saveNow, schema, updateMany]);

  const loadServerDraft = useCallback(async () => {
    const pausesAtStart = pauseCount.current;
    const [contract, result] = await Promise.all([schemaQuery.refetch(), draftQuery.refetch()]);
    const current = draftRef.current;
    const pending = needsConfirmation;
    if (!active.current || (saveStateRef.current !== 'conflict' && !(pending && saveStateRef.current === 'error'))) return;
    if (contract.isSuccess && result.isSuccess && result.data.contract_sha256 !== contract.data.contract_sha256) {
      if (pending) return setSchemaError(incompatibleDraft);
      return setIssues([{ severity: 'error', code: 'RELOAD_FAILED', message: incompatibleDraft }]);
    }
    const parsed = contract.isSuccess && readWorkbenchSchema(contract.data);
    // Revision zero has a version-specific placeholder ID until its first save.
    if (!current || !contract.isSuccess || !parsed || !parsed.ok || !result.isSuccess ||
        !belongsToWorkflow(result.data, workflowId, contract.data.contract_sha256) ||
        result.data.revision < current.revision || (current.revision > 0 && result.data.draft_id !== current.draft_id)) {
      setIssues([{ severity: 'error', code: 'RELOAD_FAILED', message: 'The current server draft could not be verified. Your local copy is still available.' }]);
      return;
    }
    // The tab may already have resumed by the time the old response arrives.
    const recheck = pausesAtStart !== pauseCount.current || document.visibilityState === 'hidden' || !navigator.onLine;
    resetRevisionCheck(recheck ? 'paused' : null);
    installDraft(result.data, parsed.value);
    if (recheck) void checkRevision();
  }, [workflowId, schemaQuery, draftQuery, installDraft, needsConfirmation, resetRevisionCheck, checkRevision]);

  const exportLocalCopy = useCallback(() => {
    const backup = localDraftCopy(
      draftRef.current,
      stateRef.current,
      invalidInputsRef.current,
      invalidInputPathsRef.current,
    );
    const blob = new Blob([JSON.stringify(backup, null, 2)], { type: 'application/json' });
    const url = URL.createObjectURL(blob);
    const anchor = document.createElement('a');
    anchor.href = url;
    anchor.download = `${draftRef.current?.draft_id ?? workflowId}.backup.json`;
    anchor.click();
    URL.revokeObjectURL(url);
  }, [workflowId]);

  const proposalUnconfirmed = saveState === 'proposal-unconfirmed';
  return {
    schema, schemaError, draft, state, ready: initialized && Boolean(schema) && !needsConfirmation,
    configEdited: saved !== null && state.config !== saved.base.config,
    optionsEdited: saved !== null && state.options !== saved.base.options,
    needsConfirmation, newReference: referenceChanged ? boundReference : undefined,
    loading: !initialized && !schemaError && !schemaQuery.isError && !draftQuery.isError,
    loadError: !initialized && (schemaQuery.isError || draftQuery.isError) ? 'Schema or server draft could not be loaded.' : schemaError,
    saveState: proposalUnconfirmed ? 'unconfirmed' as const : saveState, proposalUnconfirmed,
    revisionCheck, checkRevision, invalidInputs, invalidInputPaths, setInvalidInput, issues, validating, creating, review,
    validation: proposalUnconfirmed ? null : validation, pendingStep: proposalUnconfirmed ? undefined : pendingRun?.step,
    update, updateMany, updateConfig, updateOptions, replaceState, saveNow, submitReview, cancelCheck,
    applyAgentPatch, applyPairing,
    confirmPack, loadServerDraft, exportLocalCopy,
  };
}
