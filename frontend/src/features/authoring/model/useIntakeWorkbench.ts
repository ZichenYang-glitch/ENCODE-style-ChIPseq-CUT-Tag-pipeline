import { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import { useQuery, useQueryClient } from '@tanstack/react-query';
import { useNavigate } from 'react-router-dom';
import { createRun, getIntakeDraft, getWorkflowSchema, putIntakeDraft, validateWorkflow } from '../../../api/generated/workflows/workflows';
import type { IntakeCommand as ApiIntakeCommand, IntakeDraftWorkbenchV1, IntakePatchV1 as ApiIntakePatchV1, Issue, PutIntakeDraftRequestV1, ValidationRequestV1, ValidationResponseV1 } from '../../../api/generated/models';
import { ApiError } from '../../../api/fetcher';
import { buildDraftReview } from '../../../contracts/draft';
import { createDefaultObject, readWorkbenchSchema, rjsfValidator, type WorkbenchSchema } from '../../../contracts/schemaContract';
import { normalizeSampleRows } from '../../../domain/samples/sampleValidation';
import { stringifyConfigYaml } from '../../../contracts/yamlDraft';
import { collectVisibleConfigPaths } from '../../../contracts/sectionSwitches';
import type { ValidationRequest } from '../../../contracts/types';
import { applyIntakeCommand, type IntakeCommand, type IntakeState } from './intakeReducer';
import { validateIntakePatch, type IntakePatchV1 } from './intakePatch';

export type SaveState = 'saved' | 'dirty' | 'saving' | 'error' | 'conflict';

export function useIntakeWorkbench(workflowId: string) {
  const queryClient = useQueryClient();
  const navigate = useNavigate();
  const schemaQuery = useQuery({ queryKey: ['workflow-schema', workflowId], queryFn: () => getWorkflowSchema(workflowId), enabled: Boolean(workflowId) });
  const draftQuery = useQuery({ queryKey: ['intake-draft', workflowId], queryFn: () => getIntakeDraft(workflowId), enabled: Boolean(workflowId) });
  const [schema, setSchema] = useState<WorkbenchSchema | null>(null);
  const [schemaError, setSchemaError] = useState<string | null>(null);
  const [draft, setDraft] = useState<IntakeDraftWorkbenchV1 | null>(null);
  const [state, setState] = useState<IntakeState>({ config: {}, options: {}, rows: [], pairing_confirmation: null });
  const [saveState, setSaveState] = useState<SaveState>('saved');
  const [issues, setIssues] = useState<Issue[]>([]);
  const [validation, setValidation] = useState<ValidationResponseV1 | null>(null);
  const [validating, setValidating] = useState(false);
  const [creating, setCreating] = useState(false);
  const [initialized, setInitialized] = useState(false);
  const stateRef = useRef(state);
  const draftRef = useRef(draft);
  const editVersion = useRef(0);
  const stateVersion = useRef(0);

  useEffect(() => {
    if (!schemaQuery.data) return;
    const parsed = readWorkbenchSchema(schemaQuery.data);
    if (!parsed.ok) {
      setSchemaError(parsed.message);
      setSchema(null);
    } else {
      setSchema(parsed.value);
      setSchemaError(null);
    }
  }, [schemaQuery.data]);

  const installDraft = useCallback((serverDraft: IntakeDraftWorkbenchV1, parsedSchema: WorkbenchSchema) => {
    const next: IntakeState = {
      config: Object.keys(serverDraft.config).length > 0 ? serverDraft.config : createDefaultObject(parsedSchema.configSchema),
      options: Object.keys(serverDraft.options).length > 0 ? serverDraft.options : createDefaultObject(parsedSchema.optionSchema),
      rows: serverDraft.sample_rows,
      pairing_confirmation: serverDraft.pairing_confirmation,
    };
    stateRef.current = next;
    draftRef.current = serverDraft;
    setState(next);
    setDraft(serverDraft);
    setValidation(null);
    setInitialized(true);
  }, []);

  useEffect(() => {
    if (schema && draftQuery.data && !initialized) installDraft(draftQuery.data, schema);
  }, [schema, draftQuery.data, initialized, installDraft]);

  const update = useCallback((command: IntakeCommand) => {
    if (saveState === 'conflict') return;
    const next = applyIntakeCommand(stateRef.current, command);
    stateRef.current = next;
    editVersion.current += 1;
    stateVersion.current = editVersion.current;
    setState(next);
    setSaveState('dirty');
    setValidation(null);
  }, [saveState]);

  const replaceState = useCallback((next: IntakeState) => {
    if (saveState === 'conflict') return;
    stateRef.current = next;
    editVersion.current += 1;
    stateVersion.current = editVersion.current;
    setState(next);
    setSaveState('dirty');
    setValidation(null);
  }, [saveState]);

  const submitDraftPut = useCallback(async (
    body: PutIntakeDraftRequestV1 | ApiIntakePatchV1,
    requestVersion: number,
    forceInstall: boolean,
  ) => {
    setSaveState('saving');
    try {
      const response = await putIntakeDraft(workflowId, body);
      draftRef.current = response;
      setDraft(response);
      if (stateVersion.current === requestVersion || forceInstall) {
        const installed: IntakeState = {
          config: response.config,
          options: response.options,
          rows: response.sample_rows,
          pairing_confirmation: response.pairing_confirmation,
        };
        stateRef.current = installed;
        setState(installed);
        stateVersion.current = editVersion.current;
        setValidation(null);
        setSaveState('saved');
      } else {
        setSaveState('dirty');
      }
      await queryClient.invalidateQueries({ queryKey: ['intake-draft', workflowId] });
      return response;
    } catch (error) {
      if (error instanceof ApiError && error.status === 409) setSaveState('conflict');
      else setSaveState('error');
      throw error;
    }
  }, [workflowId, queryClient]);

  const saveNow = useCallback(async (requested?: IntakeState, commands: IntakeCommand[] = []) => {
    const currentDraft = draftRef.current;
    const next = requested ?? stateRef.current;
    if (!currentDraft) throw new Error('Draft is not loaded.');
    const requestVersion = requested ? ++editVersion.current : editVersion.current;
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
    }, requestVersion, Boolean(requested));
  }, [submitDraftPut]);

  useEffect(() => {
    if (!initialized || saveState !== 'dirty') return;
    const timer = window.setTimeout(() => { void saveNow().catch(() => undefined); }, 650);
    return () => window.clearTimeout(timer);
  }, [state, initialized, saveState, saveNow]);

  const review = useMemo(() => schema ? buildDraftReview(
    state.config,
    state.rows,
    state.options,
    schema.sampleColumns,
    schema.limits.max_request_bytes,
    schema.limits.max_sample_cell_length,
  ) : null, [schema, state]);

  const validate = useCallback(async (mode: ValidationRequest['mode']) => {
    if (!schema || !draftRef.current || !review?.ok) return;
    setValidating(true);
    try {
      const identity: ValidationRequest = {
        ...review.payload,
        mode,
        draft_id: draftRef.current.draft_id,
        base_revision: draftRef.current.revision,
        contract_sha256: draftRef.current.contract_sha256,
      };
      const response = await validateWorkflow(workflowId, identity as ValidationRequestV1);
      setValidation(response);
      setIssues(response.issues);
    } finally {
      setValidating(false);
    }
  }, [workflowId, schema, review]);

  const create = useCallback(async () => {
    if (!validation?.snapshot_id || !validation.snapshot_sha256) return;
    setCreating(true);
    try {
      const response = await createRun(workflowId, {
        snapshot_id: validation.snapshot_id,
        snapshot_sha256: validation.snapshot_sha256,
        create_key: crypto.randomUUID(),
      });
      await navigate(`/runs/${encodeURIComponent(response.run.run_id)}?view=evidence`);
    } finally {
      setCreating(false);
    }
  }, [workflowId, validation, navigate]);

  const applyAgentPatch = useCallback(async (patch: IntakePatchV1) => {
    const currentDraft = draftRef.current;
    if (!currentDraft) throw new Error('Draft is not loaded.');
    const checked = validateIntakePatch(patch, {
      draft_id: currentDraft.draft_id,
      revision: currentDraft.revision,
      contract_sha256: currentDraft.contract_sha256,
      rows: stateRef.current.rows,
      columns: schema?.sampleColumns.map((column) => column.key) ?? [],
      visible_config_paths: schema ? collectVisibleConfigPaths(schema.configSchema, stateRef.current.config) : new Set<string>(),
      allow_patch: true,
    });
    if (!checked.ok) throw new Error(checked.message);
    const next = checked.value.commands.reduce(applyIntakeCommand, stateRef.current);
    if (!schema || !rjsfValidator.isValid(schema.configSchema, next.config, schema.configSchema) ||
        !rjsfValidator.isValid(schema.optionSchema, next.options, schema.optionSchema) ||
        !normalizeSampleRows(next.rows, schema.sampleColumns, schema.limits.max_sample_cell_length).ok) {
      throw new Error('Agent patch failed the Ajv2020 shadow validation; zero draft writes were made.');
    }
    await submitDraftPut(checked.value as unknown as ApiIntakePatchV1, ++editVersion.current, true);
  }, [schema, submitDraftPut]);

  const applyPairing = useCallback(async (proposal: { proposal_id: string; proposal_digest: string }) => {
    await saveNow(stateRef.current, [{ type: 'apply_pairing', pairing_proposal_id: proposal.proposal_id, proposal_digest: proposal.proposal_digest }]);
  }, [saveNow]);

  const loadServerDraft = useCallback(async () => {
    const result = await draftQuery.refetch();
    if (result.data && schema) {
      installDraft(result.data, schema);
      setSaveState('saved');
    }
  }, [draftQuery, schema, installDraft]);

  const exportLocalCopy = useCallback(() => {
    const blob = new Blob([JSON.stringify({ identity: draftRef.current, workbench: stateRef.current }, null, 2)], { type: 'application/json' });
    const url = URL.createObjectURL(blob);
    const anchor = document.createElement('a');
    anchor.href = url;
    anchor.download = `${draftRef.current?.draft_id ?? workflowId}.backup.json`;
    anchor.click();
    URL.revokeObjectURL(url);
  }, [workflowId]);

  return {
    schema, schemaError, draft, state, ready: initialized && Boolean(schema),
    loading: schemaQuery.isPending || draftQuery.isPending,
    loadError: schemaQuery.isError || draftQuery.isError ? 'Schema or server draft could not be loaded.' : schemaError,
    saveState, issues, validation, validating, creating, review,
    update, replaceState, saveNow, validate, create, applyAgentPatch, applyPairing,
    loadServerDraft, exportLocalCopy,
  };
}
