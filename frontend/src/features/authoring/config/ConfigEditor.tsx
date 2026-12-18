import Form, { getDefaultRegistry, type IChangeEvent } from '@rjsf/core';
import { DraftInputContext, focusFieldByPath, workbenchRjsf } from '../../../components/rjsf';
import { GripVertical, RotateCcw } from 'lucide-react';
import { lazy, type ReactNode, Suspense, useContext, useEffect, useMemo, useRef, useState } from 'react';
import { Panel as ResizablePanel, PanelGroup, PanelResizeHandle } from 'react-resizable-panels';
import { Panel, PanelHeader } from '../../../components/ui/panel';
import { Button } from '../../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../../components/ui/dialog';
import { StatusGlyph } from '../../../components/scientific/StatusPill';
import type { RawValidationError } from '../../../contracts/cspSafeValidator';
import { isJsonObject, isPlainObject } from '../../../contracts/jsonSafety';
import { rjsfValidator } from '../../../contracts/schemaContract';
import { clearConditionalFields, conditionalFieldsToClear } from '../../../contracts/sectionSwitches';
import { parseConfigYaml, stringifyConfigYaml } from '../../../contracts/yamlDraft';
import type { InvalidInput } from '../../../contracts/draft';
import type { JsonObject, JsonValue } from '../../../contracts/types';
import {
  deepEquals, enumOptionsIsSelected, getChangedFields, mergeDefaultsWithFormData, retrieveSchema,
  type ArrayFieldItemButtonsTemplateProps, type ObjectFieldTemplateProps, type RJSFSchema,
} from '@rjsf/utils';
import { computeDefaults } from '@rjsf/utils/lib/schema/getDefaultFormState.js';
import { configIssueLocation, focusConfigIssue, type ConfigFocusRequest } from '../../../contracts/validationFeedback';
import { parameterQuery, ParameterSearch } from '../../packs/parameterView';
import {
  fieldInvalidInputIds, isCatalogParameterPriority, ParameterCatalog, ParameterViewContext, parametersForView,
} from './ParameterCatalog';
import { ParameterFileActions } from './ParameterFileActions';

const ConfigYamlEditor = lazy(() => import('./ConfigYamlEditor'));
// Keep an omitted boolean distinct from an explicit false in sparse drafts.
const catalogWidgets = { ...workbenchRjsf.widgets, CheckboxWidget: workbenchRjsf.widgets.SelectWidget };

function findConditionalChanges(schema: RJSFSchema, previous: unknown, next: unknown, path: string[] = []): string[][] {
  const direct = conditionalFieldsToClear(schema, previous, next, path);
  if (!isPlainObject(previous) || !isPlainObject(next)) return direct;
  return [
    ...direct,
    ...Object.entries(schema.properties ?? {}).flatMap(([key, child]) =>
      isPlainObject(child) ? findConditionalChanges(child as RJSFSchema, previous[key], next[key], [...path, key]) : []),
  ];
}

// Resolve each populated object for this pass. Otherwise computeDefaults
// merges the old data back into a nested allOf after resolving its choices.
function activeSchema(schema: RJSFSchema, value: JsonValue, root = schema): RJSFSchema {
  const active = retrieveSchema(rjsfValidator, schema, root, value);
  if (!isPlainObject(value) || !active.properties) return active;
  const properties = { ...active.properties };
  for (const [key, child] of Object.entries(value)) {
    const field = properties[key];
    if (isPlainObject(field)) properties[key] = activeSchema(field, child, root);
  }
  return { ...active, properties };
}

function objectOrEmpty(value: JsonValue | undefined): JsonObject {
  return isPlainObject(value) ? value : {};
}

// An array has one items schema, but each row can select a different branch.
// Run one pass for the root or a row. The outer loop advances them together.
function populateObject(
  schema: RJSFSchema, current: JsonObject, saved: JsonObject, rootSchema: RJSFSchema, parentDefaults?: unknown,
): JsonObject | null {
  const active = activeSchema(schema, current, rootSchema);
  const computed = computeDefaults(rjsfValidator, active, {
    rootSchema, rawFormData: saved, parentDefaults, shouldMergeDefaultsIntoFormData: true, requiredAsRoot: true,
  });
  const populated = mergeDefaultsWithFormData(saved, computed, true);
  return isJsonObject(populated) ? reconcileFields(active, current, saved, populated, rootSchema) : null;
}

function reconcileFields(
  active: RJSFSchema, current: JsonObject, saved: JsonObject, populated: JsonObject, root: RJSFSchema,
): JsonObject | null {
  if (saved.enabled === false) return saved;
  const result = { ...populated };
  for (const [key, value] of Object.entries(populated)) {
    const property = active.properties?.[key];
    const field = isPlainObject(property) ? property : {};
    const child = saved[key], prior = current[key];
    if (isPlainObject(value)) {
      const nested = reconcileFields(field, objectOrEmpty(prior), objectOrEmpty(child), value, root);
      if (!nested) return null;
      result[key] = nested;
    } else if (Array.isArray(value) && isPlainObject(field.items)) {
      const rows = value.slice();
      for (const [index, row] of value.entries()) {
        if (!isPlainObject(row)) continue;
        const input = Array.isArray(child) ? child[index] : undefined;
        const previous = Array.isArray(prior) ? prior[index] : undefined;
        const defaults = Array.isArray(field.default) ? field.default[index] : undefined;
        const resolved = populateObject(field.items, objectOrEmpty(previous), objectOrEmpty(input), root, defaults);
        if (!resolved) return null;
        rows[index] = resolved;
      }
      result[key] = rows;
    } else if (Array.isArray(field.enum) && !enumOptionsIsSelected(value, field.enum)) {
      // Without a default RJSF omits a rejected selection. Don't restore it
      // when retaining other keys that weren't populated by the schema.
      delete result[key];
    }
  }
  return result;
}

// Resolve the same active choices for display and for a whole-form edit.
// YAML maps have null prototypes. Use ordinary objects throughout the display
// copy, including closed sections, so RJSF won't echo a prop update as an edit.
function withOpenDefaults(schema: RJSFSchema, draft: JsonObject): JsonObject | null {
  const saved = structuredClone(draft);
  let value = saved;
  let filling = true;
  for (let pass = 0; pass < 64; pass++) {
    // The previous pass selects the branch. Only actual inputs may override
    // its defaults, even when both branches allow the same choice.
    const next = populateObject(schema, value, saved, schema);
    if (!next) return null;
    if (deepEquals(next, value)) return value;
    if (filling) {
      // Keep explicit choices until their controlling defaults are present.
      const filled = mergeDefaultsWithFormData(next, saved, true);
      if (filled && !deepEquals(filled, value)) {
        value = filled;
        continue;
      }
      filling = false;
    }
    value = next;
  }
  return null;
}

// The form includes suggestions. First take the actual input, even if its
// value equals a suggestion. Then take only changes caused by switching
// branches, leaving the edited field (including an explicit clear) alone.
function applyFormEdits(
  draft: JsonObject, displayed: JsonObject, data: JsonObject,
  edit: { target?: string; skip?: string }, parentId = 'root',
): JsonObject {
  const edited = { ...draft };
  const target = edit.target === parentId ? undefined : edit.target;
  const keys = target ? Object.keys({ ...displayed, ...data }) : getChangedFields(displayed, data);
  for (const key of keys) {
    const id = `${parentId}_${key}`;
    if (id === edit.skip && !Array.isArray(data[key])) continue;
    const before = displayed[key], after = data[key], saved = draft[key];
    // Keys may contain underscores. Only containers can match an ancestor ID.
    const nested = isPlainObject(after) || Array.isArray(after);
    if (target && target !== id && !(nested && target.startsWith(`${id}_`))) continue;
    if (after === undefined) delete edited[key];
    else if (isPlainObject(before) && isPlainObject(after)) {
      edited[key] = applyFormEdits(objectOrEmpty(saved), before, after, edit, id);
    } else if (Array.isArray(before) && Array.isArray(after)) {
      edited[key] = after.map((row, index) => {
        const previous = before[index], input = Array.isArray(saved) ? saved[index] : undefined;
        const rowId = `${id}_${index}`;
        if (input !== undefined && target && target !== id && target !== rowId && !target.startsWith(`${rowId}_`)) return input;
        if (!isPlainObject(previous) || !isPlainObject(row)) return row;
        return applyFormEdits(objectOrEmpty(input), previous, row, edit, rowId);
      });
    } else edited[key] = after;
  }
  return edited;
}

// Two displayed rows can be identical even when only one stores its default.
// Keep the original row index for moves/removals instead of guessing by value.
const RowButtons = getDefaultRegistry().templates.ArrayFieldItemButtonsTemplate;
function DraftRowButtons(props: ArrayFieldItemButtonsTemplateProps) {
  const { fieldPathId, registry, index } = props;
  const record = (action: typeof props.onRemoveItem, to?: number): typeof action => event => {
    registry.formContext.rowEdit.current = { path: fieldPathId.path, to };
    action(event);
  };
  return <RowButtons {...props} onRemoveItem={record(props.onRemoveItem)}
    onMoveUpItem={record(props.onMoveUpItem, index - 1)} onMoveDownItem={record(props.onMoveDownItem, index + 1)} />;
}
type RowEdit = { path: (string | number)[]; to?: number };

function editRows(draft: JsonObject, { path, to }: RowEdit) {
  const edited = structuredClone(draft);
  let rows: JsonValue = edited;
  for (const key of path.slice(0, -1)) {
    rows = Array.isArray(rows) ? rows[Number(key)] : objectOrEmpty(rows)[key];
  }
  if (!Array.isArray(rows)) return;
  const [row] = rows.splice(Number(path.at(-1)), 1);
  if (to !== undefined) rows.splice(to, 0, row);
  return edited;
}

// The displayed switch itself may be a default. Detect the click in the
// form, then copy only the closing path into the original draft.
function closeFromDraft(draft: JsonObject, displayed: JsonObject, data: JsonObject): JsonObject | undefined {
  if (displayed.enabled === true && data.enabled === false) return { ...draft, enabled: false };
  for (const [key, child] of Object.entries(displayed)) {
    const field = data[key];
    if (!isPlainObject(child) || !isPlainObject(field)) continue;
    const saved = draft[key];
    if (saved !== undefined && !isPlainObject(saved)) continue;
    const closed = closeFromDraft(saved ?? {}, child, field);
    if (closed) return { ...draft, [key]: closed };
  }
}

type ClearedField = { section: string[]; key: string; previous: JsonValue };

// Filter only the root controls. Validation and branch selection still need
// every property, including the ones outside the current search.
function FilteredParameters(props: ObjectFieldTemplateProps) {
  const hidden: Set<string> = props.registry.formContext.hidden;
  const { ObjectFieldTemplate } = workbenchRjsf.templates;
  return <ObjectFieldTemplate {...props} properties={props.properties.filter(field => !hidden.has(field.name))} />;
}

function sectionAt(config: JsonObject, path: string[]) {
  let section = config;
  for (const key of path) {
    const child = section[key];
    if (!isPlainObject(child)) return;
    section = child;
  }
  return section;
}

function findCatalogControl(container: HTMLElement, name: string): HTMLElement | null {
  const row = Array.from(container.querySelectorAll<HTMLElement>('[data-catalog-param]'))
    .find(node => node.dataset.catalogParam === name);
  const id = `root_${name}`;
  const scope = row ?? container;
  return Array.from(scope.querySelectorAll<HTMLElement>('[id]')).find(node => node.id === id) ?? null;
}

function focusCatalogElement(container: HTMLElement, element: HTMLElement) {
  for (let parent = element.parentElement; parent && parent !== container; parent = parent.parentElement) {
    if (parent instanceof HTMLDetailsElement) parent.open = true;
  }
  const target = element.tagName === 'FIELDSET'
    ? element.querySelector<HTMLElement>('input:not(:disabled), select:not(:disabled), textarea:not(:disabled), button:not(:disabled)')
      ?? element.querySelector<HTMLElement>(':scope > legend')
      ?? element
    : element;
  if (!target.matches('input, select, textarea, button, a[href], [contenteditable="true"]')) {
    target.tabIndex = -1;
  }
  target.focus();
  target.scrollIntoView?.({ block: 'center' });
}

export function ConfigEditor({ schema, value, defaultsError, onChange, focus, focusSegments, onFocusHandled, locked = false }: {
  schema: RJSFSchema;
  value: JsonObject;
  defaultsError?: ReactNode;
  onChange: (value: JsonObject) => void;
  focus?: ConfigFocusRequest | null;
  focusSegments?: readonly string[] | null;
  onFocusHandled?: () => void;
  locked?: boolean;
}) {
  const [mode, setMode] = useState<'form' | 'yaml' | 'split'>('form');
  const [yamlText, setYamlText] = useState(() => stringifyConfigYaml(value));
  const { invalidInputs, setInvalidInput } = useContext(DraftInputContext);
  const yamlError = invalidInputs.get('yaml');
  const invalidForm = [...invalidInputs.keys()].some((id) => id.startsWith('root_'));
  const rowInvalidEntries = useRef<Map<string, Map<string, { outerKey: string; input: InvalidInput; path?: readonly string[] }>>>(new Map());
  const { rowInvalidInputs, rowInvalidPaths, unownedInvalidInputs } = useMemo(() => {
    const byRow = new Map<string, Map<string, InvalidInput>>();
    const byRowPaths = new Map<string, Map<string, readonly string[]>>();
    const claimedOuterKeys = new Set<string>();
    for (const [owner, entries] of rowInvalidEntries.current) {
      const activeForRow = new Map<string, InvalidInput>();
      const pathsForRow = new Map<string, readonly string[]>();
      for (const entry of entries.values()) {
        const current = invalidInputs.get(entry.outerKey);
        if (current !== undefined) {
          activeForRow.set(entry.outerKey, current);
          if (entry.path?.length) pathsForRow.set(entry.outerKey, entry.path);
          claimedOuterKeys.add(entry.outerKey);
        }
      }
      if (activeForRow.size > 0) byRow.set(owner, activeForRow);
      if (pathsForRow.size > 0) byRowPaths.set(owner, pathsForRow);
    }
    const unowned = new Map<string, InvalidInput>();
    for (const [id, input] of invalidInputs) {
      if (!claimedOuterKeys.has(id)) unowned.set(id, input);
    }
    return { rowInvalidInputs: byRow, rowInvalidPaths: byRowPaths, unownedInvalidInputs: unowned };
  }, [invalidInputs]);
  useEffect(() => {
    for (const [owner, entries] of rowInvalidEntries.current) {
      for (const [entryKey, entry] of entries) {
        if (!invalidInputs.has(entry.outerKey)) entries.delete(entryKey);
      }
      if (entries.size === 0) rowInvalidEntries.current.delete(owner);
    }
  }, [invalidInputs]);
  const setRowInvalidInput = (ownerName: string, rawId: string, input?: InvalidInput, path?: readonly string[]) => {
    const ownedMap = rowInvalidEntries.current.get(ownerName);
    const entryKey = path?.length ? JSON.stringify(path) : rawId;
    const existing = path?.length
      ? ownedMap?.get(entryKey)
      : (ownedMap?.get(rawId) ?? (ownedMap ? [...ownedMap.values()].find(item => item.outerKey === rawId) : undefined));
    if (input === undefined) {
      if (existing) {
        for (const [k, item] of ownedMap!) {
          if (item === existing) ownedMap!.delete(k);
        }
        if (ownedMap!.size === 0) rowInvalidEntries.current.delete(ownerName);
        setInvalidInput(existing.outerKey, undefined, path ?? existing.path);
        return;
      }
      if (path?.length) return;
      // Static pre-seeded invalidInputs without a recorded owner still clear for
      // this row if unowned and structurally claimed by this parameter.
      const unownedEntry = unownedInvalidInputs.get(rawId);
      const isEditableField = (!parameters || parameters.some(item => item.name === ownerName && item.status === 'editable')) &&
        Object.prototype.hasOwnProperty.call(schema.properties ?? {}, ownerName);
      const field = isEditableField ? schema.properties?.[ownerName] : undefined;
      if (unownedEntry && fieldInvalidInputIds(schema, field, ownerName, value[ownerName], unownedInvalidInputs).includes(rawId)) {
        setInvalidInput(rawId);
      }
      return;
    }

    let outerKey = existing?.outerKey;
    if (!outerKey) {
      const usedOuter = new Set<string>(invalidInputs.keys());
      const claimedByOther = new Set<string>();
      for (const [otherOwner, entries] of rowInvalidEntries.current) {
        for (const [otherKey, entry] of entries) {
          usedOuter.add(entry.outerKey);
          if (otherOwner !== ownerName || otherKey !== entryKey) claimedByOther.add(entry.outerKey);
        }
      }
      const siblingRootIds = new Set(
        Object.keys(schema.properties ?? {}).filter(k => k !== ownerName).map(k => `root_${k}`),
      );
      const rawCollides = rawId !== `root_${ownerName}` &&
        (siblingRootIds.has(rawId) || claimedByOther.has(rawId) || usedOuter.has(rawId));
      if (!rawCollides && !claimedByOther.has(rawId)) {
        outerKey = rawId;
      } else {
        const ownerRoot = `root_${ownerName}`;
        if (!usedOuter.has(ownerRoot) && !siblingRootIds.has(ownerRoot) && !claimedByOther.has(ownerRoot)) {
          outerKey = ownerRoot;
        } else {
          let index = 1;
          while (usedOuter.has(`${ownerRoot}_#${index}`) || claimedByOther.has(`${ownerRoot}_#${index}`)) index += 1;
          outerKey = `${ownerRoot}_#${index}`;
        }
      }
    }
    const targetMap = ownedMap ?? new Map<string, { outerKey: string; input: InvalidInput; path?: readonly string[] }>();
    const resolvedPath = path?.length ? path : ['config', ownerName];
    targetMap.set(entryKey, { outerKey, input, path: resolvedPath });
    if (!ownedMap) rowInvalidEntries.current.set(ownerName, targetMap);
    setInvalidInput(outerKey, input, resolvedPath);
  };
  const editorText = yamlError?.text ?? yamlText;
  const [pending, setPending] = useState<{ value: JsonObject; paths: string[][] } | null>(null);
  const [undo, setUndo] = useState<ClearedField[] | null>(null);
  const [unstableEdit, setUnstableEdit] = useState(false);
  const clearDisabled = locked || invalidInputs.size > 0;
  const [coreOnly, setCoreOnly] = useState(false);
  const [focusOnly, setFocusOnly] = useState(false);
  const [search, setSearch] = useState('');
  const [includeReadOnly, setIncludeReadOnly] = useState(false);
  const [includeHidden, setIncludeHidden] = useState(false);
  const [resetCounts, setResetCounts] = useState<Record<string, number>>({});
  const parameters = useMemo(() => parametersForView(schema), [schema]);
  const editable = Object.keys(schema.properties ?? {}).length;
  const hasCatalogKeys = Boolean(parameters && Object.keys(value).length > 0);
  const readOnly = Boolean(parameters && !editable && !Object.keys(value).length);
  const query = parameterQuery(search);
  const showAll = includeReadOnly || !editable || Boolean(query);
  const showHidden = includeHidden || Boolean(query);
  const hiddenCount = parameters?.filter(item =>
    item.hidden &&
    (showAll || item.status === 'editable') &&
    !isCatalogParameterPriority(item, schema, value, unownedInvalidInputs, rowInvalidInputs.get(item.name)),
  ).length ?? 0;

  const container = useRef<HTMLDivElement>(null);
  const rowEdit = useRef<RowEdit>();
  const blurredField = useRef<string>();
  const pendingCatalogFocus = useRef<string | null>(null);
  const clearBlur = () => { blurredField.current = undefined; };
  const committed = useRef(value);
  useEffect(() => {
    if (!deepEquals(committed.current, value)) {
      committed.current = value;
      setYamlText(stringifyConfigYaml(value));
      setPending(null);
      setUndo(null);
    }
  }, [value]);
  useEffect(() => {
    if (!focus || !container.current) return;
    if (yamlError) {
      if (focus.path === 'config') {
        const yamlInput = container.current.querySelector<HTMLElement>('.hw-yaml-editor .cm-content, [aria-label="Config YAML editor"]');
        yamlInput?.focus();
        yamlInput?.scrollIntoView?.({ block: 'center' });
        onFocusHandled?.();
      }
      return;
    }
    const segments = focusSegments?.length ? focusSegments : configIssueLocation(schema, focus.path)?.segments;
    const key = segments?.[0];
    const targetParam = key ? parameters?.find(item => item.name === key) : undefined;
    const reveal = !includeHidden && Boolean(targetParam?.hidden);
    const revealUpstream = !includeReadOnly && Boolean(targetParam && targetParam.status !== 'editable');
    const clearFocusFilter = focusOnly && Boolean(
      targetParam && !isCatalogParameterPriority(targetParam, schema, value, unownedInvalidInputs, rowInvalidInputs.get(targetParam.name)),
    );
    if (search || coreOnly || clearFocusFilter || mode === 'yaml' || reveal || revealUpstream) {
      setSearch('');
      setCoreOnly(false);
      if (clearFocusFilter) setFocusOnly(false);
      if (reveal) setIncludeHidden(true);
      if (revealUpstream) setIncludeReadOnly(true);
      setMode('form');
      return;
    }
    const rowScope = parameters && key
      ? Array.from(container.current.querySelectorAll<HTMLElement>('[data-catalog-param]'))
          .find(node => node.dataset.catalogParam === key)
      : undefined;
    if (rowScope) {
      for (let parent = rowScope.parentElement; parent && parent !== container.current; parent = parent.parentElement) {
        if (parent instanceof HTMLDetailsElement) parent.open = true;
      }
    }
    if (!segments?.length || !focusFieldByPath(rowScope ?? container.current, segments)) {
      focusConfigIssue(rowScope ?? container.current, schema, focus.path);
    }
    onFocusHandled?.();
  }, [focus, focusSegments, onFocusHandled, schema, mode, search, coreOnly, focusOnly, yamlError, parameters, includeHidden, includeReadOnly, value, unownedInvalidInputs, rowInvalidInputs]);

  useEffect(() => {
    const name = pendingCatalogFocus.current;
    if (!name || !container.current) return;
    pendingCatalogFocus.current = null;
    const targetParam = parameters?.find(item => item.name === name);
    const priority = targetParam
      ? isCatalogParameterPriority(targetParam, schema, value, unownedInvalidInputs, rowInvalidInputs.get(targetParam.name))
      : false;
    const controlVisible = Boolean(
      targetParam &&
      targetParam.status === 'editable' &&
      (query || !targetParam.hidden || showHidden || priority) &&
      (!focusOnly || priority),
    );
    const control = controlVisible ? findCatalogControl(container.current, name) : null;
    if (control && !control.matches(':disabled')) {
      focusCatalogElement(container.current, control);
      return;
    }
    const fallback = container.current.querySelector<HTMLElement>('[data-catalog-summary]')
      ?? container.current.querySelector<HTMLElement>('input[type="search"]');
    fallback?.focus();
  }, [value, resetCounts, unownedInvalidInputs, rowInvalidInputs, schema, parameters, query, showHidden, focusOnly]);

  // YAML, conditional clear and undo always read the original draft.
  const formData = useMemo(() => parameters ? value : withOpenDefaults(schema, value), [parameters, schema, value]);
  const displayed = formData ?? value;
  const outlineEntries = useMemo(() => {
    if (parameters) return [];
    const props = schema.properties ?? {};
    return Object.entries(props).map(([key, def]) => ({
      key,
      label: isPlainObject(def) && typeof def.title === 'string' ? def.title : key,
      modified: isPlainObject(def) && 'default' in def && JSON.stringify(displayed[key]) !== JSON.stringify(def.default),
    }));
  }, [schema, displayed, parameters]);

  const hidden = useMemo(() => {
    const keys = new Set<string>();
    const term = search.toLowerCase();
    for (const { key, label, modified } of outlineEntries) {
      const field = schema.properties?.[key];
      const matches = key.toLowerCase().includes(term) || label.toLowerCase().includes(term);
      if (!matches || (coreOnly && !modified && isPlainObject(field) && 'default' in field)) keys.add(key);
    }
    return keys;
  }, [schema, outlineEntries, coreOnly, search]);

  if (!formData) return defaultsError;

  const updateForm = (next: JsonObject, fromYaml = false) => {
    setUnstableEdit(false);
    const paths = findConditionalChanges(schema, value, next);
    if (paths.length > 0) {
      setPending({ value: next, paths });
      if (fromYaml) setYamlText(stringifyConfigYaml(value));
      return;
    }
    if (undo?.some(({ section, key }) => {
      const group = sectionAt(next, section);
      return group?.enabled !== false || group[key] !== undefined;
    })) setUndo(null);
    commit(next, !fromYaml);
  };

  const commit = (next: JsonObject, syncYaml = true) => {
    committed.current = next;
    onChange(next);
    if (syncYaml) setYamlText(stringifyConfigYaml(next));
  };

  const confirmClear = () => {
    if (!pending || clearDisabled) return;
    const next = clearConditionalFields(pending.value, pending.paths) as JsonObject;
    setUndo(pending.paths.flatMap(path => {
      const section = path.slice(0, -1);
      const key = path[path.length - 1];
      const group = sectionAt(value, section);
      // A cleared ancestor already captures all of its descendants.
      return group && sectionAt(next, section) ? [{ section, key, previous: group[key] }] : [];
    }));
    setPending(null);
    commit(next);
  };

  const undoClear = () => {
    if (!undo || pending || clearDisabled) return;
    const next = structuredClone(value);
    for (const { section, key, previous } of undo) {
      const group = sectionAt(next, section);
      if (!group) return;
      group.enabled = true;
      group[key] = previous;
    }
    setUndo(null);
    commit(next);
  };

  const jumpToField = (key: string) => {
    const target = document.getElementById(`root_${key}`);
    if (target) {
      target.focus();
      target.scrollIntoView?.({ block: 'center', behavior: 'smooth' });
    }
  };

  const formDisabled = locked || Boolean(yamlError || pending);

  const updateCatalogField = (name: string, nextFieldValue: JsonValue | undefined, resetControl = false, focusField = false) => {
    if (formDisabled) return;
    if (focusField) pendingCatalogFocus.current = name;
    const ownedMap = rowInvalidEntries.current.get(name);
    if (ownedMap) {
      for (const entry of ownedMap.values()) {
        setInvalidInput(entry.outerKey);
      }
      rowInvalidEntries.current.delete(name);
    }
    const isEditableCatalogField = (!parameters || parameters.some(item => item.name === name && item.status === 'editable')) &&
      Object.prototype.hasOwnProperty.call(schema.properties ?? {}, name);
    const field = isEditableCatalogField ? schema.properties?.[name] : undefined;
    for (const key of fieldInvalidInputIds(schema, field, name, value[name], unownedInvalidInputs)) {
      setInvalidInput(key);
    }
    if (resetControl) {
      setResetCounts(previous => ({ ...previous, [name]: (previous[name] ?? 0) + 1 }));
    }
    const next = { ...value };
    if (nextFieldValue === undefined) delete next[name];
    else next[name] = structuredClone(nextFieldValue);
    if (!deepEquals(next, value)) updateForm(next);
  };

  const jumpToCatalogField = (name: string) => {
    if (!container.current) return;
    const control = findCatalogControl(container.current, name);
    if (control && !control.matches(':disabled')) {
      focusCatalogElement(container.current, control);
      return;
    }
    const row = Array.from(container.current.querySelectorAll<HTMLElement>('[data-catalog-param]'))
      .find(node => node.dataset.catalogParam === name);
    if (!row) return;
    for (let parent = row.parentElement; parent; parent = parent.parentElement) {
      if (parent instanceof HTMLDetailsElement) parent.open = true;
    }
    const target = row.querySelector<HTMLElement>('button:not(:disabled)') ?? row;
    if (!target.matches('input, select, textarea, button, a[href], [contenteditable="true"]')) target.tabIndex = -1;
    target.focus();
    target.scrollIntoView?.({ block: 'center' });
  };

  const form = (
    <div className="flex min-w-0 gap-3 pr-1">
      {outlineEntries.length >= 4 && mode !== 'yaml' && (
        <nav
          aria-label="Parameter outline"
          className="hidden w-40 shrink-0 self-start rounded-md border border-border-hairline bg-surface-inset/45 p-2 xl:sticky xl:top-2 xl:block"
        >
          <p className="mb-1.5 mt-0 px-1.5 text-[10px] font-semibold uppercase tracking-wider text-ink-muted">
            Parameters
          </p>
          <ul className="m-0 list-none space-y-0.5 p-0">
            {outlineEntries.map((entry) => (
              <li key={entry.key}>
                <button
                  type="button"
                  onClick={() => jumpToField(entry.key)}
                  className="flex w-full items-center justify-between gap-1 rounded px-1.5 py-1 text-left text-xs text-ink-muted transition-colors hover:bg-surface-selected hover:text-ink"
                >
                  <span className="truncate">{entry.label}</span>
                  {entry.modified && (
                    <span className="size-1.5 shrink-0 rounded-full bg-accent" title="Modified from default" />
                  )}
                </button>
              </li>
            ))}
          </ul>
        </nav>
      )}
      <div className="min-w-0 flex-1" onInputCapture={clearBlur}>
        {!parameters && editable === hidden.size ? (
          <div className="empty-state">
            <p className="m-0 text-sm font-medium text-ink">No matching parameters shown.</p>
            <p className="m-0 text-xs">
              {Object.keys(schema.properties ?? {}).length === 0
                ? 'This Pack declares no tunable config parameters.'
                : 'Clear search or disable "Core & modified only" to reveal hidden default fields.'}
            </p>
          </div>
        ) : (
          <ParameterViewContext.Provider value={parameters ? {
            parameters,
            query,
            showAll,
            showHidden,
            focusOnly,
            disabled: formDisabled,
            resetCounts,
            rowInvalidInputs,
            rowInvalidPaths,
            unownedInvalidInputs,
            onSetInvalidInput: setRowInvalidInput,
            onUpdateField: updateCatalogField,
            onJumpToField: jumpToCatalogField,
            onShowAllEditable: () => setFocusOnly(false),
          } : null}>
            <Form
              {...workbenchRjsf}
              className="rjsf"
              schema={schema}
              widgets={parameters ? catalogWidgets : workbenchRjsf.widgets}
              uiSchema={{ 'ui:ObjectFieldTemplate': parameters ? ParameterCatalog : FilteredParameters }}
              templates={parameters ? workbenchRjsf.templates : { ...workbenchRjsf.templates, ArrayFieldItemButtonsTemplate: DraftRowButtons }}
              formContext={parameters ? undefined : { hidden, rowEdit }}
              experimental_defaultFormStateBehavior={{ emptyObjectFields: 'skipDefaults', constAsDefaults: 'never' }}
              formData={formData}
              disabled={formDisabled}
              validator={rjsfValidator}
              liveOmit={false}
              liveValidate="onBlur"
              onFocus={clearBlur}
              onBlur={id => { blurredField.current = id; }}
              noHtml5Validate
              showErrorList={false}
              onChange={(event: IChangeEvent, id) => {
                const data = event.formData as JsonObject;
                // Blur can report new errors with unchanged data. Typing the
                // displayed default (e.g. "04" for 4) is still a real edit.
                if (id && id === blurredField.current && deepEquals(formData, data)) return;
                if (parameters) return updateForm(data);
                const operation = rowEdit.current;
                rowEdit.current = undefined;
                const rows = operation && editRows(value, operation);
                if (rows) return updateForm(rows);
                const closed = closeFromDraft(value, formData, data);
                if (closed) return updateForm(closed);
                const edited = applyFormEdits(value, formData, data, { target: id });
                const next = withOpenDefaults(schema, edited);
                if (!next) return setUnstableEdit(true);
                updateForm(applyFormEdits(edited, formData, next, { skip: id }));
              }}
            >
              <span />
            </Form>
          </ParameterViewContext.Provider>
        )}
      </div>
    </div>
  );

  const editor = (
    <div className="flex min-w-0 flex-col pl-1">
      <div className="mb-1.5 flex items-center justify-between text-[11px] text-ink-muted">
        <span className="font-mono uppercase tracking-wider">YAML</span>
        <span className="font-mono tnum">{editorText.split('\n').length} lines</span>
      </div>
      <div className="hw-yaml-editor overflow-hidden rounded-md border border-border-strong bg-surface">
        <Suspense fallback={<p role="status" className="p-4 text-sm">Loading YAML editor…</p>}>
          <ConfigYamlEditor
            value={editorText}
            readOnly={locked || invalidForm || Boolean(pending)}
            onChange={(text) => {
              const parsed = parseConfigYaml(text);
              if (!parsed.ok) return setInvalidInput('yaml', { text, message: parsed.issue.message });
              // A partial exponent such as 1e- resolves to a YAML string.
              // Only reject a type mismatch where the schema expects a number.
              const numericError = rjsfValidator.rawValidation<RawValidationError>(schema, parsed.value).errors?.find(
                ({ keyword, params }) => keyword === 'type' && (params.type === 'number' || params.type === 'integer'),
              );
              if (numericError) return setInvalidInput('yaml', {
                text, message: `${numericError.instancePath} ${numericError.message}.`,
              });
              // Check the form projection before publishing the sparse YAML.
              if (!parameters && !withOpenDefaults(schema, parsed.value)) return setInvalidInput('yaml', {
                text, message: 'Could not resolve workflow defaults. Your draft is unchanged.',
              });
              setInvalidInput('yaml');
              setYamlText(text);
              // Match the plain JSON objects returned on a save receipt.
              updateForm(structuredClone(parsed.value), true);
            }}
          />
        </Suspense>
      </div>
      {yamlError && <p role="alert" className="notice notice-error mt-2">{yamlError.message}</p>}
    </div>
  );

  return (
    <div ref={container}>
    {unstableEdit && defaultsError}
    <Panel>
      <PanelHeader
        title="Parameters"
        actions={!readOnly && (
          <div className="flex rounded-md border border-border-strong bg-surface-inset p-0.5" role="group" aria-label="Config view mode">
            {(['form', 'yaml', 'split'] as const).map((item) => (
              <Button
                key={item}
                size="sm"
                variant={mode === item ? 'primary' : 'ghost'}
                disabled={(item === 'form' && Boolean(yamlError)) || (item === 'yaml' && invalidForm)}
                onClick={() => setMode(item)}
                aria-pressed={mode === item}
              >
                {item === 'form' ? 'Form' : item === 'yaml' ? 'YAML' : 'Split'}
              </Button>
            ))}
          </div>
        )}
      >
        <p className="m-0 text-xs text-ink-muted">
          {parameters ? `${editable} editable · ${parameters.length} upstream parameters` : 'Form and YAML share the same values.'}
        </p>
      </PanelHeader>
      <div className="flex flex-wrap items-end gap-2.5 border-b border-border-hairline bg-surface-inset/25 px-3.5 py-2.5">
        <div className="min-w-44 flex-1" hidden={Boolean(parameters && mode === 'yaml')}>
          <ParameterSearch value={search} onChange={setSearch} catalog={!!parameters} />
        </div>
        {parameters ? mode !== 'yaml' && (
          <>
            {(editable > 0 || hasCatalogKeys) && (
              <label className="flex min-h-8 items-center gap-2 text-xs font-medium">
                <input type="checkbox" className="accent-accent" checked={focusOnly} disabled={!!query}
                  onChange={event => setFocusOnly(event.target.checked)} />
                Required &amp; set only
              </label>
            )}
            {editable > 0 && editable < parameters.length && (
              <label className="flex min-h-8 items-center gap-2 text-xs font-medium">
                <input type="checkbox" className="accent-accent" checked={showAll} disabled={!!query}
                  onChange={event => setIncludeReadOnly(event.target.checked)} />
                All upstream
              </label>
            )}
            {(showHidden || hiddenCount > 0) && (
              <label className="flex min-h-8 items-center gap-2 text-xs font-medium">
                <input type="checkbox" className="accent-accent" checked={showHidden} disabled={!!query}
                  onChange={event => setIncludeHidden(event.target.checked)} />
                {hiddenCount > 0 ? `Show hidden (${hiddenCount})` : 'Show hidden'}
              </label>
            )}
          </>
        ) : (
          <label className="flex min-h-8 cursor-pointer items-center gap-2 rounded-md border border-border-hairline bg-surface px-2.5 text-xs font-medium text-ink transition-colors hover:border-border-strong">
            <input
              className="accent-accent"
              type="checkbox"
              checked={coreOnly}
              onChange={(event) => setCoreOnly(event.target.checked)}
            />
            <span>
              Core & modified only
              {hidden.size > 0 && (
                <span className="ml-1 inline-flex items-center gap-1 text-status-filtered">
                  <StatusGlyph status="FILTERED" />
                  <span>(hidden {hidden.size} defaults)</span>
                </span>
              )}
            </span>
          </label>
        )}
        {parameters && editable > 0 && (
          <ParameterFileActions schema={schema} value={value} onApply={updateForm}
            disabled={locked || invalidForm || Boolean(yamlError || pending)} />
        )}
        {undo && (
          <Button size="sm" disabled={clearDisabled || Boolean(pending)} onClick={undoClear}>
            <RotateCcw aria-hidden="true" size={13} /> Undo conditional clear
          </Button>
        )}
      </div>
      <div className="p-3.5">
        {mode === 'form' && form}
        {mode === 'yaml' && editor}
        {mode === 'split' && (
          <PanelGroup direction="horizontal" className="min-h-[28rem]">
            <ResizablePanel defaultSize={52} minSize={28}>{form}</ResizablePanel>
            <PanelResizeHandle
              className="group mx-1.5 flex w-2.5 cursor-col-resize items-center justify-center rounded transition-colors hover:bg-surface-selected"
              aria-label="Resize Form and YAML panes"
            >
              <span className="flex h-10 w-1.5 items-center justify-center rounded-full bg-border-hairline transition-colors group-hover:bg-accent">
                <GripVertical aria-hidden="true" size={11} className="text-ink-muted group-hover:text-accent-ink" />
              </span>
            </PanelResizeHandle>
            <ResizablePanel defaultSize={48} minSize={28}>{editor}</ResizablePanel>
          </PanelGroup>
        )}
      </div>
      <Dialog open={pending !== null} onOpenChange={(open) => { if (!open) setPending(null); }}>
        <DialogContent>
          <DialogTitle>Confirm conditional clear</DialogTitle>
          <DialogDescription className="mt-2 text-sm text-ink-muted">
            Turning this section off clears the values below. You can undo this change.
          </DialogDescription>
          <ul className="code-box mt-3 max-h-48 list-inside list-disc">
            {pending?.paths.map((path) => <li key={path.join('.')}>{path.join('.')}</li>)}
          </ul>
          <div className="mt-4 flex justify-end gap-2">
            <Button onClick={() => setPending(null)}>Keep values</Button>
            <Button variant="dangerSolid" disabled={clearDisabled} onClick={confirmClear}>
              Clear {pending?.paths.length ?? 0} field(s)
            </Button>
          </div>
        </DialogContent>
      </Dialog>
    </Panel>
    </div>
  );
}
