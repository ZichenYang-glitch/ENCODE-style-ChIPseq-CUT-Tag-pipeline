import Form, { type IChangeEvent } from '@rjsf/core';
import { workbenchRjsf } from '../../../components/rjsf';
import CodeMirror from '@uiw/react-codemirror';
import { yaml } from '@codemirror/lang-yaml';
import { GripVertical, RotateCcw, Search } from 'lucide-react';
import { useMemo, useState } from 'react';
import { Panel as ResizablePanel, PanelGroup, PanelResizeHandle } from 'react-resizable-panels';
import { useTheme } from '../../../app/theme';
import { Panel, PanelHeader } from '../../../components/ui/panel';
import { Button } from '../../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../../components/ui/dialog';
import { StatusGlyph } from '../../../components/scientific/StatusPill';
import { isPlainObject } from '../../../contracts/jsonSafety';
import { rjsfValidator } from '../../../contracts/schemaContract';
import { clearConditionalFields, conditionalFieldsToClear } from '../../../contracts/sectionSwitches';
import { parseConfigYaml, stringifyConfigYaml } from '../../../contracts/yamlDraft';
import type { JsonObject } from '../../../contracts/types';
import type { RJSFSchema } from '@rjsf/utils';

function findConditionalChanges(schema: RJSFSchema, previous: unknown, next: unknown, path: string[] = []): string[][] {
  const direct = conditionalFieldsToClear(schema, previous, next, path);
  if (!isPlainObject(previous) || !isPlainObject(next)) return direct;
  return [
    ...direct,
    ...Object.entries(schema.properties ?? {}).flatMap(([key, child]) =>
      isPlainObject(child) ? findConditionalChanges(child as RJSFSchema, previous[key], next[key], [...path, key]) : []),
  ];
}

export function ConfigEditor({ schema, value, onChange }: { schema: RJSFSchema; value: JsonObject; onChange: (value: JsonObject) => void }) {
  const { theme } = useTheme();
  const [mode, setMode] = useState<'form' | 'yaml' | 'split'>('split');
  const [yamlText, setYamlText] = useState(() => stringifyConfigYaml(value));
  const [yamlError, setYamlError] = useState<string | null>(null);
  const [pending, setPending] = useState<{ value: JsonObject; paths: string[][] } | null>(null);
  const [undo, setUndo] = useState<JsonObject | null>(null);
  const [coreOnly, setCoreOnly] = useState(false);
  const [search, setSearch] = useState('');

  const outlineEntries = useMemo(() => {
    const props = schema.properties ?? {};
    return Object.entries(props).map(([key, def]) => ({
      key,
      label: isPlainObject(def) && typeof def.title === 'string' ? def.title : key,
      modified: isPlainObject(def) && 'default' in def && JSON.stringify(value[key]) !== JSON.stringify(def.default),
    }));
  }, [schema, value]);

  const visible = useMemo(() => {
    if (!coreOnly && !search) return { schema, hidden: 0 };
    const properties = Object.fromEntries(
      Object.entries(schema.properties ?? {}).filter(([key, definition]) => {
        const matches =
          !search ||
          key.toLowerCase().includes(search.toLowerCase()) ||
          (isPlainObject(definition) && String(definition.title ?? '').toLowerCase().includes(search.toLowerCase()));
        const isDefault =
          coreOnly &&
          isPlainObject(definition) &&
          'default' in definition &&
          JSON.stringify(value[key]) === JSON.stringify(definition.default);
        return matches && !isDefault;
      }),
    );
    return {
      schema: { ...schema, properties },
      hidden: Object.keys(schema.properties ?? {}).length - Object.keys(properties).length,
    };
  }, [schema, value, coreOnly, search]);

  const updateForm = (next: JsonObject, fromYaml = false) => {
    const paths = findConditionalChanges(schema, value, next);
    if (paths.length > 0) setPending({ value: next, paths });
    else commit(next, !fromYaml);
  };

  const commit = (next: JsonObject, syncYaml = true, rememberUndo = false) => {
    if (rememberUndo) setUndo(value);
    onChange(next);
    if (syncYaml) setYamlText(stringifyConfigYaml(next));
    setYamlError(null);
  };

  const jumpToField = (key: string) => {
    const target = document.getElementById(`root_${key}`);
    if (target) {
      target.focus();
      target.scrollIntoView?.({ block: 'center', behavior: 'smooth' });
    }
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
      <div className="min-w-0 flex-1">
        {Object.keys(visible.schema.properties ?? {}).length === 0 ? (
          <div className="empty-state">
            <p className="m-0 text-sm font-medium text-ink">No matching parameters shown.</p>
            <p className="m-0 text-xs">
              {Object.keys(schema.properties ?? {}).length === 0
                ? 'This Pack declares no tunable config parameters.'
                : 'Clear search or disable "Core & modified only" to reveal hidden default fields.'}
            </p>
          </div>
        ) : (
          <Form
            {...workbenchRjsf}
            className="rjsf"
            schema={visible.schema}
            formData={value}
            validator={rjsfValidator}
            liveOmit={false}
            liveValidate="onBlur"
            noHtml5Validate
            showErrorList={false}
            onChange={(event: IChangeEvent) => updateForm(event.formData as JsonObject)}
          >
            <span />
          </Form>
        )}
      </div>
    </div>
  );

  const editor = (
    <div className="flex min-w-0 flex-col pl-1">
      <div className="mb-1.5 flex items-center justify-between text-[11px] text-ink-muted">
        <span className="font-mono uppercase tracking-wider">YAML · Single Source Document</span>
        <span className="font-mono tnum">{yamlText.split('\n').length} lines</span>
      </div>
      <div className="hw-yaml-editor overflow-hidden rounded-md border border-border-strong bg-surface">
        <CodeMirror
          aria-label="Config YAML editor"
          theme={theme === 'dark-room' ? 'dark' : 'light'}
          value={yamlText}
          extensions={[yaml()]}
          height="28rem"
          onChange={(text) => {
            setYamlText(text);
            const parsed = parseConfigYaml(text);
            if (!parsed.ok) setYamlError(parsed.issue.message);
            else {
              setYamlError(null);
              updateForm(parsed.value, true);
            }
          }}
        />
      </div>
      {yamlError && <p role="alert" className="notice notice-error mt-2">{yamlError}</p>}
    </div>
  );

  return (
    <Panel>
      <PanelHeader
        title="Config · Draft 2020-12"
        actions={
          <div className="flex rounded-md border border-border-strong bg-surface-inset p-0.5" role="group" aria-label="Config view mode">
            {(['form', 'yaml', 'split'] as const).map((item) => (
              <Button
                key={item}
                size="sm"
                variant={mode === item ? 'primary' : 'ghost'}
                onClick={() => setMode(item)}
                aria-pressed={mode === item}
              >
                {item === 'form' ? 'Form' : item === 'yaml' ? 'YAML' : 'Split'}
              </Button>
            ))}
          </div>
        }
      >
        <p className="m-0 text-xs text-ink-muted">
          Form and YAML edit the same document. Hidden values remain retained until explicit conditional clearing.
        </p>
      </PanelHeader>
      <div className="flex flex-wrap items-end gap-2.5 border-b border-border-hairline bg-surface-inset/25 px-3.5 py-2.5">
        <div className="min-w-52 flex-1">
          <label className="label" htmlFor="config-search">Parameter search</label>
          <div className="relative">
            <Search className="pointer-events-none absolute left-2.5 top-2 text-ink-muted" aria-hidden="true" size={14} />
            <input
              id="config-search"
              className="input pl-8"
              placeholder="Filter parameter key or title…"
              value={search}
              onChange={(event) => setSearch(event.target.value)}
            />
          </div>
        </div>
        <label className="flex min-h-8 cursor-pointer items-center gap-2 rounded-md border border-border-hairline bg-surface px-2.5 text-xs font-medium text-ink transition-colors hover:border-border-strong">
          <input
            className="size-4 accent-accent"
            type="checkbox"
            checked={coreOnly}
            onChange={(event) => setCoreOnly(event.target.checked)}
          />
          <span>
            Core & modified only
            {visible.hidden > 0 && (
              <span className="ml-1 inline-flex items-center gap-1 text-status-filtered">
                <StatusGlyph status="FILTERED" />
                <span>(hidden {visible.hidden} defaults)</span>
              </span>
            )}
          </span>
        </label>
        {undo && (
          <Button
            size="sm"
            onClick={() => {
              const previous = undo;
              setUndo(null);
              commit(previous);
            }}
          >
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
            Turning this section off will remove retained scientific values. This is one undoable command; Agent patches cannot perform it.
          </DialogDescription>
          <ul className="code-box mt-3 max-h-48 list-inside list-disc">
            {pending?.paths.map((path) => <li key={path.join('.')}>{path.join('.')}</li>)}
          </ul>
          <div className="mt-4 flex justify-end gap-2">
            <Button onClick={() => setPending(null)}>Keep values</Button>
            <Button
              variant="dangerSolid"
              onClick={() => {
                if (pending) commit(clearConditionalFields(pending.value, pending.paths) as JsonObject, true, true);
                setPending(null);
              }}
            >
              Clear {pending?.paths.length ?? 0} field(s)
            </Button>
          </div>
        </DialogContent>
      </Dialog>
    </Panel>
  );
}
