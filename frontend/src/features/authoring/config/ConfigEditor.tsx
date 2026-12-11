import Form, { type IChangeEvent } from '@rjsf/core';
import { workbenchRjsf } from '../../../components/rjsf';
import CodeMirror from '@uiw/react-codemirror';
import { yaml } from '@codemirror/lang-yaml';
import { useMemo, useState } from 'react';
import { Panel as ResizablePanel, PanelGroup, PanelResizeHandle } from 'react-resizable-panels';
import { useTheme } from '../../../app/theme';
import { Panel, PanelHeader } from '../../../components/ui/panel';
import { Button } from '../../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../../components/ui/dialog';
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
  const visible = useMemo(() => {
    if (!coreOnly && !search) return { schema, hidden: 0 };
    const properties = Object.fromEntries(Object.entries(schema.properties ?? {}).filter(([key, definition]) => {
      const matches = !search || key.toLowerCase().includes(search.toLowerCase()) ||
        (isPlainObject(definition) && String(definition.title ?? '').toLowerCase().includes(search.toLowerCase()));
      const isDefault = coreOnly && isPlainObject(definition) && 'default' in definition &&
        JSON.stringify(value[key]) === JSON.stringify(definition.default);
      return matches && !isDefault;
    }));
    return { schema: { ...schema, properties }, hidden: Object.keys(schema.properties ?? {}).length - Object.keys(properties).length };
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
  const form = (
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
  );
  const editor = (
    <div>
      <CodeMirror
        aria-label="Config YAML editor"
        className="overflow-hidden rounded-md border border-border-strong"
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
      {yamlError && <p role="alert" className="notice notice-error mt-2">{yamlError}</p>}
    </div>
  );
  return (
    <Panel>
      <PanelHeader title="Config · Draft 2020-12" actions={<div className="flex rounded-md border border-border-strong p-0.5">{(['form', 'yaml', 'split'] as const).map((item) => <Button key={item} size="sm" variant={mode === item ? 'primary' : 'ghost'} onClick={() => setMode(item)} aria-pressed={mode === item}>{item === 'form' ? 'Form' : item === 'yaml' ? 'YAML' : 'Split'}</Button>)}</div>}>
        <p className="m-0 text-xs text-ink-muted">Hidden values remain in the full document until explicit conditional clearing.</p>
      </PanelHeader>
      <div className="flex flex-wrap items-end gap-2 border-b border-border-hairline p-3">
        <div className="min-w-52 flex-1"><label className="label" htmlFor="config-search">Parameter search</label><input id="config-search" className="input" value={search} onChange={(event) => setSearch(event.target.value)} /></div>
        <label className="flex min-h-8 items-center gap-2 text-xs"><input className="size-4 accent-accent" type="checkbox" checked={coreOnly} onChange={(event) => setCoreOnly(event.target.checked)} /> Core & modified only {visible.hidden > 0 && <span>(hidden {visible.hidden} defaults)</span>}</label>
        {undo && <Button size="sm" onClick={() => { const previous = undo; setUndo(null); commit(previous); }}>Undo conditional clear</Button>}
      </div>
      <div className="p-3">
        {mode === 'form' && form}
        {mode === 'yaml' && editor}
        {mode === 'split' && <PanelGroup direction="horizontal" className="min-h-[28rem]"><ResizablePanel defaultSize={50} minSize={25}>{form}</ResizablePanel><PanelResizeHandle className="mx-1 w-1 rounded bg-border-strong" aria-label="Resize Form and YAML panes" /><ResizablePanel defaultSize={50} minSize={25}>{editor}</ResizablePanel></PanelGroup>}
      </div>
      <Dialog open={pending !== null} onOpenChange={(open) => { if (!open) setPending(null); }}>
        <DialogContent>
          <DialogTitle>Confirm conditional clear</DialogTitle>
          <DialogDescription className="mt-2 text-sm text-ink-muted">Turning this section off will remove retained scientific values. This is one undoable command; Agent patches cannot perform it.</DialogDescription>
          <ul className="code-box mt-3 max-h-48 list-inside list-disc">{pending?.paths.map((path) => <li key={path.join('.')}>{path.join('.')}</li>)}</ul>
          <div className="mt-4 flex justify-end gap-2"><Button onClick={() => setPending(null)}>Keep values</Button><Button variant="danger" onClick={() => { if (pending) commit(clearConditionalFields(pending.value, pending.paths) as JsonObject, true, true); setPending(null); }}>Clear {pending?.paths.length ?? 0} field(s)</Button></div>
        </DialogContent>
      </Dialog>
    </Panel>
  );
}
