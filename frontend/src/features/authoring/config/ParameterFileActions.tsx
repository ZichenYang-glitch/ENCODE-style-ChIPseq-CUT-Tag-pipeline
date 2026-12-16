import { deepEquals, type RJSFSchema } from '@rjsf/utils';
import { Download, Upload } from 'lucide-react';
import { useEffect, useMemo, useRef, useState } from 'react';
import { Button } from '../../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../../components/ui/dialog';
import { isJsonValue, isPlainObject } from '../../../contracts/jsonSafety';
import { readParameterCatalog, type Parameter } from '../../../contracts/parameterCatalog';
import { PLATFORM_AUTHORING_LIMITS, parameterDetails, rjsfValidator } from '../../../contracts/schemaContract';
import type { JsonObject, JsonValue } from '../../../contracts/types';
import { parseJsonObject } from '../../../contracts/yamlDraft';
import { saveArtifactBlob } from '../../../domain/handoff/artifactDownload';

const FILE_NAME = 'nf-params.json';
const INVALID_FILE = 'Choose one JSON object with unique keys and numbers that can be saved without losing precision.';
const FILE_PATH = /^(?:file:|(?:[a-z]:|~|\.{1,2})?[/\\])/i;

function portable(value: JsonValue) {
  return (value === null || typeof value !== 'object') && isJsonValue(value) &&
    (typeof value !== 'string' || !FILE_PATH.test(value.trimStart()));
}

function skipReason(schema: RJSFSchema, key: string, value: JsonValue, status?: Parameter['status']) {
  if (FILE_PATH.test(key.trimStart()) || ['__proto__', 'prototype', 'constructor'].includes(key)) return 'Invalid parameter name';
  const field = Object.prototype.hasOwnProperty.call(schema.properties ?? {}, key) && schema.properties?.[key];
  if (!isPlainObject(field)) {
    // The catalog only explains omissions. It never grants write access.
    switch (status) {
      case 'reference': return 'Read-only · rebind the reference at this site';
      case 'managed': return 'Read-only · managed by this site';
      case 'fixed': return 'Read-only · fixed by the Pack';
      case 'unmapped': return 'Unavailable in this Pack';
      default: return 'Unknown parameter';
    }
  }
  const details = parameterDetails(schema, key)!;
  if (details.readOnly || details.const !== undefined) return 'Read-only · fixed by the Pack';
  if (details.format === 'file-path' || details.format === 'directory-path' || details.format === 'path' || details.exists === true) {
    return 'Read-only · rebind the file at this site';
  }
  if (!portable(value)) return 'Invalid · use a single value without a file path';
  if (!rjsfValidator.isValid(field, value, schema)) return `Invalid value for this Pack · ${JSON.stringify(value)}`;
}

function reviewParameters(schema: RJSFSchema, parameters: JsonObject, current?: JsonObject) {
  const statuses = new Map(readParameterCatalog(schema)?.map(item => [item.name, item.status]));
  const changes: JsonObject = {};
  const skipped: [string, string][] = [];
  for (const [key, value] of Object.entries(parameters)) {
    const reason = skipReason(schema, key, value, statuses.get(key));
    if (reason) skipped.push([key, reason]);
    else if (current?.[key] === value) skipped.push([key, 'Unchanged']);
    else changes[key] = value;
  }
  return { changes, skipped };
}

type Preview = ReturnType<typeof reviewParameters> & { schema: RJSFSchema; current: JsonObject };

export function ParameterFileActions({ schema, value, onApply, disabled }: {
  schema: RJSFSchema;
  value: JsonObject;
  onApply: (next: JsonObject) => void;
  disabled: boolean;
}) {
  const input = useRef<HTMLInputElement>(null);
  const pending = useRef<FileReader | null>(null);
  const [preview, setPreview] = useState<Preview | null>(null);
  const [issue, setIssue] = useState('');
  const { changes: exported } = useMemo(() => reviewParameters(schema, value), [schema, value]);

  function cancelRead() {
    const reader = pending.current;
    pending.current = null; // abort() can fire loadend synchronously.
    reader?.abort();
  }

  useEffect(() => cancelRead, []);

  function close() {
    cancelRead();
    setIssue('');
    setPreview(null);
  }

  function read(file: File) {
    close();
    if (file.size > PLATFORM_AUTHORING_LIMITS.max_request_bytes) return setIssue('Choose a JSON file up to 2 MiB.');
    const reader = new FileReader();
    pending.current = reader;
    reader.onloadend = () => {
      if (pending.current !== reader) return;
      pending.current = null;
      if (reader.result === null || typeof reader.result === 'string') return setIssue('Could not read the selected file.');
      let source: string;
      try {
        source = new TextDecoder('utf-8', { fatal: true }).decode(reader.result);
      } catch {
        return setIssue(INVALID_FILE);
      }
      const parsed = parseJsonObject(source);
      if (!parsed) return setIssue(INVALID_FILE);
      setPreview({ schema, current: value, ...reviewParameters(schema, parsed, value) });
    };
    reader.readAsArrayBuffer(file);
  }

  const stale = preview && (preview.schema !== schema || !deepEquals(preview.current, value));
  const changes = Object.entries(preview?.changes ?? {});
  return (
    <div role="group" aria-label="Parameter file" className="flex flex-wrap gap-1">
      <input type="file" ref={input} hidden disabled={disabled} aria-label={FILE_NAME} accept=".json,application/json"
        onChange={(event) => {
          const file = event.target.files?.[0];
          event.target.value = '';
          if (file) read(file);
        }} />
      <Button type="button" size="sm" variant="ghost" title="Import nf-params.json" disabled={disabled} onClick={() => input.current?.click()}>
        <Upload aria-hidden="true" size={14} /> Import JSON
      </Button>
      <Button type="button" size="sm" variant="ghost" title="Export portable settings to nf-params.json"
        disabled={disabled || !Object.keys(exported).length}
        onClick={() => saveArtifactBlob(new Blob([JSON.stringify(exported, null, 2)], { type: 'application/json' }), FILE_NAME)}>
        <Download aria-hidden="true" size={14} /> Export JSON
      </Button>
      <Dialog open={Boolean(preview || issue)} onOpenChange={open => { if (!open) close(); }}>
        <DialogContent>
          <DialogTitle>Review nf-params.json</DialogTitle>
          {issue && <p role="alert" className="notice notice-error mt-3">{issue}</p>}
          {stale && <p role="alert" className="notice notice-error mt-3">The draft changed. Choose the file again to review it.</p>}
          {preview && !stale && (
            <>
              <DialogDescription className="my-3 text-sm text-ink-muted">
                {changes.length} to apply · {preview.skipped.length} skipped. All other draft values stay as they are.
              </DialogDescription>
              <ul className="m-0 max-h-[50vh] list-none divide-y divide-border-hairline overflow-auto p-0 text-sm [overflow-wrap:anywhere]">
                {changes.map(([key, next]) => {
                  const current = Object.prototype.hasOwnProperty.call(value, key) ? value[key] : undefined;
                  return (
                    <li key={key} className="py-2">
                      <code>{key}</code> · {current === undefined ? 'New' : 'Overwrite'}{' '}
                      <code>
                        {current !== undefined && <>{portable(current) ? JSON.stringify(current) : 'Current value'} → </>}
                        {JSON.stringify(next)}
                      </code>
                    </li>
                  );
                })}
                {preview.skipped.map(([key, reason]) => (
                  <li key={key} className="py-2 text-ink-muted">
                    <code>{FILE_PATH.test(key.trimStart()) ? 'Invalid key' : key}</code> · {reason}
                  </li>
                ))}
              </ul>
            </>
          )}
          <div className="mt-4 flex justify-end gap-2">
            <Button type="button" onClick={close}>Cancel</Button>
            <Button type="button" variant="primary" disabled={disabled || !!stale || !changes.length}
              onClick={() => { if (preview) onApply({ ...value, ...preview.changes }); close(); }}>
              Apply changes
            </Button>
          </div>
        </DialogContent>
      </Dialog>
    </div>
  );
}
