import { FileJson } from 'lucide-react';
import { useEffect, useRef, useState } from 'react';
import { useAgentContext } from '../../app/agent-context';
import { Button } from '../../components/ui/button';
import { Dialog, DialogContent, DialogTitle } from '../../components/ui/dialog';
import { isPlainObject } from '../../contracts/jsonSafety';
import { PLATFORM_AUTHORING_LIMITS } from '../../contracts/schemaContract';
import type { JsonObject } from '../../contracts/types';
import { parseJsonObject } from '../../contracts/yamlDraft';
import { DraftPatchCard } from './DraftPatchCard';

const maxBytes = PLATFORM_AUTHORING_LIMITS.max_request_bytes;

export default function ImportProposal({ close }: { close: () => void }) {
  const { grant } = useAgentContext();
  const [source, setSource] = useState('');
  const [issue, setIssue] = useState('');
  const [input, setInput] = useState<JsonObject | null>(null);
  const [fileState, setFileState] = useState<'idle' | 'reading' | 'loaded'>('idle');
  const pending = useRef<FileReader | null>(null);
  const editor = useRef<HTMLTextAreaElement>(null);

  function cancelRead() {
    const reader = pending.current;
    // abort() also fires loadend. Invalidate the reader before cancelling it.
    pending.current = null;
    reader?.abort();
  }

  useEffect(() => cancelRead, []);
  useEffect(() => { editor.current?.focus(); }, [input]);

  function readFile(file: File) {
    cancelRead();
    if (file.size > maxBytes) {
      setFileState('idle');
      return setIssue('File exceeds 2 MiB. Choose a smaller file or paste just the proposal object.');
    }
    setIssue('');
    setFileState('reading');
    const reader = new FileReader();
    pending.current = reader;
    reader.onloadend = () => {
      if (pending.current !== reader) return;
      pending.current = null;
      setFileState('idle');
      if (reader.result === null || typeof reader.result === 'string') {
        return setIssue('Could not read the file. Choose another file or paste the JSON.');
      }
      try {
        const text = new TextDecoder('utf-8', { fatal: true }).decode(reader.result);
        if (!text.trim()) return setIssue('The file is empty. Choose another file or paste the JSON.');
        setSource(text);
        setFileState('loaded');
      } catch {
        setIssue('The file is not valid UTF-8. Choose a UTF-8 file or paste the JSON.');
      }
    };
    reader.readAsArrayBuffer(file);
  }

  function preview() {
    if (new TextEncoder().encode(source).byteLength > maxBytes) {
      return setIssue('Paste just the proposal object. The full result exceeds 2 MiB.');
    }
    const result = parseJsonObject(source);
    if (!result) return setIssue('Use one JSON object with unique keys and numbers that retain their precision.');
    // Only the commands enter the existing draft review. Never render a supplied preview.
    const patch = 'proposal' in result && result.requires_human_approval === true ? result.proposal : result;
    if (!isPlainObject(patch) || patch.schema_version !== 'intake-patch-v1') {
      return setIssue('Use the proposal object or a tool result that requires human approval.');
    }
    setInput(patch);
  }

  // STALE_OR_INVALID_PATCH also covers malformed commands. Let the user repair them on the same draft.
  const draft = grant?.kind === 'draft' ? grant : null;
  const sameDraft = input && draft && input.draft_id === draft.draft_id &&
    input.base_revision === draft.revision && input.contract_sha256 === draft.contract_sha256;

  const dialog = (
    <Dialog open onOpenChange={close}>
      <DialogContent className="flex max-h-[90dvh] flex-col gap-3">
        <DialogTitle>{input ? 'Review imported proposal' : 'Import proposal'}</DialogTitle>
        <p className="m-0 text-sm text-ink-muted">
          {input ? 'Changes below are calculated from your current draft. Check each value before applying.'
            : 'Choose a file or paste JSON from propose_intake_draft. Use the full result or just the proposal object. Previewing leaves your draft unchanged.'}
        </p>
        {input ? (
          <div className="-m-4 flex min-h-0 flex-col">
            <DraftPatchCard input={input} grant={draft} onEdit={sameDraft ? () => setInput(null) : undefined}
              onReject={close} onApplied={close} onLocate={close} />
          </div>
        ) : (
          <>
            <label className="flex min-h-0 min-w-0 flex-col gap-1 text-sm font-medium">
              Proposal JSON
              <textarea ref={editor} spellCheck={false} rows={8} value={source}
                className="min-h-20 resize-y rounded-lg border border-border-hairline bg-surface-inset p-3 font-mono text-xs font-normal"
                onChange={event => {
                  cancelRead();
                  setFileState('idle');
                  setSource(event.target.value);
                  setIssue('');
                }} />
            </label>
            <div className="flex flex-wrap items-center gap-2">
              <Button asChild size="sm"
                className="cursor-pointer focus-within:outline-2 focus-within:outline-offset-2 focus-within:outline-focus-ring">
                <label>
                  <FileJson size={15} aria-hidden /> Choose proposal file
                  <input type="file" className="sr-only" accept=".json,application/json" onChange={event => {
                    const file = event.currentTarget.files?.[0];
                    event.currentTarget.value = '';
                    if (file) readFile(file);
                  }} />
                </label>
              </Button>
              <span role="status" className="text-xs text-ink-muted">
                {fileState === 'reading' ? 'Reading file…' : fileState === 'loaded' ? 'File loaded' : 'Local only · 2 MiB max'}
              </span>
            </div>
            {issue && <p className="notice notice-error" role="alert">{issue}</p>}
            <div className="flex flex-wrap justify-end gap-2">
              <Button onClick={close}>Cancel</Button>
              <Button variant="primary" disabled={fileState === 'reading' || !!issue || !source.trim()} onClick={preview}>
                Preview changes
              </Button>
            </div>
          </>
        )}
      </DialogContent>
    </Dialog>
  );
  // Capture above the portal so a second Preview or Back click cannot hit a new action or the backdrop.
  return (
    <div className="contents" onClickCapture={event => { if (event.detail > 1) event.stopPropagation(); }}>
      {dialog}
    </div>
  );
}
