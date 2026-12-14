import { useState } from 'react';
import { useAgentContext } from '../../app/agent-context';
import { Button } from '../../components/ui/button';
import { Dialog, DialogContent, DialogTitle } from '../../components/ui/dialog';
import { isPlainObject } from '../../contracts/jsonSafety';
import { PLATFORM_AUTHORING_LIMITS } from '../../contracts/schemaContract';
import type { JsonObject } from '../../contracts/types';
import { parseJsonObject } from '../../contracts/yamlDraft';
import { DraftPatchCard } from './DraftPatchCard';

export default function ImportProposal({ close }: { close: () => void }) {
  const { grant } = useAgentContext();
  const [source, setSource] = useState('');
  const [issue, setIssue] = useState('');
  const [input, setInput] = useState<JsonObject | null>(null);

  function preview() {
    if (new TextEncoder().encode(source).byteLength > PLATFORM_AUTHORING_LIMITS.max_request_bytes) {
      return setIssue('Paste just the proposal object. The full result exceeds 2 MiB.');
    }
    const result = parseJsonObject(source);
    if (!result) return setIssue('Paste one JSON object with unique keys and numbers that retain their precision.');
    // Only the commands enter the existing draft review. Never render a supplied preview.
    const patch = 'proposal' in result && result.requires_human_approval === true ? result.proposal : result;
    if (!isPlainObject(patch) || patch.schema_version !== 'intake-patch-v1') {
      return setIssue('Use the proposal object or a tool result that requires human approval.');
    }
    setInput(patch);
  }

  return (
    <Dialog open onOpenChange={close}>
      <DialogContent className="flex max-h-[90dvh] flex-col gap-3">
        <DialogTitle>{input ? 'Review imported proposal' : 'Import proposal'}</DialogTitle>
        <p className="m-0 text-sm text-ink-muted">
          {input ? 'Changes below are calculated from your current draft. Check each value before applying.'
            : 'Paste the JSON result from propose_intake_draft or just its proposal object. Previewing leaves your draft unchanged.'}
        </p>
        {input ? (
          <div className="-m-4 flex min-h-0 flex-col">
            <DraftPatchCard input={input} grant={grant?.kind === 'draft' ? grant : null}
              onReject={close} onApplied={close} onLocate={close} />
          </div>
        ) : (
          <>
            <label className="flex min-h-0 flex-col gap-1 text-sm font-medium">
              Proposal JSON
              <textarea spellCheck={false} rows={8} value={source}
                className="min-h-20 resize-y rounded-lg border border-border-hairline bg-surface-inset p-3 font-mono text-xs font-normal"
                onChange={event => { setSource(event.target.value); setIssue(''); }} />
            </label>
            {issue && <p className="notice notice-error" role="alert">{issue}</p>}
            <div className="flex justify-end gap-2">
              <Button onClick={close}>Cancel</Button>
              <Button variant="primary" disabled={!source.trim()} onClick={preview}>Preview changes</Button>
            </div>
          </>
        )}
      </DialogContent>
    </Dialog>
  );
}
