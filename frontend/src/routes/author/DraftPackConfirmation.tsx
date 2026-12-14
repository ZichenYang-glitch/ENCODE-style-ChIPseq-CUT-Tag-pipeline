import { useState } from 'react';
import { Link } from 'react-router-dom';
import type { IntakeDraftWorkbenchV1 } from '../../api/generated/models';
import { Button } from '../../components/ui/button';
import type { SaveState } from '../../features/authoring/model/useIntakeWorkbench';

export function DraftPackConfirmation({ draft, newReference, saveState, checking, confirm, reload, error }: {
  draft: IntakeDraftWorkbenchV1;
  newReference?: string | null;
  saveState: SaveState;
  checking: boolean;
  confirm: () => void;
  reload: () => Promise<void>;
  error?: string;
}) {
  const [expanded, setExpanded] = useState(false);
  const { config, options, sample_rows, reference_profile_revision_id, pack_lock_sha256: lock } = draft;
  const action = newReference === undefined ? 'Use current pack' :
    draft.requires_pack_confirmation ? 'Use current pack and reference' : 'Use current reference';
  const failed = saveState === 'conflict' || saveState === 'error';
  const changingReference = newReference !== undefined;
  const saving = saveState === 'saving';

  return (
    <section aria-labelledby="pack-confirmation" className="panel mx-auto flex w-full max-w-2xl flex-col gap-4 p-5 text-sm">
      <div>
        <h1 id="pack-confirmation" className="m-0 text-xl font-semibold tracking-tight">{changingReference ? 'Review the reference change' : 'Review the current pack'}</h1>
        <p className="mt-2 leading-relaxed text-ink-muted">
          {draft.requires_pack_confirmation && 'The pack has changed or this draft predates version tracking. '}
          {changingReference && 'The site now assigns a different reference to this workflow.'}
        </p>
      </div>
      <dl className="grid grid-cols-[auto_minmax(0,1fr)] gap-x-4 gap-y-2 rounded-xl bg-surface-inset p-3">
        <dt className="text-ink-muted">Current pack</dt>
        <dd className="m-0 break-words font-medium">{draft.pack_id} {draft.pack_version}</dd>
        {changingReference && <>
          <dt className="text-ink-muted">Saved reference</dt>
          <dd className="m-0 break-all font-mono">{reference_profile_revision_id ?? 'None'}</dd>
          <dt className="text-ink-muted">Current reference</dt>
          <dd className="m-0 break-all font-mono">{newReference ?? 'None'}</dd>
        </>}
        <dt className="text-ink-muted">Saved draft</dt>
        <dd className="m-0">Revision {draft.revision} · {sample_rows.length} {sample_rows.length === 1 ? 'row' : 'rows'}</dd>
      </dl>
      <details onToggle={(event) => setExpanded(event.currentTarget.open)}>
        <summary className="cursor-pointer font-medium">View saved inputs</summary>
        {expanded && <>
          <pre tabIndex={0} className="my-2 max-h-64 overflow-auto rounded-xl bg-surface-inset p-3 text-xs">
            {JSON.stringify({ config, options, sample_rows, reference_profile_revision_id }, null, 2)}
          </pre>
          <dl className="grid grid-cols-[auto_minmax(0,1fr)] gap-2 text-xs text-ink-muted">
            <dt>Draft ID</dt><dd className="m-0 break-all font-mono">{draft.draft_id}</dd>
            <dt>Current lock</dt><dd className="m-0 break-all font-mono">{lock ?? 'Unavailable'}</dd>
          </dl>
        </>}
      </details>
      <p className="leading-relaxed">
        {changingReference ? 'Confirm to update the reference. Your rows and other settings will stay the same.' :
          'Your inputs and settings will stay the same. You can review them again before starting a run.'}
      </p>
      {failed && <p role="alert" className="notice notice-error">
        {error ?? 'The draft or pack changed during confirmation.'} Reload to check the latest version.
      </p>}
      {!lock && <p role="alert" className="notice notice-error">The current pack lock is unavailable. Reopen this draft when the pack is ready.</p>}
      <div className="flex flex-wrap items-center justify-end gap-2">
        {!saving && <Button asChild variant="ghost"><Link to="/workflows">{failed ? 'Back to Packs' : 'Leave draft unchanged'}</Link></Button>}
        {failed ? <Button variant="primary" onClick={() => void reload()}>Reload draft</Button> : (
          <Button variant="primary" disabled={checking || saving || !lock} onClick={confirm}>
            {saving ? 'Confirming…' : action}
          </Button>
        )}
      </div>
    </section>
  );
}
