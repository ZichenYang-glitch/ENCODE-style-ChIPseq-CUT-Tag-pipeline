import { useState } from 'react';
import { Link } from 'react-router-dom';
import type { IntakeDraftWorkbenchV1 } from '../../api/generated/models';
import { Button } from '../../components/ui/button';
import type { SaveState } from '../../features/authoring/model/useIntakeWorkbench';

export function DraftPackConfirmation({ draft, saveState, confirm, reload, error }: {
  draft: IntakeDraftWorkbenchV1;
  saveState: SaveState;
  confirm: () => void;
  reload: () => Promise<void>;
  error?: string;
}) {
  const [expanded, setExpanded] = useState(false);
  const { config, options, sample_rows, reference_profile_revision_id, pack_lock_sha256: lock } = draft;
  const failed = saveState === 'conflict' || saveState === 'error';
  const saving = saveState === 'saving';

  return (
    <section aria-labelledby="pack-confirmation" className="panel mx-auto w-full max-w-2xl space-y-4 p-5 text-sm">
      <h1 id="pack-confirmation" className="m-0 text-xl font-semibold tracking-tight">The default pack has changed</h1>
      <dl className="grid grid-cols-[auto_minmax(0,1fr)] gap-x-4 gap-y-2 rounded-xl bg-surface-inset p-3">
        <dt className="text-ink-muted">Saved draft</dt>
        <dd className="m-0 break-words">{draft.draft_id} · revision {draft.revision} · {sample_rows.length} {sample_rows.length === 1 ? 'row' : 'rows'}</dd>
        <dt className="text-ink-muted">Current pack</dt>
        <dd className="m-0 break-words">{draft.pack_id} {draft.pack_version}</dd>
        <dt className="text-ink-muted">Pack lock</dt>
        <dd className="m-0 font-mono" title={lock}>{lock ? `${lock.slice(0, 12)}…` : 'Unavailable'}</dd>
      </dl>
      <details onToggle={(event) => setExpanded(event.currentTarget.open)}>
        <summary className="cursor-pointer font-medium">View saved inputs</summary>
        {expanded && <pre tabIndex={0} className="max-h-64 overflow-auto rounded-xl bg-surface-inset p-3 text-xs">
          {JSON.stringify({ config, options, sample_rows, reference_profile_revision_id }, null, 2)}
        </pre>}
      </details>
      <p className="leading-relaxed">
        Keep your settings and paired inputs with the current pack. Review and validate them again before starting a run.
        Confirming only updates this draft.
      </p>
      {failed && <p role="alert" className="notice notice-error">
        {error ?? 'The draft or pack changed during confirmation.'} Reload to check the latest version.
      </p>}
      {!lock && <p role="alert" className="notice notice-error">The current pack lock is unavailable. Reopen this draft when the pack is ready.</p>}
      <div className="flex flex-wrap items-center justify-end gap-2">
        {!saving && <Button asChild variant="ghost"><Link to="/workflows">{failed ? 'Back to Packs' : 'Leave draft unchanged'}</Link></Button>}
        {failed ? <Button variant="primary" onClick={() => void reload()}>Reload draft</Button> : (
          <Button variant="primary" disabled={saving || !lock} onClick={confirm}>
            {saving ? 'Confirming…' : 'Use current pack'}
          </Button>
        )}
      </div>
    </section>
  );
}
