import { useCallback, useEffect } from 'react';
import { useBeforeUnload, useBlocker } from 'react-router-dom';
import { Button } from '../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../components/ui/dialog';
import type { SaveState, useIntakeWorkbench } from '../../features/authoring/model/useIntakeWorkbench';

export function DraftNavigationGuard({ saveState, revisionCheck, invalidYaml, exportCopy }: {
  saveState: SaveState;
  revisionCheck: ReturnType<typeof useIntakeWorkbench>['revisionCheck'];
  invalidYaml: boolean;
  exportCopy: () => void;
}) {
  // A dispatched save can still fail. Keep this editor mounted through debounce,
  // the PUT and any queued edits unless the user explicitly chooses to leave.
  const blocker = useBlocker(({ currentLocation, nextLocation }) =>
    currentLocation.pathname !== nextLocation.pathname && (invalidYaml || saveState !== 'saved'));
  useEffect(() => {
    if (blocker.state === 'blocked' && saveState === 'saved' && !invalidYaml) blocker.proceed();
  }, [blocker, invalidYaml, saveState]);
  useBeforeUnload(useCallback((event) => {
    if (saveState === 'saved' && !invalidYaml) return;
    event.preventDefault();
    event.returnValue = true;
  }, [saveState, invalidYaml]));
  if (blocker.state !== 'blocked') return null;
  const unconfirmed = saveState === 'unconfirmed';
  let title = unconfirmed ? 'Leave this draft?' : 'Leave without saving?';
  let description = 'This draft has unsaved changes. You can export a copy before leaving.';
  if (invalidYaml) {
    description = 'Correct the YAML before leaving to keep your changes.';
  } else if (saveState === 'invalid') {
    description = 'This draft has unsaved changes. Invalid settings keep their last saved values in an exported copy (with raw text in invalid_inputs).';
  } else if (unconfirmed) {
    description = 'We could not confirm whether your draft was saved. You can export a copy before leaving.';
  } else if (saveState === 'dirty' && revisionCheck) {
    title = revisionCheck === 'checking' ? 'Checking draft revision…' : 'Saving paused';
    description = revisionCheck === 'failed'
      ? 'We could not verify the draft revision. Select Stay, then Retry check. You can also export a local copy before leaving.'
      : 'Saving is paused until we verify the draft revision. You can export a local copy before leaving.';
  } else if (saveState === 'dirty' || saveState === 'saving') {
    title = 'Saving your draft…';
    description = 'The next page will open once your draft is saved. Leaving now may lose your changes.';
  }
  return (
    <Dialog open onOpenChange={(open) => { if (!open) blocker.reset(); }}>
      <DialogContent>
        <DialogTitle>{title}</DialogTitle>
        <DialogDescription className="my-3 text-sm text-ink-muted">{description}</DialogDescription>
        <div className="flex flex-wrap justify-end gap-2">
          {!invalidYaml && <Button variant="ghost" onClick={exportCopy}>Export local copy</Button>}
          <Button onClick={blocker.reset}>Stay</Button>
          <Button variant="danger" onClick={blocker.proceed}>Leave anyway</Button>
        </div>
      </DialogContent>
    </Dialog>
  );
}
