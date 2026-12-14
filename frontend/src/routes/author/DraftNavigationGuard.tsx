import { useCallback, useEffect } from 'react';
import { useBeforeUnload, useBlocker } from 'react-router-dom';
import { Button } from '../../components/ui/button';
import { Dialog, DialogContent, DialogDescription, DialogTitle } from '../../components/ui/dialog';
import type { SaveState } from '../../features/authoring/model/useIntakeWorkbench';

export function DraftNavigationGuard({ saveState, invalidYaml, exportCopy }: {
  saveState: SaveState;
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
  const saving = !invalidYaml && (saveState === 'dirty' || saveState === 'saving');
  const unconfirmed = saveState === 'unconfirmed';
  return (
    <Dialog open onOpenChange={(open) => { if (!open) blocker.reset(); }}>
      <DialogContent>
        <DialogTitle>{saving ? 'Saving your draft…' : unconfirmed ? 'Leave this draft?' : 'Leave without saving?'}</DialogTitle>
        <DialogDescription className="my-3 text-sm text-ink-muted">
          {invalidYaml ? 'Correct the YAML before leaving to keep your changes.' :
            unconfirmed ? 'We could not confirm whether your draft was saved. You can export a copy before leaving.' :
            saving ? 'The next page will open once your draft is saved. Leaving now may lose your changes.' : 'This draft has unsaved changes. You can export a copy before leaving.'}
        </DialogDescription>
        <div className="flex flex-wrap justify-end gap-2">
          {!invalidYaml && <Button variant="ghost" onClick={exportCopy}>Export local copy</Button>}
          <Button onClick={blocker.reset}>Stay</Button>
          <Button variant="danger" onClick={blocker.proceed}>Leave anyway</Button>
        </div>
      </DialogContent>
    </Dialog>
  );
}
