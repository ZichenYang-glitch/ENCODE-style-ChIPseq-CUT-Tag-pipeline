import { fireEvent, render, screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { expect, it, vi } from 'vitest';
import { Dialog, DialogContent } from './dialog';

it('leaves composing keys to the editor and resumes focus wrapping and Escape afterwards', async () => {
  const onOpenChange = vi.fn();
  render(
    <Dialog open onOpenChange={onOpenChange}>
      <DialogContent aria-label="Import">
        <textarea aria-label="Table" />
      </DialogContent>
    </Dialog>,
  );
  const editor = screen.getByRole('textbox');
  const table = 'id\tname\n1\tAlpha\n2\tBeta';
  fireEvent.change(editor, { target: { value: table } });
  fireEvent.compositionStart(editor);
  expect(fireEvent.keyDown(editor, { key: 'Escape', isComposing: true })).toBe(true);
  expect(onOpenChange).not.toHaveBeenCalled();
  expect(fireEvent.keyDown(editor, { key: 'Tab', shiftKey: true, isComposing: true })).toBe(true);
  expect(editor).toHaveFocus();
  expect(editor).toHaveValue(table);

  fireEvent.compositionEnd(editor);
  await userEvent.tab({ shift: true });
  expect(screen.getByRole('button', { name: 'Close dialog' })).toHaveFocus();
  await userEvent.tab();
  expect(editor).toHaveFocus();
  await userEvent.keyboard('{Escape}');
  expect(onOpenChange).toHaveBeenCalledTimes(1);
  expect(onOpenChange).toHaveBeenCalledWith(false);
});
