import { fireEvent, render, screen } from '@testing-library/react';
import { createMemoryRouter, RouterProvider } from 'react-router-dom';
import { expect, it, vi } from 'vitest';
import { CommandPalette } from './CommandPalette';

function mountPalette() {
  const router = createMemoryRouter([{ path: '*', element: <CommandPalette /> }], {
    initialEntries: ['/workflows'],
  });
  render(<RouterProvider router={router} />);
  return router;
}

it('keeps the query while composing and navigates once to the final match on Enter', () => {
  const router = mountPalette();
  const navigate = vi.spyOn(router, 'navigate');
  fireEvent.keyDown(window, { key: 'k', ctrlKey: true });
  const search = screen.getByRole('textbox', { name: 'Search destinations' });
  fireEvent.change(search, { target: { value: 'Runs' } });
  fireEvent.compositionStart(search);
  expect(fireEvent.keyDown(search, { key: 'Enter', isComposing: true })).toBe(true);
  expect(search).toHaveFocus();
  expect(search).toHaveValue('Runs');
  expect(navigate).not.toHaveBeenCalled();
  expect(router.state.location.pathname).toBe('/workflows');

  fireEvent.compositionEnd(search);
  fireEvent.change(search, { target: { value: 'System' } });
  fireEvent.keyDown(search, { key: 'Enter' });
  expect(navigate).toHaveBeenCalledTimes(1);
  expect(router.state.location.pathname).toBe('/system');
  expect(screen.queryByRole('dialog')).toBeNull();
});

it.each([{ ctrlKey: true }, { metaKey: true }])('ignores the search shortcut %j only while composing', modifier => {
  mountPalette();
  const shortcut = { key: 'k', ...modifier };
  expect(fireEvent.keyDown(window, { ...shortcut, isComposing: true })).toBe(true);
  expect(screen.queryByRole('dialog')).toBeNull();

  fireEvent.keyDown(window, shortcut);
  const search = screen.getByRole('textbox', { name: 'Search destinations' });
  fireEvent.change(search, { target: { value: 'Runs' } });
  expect(fireEvent.keyDown(search, { ...shortcut, isComposing: true })).toBe(true);
  expect(search).toHaveFocus();
  expect(search).toHaveValue('Runs');
  fireEvent.keyDown(search, shortcut);
  expect(screen.queryByRole('dialog')).toBeNull();
});

it('opens a ready workflow for inspection without entering authoring', async () => {
  const pack = {
    workflow_id: 'atlas', name: 'Atlas', version: '2', ready: true, tier: 1 as const, engine: 'local',
    offline_ready: true, reference_ready: true, hooks: [], draft: null,
  };
  const router = createMemoryRouter([{ path: '*', element: <CommandPalette workflows={[pack]} /> }]);
  render(<RouterProvider router={router} />);
  fireEvent.keyDown(window, { key: 'k', ctrlKey: true });
  const search = screen.getByRole('textbox', { name: 'Search destinations' });
  fireEvent.change(search, { target: { value: 'Atlas' } });
  fireEvent.keyDown(search, { key: 'Enter' });
  expect(router.state.location.pathname).toBe('/workflows/atlas');
});
