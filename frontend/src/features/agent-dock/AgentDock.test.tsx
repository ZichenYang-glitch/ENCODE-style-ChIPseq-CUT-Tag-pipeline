import { fireEvent, render, screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { afterEach, expect, it, vi } from 'vitest';
import AgentDock from './AgentDock';

afterEach(() => {
  vi.unstubAllGlobals();
  vi.restoreAllMocks();
});

function openDock() {
  vi.stubGlobal('matchMedia', () => ({ matches: true, addEventListener: vi.fn(), removeEventListener: vi.fn() }));
  const onClose = vi.fn();
  render(<AgentDock slots={[{
    slot_id: 'local', display_name: 'Local', protocol: 'ag-ui-v1', transport: 'same_origin_relay',
    endpoint_url: '/api/v1/agent-slots/local/runs',
    capabilities: { intake_patch: true, evidence_explain: true, handoff_guide: true },
  }]} grant={null} onClose={onClose} />);
  return onClose;
}

it('keeps the request on composing Escape and closes on the next ordinary Escape', async () => {
  const onClose = openDock();
  const request = screen.getByRole('textbox', { name: 'Request' });
  await userEvent.type(request, '保留原文');
  fireEvent.compositionStart(request);
  expect(fireEvent.keyDown(request, { key: 'Escape', isComposing: true })).toBe(true);
  expect(onClose).not.toHaveBeenCalled();
  expect(request).toHaveValue('保留原文');
  expect(request).toHaveFocus();

  fireEvent.compositionEnd(request);
  await userEvent.keyboard('{Escape}');
  expect(onClose).toHaveBeenCalledTimes(1);
});

it('wraps focus in the narrow dock only for ordinary Tab and Shift+Tab', async () => {
  // jsdom has no layout, so the dock would otherwise find no visible controls.
  vi.spyOn(HTMLElement.prototype, 'getClientRects').mockReturnValue({ length: 1 } as DOMRectList);
  openDock();
  const first = screen.getByRole('button', { name: 'Close AgentDock' });
  const last = screen.getByRole('button', { name: 'No context granted' });
  expect(first).toHaveFocus();
  expect(fireEvent.keyDown(first, { key: 'Tab', shiftKey: true, isComposing: true })).toBe(true);
  expect(first).toHaveFocus();
  await userEvent.tab({ shift: true });
  expect(last).toHaveFocus();
  expect(fireEvent.keyDown(last, { key: 'Tab', isComposing: true })).toBe(true);
  expect(last).toHaveFocus();
  await userEvent.tab();
  expect(first).toHaveFocus();
});
