import type { RJSFSchema } from '@rjsf/utils';
import { fireEvent, render, screen, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { useState } from 'react';
import { describe, expect, it, vi } from 'vitest';
import { DraftInputContext } from '../../../components/rjsf';
import type { JsonObject } from '../../../contracts/types';
import { ConfigEditor } from './ConfigEditor';

const schema: RJSFSchema = {
  type: 'object', additionalProperties: false,
  properties: {
    mode: { allOf: [{ type: 'string', title: 'Method', enum: ['one', 'two', 'three'], default: 'one' }, { enum: ['one', 'two'] }] },
    count: { type: 'integer', default: 5 },
    advanced: { type: 'boolean', default: true },
    other: { type: 'string' },
  },
  'x-helixweave-parameters': [
    { name: 'mode', group: 'Processing', status: 'editable', choices: ['one', 'two', 'three'] },
    { name: 'locked', group: 'Processing', status: 'fixed', choices: ['left', 'right'] },
    { name: 'input', group: 'Files', status: 'managed' },
    { name: 'index', group: 'Files', status: 'reference' },
    { name: 'future', group: 'Files', status: 'unmapped', hidden: true },
    { name: 'advanced', group: 'Tuning', status: 'editable', hidden: true },
    { name: 'count', group: 'Tuning', status: 'editable', hidden: true },
    { name: 'metadata_only', group: 'Tuning', status: 'editable' },
  ],
};

describe('upstream parameter catalog', () => {
  it('writes only explicit choices, including false, zero and selections equal to defaults', async () => {
    const user = userEvent.setup();
    const change = vi.fn();
    const sparse: RJSFSchema = {
      ...schema, properties: {
        mode: { type: 'string', enum: ['one', 'two'], default: 'one' },
        advanced: { type: 'boolean', default: true },
        count: { type: 'integer', default: 0 },
        other: { type: 'string', default: 'unchanged' },
      },
    };
    function Draft() {
      const [value, setValue] = useState<JsonObject>({});
      return <ConfigEditor schema={sparse} value={value} onChange={next => { setValue(next); change(next); }} />;
    }
    render(<Draft />);
    expect(screen.queryByLabelText('advanced')).toBeNull();
    await user.click(screen.getByLabelText(/Show hidden/));
    expect(screen.getByLabelText('advanced')).toHaveValue('');
    expect(screen.getByLabelText('advanced').closest('li')).toHaveTextContent('Default true');
    expect(screen.getByLabelText('count')).toHaveValue(null);
    expect(change).not.toHaveBeenCalled();

    await user.selectOptions(screen.getByLabelText('mode'), 'one');
    expect(change).toHaveBeenLastCalledWith({ mode: 'one' });
    await user.selectOptions(screen.getByLabelText('advanced'), 'false');
    expect(change).toHaveBeenLastCalledWith({ mode: 'one', advanced: false });
    await user.type(screen.getByLabelText('count'), '0');
    expect(change).toHaveBeenLastCalledWith({ mode: 'one', advanced: false, count: 0 });
    await user.selectOptions(screen.getByLabelText('advanced'), '');
    expect(change.mock.lastCall?.[0]).toStrictEqual({ mode: 'one', count: 0 });
  });

  it('blocks file actions during invalid input and locks an open import outside the form fieldset', async () => {
    const user = userEvent.setup();
    const change = vi.fn();
    const renderEditor = (invalid?: string, locked = false) => (
      <DraftInputContext.Provider value={{
        setInvalidInput: vi.fn(),
        invalidInputs: new Map(invalid ? [[invalid, { text: '1e', message: 'Incomplete number' }]] : []),
      }}>
        <ConfigEditor schema={schema} value={{ count: 1 }} onChange={change} locked={locked} />
      </DraftInputContext.Provider>
    );
    const { rerender } = render(renderEditor('root_count'));
    const files = within(screen.getByRole('group', { name: 'Parameter file' }));
    expect(files.getByRole('button', { name: 'Import JSON' })).toBeDisabled();
    expect(files.getByRole('button', { name: 'Export JSON' })).toBeDisabled();
    rerender(renderEditor('yaml'));
    expect(files.getByRole('button', { name: 'Import JSON' })).toBeDisabled();
    rerender(renderEditor());
    await user.upload(files.getByLabelText('nf-params.json'), new File(['{"count":0}'], 'nf-params.json'));
    const dialog = within(await screen.findByRole('dialog'));
    expect(dialog.getByRole('button', { name: 'Apply changes' })).toBeEnabled();
    rerender(renderEditor(undefined, true));
    expect(dialog.getByRole('button', { name: 'Apply changes' })).toBeDisabled();
    await user.click(dialog.getByRole('button', { name: 'Cancel' }));
    expect(change).not.toHaveBeenCalled();
  });

  it('uses only schema controls and searches the full ordered catalog without editing the draft', async () => {
    const user = userEvent.setup();
    const change = vi.fn();
    render(<ConfigEditor schema={schema} value={{ mode: 'one', count: 0, advanced: true }} onChange={change} />);
    expect(screen.getByRole('spinbutton', { name: 'count' })).toHaveValue(0);
    expect(screen.queryByLabelText('advanced')).toBeNull();
    expect(screen.getByLabelText('other')).toBeVisible();
    expect(screen.queryByText('--locked')).toBeNull();
    expect(screen.getByText('--mode').closest('li')).toHaveTextContent('Default "one"');
    expect(screen.getByText('three').parentElement).toHaveTextContent('Excluded by this Pack');
    expect(screen.queryByRole('option', { name: 'three' })).toBeNull();

    await user.click(screen.getByLabelText('All upstream'));
    expect(screen.getByText('--locked').closest('li')).toHaveTextContent('Fixed by this Pack');
    expect(screen.getByText('--locked').closest('li')).toHaveTextContent(/Upstream choices.*left.*right/);
    expect(screen.getByText('--input').closest('li')).toHaveTextContent('Managed by the site');
    expect(screen.getByText('--index').closest('li')).toHaveTextContent('Supplied by the reference profile');
    expect(screen.getByText('--metadata_only').closest('li')).toHaveTextContent('Not exposed by this Pack');
    expect(screen.getAllByRole('combobox')).toHaveLength(1);
    expect(screen.queryByText('--future')).toBeNull();
    await user.click(screen.getByLabelText(/Show hidden/));
    expect(screen.getByLabelText('advanced')).toHaveValue('true');
    expect(screen.getByText('--future')).toBeVisible();
    await user.click(screen.getByLabelText(/Show hidden/));
    await user.click(screen.getByLabelText('All upstream'));

    const search = screen.getByLabelText('Parameter search');
    await user.type(search, '--FUTURE');
    expect(screen.getByText('--future')).toBeVisible();
    expect(screen.queryByText('--index')).toBeNull();
    fireEvent.change(search, { target: { value: 'files' } });
    expect(screen.getAllByRole('listitem').map(item => item.querySelector('code')?.textContent))
      .toEqual(['--input', '--index', '--future']);
    await user.clear(search);
    expect(screen.queryByText('--future')).toBeNull();
    expect(change).not.toHaveBeenCalled();
  });

  it('shows an excluded upstream default only among the unavailable choices', () => {
    const choices = ['compact', 'full', 'legacy'];
    const restricted: RJSFSchema = {
      type: 'object',
      properties: { style: { allOf: [
        { type: 'string', enum: choices, default: 'legacy' }, { enum: ['compact', 'full'] },
      ] } },
      'x-helixweave-parameters': [{ group: 'Output', name: 'style', status: 'editable', choices }],
    };
    const change = vi.fn();
    render(<ConfigEditor schema={restricted} value={{}} onChange={change} />);
    const style = screen.getByLabelText('style');
    expect(style.closest('li')).toHaveTextContent(/Excluded by this Pack.*legacy/);
    expect(style.closest('li')).not.toHaveTextContent('Default');
    expect(style).toHaveValue('');
    expect(screen.queryByRole('option', { name: 'legacy' })).toBeNull();
    expect(change).not.toHaveBeenCalled();
  });

  it('reveals a hidden issue through search and a collapsed group', async () => {
    const user = userEvent.setup();
    const props = { schema, value: { count: 5, advanced: false }, onChange: vi.fn() };
    const { rerender } = render(<ConfigEditor {...props} />);
    expect(screen.getByLabelText('advanced')).toHaveValue('false');
    expect(screen.queryByRole('spinbutton')).toBeNull();
    await user.click(screen.getByText('Tuning'));
    await user.type(screen.getByLabelText('Parameter search'), 'method');
    rerender(<ConfigEditor {...props} focus={{ path: 'config.count', sequence: 1 }} />);
    expect(screen.getByRole('spinbutton')).toHaveFocus();
    expect(props.onChange).not.toHaveBeenCalled();
  });

  it('keeps hidden values through unrelated edits and confirms a conditional clear against the full schema', async () => {
    const user = userEvent.setup();
    const change = vi.fn();
    const conditional = {
      ...schema, properties: { ...schema.properties, enabled: { type: 'boolean' } },
    } satisfies RJSFSchema;
    const initial = { enabled: true, mode: 'one', count: 0, advanced: false };
    function Draft() {
      const [value, setValue] = useState<JsonObject>(initial);
      return <ConfigEditor schema={conditional} value={value} onChange={next => { setValue(next); change(next); }} />;
    }
    render(<Draft />);
    const search = screen.getByLabelText('Parameter search');
    await user.type(search, 'Method');
    await user.selectOptions(screen.getByRole('combobox'), 'two');
    expect(change).toHaveBeenLastCalledWith({ ...initial, mode: 'two' });
    fireEvent.change(search, { target: { value: 'enabled' } });
    await user.selectOptions(screen.getByLabelText('enabled'), 'false');
    const dialog = within(screen.getByRole('dialog'));
    expect(dialog.getByText('count')).toBeVisible();
    expect(screen.getByRole('button', { name: 'Import JSON' })).toBeDisabled();
    expect(change).toHaveBeenCalledTimes(1);
    await user.click(dialog.getByRole('button', { name: /Clear 3/ }));
    expect(change).toHaveBeenLastCalledWith({ enabled: false });
    await user.click(screen.getByRole('button', { name: 'Undo conditional clear' }));
    expect(change).toHaveBeenLastCalledWith({ ...initial, mode: 'two' });
  });
});
