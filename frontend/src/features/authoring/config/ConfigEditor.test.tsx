import type { RJSFSchema } from '@rjsf/utils';
import { fireEvent, render, screen, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { useRef, useState } from 'react';
import { describe, expect, it, vi } from 'vitest';
import { DraftInputContext } from '../../../components/rjsf';
import type { InvalidInput } from '../../../contracts/draft';
import type { JsonObject } from '../../../contracts/types';
import { parseConfigYaml } from '../../../contracts/yamlDraft';
import { ConfigEditor } from './ConfigEditor';
import { fieldInvalidInputIds } from './ParameterCatalog';

vi.mock('./ConfigYamlEditor', () => ({
  default: ({ value, readOnly, onChange }: { value: string; readOnly: boolean; onChange: (text: string) => void }) => (
    <textarea
      aria-label="Config YAML editor"
      value={value}
      readOnly={readOnly}
      onChange={event => onChange(event.target.value)}
    />
  ),
}));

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
  it('refreshes saved values and examples when the same parameter changes constraints', () => {
    const editor = (minimum: number) => (
      <ConfigEditor schema={{
        type: 'object',
        properties: { count: { type: 'integer', minimum, examples: [2, 8] } },
        'x-helixweave-parameters': [{ name: 'count', group: 'Tuning', status: 'editable' }],
      }} value={{ count: 2 }} onChange={vi.fn()} />
    );
    const { rerender } = render(editor(1));
    expect(screen.getByRole('button', { name: '2' })).toBeVisible();
    rerender(editor(4));
    expect(screen.queryByRole('button', { name: '2' })).toBeNull();
    expect(screen.getByRole('button', { name: '8' })).toBeVisible();
    expect(screen.getByText(/does not match the current Pack constraints/)).toBeVisible();
    rerender(editor(1));
    expect(screen.queryByText(/does not match the current Pack constraints/)).toBeNull();
  });

  it('validates an invalid saved catalog value on blur without reporting a change', async () => {
    const user = userEvent.setup();
    const change = vi.fn();
    const invalid: RJSFSchema = { ...schema, properties: { count: { type: 'integer', minimum: 4 } } };
    render(<ConfigEditor schema={invalid} value={{ count: 2 }} onChange={change} />);
    await user.click(screen.getByLabelText('count'));
    await user.tab();
    expect(screen.getByRole('alert')).toHaveTextContent('must be >= 4');
    expect(change).not.toHaveBeenCalled();
  });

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
    expect(screen.getByLabelText('advanced')).toHaveValue('true');
    expect(screen.getByLabelText('advanced').closest('li')).toHaveTextContent('Explicit default');
    expect(screen.getByText('--mode').closest('li')).toHaveTextContent('Explicit default');
    expect(screen.getByLabelText('count').closest('li')).toHaveTextContent('Modified');
    expect(screen.getByLabelText('other').closest('li')).toHaveTextContent('Not set');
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
    expect(screen.getAllByRole('combobox')).toHaveLength(2);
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
    const props = { schema, value: { advanced: false }, onChange: vi.fn() };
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
    expect(change).toHaveBeenCalledTimes(3);
  });

  it('surfaces required, attention and set parameters first without hiding explicit defaults or writing on view toggles', async () => {
    const user = userEvent.setup();
    const change = vi.fn();
    const focusedSchema: RJSFSchema = {
      type: 'object',
      additionalProperties: false,
      required: ['req_param', 'req_hidden'],
      properties: {
        req_param: { type: 'string', title: 'Required name' },
        req_hidden: { type: 'integer', default: 10 },
        mode: { allOf: [{ type: 'string', title: 'Method', enum: ['one', 'two', 'three'], default: 'one' }, { enum: ['one', 'two'] }] },
        count: { type: 'integer', minimum: 0, default: 0 },
        advanced: { type: 'boolean', default: true },
        optional_untouched: { type: 'string', default: 'keep' },
        hidden_untouched: { type: 'integer', default: 9 },
      },
      'x-helixweave-parameters': [
        { name: 'req_param', group: 'Core', status: 'editable' },
        { name: 'req_hidden', group: 'Tuning', status: 'editable', hidden: true },
        { name: 'mode', group: 'Processing', status: 'editable', choices: ['one', 'two', 'three'] },
        { name: 'count', group: 'Processing', status: 'editable' },
        { name: 'advanced', group: 'Tuning', status: 'editable', hidden: true },
        { name: 'optional_untouched', group: 'Optional', status: 'editable' },
        { name: 'hidden_untouched', group: 'Tuning', status: 'editable', hidden: true },
      ],
    };

    render(<ConfigEditor schema={focusedSchema} value={{ mode: 'three', count: 0, advanced: true }} onChange={change} />);
    const summary = screen.getByRole('region', { name: 'Parameter summary' });
    expect(summary).toHaveTextContent('3 need attention');
    expect(summary).toHaveTextContent('2 required');
    expect(summary).toHaveTextContent('3 set by you');
    expect(summary).toHaveTextContent('2 explicit default');
    expect(screen.getByLabelText(/^req_hidden/)).toBeVisible();
    expect(screen.getByLabelText('advanced')).toHaveValue('true');
    expect(screen.queryByLabelText('hidden_untouched')).toBeNull();
    expect(screen.getByLabelText('optional_untouched')).toBeVisible();
    expect(screen.getByLabelText('optional_untouched').closest('li')).toHaveTextContent('Using default');
    expect(screen.getByText('--mode').closest('li')).toHaveTextContent('Invalid value');
    expect(screen.getByText('--mode').closest('li')).toHaveTextContent('Saved value "three"');
    expect(screen.getByLabelText('count').closest('li')).toHaveTextContent('Explicit default');
    expect(screen.getByLabelText('advanced').closest('li')).toHaveTextContent('Explicit default');

    await user.click(screen.getByLabelText('Required & set only'));
    expect(screen.queryByLabelText('optional_untouched')).toBeNull();
    expect(screen.getByLabelText(/^Required name/)).toBeVisible();
    expect(screen.getByLabelText('advanced')).toBeVisible();

    await user.click(screen.getByLabelText(/Show hidden/));
    expect(screen.queryByLabelText('hidden_untouched')).toBeNull();
    await user.click(screen.getByRole('button', { name: 'Show all editable' }));
    expect(screen.getByLabelText('optional_untouched')).toBeVisible();
    expect(screen.getByLabelText('hidden_untouched')).toBeVisible();
    expect(change).not.toHaveBeenCalled();
  });

  it('supports single-item reset, clear, use-default and controlled override removal while preserving unrelated values', async () => {
    const user = userEvent.setup();
    const change = vi.fn();
    const resetSchema: RJSFSchema = {
      ...schema,
      required: ['req_with_default'],
      properties: {
        ...schema.properties,
        req_with_default: { type: 'integer', default: 4 },
      },
      'x-helixweave-parameters': [
        ...(schema['x-helixweave-parameters'] as Record<string, unknown>[]),
        { name: 'req_with_default', group: 'Processing', status: 'editable' },
      ],
    };

    function Draft() {
      const [value, setValue] = useState<JsonObject>({
        mode: 'two',
        count: 0,
        advanced: true,
        other: 'keep',
        locked: 'left',
        stale_extra: 42,
      });
      return <ConfigEditor schema={resetSchema} value={value} onChange={next => { setValue(next); change(next); }} />;
    }

    render(<Draft />);
    const summary = screen.getByRole('region', { name: 'Parameter summary' });
    expect(summary).toHaveTextContent('3 need attention');
    expect(screen.getByText('--locked').closest('li')).toHaveTextContent('Read-only override');
    expect(summary).toHaveTextContent('Undeclared key stale_extra = 42');

    await user.click(screen.getByRole('button', { name: 'Remove stale_extra' }));
    expect(change).toHaveBeenLastCalledWith({
      mode: 'two', count: 0, advanced: true, other: 'keep', locked: 'left',
    });

    await user.click(screen.getByRole('button', { name: 'Remove locked override' }));
    expect(change).toHaveBeenLastCalledWith({
      mode: 'two', count: 0, advanced: true, other: 'keep',
    });

    await user.click(screen.getByRole('button', { name: 'Use default for req_with_default' }));
    expect(change).toHaveBeenLastCalledWith({
      mode: 'two', count: 0, advanced: true, other: 'keep', req_with_default: 4,
    });
    expect(screen.getByLabelText(/^req_with_default/)).toHaveValue(4);

    await user.click(screen.getByRole('button', { name: 'Reset mode to default' }));
    expect(change).toHaveBeenLastCalledWith({
      count: 0, advanced: true, other: 'keep', req_with_default: 4,
    });
    expect(screen.getByLabelText('Method')).toHaveFocus();
    expect(screen.getByText('--mode').closest('li')).toHaveTextContent('Using default');

    await user.click(screen.getByRole('button', { name: 'Clear other' }));
    expect(change).toHaveBeenLastCalledWith({
      count: 0, advanced: true, req_with_default: 4,
    });
    expect(screen.getByLabelText('other')).toHaveFocus();

    await user.click(screen.getByRole('button', { name: 'Reset advanced to default' }));
    expect(change).toHaveBeenLastCalledWith({ count: 0, req_with_default: 4 });
    expect(screen.queryByLabelText('advanced')).toBeNull();
    expect(summary).toHaveFocus();

    await user.click(screen.getByRole('button', { name: 'Reset count to default' }));
    expect(change).toHaveBeenLastCalledWith({ req_with_default: 4 });

    fireEvent.input(screen.getByLabelText(/^req_with_default/), { target: { value: '9' } });
    expect(change).toHaveBeenLastCalledWith({ req_with_default: 9 });
    await user.click(screen.getByRole('button', { name: 'Reset req_with_default to default' }));
    expect(change).toHaveBeenLastCalledWith({ req_with_default: 4 });
    expect(screen.getByLabelText(/^req_with_default/)).toHaveValue(4);
  });

  it('clears an invalid draft input via single-item reset and supports valid example chips and keyboard jump', async () => {
    const user = userEvent.setup();
    const change = vi.fn();
    const exampleSchema: RJSFSchema = {
      type: 'object',
      additionalProperties: false,
      properties: {
        threads: { type: 'integer', minimum: 1, default: 8, examples: [4, 0, 16] },
        aligner: { type: 'string', examples: ['star', 'hisat2'] },
      },
      'x-helixweave-parameters': [
        { name: 'threads', group: 'Execution', status: 'editable' },
        { name: 'aligner', group: 'Alignment', status: 'editable' },
      ],
    };

    function Draft() {
      const [value, setValue] = useState<JsonObject>({ aligner: 'star' });
      const [invalidInputs, setInvalidMap] = useState<ReadonlyMap<string, { text: string; message: string }>>(new Map());
      const setInvalidInput = (id: string, input?: { text: string; message: string }) => {
        setInvalidMap(previous => {
          const next = new Map(previous);
          if (input) next.set(id, input);
          else next.delete(id);
          return next;
        });
      };
      return (
        <DraftInputContext.Provider value={{ invalidInputs, setInvalidInput }}>
          <ConfigEditor schema={exampleSchema} value={value} onChange={next => { setValue(next); change(next); }} />
        </DraftInputContext.Provider>
      );
    }

    render(<Draft />);
    expect(screen.getByRole('button', { name: '4' })).toBeVisible();
    expect(screen.getByRole('button', { name: '16' })).toBeVisible();
    expect(screen.queryByRole('button', { name: '0' })).toBeNull();

    await user.click(screen.getByText('Alignment'));
    expect(screen.getByLabelText('aligner')).not.toBeVisible();
    const jumpAligner = screen.getByRole('group', { name: 'Jump to priority parameters' })
      .querySelector('button');
    expect(jumpAligner).not.toBeNull();
    await user.click(jumpAligner!);
    expect(screen.getByLabelText('aligner')).toBeVisible();
    expect(screen.getByLabelText('aligner')).toHaveFocus();

    await user.click(screen.getByRole('button', { name: '16' }));
    expect(change).toHaveBeenLastCalledWith({ aligner: 'star', threads: 16 });
    fireEvent.input(screen.getByLabelText('threads'), { target: { value: '9007199254740993' } });
    expect(screen.getByRole('alert')).toHaveTextContent('safe integer');
    expect(screen.getByLabelText('threads').closest('li')).toHaveTextContent('Invalid input');
    await user.click(screen.getByRole('button', { name: 'Reset threads to default' }));
    expect(screen.queryByRole('alert')).toBeNull();
    expect(screen.getByLabelText('threads')).toHaveValue(null);
    expect(change).toHaveBeenLastCalledWith({ aligner: 'star' });
  });

  it('disables single-item reset and example buttons when locked and clears focus filter on external focus request', async () => {
    const user = userEvent.setup();
    const change = vi.fn();
    const exampleSchema: RJSFSchema = {
      ...schema,
      properties: {
        ...schema.properties,
        other: { type: 'string', examples: ['fast'] },
      },
    };
    const { rerender } = render(
      <ConfigEditor schema={exampleSchema} value={{ mode: 'two' }} onChange={change} locked />,
    );
    expect(screen.getByRole('button', { name: 'Reset mode to default' })).toBeDisabled();
    expect(screen.getByRole('button', { name: 'fast' })).toBeDisabled();

    rerender(<ConfigEditor schema={exampleSchema} value={{ mode: 'two' }} onChange={change} />);
    await user.click(screen.getByLabelText('Required & set only'));
    expect(screen.queryByLabelText('other')).toBeNull();
    rerender(
      <ConfigEditor
        schema={exampleSchema}
        value={{ mode: 'two' }}
        onChange={change}
        focus={{ path: 'config.other', sequence: 1 }}
      />,
    );
    expect(screen.getByLabelText('other')).toBeVisible();
    expect(screen.getByLabelText('other')).toHaveFocus();
    expect(change).not.toHaveBeenCalled();
  });

  it.each(['integer', 'number'] as const)('keeps unfinished YAML %s values local until corrected', async type => {
    const change = vi.fn();
    const setInvalidInput = vi.fn();
    const numericSchema: RJSFSchema = {
      type: 'object',
      $defs: { amount: { type } },
      properties: { amount: { $ref: '#/$defs/amount' }, label: { type: 'string' } },
    };
    render(
      <DraftInputContext.Provider value={{ invalidInputs: new Map(), setInvalidInput }}>
        <ConfigEditor schema={numericSchema} value={{ amount: 17 }} onChange={change} />
      </DraftInputContext.Provider>,
    );
    await userEvent.setup().click(screen.getByRole('button', { name: 'YAML' }));
    const editor = await screen.findByLabelText('Config YAML editor');
    const text = 'amount: 1e-\nlabel: 1e-';
    fireEvent.change(editor, { target: { value: text } });
    expect(change).not.toHaveBeenCalled();
    expect(setInvalidInput).toHaveBeenCalledWith('yaml', { text, message: expect.stringContaining('/amount') });

    const corrected = type === 'integer' ? '42' : '1.25e-2';
    fireEvent.change(editor, { target: { value: `amount: ${corrected}\nlabel: 1e-` } });
    expect(setInvalidInput).toHaveBeenLastCalledWith('yaml');
    expect(change).toHaveBeenCalledWith({ amount: type === 'integer' ? 42 : 0.0125, label: '1e-' });
  });

  it('shares explicit defaults, zero and false across Form, YAML and Split without dropping unrelated selections', async () => {
    const user = userEvent.setup();
    const change = vi.fn();
    function Draft() {
      const [value, setValue] = useState<JsonObject>({ mode: 'one', count: 0, advanced: false });
      return <ConfigEditor schema={schema} value={value} onChange={next => { setValue(next); change(next); }} />;
    }
    render(<Draft />);
    await user.click(screen.getByRole('button', { name: 'Split' }));
    const editor = await screen.findByLabelText('Config YAML editor');
    expect(editor).toHaveValue('advanced: false\ncount: 0\nmode: one\n');
    fireEvent.click(screen.getByRole('button', { name: 'Reset count to default' }));
    expect(change).toHaveBeenLastCalledWith({ mode: 'one', advanced: false });
    expect(editor).toHaveValue('advanced: false\nmode: one\n');
    fireEvent.change(editor, { target: { value: 'mode: two\ncount: 5\nadvanced: false\n' } });
    expect(change).toHaveBeenLastCalledWith({ mode: 'two', count: 5, advanced: false });
    await user.click(screen.getByRole('button', { name: 'Form' }));
    expect(screen.getByText('--mode').closest('li')).toHaveTextContent('Modified');
    expect(screen.getByLabelText('count').closest('li')).toHaveTextContent('Explicit default');
    expect(screen.getByLabelText('advanced').closest('li')).toHaveTextContent('Modified');
  });

  it('isolates invalid input state across underscore-prefixed siblings on reset and example selection', async () => {
    const user = userEvent.setup();
    const siblingSchema: RJSFSchema = {
      type: 'object',
      additionalProperties: false,
      properties: {
        count: { type: 'integer', default: 1, examples: [1, 4] },
        count_limit: { type: 'integer' },
      },
      'x-helixweave-parameters': [
        { name: 'count', group: 'Execution', status: 'editable' },
        { name: 'count_limit', group: 'Execution', status: 'editable' },
      ],
    };
    const setInvalidSpy = vi.fn();

    function Draft() {
      const [value, setValue] = useState<JsonObject>({ count: 3, count_limit: 7 });
      const invalidRef = useRef<ReadonlyMap<string, InvalidInput>>(new Map());
      const [invalidInputs, setInvalidMap] = useState<ReadonlyMap<string, InvalidInput>>(new Map());
      const setInvalidInput = (id: string, input?: InvalidInput) => {
        setInvalidSpy(id, input);
        if (!input && !invalidRef.current.has(id)) return;
        const next = new Map(invalidRef.current);
        if (input) next.set(id, input);
        else next.delete(id);
        invalidRef.current = next;
        setInvalidMap(next);
      };
      return (
        <DraftInputContext.Provider value={{ invalidInputs, setInvalidInput }}>
          <ConfigEditor schema={siblingSchema} value={value} onChange={setValue} />
        </DraftInputContext.Provider>
      );
    }

    const { unmount } = render(<Draft />);
    fireEvent.input(screen.getByLabelText('count_limit'), { target: { value: '1.5' } });
    expect(screen.getByLabelText('count_limit').closest('li')).toHaveTextContent('Invalid input');
    expect(screen.getByLabelText('count').closest('li')).toHaveTextContent('Modified');
    expect(screen.getByLabelText('count').closest('li')).not.toHaveTextContent('Invalid input');
    expect(screen.getByRole('region', { name: 'Parameter summary' })).toHaveTextContent('1 needs attention');

    setInvalidSpy.mockClear();
    await user.click(screen.getByRole('button', { name: 'Reset count to default' }));
    expect(setInvalidSpy).not.toHaveBeenCalledWith('root_count_limit', undefined);
    expect(screen.getByLabelText('count')).toHaveFocus();
    expect(screen.getByLabelText('count').closest('li')).toHaveTextContent('Using default');
    expect(screen.getByLabelText('count').closest('li')).not.toHaveTextContent('Invalid input');
    expect(screen.getByLabelText('count_limit').closest('li')).toHaveTextContent('Invalid input');
    expect(screen.getByRole('alert')).toHaveTextContent('whole number');
    unmount();

    render(<Draft />);
    fireEvent.input(screen.getByLabelText('count_limit'), { target: { value: '1.5' } });
    setInvalidSpy.mockClear();
    await user.click(screen.getByRole('button', { name: '4' }));
    expect(setInvalidSpy).not.toHaveBeenCalledWith('root_count_limit', undefined);
    expect(screen.getByLabelText('count').closest('li')).toHaveTextContent('Modified');
    expect(screen.getByLabelText('count').closest('li')).not.toHaveTextContent('Invalid input');
    expect(screen.getByLabelText('count_limit').closest('li')).toHaveTextContent('Invalid input');
    expect(screen.getByRole('alert')).toHaveTextContent('whole number');
  });

  it('keeps sibling invalid input intact when removing undeclared, read-only, or scalar YAML object overrides', async () => {
    const user = userEvent.setup();
    const setInvalidSpy = vi.fn();
    const makeSchema = (variant: 'undeclared' | 'fixed' | 'enum'): RJSFSchema => ({
      type: 'object',
      additionalProperties: variant === 'undeclared',
      properties: {
        count_limit: { type: 'integer' },
        ...(variant === 'enum' ? { count: { type: 'string', enum: ['auto', 'fast'], default: 'auto' } } : {}),
      },
      'x-helixweave-parameters': [
        ...(variant === 'fixed' ? [{ name: 'count', group: 'Execution', status: 'fixed' }] : []),
        ...(variant === 'enum' ? [{ name: 'count', group: 'Execution', status: 'editable' }] : []),
        { name: 'count_limit', group: 'Execution', status: 'editable' },
      ],
    });

    for (const [variant, buttonName] of [
      ['undeclared', 'Remove count'],
      ['fixed', 'Remove count override'],
      ['enum', 'Reset count to default'],
    ] as const) {
      const caseSchema = makeSchema(variant);
      function Draft() {
        const [value, setValue] = useState<JsonObject>({ count: { limit: 11 }, count_limit: 7 });
        const invalidRef = useRef<ReadonlyMap<string, InvalidInput>>(new Map());
        const [invalidInputs, setInvalidMap] = useState<ReadonlyMap<string, InvalidInput>>(new Map());
        const setInvalidInput = (id: string, input?: InvalidInput) => {
          setInvalidSpy(id, input);
          if (!input && !invalidRef.current.has(id)) return;
          const next = new Map(invalidRef.current);
          if (input) next.set(id, input);
          else next.delete(id);
          invalidRef.current = next;
          setInvalidMap(next);
        };
        return (
          <DraftInputContext.Provider value={{ invalidInputs, setInvalidInput }}>
            <ConfigEditor schema={caseSchema} value={value} onChange={setValue} />
          </DraftInputContext.Provider>
        );
      }

      const { unmount } = render(<Draft />);
      fireEvent.input(screen.getByLabelText('count_limit'), { target: { value: '1.5' } });
      expect(screen.getByLabelText('count_limit').closest('li')).toHaveTextContent('Invalid input');

      setInvalidSpy.mockClear();
      await user.click(screen.getByRole('button', { name: buttonName }));
      expect(setInvalidSpy).not.toHaveBeenCalledWith('root_count_limit', undefined);
      expect(screen.getByLabelText('count_limit').closest('li')).toHaveTextContent('Invalid input');
      expect(screen.getByRole('alert')).toHaveTextContent('whole number');
      unmount();
    }
  });

  it('isolates bidirectional collisions between nested parameter paths and concatenated top-level keys', async () => {
    const user = userEvent.setup();
    const setInvalidSpy = vi.fn();

    function renderScenario(
      caseSchema: RJSFSchema,
      initialValue: JsonObject,
    ) {
      function Draft() {
        const [value, setValue] = useState<JsonObject>(initialValue);
        const invalidRef = useRef<ReadonlyMap<string, InvalidInput>>(new Map());
        const [invalidInputs, setInvalidMap] = useState<ReadonlyMap<string, InvalidInput>>(new Map());
        const setInvalidInput = (id: string, input?: InvalidInput) => {
          setInvalidSpy(id, input);
          if (!input && !invalidRef.current.has(id)) return;
          const next = new Map(invalidRef.current);
          if (input) next.set(id, input);
          else next.delete(id);
          invalidRef.current = next;
          setInvalidMap(next);
        };
        return (
          <DraftInputContext.Provider value={{ invalidInputs, setInvalidInput }}>
            <ConfigEditor schema={caseSchema} value={value} onChange={setValue} />
          </DraftInputContext.Provider>
        );
      }
      return render(<Draft />);
    }

    // 1. Nested enum count.limit + top-level integer count_limit -> Clear count keeps count_limit error.
    const nestedEnumSchema: RJSFSchema = {
      type: 'object',
      additionalProperties: false,
      properties: {
        count: { type: 'object', properties: { limit: { type: 'string', enum: ['red', 'blue'] } } },
        count_limit: { type: 'integer' },
      },
      'x-helixweave-parameters': [
        { name: 'count', group: 'Execution', status: 'editable' },
        { name: 'count_limit', group: 'Execution', status: 'editable' },
      ],
    };
    let view = renderScenario(nestedEnumSchema, { count: { limit: 'blue' }, count_limit: 7 });
    const countRow1 = view.container.querySelector<HTMLElement>('[data-catalog-param="count"]')!;
    const flatRow1 = view.container.querySelector<HTMLElement>('[data-catalog-param="count_limit"]')!;
    fireEvent.input(within(flatRow1).getByRole('spinbutton'), { target: { value: '1.5' } });
    expect(flatRow1).toHaveTextContent('Invalid input');
    expect(countRow1).not.toHaveTextContent('Invalid input');
    setInvalidSpy.mockClear();
    await user.click(screen.getByRole('button', { name: 'Clear count' }));
    expect(setInvalidSpy).not.toHaveBeenCalledWith('root_count_limit', undefined);
    expect(flatRow1).toHaveTextContent('Invalid input');
    expect(screen.getByRole('alert')).toHaveTextContent('whole number');
    view.unmount();

    // 2. Nested integer count.limit + top-level enum count_limit -> Reset count_limit keeps count error.
    const nestedIntSchema: RJSFSchema = {
      type: 'object',
      additionalProperties: false,
      properties: {
        count: { type: 'object', properties: { limit: { type: 'integer' } } },
        count_limit: { type: 'string', enum: ['red', 'blue'], default: 'red' },
      },
      'x-helixweave-parameters': [
        { name: 'count', group: 'Execution', status: 'editable' },
        { name: 'count_limit', group: 'Execution', status: 'editable' },
      ],
    };
    view = renderScenario(nestedIntSchema, { count: { limit: 7 }, count_limit: 'blue' });
    const countRow2 = view.container.querySelector<HTMLElement>('[data-catalog-param="count"]')!;
    const flatRow2 = view.container.querySelector<HTMLElement>('[data-catalog-param="count_limit"]')!;
    fireEvent.input(within(countRow2).getByRole('spinbutton'), { target: { value: '1.5' } });
    expect(countRow2).toHaveTextContent('Invalid input');
    expect(flatRow2).not.toHaveTextContent('Invalid input');
    setInvalidSpy.mockClear();
    await user.click(screen.getByRole('button', { name: 'Reset count_limit to default' }));
    expect(setInvalidSpy).not.toHaveBeenCalledWith('root_count_limit', undefined);
    expect(countRow2).toHaveTextContent('Invalid input');
    expect(screen.getByRole('alert')).toHaveTextContent('whole number');
    view.unmount();

    // 3. Both count.limit and count_limit integers -> row scope keeps error and clear isolated.
    const bothIntSchema: RJSFSchema = {
      type: 'object',
      additionalProperties: false,
      properties: {
        count: { type: 'object', properties: { limit: { type: 'integer' } } },
        count_limit: { type: 'integer' },
      },
      'x-helixweave-parameters': [
        { name: 'count', group: 'Execution', status: 'editable' },
        { name: 'count_limit', group: 'Execution', status: 'editable' },
      ],
    };
    view = renderScenario(bothIntSchema, { count: { limit: 7 }, count_limit: 9 });
    const countRow3 = view.container.querySelector<HTMLElement>('[data-catalog-param="count"]')!;
    const flatRow3 = view.container.querySelector<HTMLElement>('[data-catalog-param="count_limit"]')!;
    fireEvent.input(within(flatRow3).getByRole('spinbutton'), { target: { value: '1.5' } });
    expect(flatRow3).toHaveTextContent('Invalid input');
    expect(countRow3).not.toHaveTextContent('Invalid input');
    expect(within(countRow3).getByRole('spinbutton')).toHaveValue(7);
    setInvalidSpy.mockClear();
    await user.click(screen.getByRole('button', { name: 'Clear count' }));
    expect(setInvalidSpy).not.toHaveBeenCalledWith('root_count_limit', undefined);
    expect(flatRow3).toHaveTextContent('Invalid input');
    expect(screen.getByRole('alert')).toHaveTextContent('whole number');
    view.unmount();

    // 4. Simultaneous dual invalid inputs on colliding IDs (both orders) stay independent.
    view = renderScenario(bothIntSchema, { count: { limit: 7 }, count_limit: 9 });
    const countRow4 = view.container.querySelector<HTMLElement>('[data-catalog-param="count"]')!;
    const flatRow4 = view.container.querySelector<HTMLElement>('[data-catalog-param="count_limit"]')!;
    fireEvent.input(within(flatRow4).getByRole('spinbutton'), { target: { value: '2.5' } });
    fireEvent.input(within(countRow4).getByRole('spinbutton'), { target: { value: '3.5' } });
    expect(flatRow4).toHaveTextContent('Invalid input');
    expect(countRow4).toHaveTextContent('Invalid input');
    setInvalidSpy.mockClear();
    await user.click(screen.getByRole('button', { name: 'Clear count' }));
    expect(setInvalidSpy).not.toHaveBeenCalledWith('root_count_limit', undefined);
    expect(flatRow4).toHaveTextContent('Invalid input');
    expect(within(flatRow4).getByRole('alert')).toHaveTextContent('whole number');
    expect(countRow4).not.toHaveTextContent('Invalid input');
    view.unmount();

    // Reverse order: nested count.limit enters 3.5 first, then flat count_limit enters 2.5.
    const bothIntWithDefault: RJSFSchema = {
      ...bothIntSchema,
      properties: {
        ...bothIntSchema.properties,
        count_limit: { type: 'integer', default: 5 },
      },
    };
    view = renderScenario(bothIntWithDefault, { count: { limit: 7 }, count_limit: 9 });
    const countRow5 = view.container.querySelector<HTMLElement>('[data-catalog-param="count"]')!;
    const flatRow5 = view.container.querySelector<HTMLElement>('[data-catalog-param="count_limit"]')!;
    fireEvent.input(within(countRow5).getByRole('spinbutton'), { target: { value: '3.5' } });
    fireEvent.input(within(flatRow5).getByRole('spinbutton'), { target: { value: '2.5' } });
    expect(countRow5).toHaveTextContent('Invalid input');
    expect(flatRow5).toHaveTextContent('Invalid input');
    await user.click(screen.getByRole('button', { name: 'Reset count_limit to default' }));
    expect(countRow5).toHaveTextContent('Invalid input');
    expect(within(countRow5).getByRole('alert')).toHaveTextContent('whole number');
    expect(flatRow5).not.toHaveTextContent('Invalid input');
    view.unmount();
  });

  it('resolves invalid input IDs by schema structure instead of underscore prefixes', () => {
    const nestedSchema: RJSFSchema = {
      type: 'object',
      properties: {
        count: { type: 'object', properties: { min: { type: 'integer' } } },
        count_nested_enum: { type: 'object', properties: { limit: { type: 'string', enum: ['red', 'blue'] } } },
        count_nested_enum_limit: { type: 'integer' },
        count_scalar: { type: 'integer' },
        count_enum: { type: 'string', enum: ['auto', 'fast'] },
        count_dynamic: { type: 'object', additionalProperties: { type: 'integer' } },
        count_limit: { type: 'integer' },
        tiers: { type: 'array', items: { type: 'integer' } },
        tiers_note: { type: 'integer' },
      },
    };
    const invalid = new Map<string, InvalidInput>([
      ['root_count_min', { text: '1e', message: 'Incomplete' }],
      ['root_count_nested_enum_limit', { text: '2.5', message: 'Whole number' }],
      ['root_count_scalar_0', { text: '9.5', message: 'Whole number' }],
      ['root_count_enum_limit', { text: '2.5', message: 'Whole number' }],
      ['root_count_dynamic_custom', { text: '4.5', message: 'Whole number' }],
      ['root_count_limit', { text: '2.5', message: 'Whole number' }],
      ['root_tiers_0', { text: '3.5', message: 'Whole number' }],
      ['root_tiers_note', { text: '5.5', message: 'Whole number' }],
    ]);

    expect(fieldInvalidInputIds(nestedSchema, nestedSchema.properties!.count, 'count', { min: 1 }, invalid)).toEqual(['root_count_min']);
    expect(fieldInvalidInputIds(nestedSchema, nestedSchema.properties!.count_nested_enum, 'count_nested_enum', { limit: 'blue' }, invalid)).toEqual([]);
    expect(fieldInvalidInputIds(nestedSchema, nestedSchema.properties!.count_nested_enum_limit, 'count_nested_enum_limit', 7, invalid)).toEqual(['root_count_nested_enum_limit']);
    expect(fieldInvalidInputIds(nestedSchema, undefined, 'count', { limit: 11 } as unknown as JsonObject, invalid)).toEqual([]);
    expect(fieldInvalidInputIds(nestedSchema, nestedSchema.properties!.count_scalar, 'count_scalar', [11] as unknown as JsonObject, invalid)).toEqual([]);
    expect(fieldInvalidInputIds(nestedSchema, nestedSchema.properties!.count_enum, 'count_enum', { limit: 11 } as unknown as JsonObject, invalid)).toEqual([]);
    expect(fieldInvalidInputIds(nestedSchema, nestedSchema.properties!.count_dynamic, 'count_dynamic', { custom: 1, count_limit: 7 } as unknown as JsonObject, invalid)).toEqual(['root_count_dynamic_custom']);
    expect(fieldInvalidInputIds(nestedSchema, nestedSchema.properties!.count_limit, 'count_limit', 7, invalid)).toEqual(['root_count_limit']);
    expect(fieldInvalidInputIds(nestedSchema, nestedSchema.properties!.tiers, 'tiers', [2], invalid)).toEqual(['root_tiers_0']);
    expect(fieldInvalidInputIds(nestedSchema, nestedSchema.properties!.tiers_note, 'tiers_note', 1, invalid)).toEqual(['root_tiers_note']);
  });
});

describe('conditional clear', () => {
  const conditional = (limit: RJSFSchema = {}) => ({
    type: 'object',
    properties: {
      group: { type: 'object', properties: { enabled: { type: 'boolean' }, limit: { type: 'integer', ...limit } } },
      count: { type: 'integer' },
      flag: { type: 'boolean' },
    },
  } satisfies RJSFSchema);
  const withDefault = conditional({ default: 3 });
  const initial = { group: { enabled: true, limit: 7 }, count: 5, flag: true };
  const cleared = { ...initial, group: { enabled: false } };

  const undo = () => screen.getByRole('button', { name: 'Undo conditional clear' });

  async function requestClear(schema: RJSFSchema = conditional()) {
    const user = userEvent.setup();
    const change = vi.fn();
    type Restrictions = { locked?: boolean; invalid?: string };
    function Draft({ locked, invalid }: Restrictions) {
      const [value, setValue] = useState<JsonObject>(initial);
      return (
        <DraftInputContext.Provider value={{
          setInvalidInput: vi.fn(),
          invalidInputs: new Map(invalid ? [[invalid, { text: '1e', message: 'Incomplete number' }]] : []),
        }}>
          <ConfigEditor schema={schema} value={value} locked={locked} onChange={next => { setValue(next); change(next); }} />
        </DraftInputContext.Provider>
      );
    }
    const { rerender } = render(<Draft />);
    await user.click(screen.getByLabelText('enabled'));
    const dialog = within(screen.getByRole('dialog'));
    expect(dialog.getByText('group.limit')).toBeVisible();
    expect(change).not.toHaveBeenCalled();
    const confirm = async () => {
      await user.click(dialog.getByRole('button', { name: /Clear 1/ }));
      expect(change.mock.calls).toStrictEqual([[cleared]]);
    };
    return { user, change, confirm, restrict: (props: Restrictions) => rerender(<Draft {...props} />) };
  }

  it('makes no draft change on cancellation', async () => {
    const { user, change } = await requestClear();
    await user.click(screen.getByRole('button', { name: 'Keep values' }));
    expect(change).not.toHaveBeenCalled();
    expect(screen.getByLabelText('enabled')).toBeChecked();
    expect(screen.getByLabelText('limit')).toHaveValue(7);
    expect(screen.queryByText('Undo conditional clear')).toBeNull();
  });

  it('undoes a clear immediately without first writing the schema default', async () => {
    const { user, change, confirm } = await requestClear(withDefault);
    await confirm();
    expect(screen.getByLabelText('limit')).toHaveValue(null);
    await user.click(undo());
    expect(screen.getByLabelText('limit')).toHaveValue(7);
    expect(change.mock.calls).toStrictEqual([[cleared], [initial]]);
  });

  it('accepts an explicit value equal to the default while the group is off', async () => {
    const { change, confirm } = await requestClear(withDefault);
    await confirm();
    fireEvent.input(screen.getByLabelText('limit'), { target: { value: '3' } });
    expect(change.mock.calls).toStrictEqual([[cleared], [{ ...initial, group: { enabled: false, limit: 3 } }]]);
    expect(screen.queryByText('Undo conditional clear')).toBeNull();
  });

  it('uses the schema default when manually reopening the group', async () => {
    const { user, change, confirm } = await requestClear(withDefault);
    await confirm();
    await user.click(screen.getByLabelText('enabled'));
    expect(screen.getByLabelText('limit')).toHaveValue(3);
    expect(change.mock.calls).toStrictEqual([[cleared], [{ ...initial, group: { enabled: true, limit: 3 } }]]);
    expect(screen.queryByText('Undo conditional clear')).toBeNull();
  });

  it('shows defaults for the open sibling without storing them on unrelated edits', () => {
    const change = vi.fn();
    const schema = { ...withDefault, properties: { ...withDefault.properties, other: withDefault.properties.group } };
    render(<ConfigEditor schema={schema} value={{ ...cleared, other: { enabled: true } }} onChange={change} />);
    const [closed, open] = screen.getAllByLabelText('limit');
    expect(closed).toHaveValue(null);
    expect(open).toHaveValue(3);
    fireEvent.input(screen.getByLabelText('count'), { target: { value: '0' } });
    expect(change).toHaveBeenLastCalledWith({ ...cleared, count: 0, other: { enabled: true } });
  });

  const choices: RJSFSchema = {
    ...withDefault,
    properties: { ...withDefault.properties, batch: { type: 'integer', default: 4 }, x: { type: 'string' } },
    if: { required: ['batch'] },
    then: { properties: { x: { type: 'string', enum: ['b', 'bb'], default: 'b' } } },
    else: { properties: { x: { type: 'string', enum: ['a', 'aa'], default: 'a' } } },
  };

  it('displays a sparse YAML edit without echoing it as a form change', () => {
    const change = vi.fn();
    const original = { group: { enabled: false }, count: 5, x: 'bb' };
    const { rerender } = render(<ConfigEditor schema={choices} value={original} onChange={change} />);
    const edit = parseConfigYaml('group: { enabled: false }\ncount: 0\nx: bb');
    if (!edit.ok) throw new Error(edit.issue.message);
    rerender(<ConfigEditor schema={choices} value={edit.value} onChange={change} />);
    expect(screen.getByLabelText('count')).toHaveValue(0);
    expect(screen.getByLabelText('batch')).toHaveValue(4);
    expect(screen.getByLabelText('x')).toHaveValue('bb');
    expect(edit.value).toEqual({ ...original, count: 0 });
    expect(change).not.toHaveBeenCalled();
  });

  it.each<{ temporary: number; saved: JsonObject; expected: number }>([
    { temporary: 1, saved: {}, expected: 2 },
    { temporary: 1, saved: { x: 0 }, expected: 0 },
    { temporary: 0, saved: {}, expected: 2 },
    { temporary: 0, saved: { x: 0 }, expected: 0 },
  ])('resolves successive sibling conditions with a temporary default of $temporary and $saved',
    ({ temporary, saved, expected }) => {
      const change = vi.fn();
      const extra: RJSFSchema = {
        type: 'object',
        properties: {
          enabled: { type: 'boolean' }, batch: { type: 'integer', default: 4 }, debug: { type: 'integer' },
          x: { type: 'integer' }, flag: { type: 'boolean', default: true },
        },
        allOf: [{ if: { required: ['batch'] }, then: { properties: { debug: { default: 11 } } } }],
        if: { required: ['debug'] },
        then: { properties: { x: { enum: [2, 0], default: 2 } } },
        else: { properties: { x: { enum: [temporary, 3], default: temporary } } },
      };
      const schema = { ...withDefault, properties: { ...withDefault.properties, extra } };
      const original = { ...cleared, extra: { enabled: true, flag: false, ...saved } };
      render(<ConfigEditor schema={schema} value={original} onChange={change} />);
      expect(screen.getByLabelText('x')).toHaveValue(String(expected));
      expect(change).not.toHaveBeenCalled();
      fireEvent.input(screen.getByLabelText('count'), { target: { value: '0' } });
      expect(change.mock.calls).toStrictEqual([[{
        ...original, count: 0,
      }]]);
    },
  );

  it.each<{ source: string; saved: { x?: string }; expected: string }>([
    { source: 'display', saved: {}, expected: 'b' },
    { source: 'stored', saved: { x: 'a' }, expected: 'a' },
    { source: 'manual', saved: { x: 'aa' }, expected: 'a' },
    { source: 'whole form', saved: {}, expected: 'b' },
  ])('reconciles a shared root choice from $source when the control changes', async ({ source, saved, expected }) => {
    const change = vi.fn();
    const schema: RJSFSchema = {
      ...choices,
      properties: { ...withDefault.properties, x_batch: { type: 'integer' }, x: { type: 'string' } },
      if: { properties: { x_batch: { const: 4 } } },
      then: { properties: { x: { type: 'string', enum: ['b', 'bb', 'a'], default: 'b' } } },
    };
    function Draft() {
      const [value, setValue] = useState<JsonObject>({ ...cleared, x_batch: 6, ...saved });
      return <ConfigEditor schema={schema} value={value} onChange={next => { setValue(next); change(next); }} />;
    }
    render(<Draft />);
    expect(screen.getByLabelText('x')).toHaveValue(saved.x ?? 'a');
    expect(change).not.toHaveBeenCalled();
    if (source === 'manual') await userEvent.setup().selectOptions(screen.getByLabelText('x'), 'a');
    if (source === 'whole form') fireEvent.input(screen.getByLabelText('count'), { target: { value: '0' } });
    const draft = { ...cleared, count: source === 'whole form' ? 0 : 5 };
    if (source === 'manual' || source === 'whole form') {
      expect(change.mock.calls).toStrictEqual([[{ ...draft, x_batch: 6, ...(source === 'manual' && { x: 'a' }) }]]);
      change.mockClear();
    }
    fireEvent.input(screen.getByLabelText('x_batch'), { target: { value: '4' } });
    expect(change.mock.calls).toStrictEqual([[{ ...draft, x_batch: 4, x: expected }]]);
    expect(screen.getByLabelText('x')).toHaveValue(expected);
  });

  it('reconciles a choice even when only its control matches the search', () => {
    const change = vi.fn();
    const schema = { ...choices, if: { properties: { batch: { const: 4 } } } };
    const original = { ...cleared, batch: 4, x: 'bb' };
    render(<ConfigEditor schema={schema} value={original} onChange={change} />);
    fireEvent.change(screen.getByPlaceholderText('Filter parameter key or title…'), { target: { value: 'batch' } });
    expect(change).not.toHaveBeenCalled();
    fireEvent.input(screen.getByLabelText('batch'), { target: { value: '6' } });
    expect(change.mock.calls).toStrictEqual([[{ ...original, batch: 6, x: 'a' }]]);
  });

  it('validates the complete draft on filtered blur without publishing validation changes', async () => {
    const user = userEvent.setup();
    const change = vi.fn();
    const schema: RJSFSchema = {
      ...withDefault, additionalProperties: false,
      properties: { ...withDefault.properties, batch: { type: 'integer', minimum: 4, default: 6 } },
    };
    const { rerender } = render(<ConfigEditor schema={schema} value={cleared} onChange={change} />);
    const search = screen.getByPlaceholderText('Filter parameter key or title…');
    fireEvent.change(search, { target: { value: 'batch' } });
    expect(screen.queryByLabelText('count')).toBeNull();
    await user.click(screen.getByLabelText('batch'));
    await user.tab();
    expect(screen.queryByRole('alert')).toBeNull();
    rerender(<ConfigEditor schema={schema} value={{ ...cleared, batch: 2 }} onChange={change} />);
    await user.click(screen.getByLabelText('batch'));
    await user.click(search);
    expect(screen.getByRole('alert')).toHaveTextContent('must be >= 4');
    await user.clear(search);
    expect(screen.getByLabelText('count')).toHaveValue(5);
    expect(change).not.toHaveBeenCalled();
    rerender(<ConfigEditor schema={schema} value={cleared} onChange={change} />);
    fireEvent.input(screen.getByLabelText('batch'), { target: { value: '06' } });
    expect(change.mock.calls).toStrictEqual([[{ ...cleared, batch: 6 }]]);
  });

  it('moves or removes the saved row when an omitted and an explicit value look identical', async () => {
    const user = userEvent.setup();
    const change = vi.fn();
    const schema: RJSFSchema = { type: 'object', properties: {
      rows: { type: 'array', items: { type: 'object', properties: { n: { type: 'integer', default: 0 } } } },
    } };
    function Draft() {
      const [value, setValue] = useState<JsonObject>({ rows: [{}, { n: 0 }] });
      return <ConfigEditor schema={schema} value={value} onChange={next => { setValue(next); change(next); }} />;
    }
    render(<Draft />);
    await user.click(screen.getAllByTitle('Move down')[0]);
    await user.click(screen.getAllByTitle('Remove')[0]);
    await user.click(screen.getByTitle('Add'));
    expect(change.mock.calls).toStrictEqual([
      [{ rows: [{ n: 0 }, {}] }], [{ rows: [{}] }], [{ rows: [{}, { n: 0 }] }],
    ]);
  });

  it('keeps array operations distinct from edits inside a row', async () => {
    const user = userEvent.setup();
    const change = vi.fn();
    const schema: RJSFSchema = {
      type: 'object', properties: { rows: { type: 'array', items: {
        type: 'object', properties: { n: { type: 'integer', default: 0 } },
      } } },
    };
    function Draft() {
      const [value, setValue] = useState<JsonObject>({ rows: [{ n: 1 }, { n: 2 }] });
      return <ConfigEditor schema={schema} value={value} onChange={next => { setValue(next); change(next); }} />;
    }
    render(<Draft />);
    await user.click(screen.getAllByTitle('Move down')[0]);
    await user.click(screen.getAllByTitle('Remove')[1]);
    await user.click(screen.getByTitle('Add'));
    expect(change.mock.calls).toStrictEqual([
      [{ rows: [{ n: 2 }, { n: 1 }] }], [{ rows: [{ n: 2 }] }], [{ rows: [{ n: 2 }, { n: 0 }] }],
    ]);
  });

  it('reports a cycle introduced by a form edit without emitting an intermediate choice', () => {
    const change = vi.fn();
    const schema = { ...choices, if: { properties: { batch: { const: 6 }, x: { const: 'a' } } } };
    render(<ConfigEditor schema={schema} value={cleared} onChange={change} defaultsError="Unstable defaults" />);
    fireEvent.input(screen.getByLabelText('batch'), { target: { value: '6' } });
    expect(screen.getByText('Unstable defaults')).toBeVisible();
    expect(change).not.toHaveBeenCalled();
    fireEvent.input(screen.getByLabelText('batch'), { target: { value: '5' } });
    expect(screen.queryByText('Unstable defaults')).toBeNull();
    expect(change.mock.calls).toStrictEqual([[{ ...cleared, batch: 5 }]]);
  });

  it.each<{ group?: JsonObject; defaultOn?: boolean; paths: string[] }>([
    { group: { enabled: true, note: 'keep-me' }, paths: ['group.note'] },
    { group: { enabled: true, note: 'keep-me', limit: 3 }, paths: ['group.limit', 'group.note'] },
    { group: { enabled: true }, paths: [] },
    { group: {}, defaultOn: true, paths: [] },
    { defaultOn: true, paths: [] },
    { group: { note: 'keep-me' }, defaultOn: true, paths: [] },
  ])('closes an open sibling and clears only confirmed fields %j', async ({ paths, defaultOn, ...draft }) => {
    const user = userEvent.setup();
    const change = vi.fn();
    const section = withDefault.properties.group;
    const enabled = defaultOn ? { ...section.properties.enabled, default: true } : section.properties.enabled;
    const schema: RJSFSchema = {
      type: 'object',
      properties: {
        group: { ...section, properties: { ...section.properties, enabled, note: { type: 'string' } } },
        other: { type: 'object', properties: { enabled: { type: 'boolean', title: 'Other enabled' } } },
      },
    };
    const before = { ...draft, other: { enabled: false } };
    const after = { ...before, group: { ...(paths.length ? {} : draft.group), enabled: false } };
    function Draft() {
      const [value, setValue] = useState<JsonObject>(before);
      return <ConfigEditor schema={schema} value={value} onChange={next => { setValue(next); change(next); }} />;
    }
    render(<Draft />);
    expect(screen.getByLabelText('enabled')).toBeChecked();
    expect(screen.getByLabelText('limit')).toHaveValue(3);
    expect(change).not.toHaveBeenCalled();
    await user.click(screen.getByLabelText('enabled'));
    if (paths.length) {
      const dialog = within(screen.getByRole('dialog'));
      expect(dialog.getAllByRole('listitem').map(item => item.textContent)).toEqual(paths);
      expect(change).not.toHaveBeenCalled();
      await user.click(dialog.getByRole('button', { name: /Clear \d/ }));
    }
    expect(screen.queryByRole('dialog')).toBeNull();
    expect(change.mock.calls).toStrictEqual([[after]]);
    expect(screen.getByLabelText('enabled')).not.toBeChecked();
    expect(screen.getByLabelText('limit')).toHaveValue(null);
    if (paths.length) {
      await user.click(undo());
      expect(change.mock.calls).toStrictEqual([[after], [before]]);
      expect(screen.getByLabelText('limit')).toHaveValue(3);
    }
    expect(screen.queryByText('Undo conditional clear')).toBeNull();
  });

  it.each([
    { edit: { count: 0 } }, { edit: { flag: false } }, { edit: { count: 0 }, limit: { default: 3 } },
  ])('preserves a later edit on undo %j', async ({ edit, limit }) => {
    const { user, change, confirm } = await requestClear(conditional(limit));
    await confirm();
    if ('count' in edit) fireEvent.input(screen.getByLabelText('count'), { target: { value: '0' } });
    else await user.click(screen.getByLabelText('flag'));
    expect(screen.getByLabelText('limit')).toHaveValue(null);
    await user.click(undo());
    expect.soft(screen.getByLabelText('count')).toHaveValue(edit.count ?? 5);
    if ('flag' in edit) expect.soft(screen.getByLabelText('flag')).not.toBeChecked();
    expect(screen.getByLabelText('enabled')).toBeChecked();
    expect(screen.getByLabelText('limit')).toHaveValue(7);
    expect(change.mock.calls).toStrictEqual([[cleared], [{ ...cleared, ...edit }], [{ ...initial, ...edit }]]);
    expect(screen.queryByText('Undo conditional clear')).toBeNull();
  });

  it.each([true, false])('retires undo on a new value with enabled=%s', async enabled => {
    const { user, change, confirm } = await requestClear();
    await confirm();
    if (enabled) await user.click(screen.getByLabelText('enabled'));
    expect(screen.getByLabelText('limit')).toHaveValue(null);
    fireEvent.input(screen.getByLabelText('limit'), { target: { value: '0' } });
    expect(change).toHaveBeenCalledTimes(enabled ? 3 : 2);
    expect(change).toHaveBeenLastCalledWith({ ...initial, group: { enabled, limit: 0 } });
    expect(screen.queryByText('Undo conditional clear')).toBeNull();
  });

  it('blocks undo while editing is locked or input is invalid', async () => {
    const { user, change, confirm, restrict } = await requestClear();
    await confirm();
    for (const state of [{ locked: true }, { invalid: 'root_count' }, { invalid: 'yaml' }]) {
      restrict(state);
      expect(undo()).toBeDisabled();
      await user.click(undo());
    }
    expect(change).toHaveBeenCalledTimes(1);
    restrict({});
    await user.click(undo());
    expect(change.mock.calls).toEqual([[cleared], [initial]]);
  });
});
