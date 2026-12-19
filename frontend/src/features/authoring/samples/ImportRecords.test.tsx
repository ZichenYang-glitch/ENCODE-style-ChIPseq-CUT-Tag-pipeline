import { cleanup, fireEvent, render, screen, within } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { readWorkbenchSchema } from '../../../contracts/schemaContract';
import { createAuthoringSchemaFixture } from '../../../contracts/test-fixtures';
import { ImportRecords } from './ImportRecords';

afterEach(cleanup);

function setup() {
  const fixture = createAuthoringSchemaFixture();
  const parsed = readWorkbenchSchema({
    ...fixture,
    sample_schema: {
      $schema: fixture.schema_dialect, type: 'array',
      items: {
        type: 'object', additionalProperties: false, required: ['sample_id', 'mode'],
        properties: {
          sample_id: { type: 'string', minLength: 1 },
          mode: { type: 'string', enum: ['basic', 'extended'] },
          score: { type: 'integer' },
        },
        if: { properties: { mode: { const: 'extended' } } }, then: { required: ['score'] },
      },
    },
  });
  if (!parsed.ok) throw new Error('Unsupported fixture');
  const props = {
    schema: parsed.value, maxRows: 10, disabled: false, samples: new Map([['001', 1]]), bindings: [{ id: 'bound' }],
    state: {
      rows: [{ row_id: 'original', cells: { sample_id: '001', mode: 'basic', score: '' } }],
      pairing_confirmation: null, options: {}, config: {},
    },
    onClose: vi.fn(), onImport: vi.fn(),
  };
  const { rerender } = render(<ImportRecords {...props} />);
  return { ...props, user: userEvent.setup(), changeDraft: () => rerender(<ImportRecords {...props} state={{ ...props.state }} />) };
}

const paste = (value: string) => fireEvent.change(screen.getByLabelText('Table with header'), { target: { value } });
const field = (name: string) => screen.getByRole('combobox', { name: `Map ${name}` });
const append = () => screen.getByRole('button', { name: 'Append records' });

describe('Import TSV header mapping', () => {
  it('keeps reordered template headers and omitted optional columns on the direct path', async () => {
    const { user, onImport } = setup();
    paste('mode\tsample_id\nbasic\t001');
    expect(screen.queryByRole('combobox')).toBeNull();
    await user.click(append());
    expect(onImport).toHaveBeenCalledWith([expect.objectContaining({
      cells: { sample_id: '001', mode: 'basic', score: '' },
    })], false);
  });

  it('requires an explicit decision per column and preserves quoted strings and leading zeros', async () => {
    const { user, onImport } = setup();
    paste('"Lab ID"\tmode\tAlias\r\n"001"\tbasic\t1\r\n"A""B"\tbasic\t2\r\n');
    expect(screen.getByRole('alert')).toHaveTextContent('sample_id');
    expect(field('mode')).toHaveDisplayValue('mode *');
    await user.selectOptions(field('Lab ID'), 'sample_id *');
    expect(within(field('Alias')).getByRole('option', { name: 'sample_id *' })).toBeDisabled();
    expect(append()).toBeDisabled();
    await user.selectOptions(field('Alias'), 'Ignore column');
    expect(screen.getByRole('status')).toHaveTextContent('Add 2 new records');
    expect(screen.getByRole('status')).toHaveTextContent('1 TSV column ignored');
    expect(onImport).not.toHaveBeenCalled();
    await user.click(append());
    expect(onImport).toHaveBeenCalledWith(['001', 'A"B'].map(sample_id => ({
      row_id: expect.any(String), cells: { sample_id, mode: 'basic', score: '' },
    })), false);
  });

  it('allows correcting the preselected identity without losing a second candidate silently', async () => {
    const { user, onImport } = setup();
    paste('sample_id\tLab ID\tmode\n1\t001\tbasic');
    expect(append()).toBeDisabled();
    await user.selectOptions(field('sample_id'), 'Ignore column');
    await user.selectOptions(field('Lab ID'), 'Ignore column');
    expect(screen.getByRole('alert')).toHaveTextContent('Map or add sample_id');
    expect(append()).toBeDisabled();
    await user.selectOptions(field('Lab ID'), 'sample_id *');
    await user.click(append());
    expect(onImport).toHaveBeenCalledWith([expect.objectContaining({
      cells: { sample_id: '001', mode: 'basic', score: '' },
    })], false);
  });

  it('rechecks row-dependent requirements, replacement and stale drafts before committing', async () => {
    const { user, changeDraft, onImport } = setup();
    paste('sample_id\tmode\tCount\n001\textended\t0');
    await user.selectOptions(field('Count'), 'Ignore column');
    expect(screen.getByRole('alert')).toHaveTextContent('score');
    expect(append()).toBeDisabled();
    await user.selectOptions(field('Count'), 'score');
    await user.click(screen.getByLabelText('Replace all'));
    expect(screen.getByRole('status')).toHaveTextContent('1 edited');
    expect(screen.getByRole('status')).toHaveTextContent('pairings will be cleared');
    changeDraft();
    expect(screen.queryByRole('status')).toBeNull();
    expect(field('Count')).toBeDisabled();
    await user.click(screen.getByRole('button', { name: 'Review again' }));
    expect(append()).toBeEnabled();
    await user.click(screen.getByLabelText('Replace all'));
    expect(onImport).not.toHaveBeenCalled();
    await user.click(screen.getByRole('button', { name: 'Replace records' }));
    expect(onImport).toHaveBeenCalledWith([expect.objectContaining({
      cells: { sample_id: '001', mode: 'extended', score: '0' },
    })], true);
  });

  it('discards choices on a new paste and blocks copied bindings, paths and malformed rows', async () => {
    const { user, onImport, onClose } = setup();
    for (const [value, message] of [['bound', 'reuses a file'], ['/private/file', 'file paths']]) {
      paste(`ID\tmode\n${value}\tbasic`);
      expect(field('ID')).toHaveDisplayValue('Choose field');
      await user.selectOptions(field('ID'), 'sample_id *');
      expect(screen.getByRole('alert')).toHaveTextContent(message);
      expect(append()).toBeDisabled();
    }
    for (const text of ['ID\tID\n001\tbasic', 'ID\tmode\textra\n001\tbasic', 'ID\tmode\n001\tbasic\textra']) {
      paste(text);
      expect(screen.queryByRole('combobox')).toBeNull();
      expect(screen.getByRole('alert')).toBeVisible();
      expect(append()).toBeDisabled();
    }
    await user.click(screen.getByRole('button', { name: 'Cancel' }));
    expect(onClose).toHaveBeenCalled();
    expect(onImport).not.toHaveBeenCalled();
  });
});
