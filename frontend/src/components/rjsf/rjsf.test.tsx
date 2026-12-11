import Form from '@rjsf/core';
import type { RJSFSchema } from '@rjsf/utils';
import { render, screen } from '@testing-library/react';
import userEvent from '@testing-library/user-event';
import { describe, expect, it, vi } from 'vitest';
import { rjsfValidator } from '../../contracts/schemaContract';
import { workbenchRjsf } from './index';

describe('workbenchRjsf templates', () => {
  it('renders boolean checkbox fields visibly with accessible labels and toggles values without eval', async () => {
    const schema: RJSFSchema = {
      $schema: 'https://json-schema.org/draft/2020-12/schema',
      type: 'object',
      title: 'Pipeline Configuration',
      properties: {
        threads: { type: 'integer', title: 'CPU Threads', minimum: 1, default: 8 },
        enable_spikein: { type: 'boolean', title: 'Enable E. coli Spike-in Normalization', default: true },
      },
      additionalProperties: false,
    };
    const onChange = vi.fn();
    const user = userEvent.setup();

    render(
      <Form
        {...workbenchRjsf}
        schema={schema}
        formData={{ threads: 8, enable_spikein: true }}
        validator={rjsfValidator}
        liveValidate="onBlur"
        noHtml5Validate
        showErrorList={false}
        onChange={(event) => onChange(event.formData)}
      >
        <span />
      </Form>,
    );

    const checkbox = screen.getByLabelText('Enable E. coli Spike-in Normalization') as HTMLInputElement;
    expect(checkbox).toBeVisible();
    expect(checkbox).toBeChecked();

    await user.click(checkbox);
    expect(onChange).toHaveBeenLastCalledWith(expect.objectContaining({ enable_spikein: false }));
  });
});
