import { fireEvent, render, screen, waitFor } from '@testing-library/react';
import { afterEach, describe, expect, it, vi } from 'vitest';
import { SampleIdentity } from './SampleIdentity';

afterEach(() => { vi.unstubAllGlobals(); });

describe('SampleIdentity', () => {
  it('quotes and copies repeated and trailing whitespace byte-for-byte', async () => {
    const writeText = vi.fn().mockResolvedValue(undefined);
    vi.stubGlobal('navigator', { clipboard: { writeText } });
    const { container } = render(<SampleIdentity sampleId={'a  b '} />);
    expect(container.querySelector('code')?.textContent).toBe('"a  b "');
    fireEvent.click(screen.getByRole('button', { name: /Copy sample ID/ }));
    await waitFor(() => expect(writeText).toHaveBeenCalledWith('a  b '));
  });
});
