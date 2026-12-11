import { afterEach, describe, expect, it, vi } from 'vitest';
import { verifyCanonicalBytes } from './canonicalVerify';

afterEach(() => { vi.unstubAllGlobals(); });

describe('canonical bundle bytes', () => {
  it('verifies the original UTF-8 bytes without reserializing JSON', async () => {
    vi.stubGlobal('isSecureContext', true);
    const digest = await crypto.subtle.digest('SHA-256', new TextEncoder().encode('{ "b": 2, "a": 1 }\n'));
    const expected = Array.from(new Uint8Array(digest), (byte) => byte.toString(16).padStart(2, '0')).join('');
    await expect(verifyCanonicalBytes('{ "b": 2, "a": 1 }\n', expected)).resolves.toEqual({ status: 'verified', digest: expected });
    await expect(verifyCanonicalBytes('{"a":1,"b":2}', expected)).resolves.toMatchObject({ status: 'mismatch' });
  });

  it('reports unavailable instead of a false green outside a secure context', async () => {
    vi.stubGlobal('isSecureContext', false);
    await expect(verifyCanonicalBytes('{}', '00')).resolves.toEqual({ status: 'unavailable', digest: null });
  });
});
