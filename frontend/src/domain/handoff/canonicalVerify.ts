export type CanonicalVerification =
  | { status: 'verified'; digest: string }
  | { status: 'mismatch'; digest: string }
  | { status: 'unavailable'; digest: null };

export async function verifyCanonicalBytes(canonical: string, expectedSha256: string): Promise<CanonicalVerification> {
  if (!globalThis.isSecureContext || !globalThis.crypto?.subtle) return { status: 'unavailable', digest: null };
  const bytes = new TextEncoder().encode(canonical);
  const digest = await globalThis.crypto.subtle.digest('SHA-256', bytes);
  const hex = Array.from(new Uint8Array(digest), (byte) => byte.toString(16).padStart(2, '0')).join('');
  return { status: hex === expectedSha256.toLowerCase() ? 'verified' : 'mismatch', digest: hex };
}

export function downloadCanonicalBytes(canonical: string, generationId: string): void {
  const blob = new Blob([canonical], { type: 'application/json;charset=utf-8' });
  const url = URL.createObjectURL(blob);
  const anchor = document.createElement('a');
  anchor.href = url;
  anchor.download = `${generationId}.bundle.json`;
  anchor.hidden = true;
  document.body.appendChild(anchor);
  try {
    anchor.click();
  } finally {
    anchor.remove();
    URL.revokeObjectURL(url);
  }
}
