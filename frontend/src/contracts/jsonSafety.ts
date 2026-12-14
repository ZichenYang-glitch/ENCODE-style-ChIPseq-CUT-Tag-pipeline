import type { JsonObject, JsonValue } from './types';

export function compareJsonKeys(left: string, right: string): number {
  if (left < right) return -1;
  if (left > right) return 1;
  return 0;
}

export function isPlainObject(value: unknown): value is Record<string, unknown> {
  if (value === null || typeof value !== 'object') return false;
  const prototype = Object.getPrototypeOf(value);
  return prototype === Object.prototype || prototype === null;
}

export function isJsonValue(
  value: unknown,
  seen: Set<object> = new Set(),
): value is JsonValue {
  if (value === null || typeof value === 'string' || typeof value === 'boolean') {
    return true;
  }
  if (typeof value === 'number') {
    return Number.isFinite(value) &&
      (!Number.isInteger(value) || Number.isSafeInteger(value));
  }
  if (typeof value !== 'object' || seen.has(value)) return false;
  seen.add(value);
  const valid = Array.isArray(value)
    ? value.every((item) => isJsonValue(item, seen))
    : isPlainObject(value) &&
      Object.values(value).every((item) => isJsonValue(item, seen));
  seen.delete(value);
  return valid;
}

export function isJsonObject(value: unknown): value is JsonObject {
  return isPlainObject(value) && isJsonValue(value);
}

// Compare decimal coefficients and powers without expanding a user-supplied
// exponent. Zero has a single spelling, including -0 and 0e-400.
function decimalKey(text: string): string | undefined {
  const match = /^([+-]?)(\d*)(?:\.(\d*))?(?:[eE]([+-]?\d+))?$/.exec(text);
  if (!match) return;
  const [, sign, whole, fraction = '', exponent = '0'] = match;
  if (!whole && !fraction) return;
  const digits = (whole + fraction).replace(/^0+/, '');
  if (!digits) return '0';
  let end = digits.length;
  while (digits[end - 1] === '0') end--;
  const power = Number(exponent) - fraction.length + (digits.length - end);
  return (sign === '-' ? '-' : '') + digits.slice(0, end) + 'e' + power;
}

/** Keep the original scalar until its JSON wire spelling has been checked. */
export function isExactJsonNumber(source: string, value: number): boolean {
  if (!isJsonValue(value)) return false;
  const wire = JSON.stringify(value);
  return source === wire || decimalKey(source) === decimalKey(wire);
}
