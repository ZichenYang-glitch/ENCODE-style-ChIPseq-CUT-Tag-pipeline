import { describe, expect, it } from 'vitest';
import { parseConfigYaml, parseJsonObject, stringifyConfigYaml } from './yamlDraft';

describe('config YAML', () => {
  it('round-trips advanced nested fields without losing JSON values', () => {
    const source = {
      threads: 8,
      advanced: { experimental_mode: 'bounded', flags: [true, false] },
    };
    const parsed = parseConfigYaml(stringifyConfigYaml(source));
    expect(parsed).toEqual({ ok: true, value: source });
  });

  it('preserves the largest JSON-safe integer exactly', () => {
    expect(parseConfigYaml('advanced: 9007199254740991\n')).toEqual({
      ok: true,
      value: { advanced: 9_007_199_254_740_991 },
    });
    expect(parseConfigYaml('advanced: -9007199254740991\n')).toEqual({
      ok: true,
      value: { advanced: -9_007_199_254_740_991 },
    });
  });

  it('keeps equivalent decimals numeric and leaves quoted scalars and safe aliases alone', () => {
    const text = [
      'a: [+01.2500E-02, .125, 5e-324, -5e-324, 0e-400, 0.0, 1., 0x10]',
      'b: &value 0.10000000000000000',
      'c: [*value, "1.00000000000000001", "1e-400"]',
    ].join('\n');
    expect(parseConfigYaml(text)).toEqual({ ok: true, value: {
      a: [0.0125, 0.125, 5e-324, -5e-324, 0, 0, 1, 16],
      b: 0.1, c: [0.1, '1.00000000000000001', '1e-400'],
    } });
  });

  it.each([
    '1.00000000000000001', '0.10000000000000001', '-1.00000000000000001', '1e-400',
    '4.99e-324', '1e400', '9007199254740992.0', '-9007199254740993e0', '1e-999999999999',
  ])('rejects a lossy scalar %s before expanding aliases', (literal) => {
    expect(parseConfigYaml(`nested:\n  x: [&n ${literal}, *n]`))
      .toMatchObject({ ok: false, issue: { code: 'CONFIG_YAML_INVALID', line: 2, column: 10 } });
  });

  it('stringifies keys in locale-independent UTF-16 code-unit order', () => {
    const text = stringifyConfigYaml({ z: 1, 'é': 2, a: 3, _: 4, A: 5 });
    expect(
      text
        .trim()
        .split('\n')
        .map((line) => line.split(':', 1)[0]),
    ).toEqual(['A', '_', 'a', 'z', 'é']);
  });

  it.each([
    ['invalid syntax', 'threads: ['],
    ['duplicate key', 'threads: 8\nthreads: 4\n'],
    ['multiple documents', 'threads: 8\n---\nthreads: 4\n'],
    ['custom tag', 'value: !unsafe payload\n'],
    ['array root', '- one\n- two\n'],
    ['null root', 'null\n'],
    ['non-finite value', 'value: .inf\n'],
    ['cyclic alias', '&root { self: *root }\n'],
    ['non-string mapping key', '1: value\n'],
    ['nested non-string mapping key', 'advanced:\n  true: value\n'],
    ['colliding mapping keys', '1: first\n"1": second\n'],
    ['unsafe integer', 'advanced: 9007199254740993\n'],
    ['unsafe negative integer', 'advanced: -9007199254740993\n'],
  ])('rejects %s with a controlled issue', (_label, text) => {
    const result = parseConfigYaml(text);
    expect(result.ok).toBe(false);
    if (result.ok) return;
    expect(result.issue.code).toBe('CONFIG_YAML_INVALID');
    expect(result.issue.message).not.toMatch(/Error:|at \w+ \(/);
  });
});

it('requires unambiguous JSON for pasted proposals and parameter files', () => {
  expect(parseJsonObject('{"commands":[{"value":"01"}]}')).toEqual({ commands: [{ value: '01' }] });
  expect(parseJsonObject('commands: []')).toBeNull();
  expect(parseJsonObject('{"x":{"value":1,"value":2}}')).toBeNull();
  expect(parseJsonObject('{"base_revision":9007199254740993}')).toBeNull();
});
