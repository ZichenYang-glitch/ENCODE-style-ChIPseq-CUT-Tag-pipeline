import { describe, expect, it } from 'vitest';
import type { RJSFSchema } from '@rjsf/utils';
import { clearConditionalFields, collectVisibleConfigPaths, conditionalFieldsToClear } from './sectionSwitches';

const schema = { type: 'object', properties: { enabled: { type: 'boolean' }, index: { type: 'string' }, threads: { type: 'integer' } } } satisfies RJSFSchema;

describe('conditional scientific values', () => {
  it('does not clear hidden retained values until a true-to-false human transition', () => {
    const previous = { enabled: true, index: 'private-ref', threads: 8 };
    expect(conditionalFieldsToClear(schema, previous, { ...previous, threads: 4 })).toEqual([]);
    expect(conditionalFieldsToClear(schema, previous, { enabled: false, index: 'private-ref' }, ['advanced'])).toEqual([
      ['advanced', 'index'], ['advanced', 'threads'],
    ]);
    expect(clearConditionalFields(previous, [['index']])).toEqual({ enabled: true, threads: 8 });
    expect(previous.index).toBe('private-ref');
  });

  it('makes unknown or false visibleWhen targets invisible to Agent patches', () => {
    const conditional = { type: 'object', properties: {
      ordinary: { type: 'string' },
      hidden: { type: 'string', 'x-helixweave.visibleWhen': { path: ['enabled'], equals: true } },
      malformed: { type: 'string', 'x-helixweave.visibleWhen': { path: 'enabled', equals: true } },
    } } as RJSFSchema;
    expect([...collectVisibleConfigPaths(conditional, { enabled: false })]).toEqual(['ordinary']);
    expect([...collectVisibleConfigPaths(conditional, { enabled: true })]).toEqual(['ordinary', 'hidden']);
  });
});
