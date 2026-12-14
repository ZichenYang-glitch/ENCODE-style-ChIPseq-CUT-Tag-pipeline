import { describe, expect, it } from 'vitest';
import type { RunArtifact, TrackInventoryItem } from '../../api/generated/models';
import { resultInventory, resultManifest } from './resultInventory';

function file(id: string, fields: Record<string, unknown> = {}): RunArtifact {
  return {
    artifact_id: id, generation_id: 'g1', filename: 'data.tsv', size_bytes: 12, role: 'detail',
    entity_level: 'owner', unit: 'count', scaling: 'none', protocol: 'unknown', ...fields,
  };
}

function track(id: string, fields: Record<string, unknown> = {}): TrackInventoryItem {
  return {
    artifact_id: id, generation_id: 'g1', format: 'bigWig', name: id, status: 'ready',
    reason_code: null, data_size: 12, index_size: null, ...fields,
  };
}

describe('result inventory', () => {
  it('uses sealed scopes and keeps shared and unknown files out of sample groups', () => {
    const entries = resultInventory([
      file('a', { scope: { kind: 'sample', id: 'S1' } }),
      file('b', { scope: { kind: 'experiment', id: 'S1' } }),
      file('c', { scope: { kind: 'run' }, sample_id: 'S1' }),
      file('S1', { filename: 'S1.bw', entity_level: 'sample', role: 'S1' }),
      file('d', { scope: { kind: 'sample', id: ' ' }, sample_id: 'S1' }),
      file('e', { scope: { kind: 'unknown' }, experiment_id: 'E' }),
    ], []);
    expect(entries.map(({ kind, owner }) => [kind, owner])).toEqual([
      ['sample', 'S1'], ['experiment', 'S1'], ['run', null], ['other', null], ['other', null], ['other', null],
    ]);
    expect(entries.slice(0, 4).map(({ path }) => path)).toEqual([
      'samples/S1/data.tsv', 'experiments/S1/data.tsv', 'run/data.tsv', 'other/S1.bw',
    ]);
  });

  it('accepts unambiguous legacy IDs and the G1 run projection', () => {
    const entries = resultInventory([
      file('a', { sample_id: 'A', experiment_id: '' }),
      file('b', { experiment_id: 'B' }),
      file('c', { sample_id: '', experiment_id: '', entity_level: 'run' }),
      file('d', { sample_id: 'A', experiment_id: 'B' }),
    ], []);
    expect(entries.map(({ kind, owner }) => [kind, owner])).toEqual([
      ['sample', 'A'], ['experiment', 'B'], ['run', null], ['other', null],
    ]);
  });

  it('matches exact BigWig formats or same-generation native tracks only', () => {
    const entries = resultInventory([
      file('profile', { format_profile: 'BigWig' }),
      file('format', { format: 'bigwig' }),
      file('native'), file('projected'), file('derived'), file('old'), file('bed'),
      file('suffix', { role: 'bigwig', format_profile: 'not-bigwig', filename: 'signal.bw' }),
    ], [
      track('native', { converter_id: 'native' }), track('projected'),
      track('derived', { converter_id: 'converted' }), track('old', { generation_id: 'g0' }),
      track('bed', { format: 'bigBed' }), track('unlisted'),
    ]);
    expect(entries.filter((e) => e.bigWig).map((e) => e.artifact.artifact_id)).toEqual([
      'profile', 'format', 'native', 'projected',
    ]);
  });

  it('keeps distinct owner folders and stable paths through collisions and pagination', () => {
    const files = ['A B', 'A B ', 'a b', '(2) A B', 'A B', 'A B '].map((id, i) =>
      file('a' + i, { scope: { kind: 'sample', id }, filename: i < 4 ? 'data.tsv' : 'DATA.tsv' }));
    const paths = resultInventory(files, []).map((e) => e.path);
    expect(resultInventory(files.slice(0, 2), []).map((e) => e.path)).toEqual(paths.slice(0, 2));
    const folders = paths.map((p) => p.split('/')[1].toLowerCase());
    expect(new Set(folders).size).toBe(4);
    expect(folders.slice(4)).toEqual(folders.slice(0, 2));
    expect(new Set(paths.map((p) => p.toLowerCase())).size).toBe(files.length);
  });

  it('keeps Unicode paths readable and disambiguates equivalent archive names without merging sample identities', () => {
    const entries = resultInventory(['对照组一', 'Café', 'Cafe\u0301', '对照组一'].map((owner, i) => file('u' + i, {
      scope: { kind: 'sample', id: owner }, filename: '覆盖度.bw',
    })), []);
    expect(entries.map((entry) => entry.path)).toEqual([
      'samples/对照组一/覆盖度.bw', 'samples/Café/覆盖度.bw', 'samples/(2) Café/覆盖度.bw', 'samples/对照组一/(2) 覆盖度.bw',
    ]);
    expect(JSON.parse(resultManifest('r', 'g1', entries)).files[2].sample_id).toBe('Cafe\u0301');
  });

  it('bounds and sanitizes each path component, including device names and traversal attempts', () => {
    const unsafe = [
      '../secret', '..\\secret', '.', '..', '/etc/file', 'C:\\temp', 'a:x', 'a?x',
      'CON', 'nul .txt.', 'COM1.tsv', 'Lpt9', 'a\u202e.txt', 'a\u0000.txt', 'a'.repeat(255),
    ];
    const entries = resultInventory(unsafe.map((raw, i) =>
      file('f' + i, { scope: { kind: 'sample', id: raw }, filename: raw })), []);
    for (const { path } of entries) {
      expect(path.length).toBeLessThan(240);
      expect(path.split('/')).toHaveLength(3);
      for (const part of path.split('/')) {
        expect(part).toMatch(/^[\w(). -]+$/);
        expect(part).not.toMatch(/^[ .]|[ .]$|^(con|prn|aux|nul|com\d|lpt\d) *(\.|$)/i);
      }
    }
    expect(new Set(entries.map(({ path }) => path.toLowerCase())).size).toBe(unsafe.length);
  });

  it('writes only selected paths, exact owner IDs and known digests in the download manifest', () => {
    const sha256 = 'ab'.repeat(32);
    const entries = resultInventory([
      file('a', { scope: { kind: 'sample', id: 'A B ' }, path: 'results/private/file', sha256 }),
      file('b', { experiment_id: 'E', sha256: 'invalid' }),
      file('c', { scope: { kind: 'run' } }),
      file('unselected'),
    ], []);
    expect(JSON.parse(resultManifest('r1', 'g1', entries.slice(0, 3)))).toEqual({
      run_id: 'r1', generation_id: 'g1', files: [
        { artifact_id: 'a', sample_id: 'A B ', path: 'samples/A B/data.tsv', size_bytes: 12, sha256 },
        { artifact_id: 'b', experiment_id: 'E', path: 'experiments/E/data.tsv', size_bytes: 12 },
        { artifact_id: 'c', path: 'run/data.tsv', size_bytes: 12 },
      ],
    });
  });
});
