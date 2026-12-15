import { readFileSync } from 'node:fs';
import { describe, expect, it } from 'vitest';
import type { HandoffResponse, QcMetric, RunArtifact } from '../../api/generated/models';
import { projectReport, reportOwners, reportSource, reportView } from './qualityReport';

const fixture = '../packs/hitrac-preprocess/';
const digest = JSON.parse(readFileSync(fixture + 'pack.lock.json', 'utf8')).result_contract_sha256;
const text = readFileSync(fixture + 'fixtures/golden/tracPre_summary.txt', 'utf8');
function handoff(contract = digest): HandoffResponse {
  const pin = { run_id: 'run', generation_id: 'g', attempt_id: 'a' };
  const bundle = {
    ...pin, kind: 'BundleHandoff', pack: { id: 'alias' }, documents: { 'result-contract.json': { sha256: contract } },
  };
  return { ...pin, manifest_sha256: 'm', bundle_json: JSON.stringify(bundle), bundle_json_sha256: 'h', consumers: [], issues: [] };
}
const view = reportView(handoff(), 'alias')!;
const source = {
  artifact_id: view.source_role, role: view.source_role, generation_id: 'g', format_profile: view.format_profile,
  scope: { kind: 'run' }, filename: 'summary.tsv', entity_level: 'sample', unit: 'row', scaling: 'none',
  size_bytes: text.length, protocol: 'unknown',
} satisfies RunArtifact & { format_profile: string; scope: { kind: string } };
const counts = view.columns.filter(c => c.ownerRole);
const samples = ['A B ', 'A B'];
const members = counts.flatMap(({ ownerRole: role }) => samples.map((id, i) => ({
  ...source, artifact_id: role + '.s00000' + (2 - i), role: role!, scope: { kind: 'sample', id },
  filename: 'not-an-owner',
})));
const metrics = counts.flatMap(({ metric }, i) => samples.map((sample_id, j): QcMetric => ({
  metric: metric!, sample_id, source_artifact_id: source.artifact_id, unit: 'count', status: 'measured',
  membership: 'unknown', reason_code: null, value: String([[4, 2], [2, 1]][i][j]),
})));
const owners = reportOwners(view, members, metrics);

describe('contract-bound sample report', () => {
  it('requires a declared contract, the same pin, and one matching run-level source', () => {
    expect(reportView(handoff('0'.repeat(64)), 'alias')).toBeUndefined();
    expect(reportView(handoff(), 'other')).toBeUndefined();
    expect(reportView({ ...handoff(), generation_id: 'other' }, 'alias')).toBeUndefined();
    expect(reportView({ ...handoff(), bundle_json: 'invalid' }, 'alias')).toBeUndefined();
    expect(reportSource(view, [source])).toBe(source);
    expect(reportSource(view, [source, source])).toBeUndefined();
    expect(reportSource(view, [{ ...source, scope: { kind: 'sample' } }])).toBeUndefined();
  });

  it('preserves exact report strings and reads summary counts only from QC', () => {
    const raw = text.replace('s000001\t2\t2\t1\t2', 's000001\t0\t\t0.7142857142857143\t002');
    const report = projectReport(view, owners, raw);
    expect(report.rows[1]).toMatchObject({
      sample: 'A B', token: 's000001', summary: ['0', '0.7142857142857143', '2', '1', '0.5'],
    });
    expect(report.rows[1].values.slice(0, 4)).toEqual(['0', '', '0.7142857142857143', '002']);
    expect(report.groups[1].columns[0].heading).toBe('total mapped PETs (mapq>=17)');
    expect(report.groups.flatMap(g => g.columns.map(c => c.unit))).toEqual(view.columns.map(c => c.unit));
    const reordered = reportOwners(view, [...members].reverse(), [...metrics].reverse());
    expect(projectReport(view, reordered, text).rows[1]).toMatchObject({ sample: 'A B ', summary: ['4', '1', '4', '2', '0.5'] });
  });

  it('rejects unknown, incomplete or conflicting sample bindings', () => {
    const conflict = { ...members[0], scope: members[1].scope };
    expect(() => reportOwners(view, [conflict, ...members.slice(1)], metrics)).toThrow(/matched/);
    expect(() => reportOwners(view, members.slice(1), metrics)).toThrow(/matched/);
    expect(() => reportOwners(view, members, metrics.slice(1))).toThrow(/matched/);
    expect(() => reportOwners(view, members, [metrics[0], ...metrics])).toThrow(/matched/);
    expect(() => reportOwners(view, members, metrics.map(m => ({ ...m, source_artifact_id: 'other' })))).toThrow(/matched/);
    expect(() => reportOwners(view, members, metrics.map(m => ({ ...m, scope: { kind: 'sample', id: 'other' } })))).toThrow(/matched/);
  });

  it('never binds a different header, ragged row or partial set of execution IDs', () => {
    for (const invalid of [
      'sample' + text, text.replace('mapq>=17', 'mapq>=?'), text.replace('Yield', 'yield'),
      text.replace('s000001\t', 's000001\t\t'), text.replace('s000001', 's000002'),
      text.replace('s000001', 'A B'), text.split('\n').slice(0, 2).join('\n'),
    ]) expect(() => projectReport(view, owners, invalid)).toThrow();
  });
});
