import type { HandoffResponse, QcMetric, RunArtifact } from '../../api/generated/models';

interface Column {
  name: string;
  unit: string;
  header_integer?: { prefix: string; suffix: string };
  metric?: string;
  ownerRole?: string;
}

export interface ReportView {
  contract: string;
  source_role: string;
  format_profile: string;
  columns: Column[];
  summary: { column: string; label: string }[];
  groups: { title: string; columns: string[] }[];
}

declare const __QC_REPORTS__: ReportView[];

// Resolve against the historical result contract. The active Pack may have
// changed since this generation was sealed. Leave the canonical string intact.
export function reportView(handoff: HandoffResponse, workflow: string) {
  try {
    const bundle = JSON.parse(handoff.bundle_json);
    if (bundle?.kind !== 'BundleHandoff' || bundle.pack?.id !== workflow || bundle.run_id !== handoff.run_id ||
        bundle.attempt_id !== handoff.attempt_id || bundle.generation_id !== handoff.generation_id) return;
    const digest = bundle.documents?.['result-contract.json']?.sha256;
    const views = __QC_REPORTS__.filter(view => view.contract === digest);
    if (digest && views.length === 1) return views[0];
  } catch {
    // Older handoffs without the document index still have their regular QC.
  }
}

// listRunArtifacts includes the sealed catalog fields alongside the OpenAPI projection.
type Member = RunArtifact & {
  scope?: { kind: string; id?: string };
  format_profile?: string;
  sha256?: string;
};
type Measurement = QcMetric & { scope?: Member['scope'] };

export function reportSource(view: ReportView, artifacts: Member[]) {
  const matches = artifacts.filter(file => file.role === view.source_role);
  const [file] = matches;
  if (matches.length === 1 && file.scope?.kind === 'run' && file.format_profile === view.format_profile &&
      file.artifact_id === view.source_role) return file;
}

export class ReportError extends Error {}

const ownershipError = 'The report could not be matched to this generation’s samples and QC measurements.';
const layoutError = 'The report columns do not match this generation’s result contract.';

export function reportOwners(view: ReportView, artifacts: Member[], metrics: Measurement[]) {
  const owners = new Map<string, { sample: string; counts: Map<string, string> }>();
  const counts = view.columns.filter(column => column.metric && column.ownerRole);
  // For a cardinality-one record_count_role, OutputPlan.expand seals the
  // exact ID <role>.<execution_token> alongside scope.id. Join by those two
  // fields across all declared witnesses. Never parse a path or number rows.
  const members = new Map(artifacts.map(file => [file.artifact_id, file]));
  const tokens = new Map<string, string>();
  for (const file of artifacts) {
    if (file.role !== counts[0]?.ownerRole) continue;
    const token = file.artifact_id.slice(file.role.length + 1);
    const sample = file.scope?.id;
    if (!sample?.trim() || !/^s[0-9]{6}$/.test(token) || tokens.has(sample) || owners.has(token) ||
        !counts.every(({ ownerRole }) => {
          const witness = members.get(ownerRole + '.' + token);
          return witness?.role === ownerRole && witness?.scope?.kind === 'sample' && witness.scope.id === sample;
        })) throw new ReportError(ownershipError);
    owners.set(token, { sample, counts: new Map() });
    tokens.set(sample, token);
  }
  if (!owners.size || counts.some(({ ownerRole }) => artifacts.filter(file => file.role === ownerRole).length !== owners.size)) {
    throw new ReportError(ownershipError);
  }
  for (const metric of metrics) {
    const column = counts.find(c => c.metric === metric.metric);
    if (!column) continue;
    const row = owners.get(tokens.get(metric.sample_id) ?? '');
    if (!row || row.counts.has(column.name) || metric.status !== 'measured' || metric.unit !== column.unit ||
        (metric.scope && (metric.scope.kind !== 'sample' || metric.scope.id !== row.sample)) ||
        metric.source_artifact_id !== view.source_role || metric.value == null ||
        (metric.source_artifact_ids && (metric.source_artifact_ids.length !== 1 || metric.source_artifact_ids[0] !== view.source_role))) {
      throw new ReportError(ownershipError);
    }
    row.counts.set(column.name, String(metric.value));
  }
  for (const row of owners.values()) if (row.counts.size !== counts.length) throw new ReportError(ownershipError);
  return owners;
}

function matchesHeader(column: Column, text: string) {
  const bound = column.header_integer;
  if (!bound) return text === column.name;
  // Publication has already bound the integer. Keep the actual heading.
  return text.startsWith(bound.prefix) && text.endsWith(bound.suffix) &&
    /^-?\d+$/.test(text.slice(bound.prefix.length, text.length - bound.suffix.length));
}

export function projectReport(view: ReportView, owners: ReturnType<typeof reportOwners>, text: string) {
  // This Pack dialect has a blank index heading and literal tabs, no quoting.
  // Keep cells as strings, including empty cells, zeroes and decimal precision.
  const lines = text.replace(/\n$/, '').split('\n', owners.size + 2);
  const [index, ...headings] = lines[0].split('\t', view.columns.length + 2);
  if (index !== '' || headings.length !== view.columns.length ||
      !view.columns.every((column, i) => matchesHeader(column, headings[i]))) throw new ReportError(layoutError);
  const columns = new Map(view.columns.map((col, i) => [col.name, { ...col, heading: headings[i], i }]));
  function byName(name: string) {
    const column = columns.get(name);
    if (!column) throw new ReportError(layoutError);
    return column;
  }
  const cells = new Map<string, string[]>();
  for (let i = 1; i < lines.length; i++) {
    const [token, ...values] = lines[i].split('\t', columns.size + 2);
    if (values.length !== columns.size) throw new ReportError(layoutError);
    if (!owners.has(token) || cells.has(token)) throw new ReportError(ownershipError);
    cells.set(token, values);
  }
  if (cells.size !== owners.size) throw new ReportError(ownershipError);
  const summary = view.summary.map(({ column, label }) => ({ ...byName(column), label }));
  return {
    summary,
    groups: view.groups.map(group => ({ title: group.title, columns: group.columns.map(byName) })),
    rows: Array.from(owners, ([token, { sample, counts }]) => {
      const values = cells.get(token)!;
      return { sample, token, values, summary: summary.map(c => c.metric ? counts.get(c.name)! : values[c.i]) };
    }),
  };
}
