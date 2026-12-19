import { type ReactNode, type RefObject, useId, useMemo } from 'react';
import type { MatrixMembership, QcMetric, RunQcMetricsResponse } from '../../api/generated/models';
import { comparisons, SampleComparison } from './SampleComparison';
import { Button } from '../../components/ui/button';

// The server can also pass through these fields from the sealed QC record.
// A blank sample ID alone says nothing about the scope.
type Measurement = QcMetric & {
  scope?: string | { kind?: string; id?: string };
  experiment_id?: string;
};

export type QcFileTarget =
  | { kind: 'sample'; id: string }
  | { kind: 'source'; id: string; metric: string };

interface FileActions {
  onLocate: (target: QcFileTarget, origin: HTMLButtonElement) => void;
  canLocateSource: (id: string) => boolean;
}

function scopeInfo({ scope, sample_id, experiment_id }: Measurement) {
  const { kind, id: scopeId } = typeof scope === 'string'
    ? { kind: scope, id: scope === 'experiment' ? experiment_id : undefined }
    : scope ?? {};
  const sample = !kind || kind === 'sample';
  const id = sample && sample_id ? sample_id : scopeId;
  const sampleId = ((scope === undefined && !experiment_id) || kind === 'sample') &&
    typeof id === 'string' && id.trim() && (scopeId === undefined || scopeId === id) ? id : undefined;
  return { kind, id, sample, sampleId };
}

// Never classify an unscoped or conflicting record as a whole-run result.
export function measurementSummary(metrics: Measurement[]) {
  const groups = { published: 0, excluded_trim: 0, excluded_mapping: 0, unknown: 0 };
  let runCount = 0;
  let unknownSampleMetrics = 0;
  for (const metric of metrics) {
    const { kind, sampleId } = scopeInfo(metric);
    if (metric.membership === 'unknown') {
      if (kind === 'run' && !metric.sample_id && !metric.experiment_id) {
        runCount++;
        continue;
      }
      if (sampleId) unknownSampleMetrics++;
    }
    groups[metric.membership]++;
  }
  return { groups, runCount, unknownSampleMetrics, runOnly: runCount > 0 && runCount === metrics.length };
}

function sampleOf(metric: QcMetric) {
  return scopeInfo(metric).sampleId;
}

function measurementScope(metric: Measurement) {
  const { kind, id, sample, sampleId } = scopeInfo(metric);
  const label = kind === 'run' ? 'Run-level' : !kind && !metric.sample_id ? 'Not reported' : (
    <>
      {sample ? 'Sample' : kind}
      {typeof id === 'string' && id && <> <code className="metric whitespace-pre-wrap">{JSON.stringify(id)}</code></>}
    </>
  );
  return { label, sampleId };
}

// The API may supply the single ID, the sealed list, or both. Never pick
// the first of several sources or resolve conflicting evidence by filename.
function measurementSource({ source_artifact_id: id, source_artifact_ids: ids }: QcMetric) {
  if (!id && !ids?.length) return undefined;
  if (ids != null && (!Array.isArray(ids) || ids.length !== 1 || (id && ids[0] !== id))) return null;
  const source = id ?? ids?.[0];
  return typeof source === 'string' && source.trim() ? source : null;
}

function Cell({ label, children }: { label: string; children: ReactNode }) {
  return (
    <td className="@max-xl:grid @max-xl:h-auto @max-xl:grid-cols-[6rem_1fr] @max-xl:gap-2 @max-xl:border-0 @max-xl:py-1">
      <span aria-hidden="true" className="text-ink-muted @xl:hidden">{label}</span>
      <span className="min-w-0">{children}</span>
    </td>
  );
}

function MeasurementRow({ metric, showMembership, showReason, onLocate, canLocateSource }: {
  metric: Measurement; showMembership: boolean; showReason: boolean;
} & FileActions) {
  const row = useId();
  const { label, sampleId } = measurementScope(metric);
  const source = measurementSource(metric);
  return (
    <tr data-sample={sampleId !== undefined ? true : undefined} data-membership={metric.membership} className="@max-xl:block @max-xl:py-2">
      <Cell label="Metric"><span id={row} className="font-medium text-ink">{metric.metric}</span></Cell>
      <Cell label="Value">
        <span className="metric">{metric.value ?? (metric.status === 'not_applicable' ? 'Not applicable' : 'Missing')}</span>
        {metric.value != null && typeof metric.unit === 'string' && <span className="text-ink-muted"> {metric.unit}</span>}
      </Cell>
      <Cell label="Scope"><span id={row + '-scope'}>{label}</span></Cell>
      {showMembership && <Cell label="Membership">
        <span className={metric.membership === 'published' ? '' : 'text-status-filtered'}>{metric.membership}</span>
      </Cell>}
      {showReason && <Cell label="Reason">
        {metric.reason_code ? <code className="metric">{metric.reason_code}</code> : <span className="text-ink-muted">Not reported</span>}
      </Cell>}
      <td className="@max-xl:block @max-xl:h-auto @max-xl:border-0">
        <div className="flex flex-wrap items-center gap-1.5 py-1">
          {sampleId && (
            <Button size="sm" aria-describedby={row + '-scope'}
              onClick={event => onLocate({ kind: 'sample', id: sampleId }, event.currentTarget)}>
              Sample files
            </Button>
          )}
          {source && canLocateSource(source) ? (
            <Button size="sm" aria-describedby={`${row} ${row}-scope`}
              onClick={event => onLocate({ kind: 'source', id: source, metric: metric.metric }, event.currentTarget)}>
              Metric source
            </Button>
          ) : <span className="text-ink-muted">{source === undefined ? 'Source not recorded' : 'Source unavailable'}</span>}
        </div>
      </td>
    </tr>
  );
}

interface QualityProps extends FileActions {
  compare: boolean;
  qc: RunQcMetricsResponse;
  matrices: MatrixMembership[] | null;
  summary: ReturnType<typeof measurementSummary>;
  detailsRef: RefObject<HTMLDetailsElement>;
}

export function QualityChecks({ qc, matrices, summary, detailsRef, compare, ...actions }: QualityProps) {
  const series = useMemo(() => compare ? comparisons(qc.metrics, sampleOf) : [], [compare, qc.metrics]);
  const { groups, runCount, runOnly } = summary;
  const showReason = qc.metrics.some(metric => metric.reason_code);
  const needsReview = !matrices || matrices.some(matrix => matrix.unknown.length > 0) ||
    qc.metrics.some(metric => metric.membership !== 'published' || metric.value == null || metric.reason_code);
  return (
    <>
      <SampleComparison series={series} />
      <details id="quality-checks" ref={detailsRef} className="scroll-mt-20 space-y-3" open={!series.length || needsReview}>
        <summary className="w-fit cursor-pointer rounded-md py-1 text-sm font-semibold text-ink">
          {qc.metrics.length ? `Quality checks · ${qc.metrics.length} ${qc.metrics.length === 1 ? 'measurement' : 'measurements'}` : 'Matrix membership'}
        </summary>
        {matrices === null && <p className="text-xs text-status-filtered">Matrix membership evidence is incomplete.</p>}
        {matrices?.map((matrix) => (
          <p className="text-xs text-ink-muted" key={matrix.role}>
            {matrix.role} · Published {matrix.published.length} · Excluded at trim {matrix.excluded_trim.length} · Excluded at mapping {matrix.excluded_mapping.length} · Unknown {matrix.unknown.length}
          </p>
        ))}
        {qc.metrics.length > 0 && (
          <>
            {!runOnly && qc.metrics.length > 1 && <div className="space-y-1 text-xs text-ink-muted">
              <p>Counts are per measurement. A sample can appear more than once.</p>
              <p className="flex flex-wrap gap-x-4 gap-y-1 text-ink">
                {runCount > 0 && <span>Run-level {runCount}</span>}
                {groups.published > 0 && <span>Published {groups.published}</span>}
                {groups.excluded_trim > 0 && <span>Excluded at trim {groups.excluded_trim}</span>}
                {groups.excluded_mapping > 0 && <span>Excluded at mapping {groups.excluded_mapping}</span>}
                {groups.unknown > 0 && <span>Unknown {groups.unknown}</span>}
              </p>
            </div>}
            <div className="max-h-72 overflow-auto rounded-lg border border-border-hairline" tabIndex={0}>
              <table className="data-table table-fixed @max-xl:block" aria-label="QC measurements">
                <thead className="@max-xl:sr-only @xl:sticky @xl:top-0">
                  <tr>
                    <th>Metric</th><th>Value</th><th>Scope</th>
                    {!runOnly && <th>Membership</th>}
                    {showReason && <th>Reason</th>}
                    <th className="w-36 @4xl:w-60">Files</th>
                  </tr>
                </thead>
                <tbody className="@max-xl:block @max-xl:divide-y @max-xl:divide-border-hairline">
                  {qc.metrics.map((metric, i) => <MeasurementRow key={i} metric={metric} showMembership={!runOnly} showReason={showReason} {...actions} />)}
                </tbody>
              </table>
            </div>
            {runOnly && (
              <details className="text-xs text-ink-muted">
                <summary className="w-fit">QC details</summary>
                <p>Recorded membership · unknown</p>
              </details>
            )}
          </>
        )}
        {qc.matrix_columns.length > 0 && (
          <details className="text-xs text-ink-muted">
            <summary>Matrix columns · {qc.matrix_columns.length}</summary>
            <code className="metric">{qc.matrix_columns.map(column => JSON.stringify(column)).join(', ')}</code>
          </details>
        )}
      </details>
    </>
  );
}
