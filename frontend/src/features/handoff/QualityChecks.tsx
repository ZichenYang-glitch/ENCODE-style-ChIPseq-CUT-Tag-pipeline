import type { ReactNode, RefObject } from 'react';
import type { MatrixMembership, QcMetric, RunQcMetricsResponse } from '../../api/generated/models';

export function countMembership(metrics: QcMetric[]) {
  const groups = { published: 0, excluded_trim: 0, excluded_mapping: 0, unknown: 0 };
  for (const metric of metrics) groups[metric.membership] += 1;
  return groups;
}

// The server can also pass through these fields from the sealed QC record.
// A blank sample ID alone says nothing about the scope.
type Measurement = QcMetric & {
  scope?: string | { kind?: string; id?: string };
  experiment_id?: string;
};

function scopeLabel({ scope, sample_id, experiment_id }: Measurement) {
  const { kind, id: scopeId } = typeof scope === 'string'
    ? { kind: scope, id: scope === 'experiment' ? experiment_id : undefined }
    : scope ?? {};
  if (kind === 'run') return 'Run-level';
  const sample = !kind || kind === 'sample';
  const id = sample && sample_id ? sample_id : scopeId;
  if (!kind && !sample_id) return 'Not reported';
  return (
    <>
      {sample ? 'Sample' : kind}
      {typeof id === 'string' && id && <> <code className="metric whitespace-pre-wrap">{JSON.stringify(id)}</code></>}
    </>
  );
}

function Cell({ label, children }: { label: string; children: ReactNode }) {
  return (
    <td className="@max-xl:grid @max-xl:h-auto @max-xl:grid-cols-[6rem_1fr] @max-xl:gap-2 @max-xl:border-0 @max-xl:py-1">
      <span aria-hidden="true" className="text-ink-muted @xl:hidden">{label}</span>
      <span className="min-w-0">{children}</span>
    </td>
  );
}

function MeasurementRow({ metric }: { metric: Measurement }) {
  return (
    <tr data-membership={metric.membership} className="@max-xl:block @max-xl:py-2">
      <Cell label="Metric"><span className="font-medium text-ink">{metric.metric}</span></Cell>
      <Cell label="Value">
        <span className="metric">{metric.value ?? (metric.status === 'not_applicable' ? 'Not applicable' : 'Missing')}</span>
        {metric.value != null && typeof metric.unit === 'string' && <span className="text-ink-muted"> {metric.unit}</span>}
      </Cell>
      <Cell label="Scope">{scopeLabel(metric)}</Cell>
      <Cell label="Membership">
        <span className={metric.membership === 'published' ? '' : 'text-status-filtered'}>{metric.membership}</span>
      </Cell>
      <Cell label="Reason">
        {metric.reason_code ? <code className="metric">{metric.reason_code}</code> : <span className="text-ink-muted">Not reported</span>}
      </Cell>
    </tr>
  );
}

interface QualityProps {
  report?: ReactNode;
  qc: RunQcMetricsResponse;
  matrices: MatrixMembership[] | null;
  groups: ReturnType<typeof countMembership>;
  detailsRef: RefObject<HTMLDetailsElement>;
}

export function QualityChecks({ qc, matrices, groups, detailsRef, report }: QualityProps) {
  const needsReview = !matrices || matrices.some((matrix) => matrix.unknown.length > 0) ||
    qc.metrics.some((metric) => metric.membership !== 'published' || metric.value == null || metric.reason_code);
  return (
    <details id="quality-checks" ref={detailsRef} className="scroll-mt-20 space-y-3" open={!!report || needsReview}>
      <summary className="w-fit cursor-pointer rounded-md py-1 text-sm font-semibold text-ink">
        Quality checks · {qc.metrics.length} {qc.metrics.length === 1 ? 'measurement' : 'measurements'}
      </summary>
      {report}
      {matrices === null && <p className="text-xs text-status-filtered">Matrix membership evidence is incomplete.</p>}
      {matrices?.map((matrix) => (
        <p className="text-xs text-ink-muted" key={matrix.role}>
          {matrix.role} · Published {matrix.published.length} · Excluded at trim {matrix.excluded_trim.length} · Excluded at mapping {matrix.excluded_mapping.length} · Unknown {matrix.unknown.length}
        </p>
      ))}
      {qc.metrics.length > 0 && (
        <>
          <div className="space-y-1 text-xs text-ink-muted">
            {qc.metrics.length > 1 && <p>Counts are per measurement. A sample can appear more than once.</p>}
            <p className="flex flex-wrap gap-x-4 gap-y-1 text-ink">
              <span className="font-medium">Measurement summary</span>
              <span>Published {groups.published}</span>
              <span>Excluded at trim {groups.excluded_trim}</span>
              <span>Excluded at mapping {groups.excluded_mapping}</span>
              <span>Unknown {groups.unknown}</span>
            </p>
          </div>
          <div className="max-h-72 overflow-auto rounded-lg border border-border-hairline" tabIndex={0}>
            <table className="data-table table-fixed @max-xl:block" aria-label="QC measurements">
              <thead className="@max-xl:sr-only @xl:sticky @xl:top-0">
                <tr><th>Metric</th><th>Value</th><th>Scope</th><th>Membership</th><th>Reason</th></tr>
              </thead>
              <tbody className="@max-xl:block @max-xl:divide-y @max-xl:divide-border-hairline">
                {qc.metrics.map((metric, i) => <MeasurementRow key={i} metric={metric} />)}
              </tbody>
            </table>
          </div>
        </>
      )}
      <p className="text-xs text-ink-muted">
        Matrix columns · <code className="metric">{qc.matrix_columns.map((column) => JSON.stringify(column)).join(', ') || 'None reported'}</code>
      </p>
    </details>
  );
}
