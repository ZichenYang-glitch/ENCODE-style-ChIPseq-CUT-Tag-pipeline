import { useState } from 'react';
import type { QcMetric } from '../../api/generated/models';

interface Series {
  name: string;
  rows: Map<string, QcMetric>;
  duplicate: boolean;
  measured: number;
  maximum: number;
}

// Use numeric conversion only for relative bar widths. The recorded string
// remains the display value, even when it exceeds JS decimal precision.
function magnitude(metric: QcMetric) {
  if (metric.status && metric.status !== 'measured') return;
  const raw = metric.value;
  if (raw == null || !/^(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$/.test(String(raw))) return;
  const value = Number(raw);
  return Number.isFinite(value) ? value : undefined;
}

export function comparisons(metrics: QcMetric[], sampleOf: (metric: QcMetric) => string | undefined) {
  const groups = new Map<string, Series>();
  for (const metric of metrics) {
    const sample = sampleOf(metric);
    if (!sample || !metric.metric || typeof metric.unit !== 'string' || !metric.unit.trim() || metric.unit === 'unknown') continue;
    const key = JSON.stringify([metric.metric, metric.quantity, metric.unit]);
    let group = groups.get(key);
    if (!group) {
      const name = [metric.metric, metric.quantity, metric.unit].filter(Boolean).join(' · ');
      group = { name, rows: new Map(), duplicate: false, measured: 0, maximum: 0 };
      groups.set(key, group);
    }
    if (group.rows.has(sample)) group.duplicate = true;
    group.rows.set(sample, metric);
    const value = magnitude(metric);
    if (value !== undefined) {
      group.measured++;
      group.maximum = Math.max(group.maximum, value);
    }
  }
  // No aggregation or arbitrary choice between repeated measurements.
  return [...groups.values()].filter(group => !group.duplicate && group.measured >= 2);
}

export function SampleComparison({ series }: { series: Series[] }) {
  const [index, select] = useState(0);
  const active = series[index] ?? series[0];
  if (!active) return null;
  return (
    <section aria-label="Sample measurements" className="space-y-3">
      <div className="flex flex-wrap items-center justify-between gap-2">
        <h2 className="text-lg font-semibold tracking-tight">Sample QC</h2>
        {series.length === 1 ? <span className="font-medium">{active.name}</span> : (
          <select aria-label="QC metric" className="input max-w-full @xl:w-auto" value={index}
            onChange={event => select(Number(event.target.value))}>
            {series.map(({ name }, i) => <option key={i} value={i}>{name}</option>)}
          </select>
        )}
      </div>
      <div key={index} tabIndex={0} className="max-h-72 overflow-auto">
        <table className="w-full table-fixed text-[13px]" aria-label={active.name}>
          <thead className="sticky top-0 bg-surface text-left text-xs text-ink-muted">
            <tr>
              <th className="w-[30%] py-2 font-normal">Sample</th>
              <th className="w-[33%] text-right @xl:w-[42%] font-normal">Value</th>
              <th className="pl-4 text-right font-normal">Membership</th>
            </tr>
          </thead>
          <tbody className="divide-y divide-border-hairline border-y border-border-hairline">
            {Array.from(active.rows, ([sample, metric]) => {
              const value = magnitude(metric);
              return (
                <tr key={sample}>
                  <th scope="row" className="py-3 pr-2 text-left font-semibold whitespace-pre-wrap">
                    {sample.trim() === sample ? sample : JSON.stringify(sample)}
                  </th>
                  <td className="py-2 text-right">
                    {metric.status === 'not_applicable' ? 'Not applicable' : metric.status === 'missing' ? 'Missing' : metric.value ?? 'Missing'}
                    {value !== undefined && active.maximum > 0 && (
                      <svg viewBox="0 0 100 4" preserveAspectRatio="none" aria-hidden className="mt-1 h-1.5 w-full rounded-sm bg-surface-inset text-focus-ring">
                        <rect width={100 * (value / active.maximum)} height="4" fill="currentColor" />
                      </svg>
                    )}
                  </td>
                  <td className={metric.membership === 'published' ? 'pl-4 text-right text-ink-muted' : 'pl-4 text-right text-status-filtered'}>
                    {metric.membership.replace(/_/g, ' ')}
                  </td>
                </tr>
              );
            })}
          </tbody>
        </table>
      </div>
      {active.maximum > 0 && <p className="text-xs text-ink-muted">Bars start at zero and scale to the largest recorded value for this metric.</p>}
    </section>
  );
}
