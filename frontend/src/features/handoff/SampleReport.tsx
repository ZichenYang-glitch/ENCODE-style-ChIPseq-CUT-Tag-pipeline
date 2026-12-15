import { type RefObject, useId, useState } from 'react';
import { useQuery } from '@tanstack/react-query';
import { ChevronDown, ChevronRight } from 'lucide-react';
import type { HandoffResponse, QcMetric, RunArtifact } from '../../api/generated/models';
import { downloadRunArtifact } from '../../api/generated/runs/runs';
import { verifyCanonicalBytes } from '../../domain/handoff/canonicalVerify';
import { projectReport, ReportError, reportOwners, type reportSource, type ReportView } from '../../domain/handoff/qualityReport';
import { fileAccessError, FileDownload, hasValidSize, resultFilename, useFileDownloads } from './ResultFile';

interface Props {
  view: ReportView;
  source: ReturnType<typeof reportSource>;
  destination?: RefObject<HTMLElement>;
  handoff: HandoffResponse;
  metrics: QcMetric[];
  artifacts: RunArtifact[];
  more: boolean;
  unavailable: ReadonlySet<string>;
  onUnavailable: (id: string) => void;
}

type Report = ReturnType<typeof projectReport>;

function Value({ value }: { value: string }) {
  return value === '' ? <span className="text-ink-muted">Missing</span> : <span className="metric">{value}</span>;
}

function SampleRow({ report, row }: { report: Report; row: Report['rows'][number] }) {
  const [open, setOpen] = useState(false);
  const id = useId();
  const sampleLabel = JSON.stringify(row.sample);
  const Arrow = open ? ChevronDown : ChevronRight;
  return (
    <>
      <tr className="@max-2xl:block @max-2xl:pb-2">
        <th scope="row" className="bg-transparent text-ink @max-2xl:block @max-2xl:h-auto @max-2xl:border-0">
          <button type="button" className="flex min-h-10 w-full items-center gap-2 text-left text-[13px] hover:underline"
            aria-expanded={open} aria-controls={open ? id : undefined} onClick={() => setOpen(!open)}>
            <Arrow size={15} className="shrink-0 text-ink-muted" aria-hidden />
            <span className="whitespace-pre-wrap">{sampleLabel}</span>
          </button>
        </th>
        {report.summary.map(({ name, label, unit, metric }, i) => (
          <td key={name} className="text-right @2xl:whitespace-nowrap @max-2xl:flex @max-2xl:h-auto @max-2xl:justify-between @max-2xl:gap-3 @max-2xl:border-0 @max-2xl:py-1">
            <span aria-hidden className="shrink-0 text-left text-ink-muted @2xl:hidden">{label} · {metric && 'QC '}{unit}</span>
            <Value value={row.summary[i]} />
          </td>
        ))}
      </tr>
      {open && (
        <tr id={id} className="@max-2xl:block">
          <td colSpan={report.summary.length + 1} className="bg-surface-inset/50 px-4 py-3 @max-2xl:block @max-2xl:h-auto">
            <div className="mb-3 flex flex-wrap items-center justify-between gap-1 text-ink-muted">
              <span>Workflow report · {row.values.length} fields</span>
              <span>Execution ID <code className="metric">{row.token}</code></span>
            </div>
            {/* Expanding the detail grid must not resize the summary columns. */}
            <div className="grid gap-x-6 gap-y-4 contain-inline-size @4xl:grid-cols-3">
              {report.groups.map(group => (
                <section key={group.title} aria-label={group.title}>
                  <h4 className="mb-1 text-[13px] font-semibold">{group.title}</h4>
                  <dl className="divide-y divide-border-hairline">
                    {group.columns.map(({ name, heading, unit, i }) => (
                      <div key={name} className="flex items-baseline justify-between gap-3 py-1.5">
                        <dt className="text-ink-muted">{heading}</dt>
                        <dd className="min-w-[4rem] text-right">
                          <Value value={row.values[i]} /> <span className="text-ink-muted">{unit}</span>
                        </dd>
                      </div>
                    ))}
                  </dl>
                </section>
              ))}
            </div>
            <p className="flex flex-wrap justify-between gap-1 border-t border-border-hairline pt-2 text-ink-muted @2xl:hidden">
              <span className="whitespace-pre-wrap font-medium text-ink">Sample {sampleLabel}</span>
              <span>Execution ID {row.token}</span>
            </p>
          </td>
        </tr>
      )}
    </>
  );
}

function ReportTable({ report }: { report: Report }) {
  return (
    <div className="overflow-auto rounded-lg border border-border-hairline @2xl:max-h-[32rem]" tabIndex={0}>
      <table className="data-table @max-2xl:block" aria-label="Sample summary">
        <thead className="sticky top-0 wrap-normal @max-2xl:sr-only">
          <tr>
            <th scope="col" className="w-1/5">Sample</th>
            {report.summary.map(({ label, name, unit, metric }) => (
              <th scope="col" key={name} className="py-2 text-right">
                <span className="text-ink">{label}</span>
                <span className="block font-normal">{metric && 'QC '}{unit}</span>
              </th>
            ))}
          </tr>
        </thead>
        <tbody className="@max-2xl:block @max-2xl:divide-y @max-2xl:divide-border-hairline">
          {report.rows.map(row => <SampleRow key={row.token} report={report} row={row} />)}
        </tbody>
      </table>
    </div>
  );
}

export function SampleReport({ view, source, destination, handoff, metrics, artifacts, more, unavailable, onUnavailable }: Props) {
  const { run_id: run, generation_id, attempt_id, manifest_sha256 } = handoff;
  const downloads = useFileDownloads(unavailable);
  const file = source && hasValidSize(source) && !unavailable.has(source.artifact_id) ? source : undefined;
  // Match the indexed TSV reader's size ceiling. Never fetch witness files.
  const preview = !!file && file.size_bytes <= 16 * 1024 * 1024 && !more;
  const load = (signal: AbortSignal) => downloadRunArtifact(run, view.source_role, { generation_id }, { signal });
  const report = useQuery({
    queryKey: ['sample-report', run, generation_id, attempt_id, manifest_sha256, source?.artifact_id, source?.sha256],
    enabled: preview, retry: false, gcTime: 0, staleTime: Infinity,
    queryFn: async ({ signal }) => {
      if (!file?.sha256) throw new ReportError('The original report has no file digest.');
      const owners = reportOwners(view, artifacts, metrics);
      const blob = await load(signal).catch(error => {
        if (!signal.aborted && fileAccessError(error)) onUnavailable(file.artifact_id);
        throw error;
      });
      const text = await blob.text();
      if (blob.size !== file.size_bytes || (await verifyCanonicalBytes(text, file.sha256)).status === 'mismatch') {
        throw new ReportError('The report differs from the file listed for this generation.');
      }
      signal.throwIfAborted();
      return projectReport(view, owners, text);
    },
  });
  return (
    <section aria-label="Workflow report" tabIndex={-1} ref={destination} className="scroll-mt-20 space-y-2 border-b border-border-hairline pb-4 text-xs">
      <div className="flex flex-wrap items-center justify-between gap-2">
        <div className="space-y-1">
          <h3 className="text-sm font-medium">Sample summary</h3>
          {destination && file && <p className="font-medium">Metric source · {resultFilename(file)}</p>}
          <p className="text-ink-muted">QC counts use recorded measurements. Other values come from the workflow report.</p>
        </div>
        {file && <FileDownload downloads={downloads} fileKey={file.artifact_id} filename={resultFilename(file)}
          label="Download original" qualifier={resultFilename(file)} load={load} expectedBytes={file.size_bytes}
          onUnavailable={() => onUnavailable(file.artifact_id)} />}
      </div>
      {more ? <p role="status">Waiting for the complete file list to match samples.</p>
        : !file ? <p className="text-status-filtered">Original report unavailable for this generation.</p>
        : !preview ? <p>The original report is too large to preview.</p>
        : report.isPending ? <p role="status">Reading workflow report…</p>
        : report.isError ? <p role="alert" className="text-status-filtered">
          {report.error instanceof ReportError ? report.error.message : 'Could not open the original report.'}
        </p>
        : <ReportTable report={report.data} />}
    </section>
  );
}
