import { type MutableRefObject, type ReactNode, type RefObject, useEffect, useLayoutEffect, useMemo, useState } from 'react';
import { ChevronDown, ChevronRight, Search, X } from 'lucide-react';
import type { RunArtifact, TrackInventoryItem } from '../../api/generated/models';
import { downloadRunArtifact } from '../../api/generated/runs/runs';
import { Button } from '../../components/ui/button';
import { ownership, resultInventory, type ResultEntry } from '../../domain/handoff/resultInventory';
import { downloadManifestName } from '../../domain/handoff/resultZip';
import { ArchiveActions, totalBytes, type DownloadChoices } from './ArchiveActions';
import type { QcFileTarget } from './QualityChecks';
import { FileDownload, formatBytes, hasValidSize, ResultFile, resultFilename, useFileDownloads } from './ResultFile';

interface Pin {
  runId: string;
  generationId: string;
  choices: MutableRefObject<DownloadChoices>;
  downloadable: ReadonlySet<string>;
  pruned: ReadonlySet<string>;
  unavailable: ReadonlySet<string>;
  onUnavailable: (id: string) => void;
}

interface BrowserProps extends Pin {
  downloads: ReturnType<typeof useFileDownloads>;
}

interface ResultsProps extends Pin {
  target?: QcFileTarget;
  sourcePreview?: ReactNode;
  destination?: RefObject<HTMLElement>;
  onBackToQC: () => void;
  onClearTarget: () => void;
  artifacts: RunArtifact[];
  tracks: TrackInventoryItem[];
  more: boolean;
  loadForReport?: boolean;
  reports: RunArtifact[];
  loadingMore: boolean;
  pageFailed: boolean;
  onLoadMore: () => void;
}

// A shortcut needs a published report role or format profile. Never run HTML
// or infer a report from a workflow name, file path or extension.
export function isReport(file: RunArtifact & { format_profile?: string }) {
  return [file.role, file.format_profile].some(value =>
    typeof value === 'string' && /(^|[._-])(report|multiqc)([._-]|$)/i.test(value));
}

function reportLabels(reports: RunArtifact[]) {
  const names = new Map<string, number>();
  const labels = new Map<string, number>();
  const rows = reports.map(file => {
    const name = resultFilename(file);
    const label = name + ' · ' + scopeLabel(ownership(file));
    names.set(name, (names.get(name) ?? 0) + 1);
    labels.set(label, (labels.get(label) ?? 0) + 1);
    return { file, name, label };
  });
  return rows.map(({ file, name, label }) => {
    const needsId = labels.get(label) !== 1;
    const title = names.get(name) === 1 ? name : needsId ? label + ' · ' + file.artifact_id : label;
    return { file, name, title, qualifier: needsId ? undefined : file.artifact_id };
  });
}

export function ResultFiles({
  target, sourcePreview, destination, onBackToQC, onClearTarget, artifacts, tracks, more, loadForReport,
  loadingMore, pageFailed, onLoadMore, reports, ...pin
}: ResultsProps) {
  // Reports and QC lookups share the batch picker's paged inventory and retry.
  const [loadAll, setLoadAll] = useState(more && !!loadForReport);
  const downloads = useFileDownloads(pin.unavailable);
  // A denied shortcut disappears immediately. Keep its error visible even if
  // the matching file group is collapsed or hidden by the current search.
  const [deniedReport, setDeniedReport] = useState<string>();
  const collecting = more && (loadAll || !!target) && !pageFailed;
  const entries = useMemo(() => collecting ? [] : resultInventory(artifacts, tracks), [collecting, artifacts, tracks]);
  useEffect(() => {
    if (collecting && !loadingMore) onLoadMore();
  }, [collecting, loadingMore, onLoadMore]);

  if (!more && !entries.length && !target) return null;
  const batch = more || entries.length > 1 || entries[0]?.bigWig || loadAll;
  // Filter only the visible list. Selection, ZIP paths and all BigWig must
  // keep using the full generation, including files outside the QC view.
  const listed = target ? entries.filter(({ kind, owner, artifact }) => {
    if (more) return false;
    if (target.kind === 'sample') return kind === 'sample' && owner === target.id;
    return artifact.artifact_id === target.id && hasValidSize(artifact) && !pin.unavailable.has(target.id);
  }) : entries;
  const located = target && { key: `${target.kind}/${target.id}`, files: listed };
  const paging = more ? {
    loaded: artifacts.length, busy: collecting || loadingMore, failed: pageFailed,
    load: () => setLoadAll(true), cancel: () => setLoadAll(false), retry: onLoadMore,
  } : undefined;

  return (
    <div id="result-files" tabIndex={-1} className="min-w-0 scroll-mt-20 space-y-3">
      {deniedReport && <p role="alert" className="notice notice-error">Report unavailable · {deniedReport}</p>}
      {batch && !target && reports.length > 0 && (
        <section aria-label="Reports" className="space-y-2 pb-3">
          <h2 className="text-lg font-semibold tracking-tight">Reports</h2>
          <div className="flex max-h-44 flex-wrap gap-2 overflow-auto">
            {reportLabels(reports).map(({ file, name, title, qualifier }) => (
              <FileDownload key={file.artifact_id} downloads={downloads} fileKey={file.artifact_id}
                filename={name} label={'Download report · ' + title}
                qualifier={qualifier} expectedBytes={file.size_bytes}
                onUnavailable={() => {
                  setDeniedReport(title);
                  pin.onUnavailable(file.artifact_id);
                }}
                load={signal => downloadRunArtifact(pin.runId, file.artifact_id, { generation_id: pin.generationId }, { signal })} />
            ))}
          </div>
        </section>
      )}
      <h2 className="text-lg font-semibold tracking-tight">{!batch && reports.length ? 'Report' : 'Files'}</h2>
      <section aria-label="Result files" tabIndex={-1} ref={destination} className="min-w-0 scroll-mt-20 space-y-3">
        {!batch && !target && entries[0]?.kind === 'sample' && (
          <p className="text-sm font-medium whitespace-pre-wrap">Sample · {JSON.stringify(entries[0].owner)}</p>
        )}
        {target && (
          <div className="flex flex-wrap items-center gap-2 rounded-lg bg-surface-selected px-3 py-2 text-xs">
            <span role="status" className="font-medium whitespace-pre-wrap">
              {target.kind === 'sample' ? `Sample files · ${JSON.stringify(target.id)}` : `Metric source · ${target.metric}`}
            </span>
            {sourcePreview}
            <div className="ml-auto flex flex-wrap gap-1">
              <Button size="sm" variant="ghost" onClick={onBackToQC}>Back to QC</Button>
              <Button size="sm" onClick={event => {
                event.currentTarget.closest('section')?.focus({ preventScroll: true });
                onClearTarget();
              }}>Clear QC filter</Button>
            </div>
          </div>
        )}
        {target && !more && !listed.length && (
          <p role="status" className="notice">{target.kind === 'sample'
            ? 'No files are listed for this sample in this generation.'
            : 'The recorded source is unavailable for this generation.'}</p>
        )}
        {batch && <BatchFiles {...pin} downloads={downloads} entries={entries} located={located} paging={paging} />}
        {(!batch || more) && listed.length > 0 && (
          <>
            <ul className="divide-y divide-border-hairline rounded-xl bg-surface-inset/60">
              {listed.map(({ artifact }) => (
                <li key={artifact.artifact_id}>
                  <ResultFile {...pin} downloads={downloads} artifact={artifact} single={!more}>
                    {!more && !pin.pruned.has(artifact.artifact_id) && hasValidSize(artifact) && <ArchiveActions {...pin} selected={entries} />}
                  </ResultFile>
                </li>
              ))}
            </ul>
            {more && <p className="text-xs text-ink-muted">Your browser handles each file separately. The server keeps its copy.</p>}
          </>
        )}
        {more && !collecting && !pageFailed && <Button disabled={loadingMore} onClick={onLoadMore}>{loadingMore ? 'Loading files…' : 'Load more files'}</Button>}
      </section>
    </div>
  );
}

const scopeNames = { sample: 'Sample', experiment: 'Experiment', run: 'Run-level', other: 'Unassigned' };
const id = (entry: ResultEntry) => entry.artifact.artifact_id;

function scopeLabel({ kind, owner }: Pick<ResultEntry, 'kind' | 'owner'>) {
  if (!owner) return scopeNames[kind];
  return scopeNames[kind] + ' · ' + (owner.trim() === owner ? owner : JSON.stringify(owner));
}

function groupFiles(files: ResultEntry[]) {
  const groups = new Map<string, ResultEntry[]>();
  for (const entry of files) {
    const key = `${entry.kind}/${entry.owner ?? ''}`;
    const group = groups.get(key);
    if (group) group.push(entry);
    else groups.set(key, [entry]);
  }
  return groups;
}

interface Selection {
  picked: ReadonlySet<string>;
  toggle: (files: ResultEntry[], checked: boolean) => void;
  available: (entry: ResultEntry) => boolean;
}

function Pick({ files, selection, label }: { files: ResultEntry[]; selection: Selection; label: string }) {
  const selectable = files.filter(selection.available);
  const checked = selectable.filter((entry) => selection.picked.has(id(entry))).length;
  return (
    <input
      type="checkbox" className="size-4 shrink-0 appearance-auto p-0 accent-accent before:hidden max-sm:size-5"
      aria-label={label} disabled={!selectable.length}
      checked={checked > 0 && checked === selectable.length}
      ref={(node) => { if (node) node.indeterminate = checked > 0 && checked < selectable.length; }}
      onChange={(event) => selection.toggle(selectable, event.target.checked)}
    />
  );
}

function FileGroup({ files, selection, expanded, ...pin }: BrowserProps & {
  files: ResultEntry[]; selection: Selection; expanded: boolean;
}) {
  const label = scopeLabel(files[0]);
  const names = new Set<string>();
  const duplicateNames = new Set<string>();
  for (const { artifact } of files) {
    const name = resultFilename(artifact);
    if (names.has(name)) duplicateNames.add(name);
    names.add(name);
  }
  const [open, setOpen] = useState(expanded);
  const [visible, showFiles] = useState(30);
  const Arrow = open ? ChevronDown : ChevronRight;
  const selected = files.filter((entry) => selection.picked.has(id(entry))).length;
  return (
    <li>
      <div className="flex items-center gap-3 bg-surface-inset/70 px-3">
        <Pick files={files} selection={selection} label={`Select ${label}`} />
        <button
          className="flex min-h-11 flex-1 flex-wrap items-center gap-x-2 gap-y-1 py-2 text-left text-[13px] font-medium"
          aria-expanded={open} onClick={() => setOpen(!open)}
        >
          <span className="min-w-0 flex-1 whitespace-pre-wrap [overflow-wrap:anywhere]">{label}</span>
          <span className="text-xs font-normal text-ink-muted">
            {selected > 0 && `${selected}/`}{files.length} {files.length === 1 ? 'file' : 'files'}
          </span>
          <Arrow aria-hidden size={15} className="text-ink-muted" />
        </button>
      </div>
      {open && <ul className="divide-y divide-border-hairline">
        {files.slice(0, visible).map((entry) => (
          <li key={id(entry)} className="flex items-start gap-3 px-3 py-3 sm:pl-8">
            <Pick files={[entry]} selection={selection} label={`Select file ${id(entry)}`} />
            <ResultFile {...pin} compact bigWig={entry.bigWig} artifact={entry.artifact}
              showId={duplicateNames.has(resultFilename(entry.artifact))}>
              <p className="mt-1">ZIP path · <code>{entry.path}</code></p>
            </ResultFile>
          </li>
        ))}
        {files.length > visible && (
          <li className="p-2"><Button size="sm" onClick={() => showFiles((count) => count + 30)}>Show more files · {visible} of {files.length}</Button></li>
        )}
      </ul>}
    </li>
  );
}

function ZipPreview({ files, remove }: { files: ResultEntry[]; remove: (file: ResultEntry) => void }) {
  const [open, setOpen] = useState(false);
  return (
    <details className="text-xs" onToggle={(event) => setOpen(event.currentTarget.open)}>
      <summary className="w-fit cursor-pointer py-1 font-medium">Review selected ZIP contents</summary>
      {open && (
        <ul className="mt-1 max-h-48 divide-y divide-border-hairline overflow-y-auto rounded-lg bg-surface-inset/60 px-3">
          {files.map((entry) => (
            <li key={id(entry)} className="flex items-center gap-2 py-1">
              <code className="min-w-0 flex-1">{entry.path}</code>
              <span className="text-ink-muted">{hasValidSize(entry.artifact) ? formatBytes(entry.artifact.size_bytes) : '—'}</span>
              <Button size="icon" variant="ghost" aria-label={`Remove ${entry.path}`} onClick={() => remove(entry)}>
                <X size={14} aria-hidden />
              </Button>
            </li>
          ))}
          <li className="py-2"><code>{downloadManifestName}</code> · File list and generation ID</li>
        </ul>
      )}
    </details>
  );
}

interface Paging {
  loaded: number;
  busy: boolean;
  failed: boolean;
  load: () => void;
  cancel: () => void;
  retry: () => void;
}

function BatchFiles({ entries, located, paging, ...pin }: BrowserProps & {
  entries: ResultEntry[]; located?: { key: string; files: ResultEntry[] }; paging?: Paging;
}) {
  const [search, setSearch] = useState('');
  const [scope, setScope] = useState('');
  const [format, setFormat] = useState('');
  const [visibleGroups, showGroups] = useState(40);
  const { choices, downloadable } = pin;
  const [picked, setPicked] = useState<ReadonlySet<string>>(() => {
    const previous = choices.current.picked;
    return previous && !paging && [...previous].every(id => downloadable.has(id)) ? previous : new Set<string>();
  });
  useLayoutEffect(() => { choices.current.picked = picked; }, [choices, picked]);
  const available = (entry: ResultEntry) => downloadable.has(id(entry));
  const toggle = (files: ResultEntry[], checked: boolean) => {
    setPicked((previous) => {
      const next = new Set(previous);
      for (const entry of files) {
        if (checked) next.add(id(entry));
        else next.delete(id(entry));
      }
      return next;
    });
  };
  const selection = { picked, available, toggle };
  const needle = search.trim().toLowerCase();
  const matches = located?.files ?? entries.filter(({ owner, artifact, kind, bigWig }) =>
    (!scope || scope === kind) && (!format || (format === 'bigwig') === bigWig) &&
    (!needle || [owner, artifact.filename, artifact.artifact_id, artifact.role].some((v) => typeof v === 'string' && v.toLowerCase().includes(needle))));
  const groups = groupFiles(matches);
  const selected = entries.filter((entry) => picked.has(id(entry)));
  // A fast refetch can replace the inventory without unmounting this list.
  // Never turn a missing selection into a smaller, downloadable ZIP.
  if (!paging && selected.length !== picked.size) setPicked(new Set());
  const samples = new Set(selected.filter((item) => item.kind === 'sample').map((item) => item.owner)).size;
  const shown = new Set(matches.map(id));
  const hidden = selected.filter((entry) => !shown.has(id(entry)));
  const bigWigs = entries.filter((entry) => entry.bigWig);
  const reset = () => { setSearch(''); setScope(''); setFormat(''); };
  return (
    <>
      {!paging && !located && <div className="flex flex-wrap items-center gap-2">
        <div className="relative min-w-0 flex-[2_1_10rem] max-sm:order-first sm:basis-56">
          <Search aria-hidden size={15} className="absolute left-3 top-2.5 text-ink-muted" />
          <input
            className="input pl-9" type="search" aria-label="Search result files"
            placeholder="Search samples or files" value={search} onChange={(event) => setSearch(event.target.value)}
          />
        </div>
        <select className="input order-last flex-1 basis-32 sm:order-none" aria-label="File scope" value={scope} onChange={(event) => setScope(event.target.value)}>
          <option value="">All scopes</option>
          {Object.entries(scopeNames).map(([key, name]) => entries.some((e) => e.kind === key) &&
            <option key={key} value={key}>{name}</option>)}
        </select>
        {bigWigs.length > 0 && (
          <select className="input order-last flex-1 basis-32 sm:order-none" aria-label="File format" value={format} onChange={(event) => setFormat(event.target.value)}>
            <option value="">All formats</option>
            <option value="bigwig">BigWig</option>
            <option value="other">Other files</option>
          </select>
        )}
        {(scope || format || search) && <Button size="sm" variant="ghost" onClick={reset}>Reset filters</Button>}
      </div>}
      <div className="flex flex-wrap items-start justify-between gap-2">
        {paging ? (
          <div className="flex flex-wrap items-center gap-3">
            {paging.failed ? (
              <>
                <span role="alert" className="text-xs text-status-filtered">Could not load the next page. Batch download paused.</span>
                <Button size="sm" disabled={paging.busy} onClick={paging.retry}>Retry file list</Button>
              </>
            ) : (
              <Button size="sm" disabled={paging.busy} onClick={paging.load}>
                {paging.busy ? 'Loading file list…' : 'Load all for batch download'}
              </Button>
            )}
            <span role="status" className="text-xs text-ink-muted">{paging.loaded} {paging.loaded === 1 ? 'file' : 'files'} listed so far</span>
          </div>
        ) : <div className="space-y-1 text-xs">
          <div className="flex min-h-8 flex-wrap items-center gap-x-2 gap-y-0">
            <label className="flex cursor-pointer items-center gap-2">
              <Pick files={matches} selection={selection} label="Select matching files" />
              Select matching ({matches.length})
            </label>
            {selected.length > 0 && (
              <>
                <span className="text-ink-muted max-sm:order-last max-sm:basis-full" role="status">
                  {selected.length} selected · {formatBytes(totalBytes(selected))}
                  {samples > 0 && ` · ${samples} ${samples === 1 ? 'sample' : 'samples'}`}
                </span>
                <Button size="sm" variant="ghost" aria-label="Clear selection" onClick={() => setPicked(new Set())}>Clear</Button>
              </>
            )}
          </div>
          {hidden.length > 0 && (
            <p className="text-status-filtered">
              {hidden.length} selected outside filters.{' '}
              <button className="underline" onClick={() => toggle(hidden, false)}>Remove hidden</button>
            </p>
          )}
          {selected.some((entry) => !available(entry)) && (
            <p className="text-status-filtered">Selection includes unavailable files.{' '}
              <button className="underline" onClick={() => toggle(selected.filter((e) => !available(e)), false)}>Remove unavailable</button>
            </p>
          )}
        </div>}
        <ArchiveActions {...pin} selected={selected} bigWigs={bigWigs} paging={paging} />
      </div>
      {!paging && (
        <>
          <p className="text-xs text-ink-muted">
            {bigWigs.length > 0 && 'All BigWig covers this generation, including files hidden by filters.'}
            {' '}Each ZIP includes a file list.
          </p>
          {selected.length > 0 && <ZipPreview files={selected} remove={(entry) => toggle([entry], false)} />}
          {matches.length ? (
            <ul key={located?.key} className="max-h-[min(54vh,35rem)] divide-y divide-border-hairline overflow-y-auto rounded-xl border border-border-hairline">
              {Array.from(groups).slice(0, visibleGroups).map(([key, files]) => (
                <FileGroup key={key} {...pin} files={files} selection={selection}
                  expanded={!!located || (groups.size <= 6 && matches.length <= 24)} />
              ))}
              {groups.size > visibleGroups && (
                <li className="p-2"><Button size="sm" onClick={() => showGroups((count) => count + 40)}>Show more groups · {visibleGroups} of {groups.size}</Button></li>
              )}
            </ul>
          ) : !located && <p role="status" className="notice">No matching files. Reset filters to see all results.</p>}
        </>
      )}
    </>
  );
}
