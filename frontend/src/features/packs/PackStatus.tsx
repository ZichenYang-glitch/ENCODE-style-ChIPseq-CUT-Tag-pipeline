import { Eye } from 'lucide-react';
import { Link } from 'react-router-dom';
import type { WorkflowListItem } from '../../api/generated/models';
import { StatusPill } from '../../components/scientific/StatusPill';

export function packEntry(pack: WorkflowListItem) {
  const details = `/workflows/${encodeURIComponent(pack.workflow_id)}`;
  // PACK_READ_ONLY alone does not tell us whether the Pack forbids execution.
  const reviewOnly = pack.review_only;
  const installable = pack.engine === 'nextflow' && pack.tier === 1;
  const readOnly = reviewOnly === true || pack.readiness_reasons?.includes('PACK_READ_ONLY') === true;
  const canRun = pack.ready && !readOnly;
  const pendingReference = !canRun && !readOnly && pack.offline_ready && pack.reference_ready === false &&
    pack.readiness_reasons?.length === 1 && pack.readiness_reasons[0] === 'REFERENCE_UNAVAILABLE';
  const status = readOnly ? 'Read only' : canRun ? 'Ready' : pendingReference ? 'Needs reference' : 'Needs setup';
  const draftAction = pack.draft && !pendingReference ? 'Resume Draft' : 'New Run';
  const action = canRun ? draftAction : readOnly ? 'Inspect Pack' : 'Inspect Readiness';
  // Search and the sidebar can still have the pre-save catalog summary.
  const navigationHint = `${status} · v${pack.version} · ${canRun ? 'Open draft' : action}`;
  const setup = canRun || readOnly ? null : setupMessage(pack);
  const draftLink = pendingReference ? (pack.draft ? 'Resume draft' : 'Start a draft') : null;
  return { details, draftLink, href: canRun ? details + '/new-run' : details, readOnly, reviewOnly, installable, canRun, status, action, draftAction, navigationHint, setup };
}

export function readinessReason(code: string) {
  switch (code) {
    case 'RUNTIME_UNAVAILABLE': return 'The workflow runtime is unavailable.';
    case 'REFERENCE_UNAVAILABLE': return 'Required reference data is unavailable.';
    case 'ISOLATION_UNAVAILABLE': return 'Process isolation is unavailable.';
  }
}

function setupMessage(pack: WorkflowListItem) {
  const codes = new Set(pack.readiness_reasons);
  if (pack.offline_ready === false) codes.add('RUNTIME_UNAVAILABLE');
  if (pack.reference_ready === false) codes.add('REFERENCE_UNAVAILABLE');
  const reasons = Array.from(codes, code => readinessReason(code) ?? `Setup check failed (${code}).`);
  const message = reasons.join(' ') || 'This workflow is unavailable.';
  return `${message} Contact your site administrator.`;
}

export function PackGuidance({ entry }: { entry: ReturnType<typeof packEntry> }) {
  if (entry.canRun) return <>Review inputs in a draft. Start the run separately after preflight.</>;
  if (entry.draftLink) return (
    <>
      <Link className="font-medium text-accent underline" to={entry.details + '/new-run'}>
        {entry.draftLink}
      </Link>
      {' '}and save your inputs now. Before preparing a run, ask your site administrator to register and bind a compatible reference revision to this workflow.
    </>
  );
  if (entry.setup) return <>{entry.setup}</>;
  if (entry.reviewOnly) return (
    <>This Pack is for review and cannot run. Inspect inputs here or ask your administrator for a separate execution version.</>
  );
  return (
    <>
      {entry.reviewOnly === false ? 'The site lists this Pack for preview only.' : 'Input preview only.'}
      {' '}You can inspect parameters, but drafts and runs are disabled.
      {entry.installable ? <details className="mt-1 text-xs">
        <summary>Administrator preview with <code>pack install</code></summary>
        <div className="mt-1.5 space-y-1.5 border-l border-border-hairline pl-3">
          {entry.reviewOnly === undefined && <p>Review-only Packs require a separate execution version.</p>}
          <p>{entry.reviewOnly === false
            ? 'On a Docker site, preview enabling this Pack with its current directory.'
            : 'For Standard Nextflow on Docker, preview the change using an execution Pack.'}</p>
          <code className="block font-medium">helixweave pack install PACK --config SITE</code>
          <p>The preview is read only. Only a site administrator can approve the change in the terminal.</p>
        </div>
      </details> : <> Ask your administrator about a compatible execution version.</>}
    </>
  );
}

export function DeclaredOutputs({ workflow }: { workflow: WorkflowListItem }) {
  // Only public role names are suitable here. A hook or tier says nothing about delivery.
  const { declared_roles: roles, qc_metric_count: metrics } = workflow;
  const listed = Array.isArray(roles) && roles.length > 0 &&
    roles.every(role => typeof role === 'string' && /^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$/.test(role));
  return (
    <div className="min-w-0 [overflow-wrap:anywhere]">
      <dt className="text-ink-muted">Declared outputs</dt>
      <dd className="mt-0.5">{listed ? roles.join(', ') : roles?.length === 0 ? 'No public outputs declared.' : 'Not listed here. Check the Pack declaration.'}</dd>
      {metrics !== undefined && (
        <dd className="mt-1 text-ink-muted">{metrics === 0 ? 'No structured QC metrics declared' : `${metrics} QC metric${metrics === 1 ? '' : 's'} declared`}</dd>
      )}
    </div>
  );
}

export function PackStatus({ entry }: { entry: ReturnType<typeof packEntry> }) {
  if (entry.readOnly) return (
    <span className="inline-flex items-center gap-1.5 text-xs font-medium text-ink-muted">
      <Eye size={14} aria-hidden />{entry.status}
    </span>
  );
  return <StatusPill status={entry.canRun ? 'READY' : 'FILTERED'} label={entry.status} />;
}
