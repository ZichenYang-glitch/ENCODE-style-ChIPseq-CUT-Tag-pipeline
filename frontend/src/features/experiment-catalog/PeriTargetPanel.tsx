import { useState, type FormEvent } from 'react';
import { catalogGenerateClassificationSuggestion } from '../../api/generated/catalog/catalog';
import type {
  CatalogAdoptionReceiptResponse,
  CatalogExperimentResponse,
  CatalogProposalResponse,
  CatalogTermSummaryResponse,
} from '../../api/generated/models';
import { ApiError } from '../../api/fetcher';
import { Button } from '../../components/Button';
import { newIdempotencyHeaders } from './catalogModel';
import { PeriProposalReview } from './PeriProposalReview';

interface Props {
  projectId: string;
  experiment: CatalogExperimentResponse;
  terms: readonly CatalogTermSummaryResponse[];
  onAdopted: (receipt: CatalogAdoptionReceiptResponse) => void;
}

export function PeriTargetPanel({ projectId, experiment, terms, onAdopted }: Props) {
  const [clue, setClue] = useState('');
  const [termRevision, setTermRevision] = useState('');
  const [headers, setHeaders] = useState(newIdempotencyHeaders);
  const [busy, setBusy] = useState(false);
  const [proposal, setProposal] = useState<CatalogProposalResponse | null>(null);
  const [insufficient, setInsufficient] = useState(false);
  const [error, setError] = useState('');
  const targets = terms.filter((term) => term.term_type === 'target' && term.archived_at == null);

  function resetRequest() {
    setHeaders(newIdempotencyHeaders());
    setProposal(null);
    setInsufficient(false);
    setError('');
  }

  async function generate(event: FormEvent) {
    event.preventDefault();
    if (busy || !clue.trim()) return;
    setError('');
    setBusy(true);
    try {
      const result = await catalogGenerateClassificationSuggestion(projectId, experiment.experiment_id, {
        experiment_revision_id: experiment.experiment_revision_id,
        field: 'target',
        reason_code: 'TARGET_TERM_MATCH',
        clue: clue.trim(),
        ...(termRevision && { vocabulary_term_revision_id: termRevision }),
      }, headers);
      if (result.experiment_revision_id !== experiment.experiment_revision_id || result.experiment_id !== experiment.experiment_id) {
        setError('The suggestion belongs to a different revision.');
      } else if (result.outcome === 'insufficient_evidence') {
        setInsufficient(true);
      } else if (result.proposal?.project_id === projectId) {
        setProposal(result.proposal);
      } else {
        setError('Could not load the proposal for this project.');
      }
    } catch (cause) {
      if (cause instanceof ApiError) {
        setError(cause.message);
      } else {
        setError('Could not retrieve the suggestion. You can retry the same request.');
      }
    } finally {
      setBusy(false);
    }
  }

  return (
    <section aria-label="Peri target suggestions"
      className="space-y-3 rounded-[6px] border border-[var(--color-border)] bg-[var(--color-surface)] p-4">
      <h3 className="text-base font-semibold">Suggest an experiment target</h3>
      <form onSubmit={generate} className="space-y-2">
        <fieldset disabled={busy} className="space-y-2">
          <label className="block text-sm">
            Target clue
            <input className="mt-1 block rounded border px-2 py-1" value={clue} minLength={2} maxLength={64}
              placeholder="H3K27ac" required autoComplete="off" onChange={(event) => {
                setClue(event.target.value);
                resetRequest();
              }} />
          </label>
          <label className="block text-sm">
            Candidate target
            <select className="mt-1 block rounded border px-2 py-1" value={termRevision} onChange={(event) => {
              setTermRevision(event.target.value);
              resetRequest();
            }}>
              <option value="">Use targets recorded in this project</option>
              {targets.map((term) => (
                <option key={term.term_revision_id} value={term.term_revision_id}>{term.display_name}</option>
              ))}
            </select>
          </label>
          <p className="text-sm text-[var(--color-text-muted)]">Your clue and candidate target labels go to the bound model. Use a target name or alias.</p>
          <Button type="submit" disabled={busy || clue.trim().length < 2 || !!proposal || insufficient}>
            {busy ? 'Requesting…' : 'Ask Peri'}
          </Button>
        </fieldset>
      </form>
      {error && <p role="alert">{error}</p>}
      {insufficient && <p role="status">Insufficient evidence to suggest a target. Refine the clue or candidate.</p>}
      {proposal && <PeriProposalReview key={proposal.proposal_id} proposal={proposal} terms={targets} onAdopted={onAdopted} />}
    </section>
  );
}
