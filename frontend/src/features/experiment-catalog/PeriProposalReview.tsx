import { useState } from 'react';
import {
  catalogAdoptProposal,
  catalogPreviewProposal,
} from '../../api/generated/catalog/catalog';
import type {
  CatalogAdoptionReceiptResponse,
  CatalogProposalPreviewResponse,
  CatalogProposalResponse,
  CatalogTermSummaryResponse,
} from '../../api/generated/models';
import { ApiError } from '../../api/fetcher';
import { Button } from '../../components/Button';
import { newIdempotencyHeaders } from './catalogModel';

type TargetTerm = Pick<CatalogTermSummaryResponse, 'term_revision_id' | 'display_name'>;

function targetLabel(value: unknown, terms: readonly TargetTerm[]): string {
  const unavailable = 'Unavailable';
  if (!value || typeof value !== 'object') return unavailable;
  if ('display_name' in value && typeof value.display_name === 'string') return value.display_name;
  if ('term_revision_id' in value && typeof value.term_revision_id === 'string') {
    const revision = value.term_revision_id;
    return terms.find((term) => term.term_revision_id === revision)?.display_name ??
      `Vocabulary revision ${revision}`;
  }
  if ('status' in value && typeof value.status === 'string') {
    return value.status;
  }
  return unavailable;
}

export function PeriProposalReview({ proposal, terms, onAdopted }: {
  proposal: CatalogProposalResponse;
  terms: readonly TargetTerm[];
  onAdopted: (receipt: CatalogAdoptionReceiptResponse) => void;
}) {
  const [selection, setSelection] = useState<string[]>([]);
  const [preview, setPreview] = useState<CatalogProposalPreviewResponse | null>(null);
  const [adoptionHeaders, setAdoptionHeaders] = useState(newIdempotencyHeaders);
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState('');
  const [receipt, setReceipt] = useState<CatalogAdoptionReceiptResponse | null>(null);

  function toggle(itemId: string, checked: boolean) {
    setSelection((ids) => checked ? [...ids, itemId] : ids.filter((id) => id !== itemId));
    setPreview(null);
    setError('');
  }

  async function previewSelected() {
    setBusy(true);
    setError('');
    try {
      const next = await catalogPreviewProposal(proposal.proposal_id, { selected_item_ids: selection });
      setPreview(next);
      setAdoptionHeaders(newIdempotencyHeaders());
    } catch (cause) {
      setPreview(null);
      setError(cause instanceof ApiError ? cause.message : 'Could not load the preview. Try again.');
    } finally {
      setBusy(false);
    }
  }

  async function adoptSelected() {
    if (!preview || preview.has_conflicts) return;
    setBusy(true);
    setError('');
    try {
      const result = await catalogAdoptProposal(proposal.proposal_id, {
        preview_digest: preview.preview_digest,
        expected_revisions: preview.expected_revisions,
        selected_item_ids: preview.selected_item_ids,
      }, adoptionHeaders);
      setReceipt(result);
      onAdopted(result);
    } catch (cause) {
      // Keep the preview and its key after a lost response so retry retrieves the receipt.
      if (cause instanceof ApiError && [403, 409, 410].includes(cause.status)) setPreview(null);
      setError(cause instanceof ApiError ? cause.message : 'Could not confirm adoption. Retry with the same preview.');
    } finally {
      setBusy(false);
    }
  }

  const supported = proposal.items.every((item) =>
    item.target_kind === 'experiment' && item.allowed_fields.length === 1 && item.allowed_fields[0] === 'target',
  );
  if (!supported) return <p role="alert">This proposal contains changes outside the experiment target field.</p>;
  if (receipt) return <p role="status">Adopted. Receipt {receipt.receipt_id}</p>;
  if (!proposal.adoptable_by_caller) return <p role="status">Proposal status · {proposal.proposal_state}</p>;
  return (
    <div className="space-y-2">
      <fieldset disabled={busy} className="space-y-1">
        <legend className="font-medium">Choose target changes to preview</legend>
        {proposal.items.map((item) => (
          <label key={item.item_id} className="flex items-center gap-2">
            <input type="checkbox" checked={selection.includes(item.item_id)}
              onChange={(event) => toggle(item.item_id, event.target.checked)} />
            Target · {targetLabel(item.before.target, terms)} → {targetLabel(item.after.target, terms)} (revision {item.base_revision_number})
          </label>
        ))}
      </fieldset>
      <Button type="button" disabled={busy || selection.length === 0} onClick={previewSelected}>
        Preview selected
      </Button>
      {preview && (
        <div className="space-y-1">
          {preview.has_conflicts ? (
            <p role="alert">The experiment or its terms changed. Review the current revision before generating a new suggestion.</p>
          ) : (
            <>
              <p>{`${preview.selected_item_ids.length} selected, ${preview.excluded_item_ids.length} excluded.`}</p>
              <ul>
                {preview.items.map((item) => (
                  <li key={item.item_id}>
                    {targetLabel(item.before.target, terms)} → {targetLabel(item.after.target, terms)}
                  </li>
                ))}
              </ul>
              <Button type="button" variant="primary" disabled={busy} onClick={adoptSelected}>
                Adopt previewed changes
              </Button>
            </>
          )}
        </div>
      )}
      {error && <p role="alert">{error}</p>}
    </div>
  );
}
