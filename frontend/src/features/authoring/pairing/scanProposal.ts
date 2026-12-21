import { deepEquals } from '@rjsf/utils';
import { createIntakeScan } from '../../../api/generated/intake/intake';
import type { CreateIntakeScanRequestV1, IntakeScanResponse, PairingProposal } from '../../../api/generated/models';

export async function scanProposal(request: CreateIntakeScanRequestV1, pathColumns: readonly string[]) {
  const first = await createIntakeScan(request);
  const grouped = !!first.pairing_page;
  const initial = first.pairing_page ?? first.pairing_proposal;
  const paths = new Map<string, string>();
  if (!initial) return { proposal: null, files: first.files, paths };

  // Group pages carry slices of one sealed proposal. Legacy pages repeat the
  // whole proposal and paginate only the directory (including unrelated files).
  const proposal: PairingProposal = { ...initial, entries: [], issues: [] };
  const files: IntakeScanResponse['files'] = [];
  const needed = new Set<string>();
  const cursors = new Set<string>();
  let page = first;
  for (;;) {
    const part = grouped ? page.pairing_page : page.pairing_proposal;
    if (!part || (grouped ? page.pairing_proposal !== null : page.pairing_page) ||
        !page.scan_id || page.scan_id !== first.scan_id || part.scan_id !== page.scan_id ||
        part.draft_id !== request.draft_id || part.base_revision !== request.base_revision ||
        part.contract_sha256 !== request.contract_sha256 || part.schema_version !== 'pairing-proposal-v1' ||
        !part.proposal_id || part.proposal_id !== initial.proposal_id ||
        !/^[0-9a-f]{64}$/.test(part.proposal_digest) || part.proposal_digest !== initial.proposal_digest ||
        part.created_at !== initial.created_at || part.expires_at !== initial.expires_at ||
        page.total_entries !== first.total_entries || page.total_issues !== first.total_issues) {
      throw new Error('Inconsistent pairing proposal');
    }

    if (!grouped && page !== first) {
      if (!deepEquals(part, initial)) throw new Error('Changed pairing proposal');
    } else {
      proposal.entries.push(...part.entries);
      proposal.issues.push(...part.issues);
      for (const { cells } of part.entries) {
        if (pathColumns.length && !pathColumns.some(key => cells[key])) throw new Error('Missing file reference');
        for (const key of pathColumns) {
          const ref = cells[key];
          if (!ref) continue;
          if (needed.has(ref) || paths.has(ref)) throw new Error('Repeated file in proposal');
          needed.add(ref);
        }
      }
    }
    for (const file of page.files) {
      if (paths.has(file.file_ref)) throw new Error('Repeated scan file');
      if (!needed.delete(file.file_ref)) continue;
      if (!file.display_path?.trim() || file.display_path.includes('\\') ||
          file.display_path.split('/').some(segment => !segment || segment === '.' || segment === '..')) {
        throw new Error('Missing relative path');
      }
      paths.set(file.file_ref, file.display_path);
      files.push(file);
    }

    const { total_entries, total_issues, next_cursor } = page;
    if (next_cursor && cursors.has(next_cursor)) throw new Error('Repeated scan cursor');
    if (grouped) {
      if (needed.size || !(part.entries.length || part.issues.length) ||
          total_entries === undefined || total_issues === undefined ||
          proposal.entries.length > total_entries || proposal.issues.length > total_issues) {
        throw new Error('Incomplete group page');
      }
      if (!next_cursor) break;
      if (proposal.entries.length === total_entries && proposal.issues.length === total_issues) {
        throw new Error('Unexpected next page');
      }
    } else if (!needed.size) break;
    if (!next_cursor) throw new Error('Missing scan page');
    cursors.add(next_cursor);
    page = await createIntakeScan({ ...request, cursor: next_cursor });
  }
  if ((first.total_entries !== undefined && proposal.entries.length !== first.total_entries) ||
      (first.total_issues !== undefined && proposal.issues.length !== first.total_issues)) {
    throw new Error('Incomplete pairing proposal');
  }
  return { proposal, files: pathColumns.length && proposal.entries.length ? files : first.files, paths };
}
