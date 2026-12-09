import { describe, expect, it } from 'vitest';
import {
  CATALOG_PAGE_SIZE,
  RUN_INPUT_SCOPE_TEXT,
  editingHead,
  experimentCellTypeLabel,
  experimentListParams,
  experimentTraceText,
  headRevision,
  knownTermSlot,
  multiSlotLabel,
  revisionChoices,
  revisionMarkLabel,
  revisionNumberLabel,
  runSampleLine,
  samplesForWrite,
  singleSlotLabel,
  writeSlot,
} from './catalogModel';

describe('catalog display labels', () => {
  it('uses natural English and keeps researcher names and API values', () => {
    expect(singleSlotLabel({ status: 'known', display_name: 'CUT&Tag' })).toBe(
      'CUT&Tag',
    );
    expect(
      singleSlotLabel({ status: 'known', display_name: 'CD4⁺ T cells · batch A' }),
    ).toBe('CD4⁺ T cells · batch A');
    expect(singleSlotLabel({ status: 'known', display_name: '' })).toBe('Known');
    expect(singleSlotLabel({ status: 'unknown' })).toBe('Unknown');
    expect(singleSlotLabel({ status: 'not_applicable' })).toBe('Not applicable');
    expect(singleSlotLabel({ status: 'not_detected' })).toBe('Not detected');
    expect(singleSlotLabel({ status: 'ambiguous' })).toBe('Ambiguous');
    expect(singleSlotLabel({ status: 'custom_api_status' })).toBe(
      'custom_api_status',
    );
    expect(singleSlotLabel(undefined)).toBe('Unclassified');
    expect(
      multiSlotLabel(
        {
          status: 'known',
          values: [{ display_name: 'regulatory T cell' }, { display_name: 'Kératinocytes' }],
        },
      ),
    ).toBe('regulatory T cell, Kératinocytes');
    expect(
      experimentCellTypeLabel(
        [
          { catalog_state: 'absent' },
          {
            cell_type: {
              status: 'known',
              values: [{ display_name: 'keratinocyte' }],
            },
          },
        ],
      ),
    ).toBe('Unclassified, keratinocyte');
    expect(
      experimentTraceText(
        {
          trace_status: 'unresolved',
          reason: 'experiment_snapshot_binding_absent',
        },
      ),
    ).toEqual({
      title: 'Unbound',
      detail:
        'This experiment revision has no bound run (experiment_snapshot_binding_absent). Its trace contains no artifacts or file-level sample attributions.',
    });
    expect(experimentTraceText({ trace_status: 'resolved' })).toEqual({
      title: 'resolved',
      detail:
        'Each artifact lists the samples used as inputs to its run.',
    });
    expect(RUN_INPUT_SCOPE_TEXT).toBe(
      'These samples were inputs to this run. File-level contributions are not recorded here.',
    );
    expect(revisionMarkLabel(true, 2)).toBe('Current revision 2');
    expect(revisionMarkLabel(false, 1)).toBe('Earlier revision 1');
    expect(revisionNumberLabel(2)).toBe('Revision 2');
    expect(runSampleLine('smp_treg', 2)).toBe('Run sample smp_treg revision 2');
  });
});

describe('catalog write and query shaping', () => {
  it('copies known and negative slots and refuses ambiguous ones', () => {
    expect(
      writeSlot({
        status: 'known',
        term_id: 'term_a',
        term_revision_id: 'trmv_a',
        display_name: 'CUT&Tag',
      }),
    ).toEqual({
      status: 'known',
      term_id: 'term_a',
      term_revision_id: 'trmv_a',
    });
    expect(writeSlot({ status: 'unknown' })).toEqual({ status: 'unknown' });
    expect(
      writeSlot({
        status: 'ambiguous',
        term_id: 'term_a',
        term_revision_id: 'trmv_a',
      }),
    ).toBeNull();
    expect(
      samplesForWrite([
        {
          sample_revision_id: 'smpr_1',
          replicate_group: 'biorep-1',
          replicate_role: {
            status: 'known',
            term_id: 'term_role',
            term_revision_id: 'trmv_role',
          },
        },
      ]),
    ).toEqual([
      {
        sample_revision_id: 'smpr_1',
        replicate_group: 'biorep-1',
        replicate_role: {
          status: 'known',
          term_id: 'term_role',
          term_revision_id: 'trmv_role',
        },
      },
    ]);
    expect(
      samplesForWrite([
        {
          sample_revision_id: 'smpr_1',
          replicate_role: { status: 'ambiguous' },
        },
      ]),
    ).toBeNull();
  });

  it('asks for one page of project, assay, and cell type filters', () => {
    expect(
      experimentListParams({
        assayTermIds: ['term_assay'],
        cellTypeTermIds: ['term_cell', 'term_other'],
      }),
    ).toEqual({
      limit: CATALOG_PAGE_SIZE,
      assay_term_id: ['term_assay'],
      cell_type_term_id: ['term_cell', 'term_other'],
    });
    expect(
      experimentListParams({
        cursor: 'catcur_next',
        assayTermIds: [],
        cellTypeTermIds: [],
      }).cursor,
    ).toBe('catcur_next');
    expect(CATALOG_PAGE_SIZE).toBe(20);
  });

  it('picks the current head and a known term revision', () => {
    expect(
      headRevision([
        { revision_number: 1, name: 'old' },
        { revision_number: 3, name: 'head' },
        { revision_number: 2, name: 'middle' },
      ]),
    ).toEqual({ revision_number: 3, name: 'head' });
    expect(
      knownTermSlot(
        [{ term_id: 'term_a', term_revision_id: 'trmv_a' }],
        'term_a',
      ),
    ).toEqual({
      status: 'known',
      term_id: 'term_a',
      term_revision_id: 'trmv_a',
    });
    expect(knownTermSlot([], 'missing')).toBeNull();
  });

  it('keeps a newer pinned head and still offers revisions from another page', () => {
    const listRow = { experiment_id: 'exp_1', revision_number: 401 };
    const pinned = { experiment_id: 'exp_1', revision_number: 402 };
    expect(editingHead(listRow, null)).toEqual(listRow);
    expect(editingHead(listRow, pinned)).toEqual(pinned);
    expect(editingHead({ ...listRow, revision_number: 403 }, pinned)).toEqual({
      experiment_id: 'exp_1',
      revision_number: 403,
    });
    const page = [{ experiment_revision_id: 'expr_1' }];
    expect(
      revisionChoices(
        [{ experiment_revision_id: 'expr_401' }, page[0] ?? null],
        page,
      ).map((item) => item.experiment_revision_id),
    ).toEqual(['expr_401', 'expr_1']);
  });
});
