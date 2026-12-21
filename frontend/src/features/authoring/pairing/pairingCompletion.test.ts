import type { RJSFSchema } from '@rjsf/utils';
import { afterEach, describe, expect, it, vi } from 'vitest';
import type { PairingProposal } from '../../../api/generated/models';
import { listCompatibleReferenceProfiles } from '../../../api/generated/workflows/workflows';
import type { SampleColumn } from '../../../contracts/schemaContract';
import type { DraftSampleRow } from '../../../contracts/types';
import {
  buildPairingCompletionPlan,
  fetchCompatibleReferenceSummary,
  needsReferenceResolution,
  validateCompletionCell,
} from './pairingCompletion';

vi.mock('../../../api/generated/workflows/workflows', () => ({
  listCompatibleReferenceProfiles: vi.fn(),
}));

const bulkColumns: SampleColumn[] = [
  { key: 'sample_id', label: 'sample_id', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'fastq_1', label: 'fastq_1', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'fastq_2', label: 'fastq_2', description: null, required: false, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'strandedness', label: 'strandedness', description: null, required: true, kind: 'string', enumValues: ['forward', 'reverse', 'unstranded', 'auto'], defaultValue: '', readOnly: false },
  { key: 'library_id', label: 'library_id', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'lane_id', label: 'lane_id', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
  { key: 'layout', label: 'layout', description: null, required: true, kind: 'string', enumValues: ['SE', 'PE'], defaultValue: '', readOnly: false },
  { key: 'reference_id', label: 'reference_id', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
];

const bulkSampleSchema: RJSFSchema = {
  $schema: 'https://json-schema.org/draft/2020-12/schema',
  type: 'array',
  minItems: 1,
  items: {
    type: 'object',
    additionalProperties: false,
    required: ['sample_id', 'fastq_1', 'strandedness', 'library_id', 'lane_id', 'layout', 'reference_id'],
    properties: {
      sample_id: { type: 'string', pattern: '^[A-Za-z0-9_. -]{1,255}$' },
      fastq_1: { type: 'string', minLength: 1, pattern: '^([\\S\\s]*\\/)?[^\\s\\/]+\\.f(ast)?q(\\.gz)?$' },
      fastq_2: { type: 'string', anyOf: [{ type: 'string', minLength: 1 }, { const: '' }] },
      strandedness: { type: 'string', enum: ['forward', 'reverse', 'unstranded', 'auto'] },
      library_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$' },
      lane_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$' },
      layout: { type: 'string', enum: ['SE', 'PE'] },
      reference_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$' },
    },
  },
};

function makeProposal(overrides: Partial<PairingProposal> = {}): PairingProposal {
  return {
    schema_version: 'pairing-proposal-v1',
    proposal_id: 'prop-1',
    scan_id: 'scan-1',
    draft_id: 'draft-1',
    base_revision: 0,
    contract_sha256: 'a'.repeat(64),
    entries: [{
      operation: 'add',
      row_id: null,
      cells: { sample_id: 'S1', fastq_1: 'file-1', fastq_2: 'file-2', layout: 'PE' },
    }],
    issues: [],
    created_at: '2026-12-18T00:00:00Z',
    expires_at: '2026-12-18T00:05:00Z',
    proposal_digest: 'b'.repeat(64),
    ...overrides,
  };
}

afterEach(() => {
  vi.resetAllMocks();
});

describe('fetchCompatibleReferenceSummary', () => {
  const mockedRefs = vi.mocked(listCompatibleReferenceProfiles);

  it('returns ready_single when exactly one profile is ready across pages even alongside unavailable profiles', async () => {
    mockedRefs
      .mockResolvedValueOnce({
        profiles: [{ reference_profile_revision_id: 'ref-old', name: 'Old', ready: false }],
        next_cursor: 'page-2',
        complete: false,
      })
      .mockResolvedValueOnce({
        profiles: [{ reference_profile_revision_id: 'GRCh38-v1', name: 'Human GRCh38', ready: true }],
        next_cursor: null,
        complete: true,
      });

    await expect(fetchCompatibleReferenceSummary('bulk-rnaseq')).resolves.toEqual({
      status: 'ready_single',
      profile: { reference_profile_revision_id: 'GRCh38-v1', name: 'Human GRCh38', ready: true },
      unavailableCount: 1,
    });
    expect(mockedRefs).toHaveBeenCalledTimes(2);
  });

  it('stops paging and returns ready_multiple once two ready profiles are found', async () => {
    mockedRefs.mockResolvedValueOnce({
      profiles: [
        { reference_profile_revision_id: 'ref-1', name: 'Ref A', ready: true },
        { reference_profile_revision_id: 'ref-2', name: 'Ref B', ready: true },
      ],
      next_cursor: 'page-2',
      complete: false,
    });

    await expect(fetchCompatibleReferenceSummary('bulk-rnaseq')).resolves.toEqual({
      status: 'ready_multiple',
      profiles: [
        { reference_profile_revision_id: 'ref-1', name: 'Ref A', ready: true },
        { reference_profile_revision_id: 'ref-2', name: 'Ref B', ready: true },
      ],
      hasMore: true,
      unavailableCount: 0,
    });
    expect(mockedRefs).toHaveBeenCalledTimes(1);
  });

  it('returns none_available when only unavailable profiles or zero profiles exist', async () => {
    mockedRefs.mockResolvedValueOnce({
      profiles: [{ reference_profile_revision_id: 'ref-pending', name: 'Pending', ready: false }],
      next_cursor: null,
      complete: true,
    });

    await expect(fetchCompatibleReferenceSummary('bulk-rnaseq')).resolves.toEqual({
      status: 'none_available',
      unavailableCount: 1,
    });
  });

  it('returns error when the endpoint fails or returns duplicate revisions', async () => {
    mockedRefs.mockRejectedValueOnce(new Error('network'));
    await expect(fetchCompatibleReferenceSummary('bulk-rnaseq')).resolves.toEqual({ status: 'error' });

    mockedRefs.mockResolvedValueOnce({
      profiles: [
        { reference_profile_revision_id: 'dup', name: 'A', ready: true },
        { reference_profile_revision_id: 'dup', name: 'B', ready: true },
      ],
      next_cursor: null,
      complete: true,
    });
    await expect(fetchCompatibleReferenceSummary('bulk-rnaseq')).resolves.toEqual({ status: 'error' });
  });
});

describe('buildPairingCompletionPlan', () => {
  it('proposes grounded completions for the first single paired record with one ready reference and auto strandedness', () => {
    const plan = buildPairingCompletionPlan({
      proposal: makeProposal(),
      sampleColumns: bulkColumns,
      sampleSchema: bulkSampleSchema,
      existingRows: [],
      referenceState: {
        status: 'ready_single',
        profile: { reference_profile_revision_id: 'GRCh38-v1', name: 'Human GRCh38', ready: true },
        unavailableCount: 0,
      },
    });

    expect(plan.eligible).toBe(true);
    expect(plan.fields.map((field) => [field.key, field.kind, field.suggestedValue])).toEqual([
      ['strandedness', 'auto_detect', 'auto'],
      ['library_id', 'local_id', 'local-lib-1'],
      ['lane_id', 'local_id', 'local-lane-1'],
      ['reference_id', 'single_reference', 'GRCh38-v1'],
    ]);
    expect(plan.fields.find((f) => f.key === 'library_id')?.hint).toContain('not from sequencer');
    expect(plan.fields.find((f) => f.key === 'strandedness')?.hint).toContain('not guessed');
  });

  it('does not guess strandedness when auto and default are absent, and guides when references are missing or multiple', () => {
    const noAutoColumns = bulkColumns.map((col) =>
      col.key === 'strandedness' ? { ...col, enumValues: ['forward', 'reverse', 'unstranded'] } : col,
    );
    const missingRefPlan = buildPairingCompletionPlan({
      proposal: makeProposal(),
      sampleColumns: noAutoColumns,
      sampleSchema: bulkSampleSchema,
      existingRows: [],
      referenceState: { status: 'none_available', unavailableCount: 1 },
    });

    expect(missingRefPlan.fields.find((f) => f.key === 'strandedness')).toMatchObject({
      kind: 'needs_choice',
      suggestedValue: null,
      options: ['forward', 'reverse', 'unstranded'],
    });
    expect(missingRefPlan.fields.find((f) => f.key === 'reference_id')).toMatchObject({
      kind: 'none_available',
      suggestedValue: null,
      inputMode: 'readonly_note',
    });

    const multiRefPlan = buildPairingCompletionPlan({
      proposal: makeProposal(),
      sampleColumns: noAutoColumns,
      sampleSchema: bulkSampleSchema,
      existingRows: [],
      referenceState: {
        status: 'ready_multiple',
        profiles: [
          { reference_profile_revision_id: 'ref-a', name: 'Ref A', ready: true },
          { reference_profile_revision_id: 'ref-b', name: 'Ref B', ready: true },
        ],
        hasMore: false,
        unavailableCount: 0,
      },
    });
    expect(multiRefPlan.fields.find((f) => f.key === 'reference_id')).toMatchObject({
      kind: 'needs_choice',
      suggestedValue: null,
      inputMode: 'select',
      options: ['ref-a', 'ref-b'],
    });
  });

  it('does not suggest library_id or lane_id when existing records exist or proposal already contains values', () => {
    const existingRows: DraftSampleRow[] = [
      { row_id: 'row-0', cells: { sample_id: 'S0', fastq_1: 'f0', fastq_2: 'r0', layout: 'PE' } },
    ];
    const planWithExisting = buildPairingCompletionPlan({
      proposal: makeProposal(),
      sampleColumns: bulkColumns,
      sampleSchema: bulkSampleSchema,
      existingRows,
      referenceState: { status: 'none_available', unavailableCount: 0 },
    });
    expect(planWithExisting.fields.find((f) => f.key === 'library_id')).toMatchObject({
      kind: 'needs_explicit',
      suggestedValue: null,
    });
    expect(planWithExisting.fields.find((f) => f.key === 'lane_id')).toMatchObject({
      kind: 'needs_explicit',
      suggestedValue: null,
    });

    const planWithPreexistingCell = buildPairingCompletionPlan({
      proposal: makeProposal({
        entries: [{
          operation: 'add',
          row_id: null,
          cells: { sample_id: 'S1', fastq_1: 'file-1', fastq_2: 'file-2', layout: 'PE', library_id: 'given-lib', strandedness: 'forward' },
        }],
      }),
      sampleColumns: bulkColumns,
      sampleSchema: bulkSampleSchema,
      existingRows: [],
      referenceState: { status: 'none_available', unavailableCount: 0 },
    });
    expect(planWithPreexistingCell.fields.map((f) => f.key)).toEqual(['lane_id', 'reference_id']);
  });

  it('disables completion suggestions for multi-record or ambiguous proposals', () => {
    const multiProposal = makeProposal({
      entries: [
        { operation: 'add', row_id: null, cells: { sample_id: 'S1', fastq_1: 'f1', fastq_2: 'f2', layout: 'PE' } },
        { operation: 'add', row_id: null, cells: { sample_id: 'S2', fastq_1: 'f3', fastq_2: 'f4', layout: 'PE' } },
      ],
    });
    const plan = buildPairingCompletionPlan({
      proposal: multiProposal,
      sampleColumns: bulkColumns,
      sampleSchema: bulkSampleSchema,
      existingRows: [],
      referenceState: { status: 'idle' },
    });
    expect(plan.eligible).toBe(false);
    expect(plan.reason).toContain('Multiple paired records');
    expect(plan.fields).toEqual([]);
    expect(needsReferenceResolution(multiProposal, bulkColumns, [])).toBe(false);

    const blockedProposal = makeProposal({
      issues: [{ severity: 'error', code: 'AMBIGUOUS_READ_PAIR', message: 'AMBIGUOUS_READ_PAIR' }],
    });
    expect(buildPairingCompletionPlan({
      proposal: blockedProposal,
      sampleColumns: bulkColumns,
      sampleSchema: bulkSampleSchema,
      existingRows: [],
      referenceState: { status: 'idle' },
    })).toEqual({ eligible: false, fields: [] });
  });

  it('uses declared defaults from schema without hardcoding workflow names and validates custom regex patterns', () => {
    const customCols: SampleColumn[] = [
      ...bulkColumns.slice(0, 3),
      { key: 'strandedness', label: 'strandedness', description: null, required: true, kind: 'string', enumValues: ['forward', 'reverse', 'unstranded'], defaultValue: 'reverse', readOnly: false },
      { key: 'library_id', label: 'library_id', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
    ];
    const customSchema: RJSFSchema = {
      type: 'array',
      items: {
        type: 'object',
        properties: {
          strandedness: { type: 'string', enum: ['forward', 'reverse', 'unstranded'], default: 'reverse' },
          library_id: { type: 'string', pattern: '^lib-[0-9]+$' },
        },
      },
    };
    const plan = buildPairingCompletionPlan({
      proposal: makeProposal(),
      sampleColumns: customCols,
      sampleSchema: customSchema,
      existingRows: [],
      referenceState: { status: 'idle' },
    });
    expect(plan.fields.find((f) => f.key === 'strandedness')).toMatchObject({
      kind: 'declared_default',
      suggestedValue: 'reverse',
    });
    expect(plan.fields.find((f) => f.key === 'library_id')).toMatchObject({
      kind: 'local_id',
      suggestedValue: 'lib-1',
    });

    const bad = validateCompletionCell(bulkColumns[4], bulkSampleSchema, 'bad id');
    expect(bad).toMatchObject({
      ok: false,
      message: 'library_id has an unsupported format.',
      details: 'Pattern: ^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$',
    });
  });

  it('always grounds reference_id in compatible ready site profiles even when schema declares a default', () => {
    const defaultedColumns = bulkColumns.map((col) =>
      col.key === 'reference_id' ? { ...col, defaultValue: 'unlisted-v7' } : col,
    );
    const defaultedSchema: RJSFSchema = {
      ...bulkSampleSchema,
      items: {
        ...(bulkSampleSchema.items as Record<string, unknown>),
        properties: {
          ...((bulkSampleSchema.items as { properties: Record<string, unknown> }).properties),
          reference_id: { type: 'string', pattern: '^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$', default: 'unlisted-v7' },
        },
      },
    };
    const proposal = makeProposal();
    expect(needsReferenceResolution(proposal, defaultedColumns, [])).toBe(true);

    const nonePlan = buildPairingCompletionPlan({
      proposal,
      sampleColumns: defaultedColumns,
      sampleSchema: defaultedSchema,
      existingRows: [],
      referenceState: { status: 'none_available', unavailableCount: 0 },
    });
    expect(nonePlan.fields.find((f) => f.key === 'reference_id')).toMatchObject({
      kind: 'none_available',
      suggestedValue: null,
    });

    const singlePlan = buildPairingCompletionPlan({
      proposal,
      sampleColumns: defaultedColumns,
      sampleSchema: defaultedSchema,
      existingRows: [],
      referenceState: {
        status: 'ready_single',
        profile: { reference_profile_revision_id: 'ref2', name: 'Synthetic Ref2', ready: true },
        unavailableCount: 0,
      },
    });
    expect(singlePlan.fields.find((f) => f.key === 'reference_id')).toMatchObject({
      kind: 'single_reference',
      suggestedValue: 'ref2',
    });
  });

  it('supports generic single-file path columns without requiring fastq_1', () => {
    const genericColumns: SampleColumn[] = [
      { key: 'sample', label: 'sample', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false },
      { key: 'input_file', label: 'input_file', description: null, required: true, kind: 'string', enumValues: null, defaultValue: '', readOnly: false, isPath: true },
    ];
    const genericProposal: PairingProposal = {
      ...makeProposal(),
      entries: [{ operation: 'add', row_id: null, cells: { sample: 'a', input_file: 'file-a' } }],
    };
    const plan = buildPairingCompletionPlan({
      proposal: genericProposal,
      sampleColumns: genericColumns,
      existingRows: [],
      referenceState: { status: 'idle' },
    });
    expect(plan).toEqual({ eligible: true, targetRowId: null, fields: [] });

    const missingFile = buildPairingCompletionPlan({
      proposal: { ...genericProposal, entries: [{ operation: 'add', row_id: null, cells: { sample: 'a' } }] },
      sampleColumns: genericColumns,
      existingRows: [],
      referenceState: { status: 'idle' },
    });
    expect(missingFile).toEqual({ eligible: false, fields: [] });
  });
});
