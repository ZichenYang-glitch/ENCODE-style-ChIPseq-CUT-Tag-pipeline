# IDR Contract (v0.2)

This contract covers ChIP-seq narrow IDR (Irreproducible Discovery Rate).
**A pass can accompany an empty final file.** Read the experiment's
[summary and both final peak sets](#final-peak-sets) together.

## Master gate

ChIP-seq narrow IDR requires `replicate_analysis: true` and an effective
`chipseq_idr: true`. The [reproducibility policy](reproducibility-policy.md)
covers the alias, mixed groups and separate IDR switches for other modes.

## Eligibility

All of the following must be true:

| Condition | Requirement |
| :--- | :--- |
| `assay` | `chipseq` |
| `peak_mode` | `narrow` |
| Biological replicates | Exactly 2 treatment biological replicates per experiment |

Technical replicates merge before IDR. Eligibility counts distinct treatment
`biological_replicate` values. [Controls](qc-interpretation.md#which-control-was-used)
do not count. Check input provenance if two labels reuse a treatment file.
Distinct labels alone cannot establish independence. A histone target can
pass the narrow-mode gate. Review a pooled `peak_mode_status` of `mismatch`
and check [histone-specific criteria](https://www.encodeproject.org/chip-seq/histone/)
before drawing a conclusion for that mark.

## Outputs

Paths below start at `experiments/<experiment>/` under the
[analysis root](output-contract.md#analysis-namespace-boundary).

### True-replicate IDR

| Output | Path | Description |
| :--- | :--- | :--- |
| IDR-ready biorep peaks | `04_peaks/idr/<exp>_biorep<N>_idr_peaks.narrowPeak` | MACS3 per-biorep peak calls with relaxed `-p` threshold (`tool_parameters.idr_macs3.pvalue`, default 0.1) |
| True-replicate IDR raw | `06_idr/true_replicates/idr.txt` | Raw IDR output from `idr --samples` between the two biorep peak sets |
| True-replicate IDR thresholded | `06_idr/true_replicates/idr.thresholded.narrowPeak` | IDR-thresholded narrowPeak at configured `idr.threshold` (default 0.05) |

### Pseudoreplicate IDR

| Output | Path | Description |
| :--- | :--- | :--- |
| Pseudorep BAMs | `05_pseudorep/<exp>_biorep<N>.pr1.bam`, `.pr2.bam` | Deterministic hash-based pseudoreplicate split of each biorep BAM and pooled BAM |
| Pseudorep MACS3 peaks | `04_peaks/idr/<exp>_<source>_pr<1\|2>_idr_peaks.narrowPeak` | MACS3 peak calls on each pseudoreplicate BAM |
| Self-IDR per biorep | `06_idr/self_pseudoreplicates/biorep<N>.idr.txt` | Self-consistency IDR between pseudoreps of the same biorep |
| Pooled-IDR | `06_idr/pooled_pseudoreplicates/idr.txt` | IDR between pooled pseudoreps |

### Final peak sets

**IDR QC before final blacklist filtering.** In
`06_idr/final/reproducibility_summary.tsv`, all four counts are already
IDR-thresholded. Rescue compares the true replicates' `true_peaks(Nt)`
with the pooled pseudoreplicates' `pooled_peaks(Np)`. Self-consistency
compares the two within-replicate counts `self1_peaks(N1)` and `self2_peaks(N2)`.
Each ratio divides the larger count by the smaller. A single
`reproducibility_status` is `pass` only if both unrounded ratios are defined
and below 2. A ratio of 1.9996 displays as `2.000` and passes that test.
Exactly 2, `NA` (0/0) and `inf` (positive/0) fail.

**Delivery after filtering.** The [summary writer](../scripts/chipseq_idr_summary.py)
removes peaks overlapping the blacklist in `analysis` mode and copies the
thresholded sets unchanged in `copies` or `off`. Both files are written
regardless of grade. This project takes conservative from true replicates
and optimal from pooled pseudoreplicates, even when smaller. The
[ENCODE TF standard](https://www.encodeproject.org/chip-seq/transcription_factor/)
selects the larger set for optimal.

For example, take three 10 bp peaks starting at 0, 30 and 60 on one chromosome for Nt.
Use the first two for Np, N1 and N2. Rescue is `1.500`, self-consistency is
`1.000` and QC is **pass**. Blacklisting `[0,40)` gives these files.

| File under `06_idr/final/` | Before final filter | Delivered peaks | File state |
| --- | --- | ---: | --- |
| `conservative.narrowPeak` | True replicates (Nt) 3 | 1 | Present, starts at 60 |
| `optimal.narrowPeak` | Pooled pseudoreplicates (Np) 2 | 0 | Present, empty |

Match `experiment_id`, `output_type` and `path` in the
[manifest](output-contract.md#manifest-field-schema) when available.
`present` records existence at that time. Count peaks in each readable final
file, excluding headers and blank lines. A required file absent from the
delivery is **missing**, with an unknown count. If IDR was disabled or
inapplicable, record **not assessed**. A missing summary leaves the grade
unknown even if the peaks are available.

## Configuration

```yaml
chipseq_idr: true
replicate_analysis: true           # required
idr:
  seed: 42              # pseudorep split seed (positive int)
  threshold: 0.05       # passed directly to idr --idr-threshold
  rank: "p.value"       # p.value or signal.value

tool_parameters:
  idr_macs3:
    pvalue: 0.1         # relaxed p-value for IDR-ready peak calls
```

## Manifest coverage

When generated, the manifest lists three ChIP-seq narrow IDR outputs.

- `idr_conservative` (`conservative.narrowPeak`)
- `idr_optimal` (`optimal.narrowPeak`)
- `idr_reproducibility_summary` (`reproducibility_summary.tsv`)

Raw and intermediate IDR outputs (true-replicate raw/thresholded, self-IDR,
pooled-IDR, pseudorep peaks) are documented in
[`docs/output-contract.md`](output-contract.md) but not included in the
minimal manifest.

## Other modes

There is no cross-assay IDR or automatic pair selection from three or more
replicates. ATAC and CUT&Tag narrow IDR and experimental ChIP-seq and CUT&Tag
broad IDR use the [separate summary](../scripts/idr_reproducibility_summary.py)
in `06_reproducibility/final/`. The same pre-filter grade applies. The single
`final_output` points to the true-replicate set after any final filter.
In the example above, CUT&Tag narrow delivers one peak. The path alone gives
no count or file status.

## Relationship to assay policy

See [`docs/assay-policy.md`](assay-policy.md) for the full assay-specific
duplicate, MACS3, and read-extension policies that affect IDR input quality.
