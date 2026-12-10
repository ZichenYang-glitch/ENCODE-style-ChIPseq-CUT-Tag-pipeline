# Known scientific limits

### ENCODE-style epigenomics

The ENCODE-inspired workflow does not claim complete ENCODE pipeline parity
for every assay, mark, replicate design, or QC metric.

- Broad-peak IDR is experimental and opt-in. It is not the default final-output
  policy. See [reproducibility policy](docs/reproducibility-policy.md).
- The opt-in broad-peak IDR warning says consensus remains primary, while the
  current DAG and result manifest select the broad-IDR artifact as the final
  reproducibility output. This pre-existing policy/implementation mismatch
  needs an explicit scientific decision before either behavior is changed.
- SEACR CUT&Tag outputs use consensus behavior; SEACR IDR has no supported rank
  scheme and is outside the current policy.
- IDR eligibility remains bounded by assay, peak mode, and replicate policy.
  Larger or irregular replicate designs must use the documented consensus
  behavior rather than inferred IDR semantics.
- ATAC broad peaks, footprinting, and ATAC-specific nucleosome positioning are
  not supported.
- MNase fragment classes, dyad/occupancy tracks, and QC are supported, but a
  dedicated nucleosome caller such as DANPOS3, iNPS, or SEM is not implemented.
- CUT&Tag spike-in normalization and a multi-caller comparison framework are
  not implemented.
- GC-bias metrics and optional `plotFingerprint` QC are not implemented.

### Bulk RNA-seq

- The adapter is pinned to nf-core/rnaseq 3.26.0. Authoring and validation are
  available without execution assets, but create and start remain fail-closed
  until the complete operator-owned runtime and transcriptome binding pass
  live admission.
- Nextflow, the JDK/plugin/source closure, OCI images, references, STAR/Salmon
  indexes, and SortMeRNA database/index assets are not bundled or downloaded
  automatically.
- The controlled synthetic acceptance fixture proves runtime, lifecycle,
  cleanup, artifact, QC, and product contracts. It does not establish
  biological validity or production-scale performance.
- RiboDetector/GPU, Tower/Wave, cloud/HPC executors, and cross-attempt resume
  are outside the current product boundary.

Assay-specific truth is maintained in [assay policy](docs/assay-policy.md),
[configuration](docs/configuration.md), and
[QC interpretation](docs/qc-interpretation.md).

## Reference data and external validation

- No real public FASTQ, BAM, BigWig, reference genome, or index is bundled.
- Public-data reports describe external executions and must not be interpreted
  as reproducible downloads unless their external data identifiers and
  environment are still available.
- Site-specific reference preparation, storage throughput, and scheduler
  behavior remain operator responsibilities.
- Existing real-data, container, and release evidence is retained under
  [`docs/release-checks/`](https://github.com/ZichenYang-glitch/ENCODE-style-ChIPseq-CUT-Tag-pipeline/blob/560565346103b3e5702e54c7b612080955e08a85/docs/release-checks).
