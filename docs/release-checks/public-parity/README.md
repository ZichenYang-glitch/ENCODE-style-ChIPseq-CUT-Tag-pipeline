# Public workflow parity

**Release gate open.** The 2026-12-10 host attempts stopped during preparation. All six engine runs and their output comparisons are pending.

| Dataset | Platform | Native | Scientific measurements and normalized SHA-256 |
| --- | --- | --- | --- |
| ENCSR000DRZ + ENCSR000DRV | Pending complete GRCh38 and FASTQs | Pending same inputs | Unmeasured |
| GSE52778 | Pending complete GRCh38 and FASTQs | Pending same inputs | Unmeasured |
| nf-core/rnaseq official test | Adapter resolves `skip_bbsplit=true` | Official profile requires `false` | Unmeasured |

The pinned upstream `conf/test.config` also supplies an additional FASTA, a BBSplit reference list and a Salmon index. The current standard Bulk authoring contract fixes `skip_bbsplit` and reserves those input paths. The preparation probe validated the official sample rows through the adapter and observed its resolved value. Qualifying this profile requires a supported binding for its complete inputs and parameters. [Upstream test configuration](https://github.com/nf-core/rnaseq/blob/e7ca46272c8f9d5ceee3f71759f4ba551d3217a4/conf/test.config)

## Host observations

The host returned ENCODE file metadata and the ENA file report. Full GETs subsequently ended early. The byte counts below are from the HTTP reader when the connections closed. Partial bytes were excluded from the verified input cache.

| File | Bytes received | Bytes expected |
| --- | ---: | ---: |
| ENCFF001HHX.fastq.gz | 57,219,637 | 479,087,832 |
| ENCFF001HIA.fastq.gz | 42,892,158 | 1,109,985,066 |
| ENCFF001HID.fastq.gz | 49,994,292 | 707,144,402 |
| GRCh38.primary_assembly.genome.fa.gz | 551,689 | 845,635,028 |
| SRR1039508_1.fastq.gz | 1,119,688 | 1,243,786,980 |

The release-47 GTF endpoint also closed the TLS handshake on retry. The dataset subdirectories contain the JSON and Markdown reports from the registered preparation command. Each records the manifest digest, expected settings, arm status and failure. The initial human-data probes used the input registration at `db0286e4`. The later `ecfc5b21` commit added descriptions of the comparison algorithms. Both registrations specify the same inputs, parameters and cutoffs. The current ChIP registration also makes the platform reference and control admission settings explicit for the native arm.

A later GRCh38 download failed its registered MD5 check. The GTF server accepted HTTP range requests, but only three of eight chunks completed. TLS failures persisted after retrying the missing ranges. The duplicate GRCh38 transfer for the second dataset was stopped after this shared prerequisite failed. See `host-retries.json` for the byte counts.

## Reproduce

Run from the repository root with the exact checkout installed in a task-local environment. Use a cache and a fresh work directory outside Git. A verified local mirror can prepopulate the cache with the filenames and exact byte digests in `scripts/public_parity/manifest.v1.json`. Preparation checks the compressed input bytes and shared reference identities before either engine starts.

```bash
case_id=ENCSR000DRZ  # or GSE52778 or nfcore-test
cache=../parity-data
work="../parity-runs/$case_id"
report="../parity-reports/$case_id"
python -m scripts.public_parity prepare "$case_id" --cache "$cache" --work "$work" --report "$report" &&
python -m scripts.public_parity run "$case_id" --cache "$cache" --work "$work" --report "$report"
```

For ENCODE, put `bowtie2-build` and `samtools` from `workflow/envs/align.lock` on PATH for preparation. Set `HELIXWEAVE_ENCODE_RUNTIME_ROOT`, `HELIXWEAVE_ENCODE_RUNNER_ROOT` and `HELIXWEAVE_ENCODE_CONDA_PREFIX` to the matching deployed runtime. Both arms use 8 cores, the same per-process address-space ceiling and a 24-hour timeout. The runner checks the deployed lock coordinates and compares the effective ChIP configuration and sample table before native execution.

For GSE52778, configure the admitted Bulk runtime with `HELIXWEAVE_BULK_RNASEQ_RUNTIME_ROOT`, `ENCODE_PIPELINE_MANAGED_DOCKER_EXECUTABLE` and `ENCODE_PIPELINE_MANAGED_DOCKER_SOCKET`. The manifest pins 56 process-to-image mappings and the availability lock. The pinned Gffread image derives a shared transcriptome from the registered reference files. The native command uses the admitted Docker configuration, pinned Nextflow distribution, JDK and plugin in a separate work directory. The driver checks the platform parameters, input table, execution mode and all three resource limits against the registration.

Set `ENCODE_PIPELINE_REDIS_URL` to a reachable Redis instance. The driver creates a private database, registers a reference revision, and launches a dedicated worker on a unique queue. It records completion only after `helixweave validate`, `helixweave run --wait` and the native engine all succeed. To inspect that completed pair again, repeat the command with `compare` in place of `run`. To retry execution, use a fresh work directory with the verified cache.

The JSON and Markdown include exact peak intersections and unions, directional coverage, raw read-record counts, sample-level QC values and gene matrix differences. Relative errors use the native arm as denominator. For fractional matrices, the absolute tolerance applies only when both counts are at most one. Integral native matrices require exact counts. Digests retain complete gene identifiers and scientific rows. Platform-minus-native elapsed time includes CLI validation, queueing and execution, so it also includes run-to-run variation.

```bash
python -I -S scripts/checkout_bootstrap.py --repository-root . pytest test/parity -q
```
