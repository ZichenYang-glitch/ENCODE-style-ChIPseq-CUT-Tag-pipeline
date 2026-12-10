# nfcore-test public parity

**failed** · prepare

Registration SHA-256 `1c47cebf1161fc155a72971a9341f35ecaaf7c35190b2fd992f043ef590c5795`

official test profile skip_bbsplit=false, adapter skip_bbsplit=true

| Arm | Status | Seconds |
|---|---|---:|
| platform | not_run | — |
| native | not_run | — |

| Measurement | Platform | Native | Comparison |
|---|---|---|---|

## Thresholds

```json
{
  "counts_absolute_max": 0.01,
  "counts_relative_max": 0.0001,
  "coverage_min": 0.999,
  "frip_relative_max": 1e-06,
  "integer_difference_max": 0,
  "jaccard_min": 0.999,
  "mapped_difference_max": 0,
  "multiqc_relative_max": 0.0001,
  "near_zero_max": 1
}
```

## Parameters

```json
{
  "aligner": "star_salmon",
  "execution_mode": "standard-v1",
  "profile": "test",
  "pseudo_aligner": "salmon",
  "skip_bbsplit": false,
  "test_config_sha256": "d301e3fef63eff53d7dbf58727d472c234e0515da925a95a344404575845c1a4",
  "umitools_bc_pattern": "NNNN"
}
```

## Resources

```json
{
  "cpus": 12,
  "memory": "64.GB",
  "time": "12.h"
}
```

## Software

```json
{
  "commit": "e7ca46272c8f9d5ceee3f71759f4ba551d3217a4",
  "container_lock_sha256": "3452681794b267d22bd96b6c5cec2523c3ed14222c3ce99f572a1b78e341c191",
  "lock_files": {
    "src/encode_pipeline/contracts/nfcore_rnaseq/container-inventory-3.26.0.json": "3cae9f36c2b872958dd82b2233cc178aa53fe7ab6111f7bdb0346f8e2bbbe9cf",
    "src/encode_pipeline/contracts/nfcore_rnaseq/runtime-identity-3.26.0.json": "62cf06b9612239cd799bb458135194206b3a76ca0209fb9dd6ad56e35ac3bcee",
    "workflow/envs/align.lock": "109d95ac0fd784dd99ff6968e5bb7f9a07e6a8f1c7c2bae9bdb497ae256df60d",
    "workflow/envs/chipseq.lock": "9850154bf27e73c8ef0a52ffe68d4b9b2e4f9e9cdadbdb9b831b97ada252ab4a",
    "workflow/envs/ci-conda.lock": "04d9344a0ad7835019e951bfbe2cde9416d86aca4eb043bb5577973cf111b067",
    "workflow/envs/ci-fast.lock": "83a226d92dcc363d05ab516408c0945591fd56dd7fff895efe200da70339bb91",
    "workflow/envs/ci-lint.lock": "64c37abf116e46547491ce923d69302b4ee6b816f59abad65484a046639f76b8",
    "workflow/envs/deeptools.lock": "5903d5e90b1c3306990a6d1fac8a9cd028f3c9075089082396cb4d2fc45bce74",
    "workflow/envs/duplicate.lock": "deea1bd69ee2da52322a4fc9c8008d1c0b0595ed49554e0be29d66d73480a5d4",
    "workflow/envs/fastqc.lock": "3bbe95d39317180f6d6bae77670a42863cf526fe608091dfec4085d9b344e215",
    "workflow/envs/idr.lock": "9d83369d783d32ba29ff7eb1903d021e6089e2f5ef26c901987738935f28a62f",
    "workflow/envs/macs3.lock": "b2961feb01b1d6ab544d37289579b069b522c42f7045615235fec8328edba065",
    "workflow/envs/multiqc.lock": "62279fa610fc8d801b8ffa0f84bf4defd6d1c1d2cc2ff8ac86479ce92aefe979",
    "workflow/envs/phantompeakqualtools.lock": "456a2fd64bf3e187b72783bd7ccc15b77355b09e3ed89a2c498c00b95a203927",
    "workflow/envs/picard.lock": "e0943b1b7ee75c973f2e14a1c12ffd5bcbb35fe795168dd921475cf7d5ab7583",
    "workflow/envs/preseq.lock": "4e0118e8dd9680c9f6f5d25f4844df11883a1a341ed486c93a8e52defe06743d",
    "workflow/envs/python.lock": "afdd0087e5bbe3638f64066bd846f1898bd54fe92d601ffb013bca997dc6be51",
    "workflow/envs/runner.lock": "96f6c0788861f724343858c87e659f8deed82023fc64a13c52c197d38e9207c9",
    "workflow/envs/samtools.lock": "e8a18e683a8ffbbc4de677e389762adbda4de2f86ae0dab531aa0d645e5b2410",
    "workflow/envs/seacr.lock": "23a35f6d707b5e0e0bd72ef42b8001b1d75f89b2be96b72ba8f3e15c69e1cbb4",
    "workflow/envs/trim.lock": "d914440edb9bf3f18599ce89f3b80593f177e5ec6b4719bbb25dbf9eedff30d8",
    "workflow/envs/ucsc.lock": "f1ef8c77a71f3123ef5b871948b99a64a6bc897c124756781b9c42e1f9a5d329"
  },
  "nextflow": "25.04.3",
  "nf_core_rnaseq": "3.26.0",
  "workflow_baseline": "6bd506924a4feb5f1298df52c58bacb8092e1e50"
}
```
