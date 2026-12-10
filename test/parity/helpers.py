def put(path, content):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content)
    return path


def make_outputs(root, case):
    if case["workflow"] == "bulk-rnaseq":
        samples = sorted({s["sample"] for s in case["samples"]})
        put(
            root / "star_salmon/salmon.merged.gene_counts.tsv",
            "gene_id\t"
            + "\t".join(samples)
            + "\ng.1\t"
            + "\t".join(["1.5"] * len(samples))
            + "\n",
        )
        for key, columns in {
            "star": ["uniquely_mapped_percent"],
            "picard_dups": ["PERCENT_DUPLICATION"],
            "rseqc_infer_experiment": ["pe_sense", "pe_antisense", "failed"],
        }.items():
            put(
                root / f"multiqc/star_salmon/multiqc_report_data/multiqc_{key}.txt",
                "Sample\t"
                + "\t".join(columns)
                + "\n"
                + "".join(
                    s + "\t" + "\t".join(["0.5"] * len(columns)) + "\n" for s in samples
                ),
            )
        return
    analysis = root / "analysis_filtered"
    exp = analysis / "experiments/ENCSR000DRZ"
    bed = "chr1\t0\t8\n"
    put(
        exp
        / "04_peaks/pooled/ENCSR000DRZ_pooled_peaks/ENCSR000DRZ_pooled_peaks.narrowPeak",
        bed,
    )
    for stage in ["conservative", "optimal"]:
        put(exp / f"06_idr/final/{stage}.narrowPeak", bed)
    samples = [r["sample"] for r in case["samples"]]
    for key, col in [
        ("bowtie2", "overall_alignment_rate"),
        ("picard_dups", "PERCENT_DUPLICATION"),
    ]:
        put(
            analysis / f"multiqc/multiqc_report_data/multiqc_{key}.txt",
            f"Sample\t{col}\n" + "".join(s + "\t0.5\n" for s in samples),
        )
    for row in case["samples"]:
        s = row["sample"]
        put(root / f"{s}/01_qc/{s}.flagstat.txt", "500 + 0 mapped (100.00% : N/A)\n")
        if row["role"] == "treatment":
            put(analysis / f"{s}/04_peaks/{s}/{s}_peaks.narrowPeak", bed)
            put(
                analysis / f"{s}/01_qc/{s}.frip.tsv",
                f"sample\treads_in_peaks\ttotal_reads\n{s}\t5\t500\n",
            )
