# Replace only the external checkout's producer. A default invocation or
# a request for result_manifest (which would run the whole DAG) must fail.
import csv
import os
from pathlib import Path

case_dir = Path(workflow.basedir).parents[1]
assert os.environ["PATH"].split(os.pathsep)[:2] == [str(case_dir / name) for name in ("first bin", "second bin")]

with open(config["samples"], newline="") as stream:
    samples = list(csv.DictReader(stream, delimiter="\t"))
for row in samples:
    for key in ("fastq_1", "fastq_2"):
        if row[key]:
            assert Path(row[key]).read_text().startswith("Synthetic identifier only:")
    assert Path(row["bowtie2_index"] + ".1.bt2").read_text().startswith("Synthetic identifier only:")

root = config["outdir"]
if config["blacklist_mode"] == "analysis":
    root += "/analysis_filtered"


rule unexpected:
    shell: "exit 1"


rule track:
    output: f"{root}/{{sample}}/03_bigwig/{{sample}}.CPM.bw"
    shell: "printf %s {wildcards.sample:q} > {output:q}"


rule summary:
    output: f"{root}/{{sample}}/01_qc/{{sample}}.qc_summary.tsv"
    run:
        import sys
        sys.path.insert(0, str(Path(workflow.basedir).parent / "scripts"))
        from qc_common import FRAGMENT_QC_V2_COLUMNS, SAMPLE_QC_V2_COLUMNS, write_exact_tsv
        s = wildcards.sample
        owner = next(r for r in samples if r["sample"] == s)
        assert owner["role"] != "control"
        folder = Path(root) / s / "04_peaks" / s
        folder.mkdir(parents=True)
        mode = config["blacklist_mode"]
        suffix = owner["peak_mode"] + "Peak"
        peak = folder / f"{s}_peaks.{suffix}"
        peak.write_text("toy\t0\t4\n")
        if mode == "analysis":
            peak = folder.with_name(s + "_blacklist_filtered") / f"{s}_peaks.blacklist_filtered.{suffix}"
            peak.parent.mkdir()
            peak.touch()
        row = dict(owner, schema_version="2", peaks=str(peak), blacklist="/private/list.bed",
                   analysis_bam=f"{root}/{s}/02_align/{s}.analysis.bam", analysis_input_stage="analysis_bam",
                   control_type="control_sample" if owner["control_sample"] else "none",
                   duplicate_analysis="exclude", blacklist_mode=mode,
                   raw_peak_count="1", delivered_peak_count="0" if mode == "analysis" else "1",
                   total_reads="2", reads_in_peaks="0", frip="0.000000")
        fault = case_dir / "fault"
        row["blacklist_applied"] = str(mode == "analysis").lower()
        if owner["assay"] == "cuttag":
            frag = dict(row, input_stage="analysis_bam", status="ok", fragment_count="1")
            if fault.exists() and fault.read_text() == "fragment":
                frag["sample"] = "s000002"
            write_exact_tsv(f"{root}/{s}/01_qc/{s}.cuttag_fragment_size.tsv", FRAGMENT_QC_V2_COLUMNS, frag)
        if fault.exists() and fault.read_text() != "fragment" and not fault.read_text().startswith("idr"):
            field = fault.read_text()
            if field == "missing":
                peak.unlink()
            else:
                row[field] = {"sample": "s000002", "delivered_peak_count": "0",
                              "peaks": "native/analysis_filtered/other.narrowPeak"}[field]
        if mode == "copies":
            row.update(total_reads="0", frip="NA")
        write_exact_tsv(output[0], SAMPLE_QC_V2_COLUMNS, row)


rule replicate_outputs:
    output:
        summary=f"{root}/experiments/E1/06_idr/final/reproducibility_summary.tsv",
        cons=f"{root}/experiments/E1/06_idr/final/conservative.narrowPeak",
        opt=f"{root}/experiments/E1/06_idr/final/optimal.narrowPeak"
    run:
        assert config["chipseq_idr"] and config["replicate_analysis"]
        base = Path(output.summary).parents[1]
        fault = case_dir / "fault"
        error = fault.read_text() if fault.exists() else ""
        # The last peak overlaps toy.bed. Nt=2 and Np=1 before filtering.
        kept, dropped = "toy\t0\t4\n", "toy\t21\t22\n"
        for rel, body in {
            "true_replicates/idr": kept + dropped,
            "pooled_pseudoreplicates/idr": dropped,
            "self_pseudoreplicates/biorep1.idr": kept,
            "self_pseudoreplicates/biorep2.idr": dropped,
        }.items():
            if error == "idr_missing" and rel.startswith("true_"):
                continue
            path = base / (rel + ".thresholded.narrowPeak")
            path.parent.mkdir(exist_ok=True)
            path.write_text(body)
        Path(output.cons).write_text(kept)
        Path(output.opt).touch()
        exp = "E2" if error == "idr_owner" else "E1"
        nt = "1" if error == "idr_count" else "2"
        Path(output.summary).write_text(
            "experiment\ttrue_peaks(Nt)\tpooled_peaks(Np)\tself1_peaks(N1)\tself2_peaks(N2)\t"
            "rescue_ratio\tself_consistency_ratio\treproducibility_status\n"
            f"{exp}\t{nt}\t1\t1\t1\t2.000\t1.000\tfail\n")


rule marker:
    output: f"{root}/{{sample}}/05_qc/{{sample}}.mito_fraction.tsv"
    wildcard_constraints: sample="|".join(row["sample"] for row in samples)
    shell:
        r"""
        printf 'schema_version\tsample\torganelle_reads\ttotal_mapped_reads\tfraction\tmode\tstatus\tinput_stage\tmatched_contigs\torganelle_chroms_explicit\n2\t%s\t2\t20\t0.100000\texclude\tok\tpre_duplicate_mapq_bam\tchrM\tfalse\n' {wildcards.sample:q} > {output:q}
        """
