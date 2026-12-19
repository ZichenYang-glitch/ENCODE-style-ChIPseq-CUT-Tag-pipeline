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


rule marker:
    output: f"{root}/{{sample}}/05_qc/{{sample}}.mito_fraction.tsv"
    wildcard_constraints: sample="|".join(row["sample"] for row in samples)
    shell:
        r"""
        printf 'schema_version\tsample\torganelle_reads\ttotal_mapped_reads\tfraction\tmode\tstatus\tinput_stage\tmatched_contigs\torganelle_chroms_explicit\n2\t%s\t2\t20\t0.100000\texclude\tok\tpre_duplicate_mapq_bam\tchrM\tfalse\n' {wildcards.sample:q} > {output:q}
        """
