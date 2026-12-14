// Test doubles only. All numbers are marker counts or arithmetic on token ordinals.
process CUSTOM_TX2GENE {
    input:
    path first
    path second
    output:
    path 'star_salmon/salmon.merged.tx2gene.tsv'
    script:
    """
    test "\$(cat $first)" = 'Synthetic fasta identity fixture only.'
    test "\$(cat $second)" = 'Synthetic gtf identity fixture only.'
    mkdir -p star_salmon
    printf 'transcript_id\tgene_id\nT1\tG1\nT2\tG1\n' > star_salmon/salmon.merged.tx2gene.tsv
    """
}

process RSEQC_TIN {
    tag "$sample"
    input:
    tuple val(sample), val(lanes), path(reads, stageAs: 'marker??/*')
    output:
    path "star_salmon/rseqc/tin/${sample}.summary.txt"
    script:
    def n = sample.substring(1).toInteger()
    """
    markers=\$(gzip -cd marker*/* | grep -c '^synthetic ')
    mkdir -p star_salmon/rseqc/tin
    {
      printf 'Bam_file\\tTIN(mean)\\tTIN(median)\\tTIN(stdev)\\n'
      printf '%s\\t%s\\t%s\\t%s\\n' '${sample}.bam' '${10*n+lanes}' '${10*n}.5' "\$markers"
    } > star_salmon/rseqc/tin/${sample}.summary.txt
    """
}

process MULTIQC {
    input:
    path parts, stageAs: 'parts/*'
    output:
    path 'multiqc/star_salmon/multiqc_report_data/multiqc_rseqc_tin.txt'
    script:
    """
    mkdir -p multiqc/star_salmon/multiqc_report_data
    {
      printf 'Sample\\tTIN(mean)\\tTIN(median)\\tTIN(stdev)\\n'
      awk -F '\\t' 'FNR==2 { sub(/[.]bam/,"",\$1); print \$1,\$2,\$3,\$4 }' OFS='\\t' parts/* | LC_ALL=C sort -r
    } > multiqc/star_salmon/multiqc_report_data/multiqc_rseqc_tin.txt
    """
}

workflow {
    CUSTOM_TX2GENE(file(params.fasta), file(params.gtf))
    rows = Channel.fromPath(params.input).splitCsv(header:true)
        .map { r -> tuple(r.sample, [r.fastq_1,r.fastq_2].findAll{ it }.collect{ file(it) }) }
        .groupTuple()
        .map { sample, lanes -> tuple(sample, lanes.size(), lanes.flatten()) }
    RSEQC_TIN(rows)
    MULTIQC(RSEQC_TIN.out.collect())
}
