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

// Two tables from one task. The values identify the sample and its marker files.
process SALMON_QUANT {
    tag "$sample"
    input:
    tuple val(sample), val(lanes), path(reads, stageAs: 'marker??/*')
    output:
    path "star_salmon/${sample}/quant.sf"
    path "star_salmon/${sample}/quant.genes.sf"
    stdout emit: keyed_gene
    script:
    def n = sample.substring(1).toInteger()
    def dir = "star_salmon/${sample}"
    """
    markers=\$(gzip -cd marker*/* | grep -c '^synthetic ')
    mkdir -p $dir
    printf 'Name\\tLength\\tEffectiveLength\\tTPM\\tNumReads\\n' > $dir/quant.sf
    cp $dir/quant.sf $dir/quant.genes.sf
    printf 'T1\\t100\\t90\\t250000\\t${n}.25\\nT2\\t100\\t90\\t750000\\t%s.5\\n' "\$markers" >> $dir/quant.sf
    printf 'G1\\t100\\t90\\t1000000\\t%s.75\\n' "\$(( $n + markers ))" >> $dir/quant.genes.sf
    awk 'NR==2 {print "$sample", \$1, \$3, \$4, \$5}' OFS='\\t' $dir/quant.genes.sf
    """
}

// Carry the CSV token with each observation, regardless of task completion order.
process STAR_ALIGN {
    tag "$sample"
    input:
    val sample
    output:
    path "star_salmon/${sample}/mapping_counts.tsv"
    stdout emit: keyed_mapping
    script:
    def n = sample.substring(1).toInteger()
    """
    mkdir -p star_salmon/$sample
    printf 'uniquely_mapped\\tinput_reads\\n%d\\t40\\n' $n > star_salmon/$sample/mapping_counts.tsv
    printf '%s\\t%d\\t40\\n' '$sample' $n
    """
}

// A and B are both below 7.5%. This upstream double retains A but omits B.
// A single gene with all the abundance gives identical scaled and raw totals.
process TXIMETA_TXIMPORT {
    input:
    path genes
    output:
    path 'star_salmon/salmon.merged.gene_*.tsv'
    script:
    """
    mkdir -p star_salmon
    LC_ALL=C sort -r $genes | awk -F '\\t' '
      BEGIN { header = "gene_id\\tgene_name" }
      \$1 != "s000002" {
        header = header "\\t" \$1
        id = \$2 "\\tMarker"
        for (col=3; col<=5; col++) data[col] = data[col] "\\t" \$col
      }
      END {
        prefix = "star_salmon/salmon.merged.gene_"
        print header "\\n" id data[3] > (prefix "lengths.tsv")
        print header "\\n" id data[4] > (prefix "tpm.tsv")
        print header "\\n" id data[5] > (prefix "counts.tsv")
        print header "\\n" id data[5] > (prefix "counts_scaled.tsv")
        print header "\\n" id data[5] > (prefix "counts_length_scaled.tsv")
      }'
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
    path counts
    output:
    path 'multiqc/star_salmon/multiqc_report_data/multiqc_rseqc_tin.txt'
    path 'multiqc/star_salmon/multiqc_report_data/star_mapping.tsv'
    script:
    """
    mkdir -p multiqc/star_salmon/multiqc_report_data
    {
      printf 'Sample\\tTIN(mean)\\tTIN(median)\\tTIN(stdev)\\n'
      awk -F '\\t' 'FNR==2 { sub(/[.]bam/,"",\$1); print \$1,\$2,\$3,\$4 }' OFS='\\t' parts/* | LC_ALL=C sort -r
    } > multiqc/star_salmon/multiqc_report_data/multiqc_rseqc_tin.txt
    {
      printf 'Sample\\tMapped\\n'
      awk '{print \$1, 100 * \$2 / \$3}' OFS='\\t' $counts | LC_ALL=C sort
    } > multiqc/star_salmon/multiqc_report_data/star_mapping.tsv
    """
}

workflow {
    CUSTOM_TX2GENE(file(params.fasta), file(params.gtf))
    rows = Channel.fromPath(params.input).splitCsv(header:true)
        .map { r -> tuple(r.sample, [r.fastq_1,r.fastq_2].findAll{ it }.collect{ file(it) }) }
        .groupTuple()
        .map { sample, lanes -> tuple(sample, lanes.size(), lanes.flatten()) }
    SALMON_QUANT(rows)
    STAR_ALIGN(rows.map { sample, lanes, reads -> sample })
    RSEQC_TIN(rows)
    TXIMETA_TXIMPORT(SALMON_QUANT.out.keyed_gene.collectFile(name: 'genes.tsv'))
    MULTIQC(RSEQC_TIN.out.collect(), STAR_ALIGN.out.keyed_mapping.collectFile(name: 'counts.tsv'))
}
