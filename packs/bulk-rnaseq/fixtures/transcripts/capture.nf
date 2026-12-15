// Synthetic seven-row fixture only. Reuse the sample and QC doubles.
include { CUSTOM_TX2GENE; SALMON_QUANT; STAR_ALIGN; RSEQC_TIN; MULTIQC } from '../../../../cmd/helixweave/testdata/bulk-capture'

process TXIMETA_TXIMPORT {
    input:
    path genes
    path transcripts
    path annotation
    output:
    path 'star_salmon/salmon.merged.gene_*.tsv'
    path 'star_salmon/salmon.merged.transcript_*.tsv'
    script:
    """
    python3 - "$genes" "$transcripts" "$annotation" <<'PY'
    import csv
    import sys
    from pathlib import Path

    def rows(filename):
        return [line.split() for line in Path(filename).read_text().splitlines()]

    # Both inputs end in EffectiveLength, TPM and NumReads.
    gene = {(r[0], r[1]): r[-3:] for r in rows(sys.argv[1])}
    tx = {(r[0], r[1]): r[-3:] for r in rows(sys.argv[2])}
    annotations = rows(sys.argv[3])[1:]
    out = Path('star_salmon')
    out.mkdir()

    def write(name, header, features, values, field, order):
        columns = ['s%06d' % n for n in order]
        with (out / ('salmon.merged.' + name + '.tsv')).open('w') as f:
            table = csv.writer(f, delimiter='\\t', lineterminator='\\n')
            table.writerow(header + columns)
            for feature in features:
                table.writerow(feature + [values[s, feature[0]][field] for s in columns])

    # The one synthetic gene keeps the same marker counts in the scaled fixtures.
    for name, field in [('lengths', 0), ('tpm', 1), ('counts', 2), ('counts_scaled', 2), ('counts_length_scaled', 2)]:
        write('gene_' + name, ['gene_id', 'gene_name'], [['G1', 'Marker']], gene, field, [5, 4, 3, 1])

    # Deliberately vary membership and order independently across the three tables.
    write('transcript_counts', ['tx', 'gene_id'], annotations, tx, 2, [3, 1, 5, 4])
    write('transcript_tpm', ['tx', 'gene_id'], annotations, tx, 1, [4, 2, 3, 5, 1])
    write('transcript_lengths', ['tx', 'gene_id'], annotations, tx, 0, [5, 3, 2, 4])
    PY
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
    transcripts = SALMON_QUANT.out[0].collectFile(name: 'transcripts.tsv') { quant ->
        quant.readLines().drop(1).collect { line -> "${quant.parent.name}\t${line}\n" }.join()
    }
    TXIMETA_TXIMPORT(SALMON_QUANT.out.keyed_gene.collectFile(name: 'genes.tsv'), transcripts, CUSTOM_TX2GENE.out)
    MULTIQC(RSEQC_TIN.out.collect(), STAR_ALIGN.out.keyed_mapping.collectFile(name: 'counts.tsv'))
}
