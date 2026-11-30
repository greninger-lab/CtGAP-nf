/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    EXTRACT_CHLAMYDIALES - Extract Chlamydiales reads using KrakenTools
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Equivalent to Snakemake rule: extract_chlamydiales_reads (2-scrub_hocort.smk)
    Extracts reads classified as Chlamydiales (taxid 51291) + children + parents.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process EXTRACT_CHLAMYDIALES {
    tag "${sample_id}"
    label 'process_low'

    container "quay.io/jefffurlong/krakentools"

    publishDir "${params.outdir}/${sample_id}/scrub", mode: 'copy', pattern: '*_trim_scrub_R{1,2}.fastq.gz'
    publishDir "${params.outdir}/status",             mode: 'copy', pattern: '*.status.txt'

    input:
    tuple val(sample_id), path(r1), path(r2), path(k2_output), path(k2_report)

    output:
    tuple val(sample_id), path("${sample_id}_trim_scrub_R1.fastq.gz"), path("${sample_id}_trim_scrub_R2.fastq.gz"), emit: reads
    path "scrub.${sample_id}.status.txt",                                                                            emit: status
    tuple val(sample_id), path("${sample_id}.scrub_counts.tsv"), emit: counts

    script:
    """
    tmp1=\$(mktemp)
    tmp2=\$(mktemp)

    # With no classification records there are no reads to extract. KrakenTools
    # rejects empty FASTQ inputs, so retain the empty temporary files in this case.
    if [ -s ${k2_output} ]; then
        python3 /usr/share/KrakenTools/extract_kraken_reads.py \\
            -k ${k2_output} \\
            --report ${k2_report} \\
            -s ${r1} -s2 ${r2} \\
            -o "\$tmp1" -o2 "\$tmp2" \\
            -t ${params.chlamydiales_taxid} \\
            --include-children \\
            --include-parents \\
            --fastq-output
    fi

    awk 'END {print "r1_reads\\tr2_reads"; printf "%.0f\\n", NR/4}' "\$tmp1" > r1.count
    awk 'END {printf "%.0f\\n", NR/4}' "\$tmp2" > r2.count
    { head -1 r1.count; paste <(tail -1 r1.count) r2.count; } > ${sample_id}.scrub_counts.tsv

    gzip -c "\$tmp1" > ${sample_id}_trim_scrub_R1.fastq.gz
    gzip -c "\$tmp2" > ${sample_id}_trim_scrub_R2.fastq.gz
    rm -f "\$tmp1" "\$tmp2"

    touch scrub.${sample_id}.status.txt
    """
}
