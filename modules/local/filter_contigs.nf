/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FILTER_ASSEMBLY_CONTIGS - Remove non-Ct contigs via minimap2 alignment
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Equivalent to Snakemake rules: filter_assembly_contigs + apply_filtered_assembly
    (6b-filter-contigs.smk)

    Aligns contigs to Ct reference, keeps those with sufficient identity/coverage.
    Outputs the filtered assembly (replacing original) plus a backup and report.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

/*
 * Step 1: Index assembly with samtools faidx
 */
process FILTER_INDEX_ASSEMBLY {
    tag "${sample_id}"
    label 'process_low'

    container "quay.io/biocontainers/samtools:1.24--h9dcdb79_1"    

    input:
    tuple val(sample_id), path(assembly)

    output:
    tuple val(sample_id), path(assembly), path("${assembly}.fai"), emit: indexed

    script:
    """
    samtools faidx ${assembly}
    """
}

/*
 * Step 2: Align contigs to Ct reference with minimap2
 */
process FILTER_MINIMAP2_ALIGN {
    tag "${sample_id}"
    label 'process_low'

    container "quay.io/biocontainers/minimap2:2.31--h118bc1c_0"

    input:
    tuple val(sample_id), path(assembly), path(fai)

    output:
    tuple val(sample_id), path(assembly), path(fai), path("assembly.paf"), emit: aligned

    script:
    """
    minimap2 -c --cs=long --secondary=no -x asm5 -t ${task.cpus} ${params.ref_genome} ${assembly} > assembly.paf 2> minimap2.log
    """
}

/*
 * Step 3: Filter contigs based on PAF alignment and generate report
 */
process FILTER_APPLY_CONTIGS {
    tag "${sample_id}"
    label 'process_low'

    container "quay.io/biocontainers/pandas:2.2.1"

    publishDir "${params.outdir}/${sample_id}/best", mode: 'copy', pattern: '*.assembly.*.fasta'
    publishDir "${params.outdir}/${sample_id}/best", mode: 'copy', pattern: '*.filter_report.txt'

    input:
    tuple val(sample_id), path(assembly), path(fai), path(paf)
    path filter_script

    output:
    tuple val(sample_id), path("${sample_id}.assembly.filtered.fasta"), emit: assembly
    path "${sample_id}.assembly.unfiltered.fasta", emit: backup
    path "${sample_id}.filter_report.txt", emit: report

    script:
    """
    python3 '${filter_script}' \\
        --sample '${sample_id}' --assembly '${assembly}' --paf '${paf}' \\
        --reference '${params.ref_genome}' \\
        --min-identity ${params.filter_min_identity} \\
        --min-coverage ${params.filter_min_coverage} \\
        --minimum-length ${params.quast_min_contig} \\
        --min-retained-fraction ${params.filter_min_retained_fraction} \\
        --filtered '${sample_id}.assembly.filtered.fasta' \\
        --backup '${sample_id}.assembly.unfiltered.fasta' \\
        --report '${sample_id}.filter_report.txt'
    """
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FILTER_SUMMARY - Summarize filtering across all samples
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Equivalent to Snakemake rule: filter_summary (6b-filter-contigs.smk)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

process FILTER_SUMMARY {
    tag "all_samples"
    label 'process_low'

    container "quay.io/biocontainers/pandas:2.2.1"

    publishDir "${params.outdir}/reports", mode: 'copy'

    input:
    path ('reports/*')

    output:
    path "assembly_filter_summary.tsv", emit: summary

    script:
    """
    echo -e "sample\\toriginal_bp\\tfiltered_bp\\tremoved_bp\\ttotal_contigs\\tkept_contigs\\tretained_called_fraction\\toutcome" > assembly_filter_summary.tsv

    for report in reports/*; do
        sample=\$(grep "^Sample:" "\$report" | head -1 | awk '{print \$2}')
        if [ -z "\$sample" ]; then
            sample=\$(basename "\$report" .txt)
            sample=\${sample%%.filter_report}
        fi
        original=\$(grep "^Original size:" "\$report" | head -1 | awk '{print \$3}')
        filtered=\$(grep "^Filtered size:" "\$report" | head -1 | awk '{print \$3}')
        removed_bp=\$(grep "^Removed:" "\$report" | head -1 | awk '{print \$2}')
        total=\$(grep "^Total contigs:" "\$report" | head -1 | awk '{print \$3}')
        kept=\$(grep "^Kept contigs:" "\$report" | head -1 | awk '{print \$3}')
        retained=\$(grep "^Retained called fraction:" "\$report" | head -1 | awk '{print \$4}')
        outcome=\$(grep "^Outcome:" "\$report" | head -1 | awk '{print \$2}')
        echo -e "\${sample:-NA}\\t\${original:-NA}\\t\${filtered:-NA}\\t\${removed_bp:-NA}\\t\${total:-NA}\\t\${kept:-NA}\\t\${retained:-NA}\\t\${outcome:-NA}" >> assembly_filter_summary.tsv
    done

    sort -t\$'\\t' -k1,1 -o assembly_filter_summary.tsv <(head -1 assembly_filter_summary.tsv) <(tail -n +2 assembly_filter_summary.tsv | sort -t\$'\\t' -k1,1)
    """
}
