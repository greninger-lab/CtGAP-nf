/* Map the cleaned read pairs to all sequences exported by Bakta. */
process ANNOTATION_BOWTIE_ALIGN {
    tag "${sample_id}"
    label 'process_medium'
    container "quay.io/biocontainers/bowtie2:2.5.5--h63e9258_1"

    input:
    tuple val(sample_id), path(reference), path(r1), path(r2)

    output:
    tuple val(sample_id), path("${sample_id}.annotation.sam"), emit: aligned

    script:
    """
    bowtie2-build --threads ${task.cpus} '${reference}' annotation > bowtie2-build.log 2>&1
    bowtie2 \\
        -x annotation \\
        -1 '${r1}' -2 '${r2}' \\
        --threads ${task.cpus} \\
        -S '${sample_id}.annotation.sam' \\
        2> bowtie2.log
    """
}

process ANNOTATION_SAMTOOLS_SORT {
    tag "${sample_id}"
    label 'process_medium'
    container "quay.io/biocontainers/samtools:1.24--h9dcdb79_1"

    publishDir "${params.outdir}/${sample_id}/annotation", mode: 'copy'

    input:
    tuple val(sample_id), path(sam)

    output:
    tuple val(sample_id), path("${sample_id}.sorted.bam"), path("${sample_id}.sorted.bam.bai"), emit: bam

    script:
    """
    samtools sort -@ ${task.cpus} -o '${sample_id}.sorted.bam' '${sam}'
    samtools index -@ ${task.cpus} '${sample_id}.sorted.bam'
    samtools quickcheck '${sample_id}.sorted.bam'
    """
}
