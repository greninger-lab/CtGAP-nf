nextflow.enable.dsl = 2
params.ct_reference_size = 1000
params.min_final_called_fraction = 0.8
params.filter_min_retained_fraction = 0.8
params.outdir = 'contig-filter-test-output'
params.filter_min_identity = 90
params.filter_min_coverage = 50
params.quast_min_contig = 500
params.ref_genome = 'synthetic-reference'

include { FILTER_APPLY_CONTIGS; FILTER_SUMMARY } from '../modules/local/filter_contigs'
include { CHECK_FINAL_ASSEMBLY } from '../modules/local/final_assembly_check'

process GENERATE {
    input:
    val sample_id
    output:
    tuple val(sample_id), path('assembly.fasta'), path('assembly.fasta.fai'), path('assembly.paf')
    script:
    def matches = sample_id == 'fallback' ? 895 : 990
    """
    python3 - <<'PY'
    from pathlib import Path
    Path('assembly.fasta').write_text('>genome\\n' + 'A' * 1000 + '\\n>tiny\\n' + 'A' * 200 + '\\n>other\\n' + 'C' * 600 + '\\n')
    Path('assembly.fasta.fai').write_text('genome\\t1000\\n')
    Path('assembly.paf').write_text(
        'genome\\t1000\\t0\\t1000\\t+\\tref\\t1000\\t0\\t1000\\t${matches}\\t1000\\t60\\ttp:A:P\\tcg:Z:1000M\\tcs:Z::${matches}' + '*ca' * (1000-${matches}) + '\\n' +
        'tiny\\t200\\t0\\t200\\t+\\tref\\t1000\\t0\\t200\\t200\\t200\\t60\\ttp:A:P\\tcg:Z:200M\\tcs:Z::200\\n')
    PY
    """
}

workflow {
    GENERATE(Channel.of('fallback', 'filtered'))
    FILTER_APPLY_CONTIGS(GENERATE.out, Channel.value(file("${projectDir}/../bin/filter_assembly_contigs.py", checkIfExists: true)))
    FILTER_APPLY_CONTIGS.out.assembly.map { id, fasta ->
        assert fasta.text.contains('>genome')
        assert fasta.text.contains('>other') == (id == 'fallback')
        id
    }.toList().map { ids ->
        assert ids.sort() == ['fallback', 'filtered']
        'PASS: genome retained by corrected identity or explicit fallback'
    }.view()
    FILTER_SUMMARY(FILTER_APPLY_CONTIGS.out.report.collect())
    FILTER_SUMMARY.out.summary.map { summary ->
        assert summary.text.contains('fallback\t1800\t1800\t0\t3\t3')
        assert summary.text.contains('filtered\t1800\t1200\t600\t3\t2\t0.666667\tFILTERED_HIGH_SEQUENCE_LOSS')
        'PASS: summary counts match actual filtered and fallback outputs'
    }.view()
    CHECK_FINAL_ASSEMBLY(FILTER_APPLY_CONTIGS.out.assembly, Channel.value(file("${projectDir}/../bin/check_final_assembly.py", checkIfExists: true)))
    CHECK_FINAL_ASSEMBLY.out.decision.map { id, passes ->
        assert passes == 'true'
        id
    }.toList().map { ids ->
        assert ids.sort() == ['fallback', 'filtered']
        'PASS: both genomes pass final assembly QC'
    }.view()
}
