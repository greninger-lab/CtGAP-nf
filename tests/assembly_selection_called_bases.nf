nextflow.enable.dsl = 2
params.outdir = 'assembly-selection-called-test-output'
params.ct_reference_size = 1000
params.quast_min_contig = 500
params.min_final_called_fraction = 0.8

include { SELECT_BEST_ASSEMBLY } from '../modules/local/select_best'

process GENERATE {
    input:
    val sample_id
    output:
    tuple val(sample_id), path('denovo.fasta'), path('reference.fasta'), path('denovo.tsv'), path('reference.tsv')
    script:
    """
    python3 - <<'PY'
    from pathlib import Path
    # Both QUAST scaffold lengths look complete; only one has enough called DNA.
    for method in ('denovo', 'reference'):
        incomplete = ('${sample_id}' == 'reference_wins' and method == 'denovo') or ('${sample_id}' == 'denovo_wins' and method == 'reference')
        sequence = 'A' * 100 + 'N' * 900 if incomplete else 'A' * 1000
        Path(f'{method}.fasta').write_text(f'>{method}\\n{sequence}\\n')
        Path(f'{method}.tsv').write_text('Assembly\\ttest\\nN50\\t1000\\n# contigs\\t1\\nTotal length\\t1000\\nGC (%)\\t41\\n')
    PY
    """
}

workflow {
    GENERATE(Channel.of('reference_wins', 'denovo_wins', 'tie'))
    SELECT_BEST_ASSEMBLY(GENERATE.out)
    SELECT_BEST_ASSEMBLY.out.method.map { method ->
        def sample = method.name.replace('.method.txt', '')
        assert method.text.trim() == (sample == 'reference_wins' ? 'reference-denovo' : 'denovo')
        sample
    }.toList().map { samples ->
        assert samples.sort() == ['denovo_wins', 'reference_wins', 'tie']
        'PASS: called sequence outranks N-padded scaffold length; ties favor de novo'
    }.view()
}
