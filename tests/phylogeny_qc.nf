nextflow.enable.dsl = 2
params.phylogeny_min_called_fraction = 0.8
params.outdir = 'phylogeny-qc-test-output'
params.organism = 'ct'
params.too_few = false

include { PREPARE_PHYLOGENY_ALIGNMENT; IQTREE } from '../modules/local/phylogeny'

process GENERATE {
    output:
    path 'ska_alignment.fasta'
    script:
    def count = params.too_few ? 3 : 4
    """
    python3 - <<'PY'
    import random
    from pathlib import Path
    rng = random.Random(42)
    ancestor = ''.join(rng.choice('ACGT') for _ in range(1000))
    records = [('CHIR_022', 'N' * 1000), ('all_gaps', '-' * 1000)]
    for i in range(${count}):
        sequence = ''.join(rng.choice('ACGT'.replace(base,'')) if rng.random() < 0.08 else base for base in ancestor)
        records.append((f'sample{i}', sequence))
    if ${count} == 4:
        records.append(('sparse', ancestor[:100] + 'N' * 900))
    Path('ska_alignment.fasta').write_text(''.join(f'>{name}\\n{sequence}\\n' for name,sequence in records))
    PY
    """
}

workflow {
    GENERATE()
    PREPARE_PHYLOGENY_ALIGNMENT(GENERATE.out, Channel.value(file("${projectDir}/../bin/prepare_phylogeny_alignment.py", checkIfExists: true)))
    PREPARE_PHYLOGENY_ALIGNMENT.out.metrics.map { metrics ->
        assert metrics.text.contains('CHIR_022\t1000\t0\t0.0\tEXCLUDED_NO_CALLED_BASES')
        assert metrics.text.contains('all_gaps\t1000\t0\t0.0\tEXCLUDED_NO_CALLED_BASES')
        if (!params.too_few) {
            assert metrics.text.contains('sparse\t1000\t100\t10.0\tEXCLUDED_LOW_CALLED_FRACTION')
        }
        'PASS: no-data samples are excluded and sparse samples are excluded and reported'
    }.view()
    IQTREE(PREPARE_PHYLOGENY_ALIGNMENT.out.alignment)
    IQTREE.out.tree.map { tree ->
        if (params.too_few) {
            assert tree.text.trim() == '(no_tree)'
        } else {
            assert !tree.text.contains('CHIR_022')
            assert !tree.text.contains('all_gaps')
            assert !tree.text.contains('sparse')
            (0..3).each { assert tree.text.contains("sample${it}") }
        }
        'PASS: supported tree uses retained taxa, or skips when fewer than four remain'
    }.view()
}
