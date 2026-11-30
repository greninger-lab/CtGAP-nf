nextflow.enable.dsl = 2
params.outdir = 'sample-summary-test-output'
params.all_rejected = false
params.chlamydiales_taxid = 51291
params.annotation_min_coverage = 80
params.ct_reference_size = 1000

include { SUMMARY_CSV; BATCH_SUMMARY } from '../modules/local/reports'
include { EXTRACT_CHLAMYDIALES } from '../modules/local/extract_chlamydiales'
include { CHECK_ANNOTATION_COVERAGE } from '../modules/local/annotate'

process FIXTURES {
    input:
    val sample
    output:
    tuple val(sample), path('trim.json'), path('denovo/flagstat.txt'), path('ref/flagstat.txt'),
        path('final.tsv'), path('quast.tsv'), path('gate.tsv'), emit: metrics
    tuple val(sample), path('r1.fastq.gz'), path('r2.fastq.gz'), path('kraken.out'), path('kraken.report'), emit: extraction
    script:
    """
    python3 - <<'PY'
    import gzip, json
    from pathlib import Path
    sample = '${sample}'
    passed = sample != 'CHIR_019' and '${params.all_rejected}' != 'true'
    length = {'CHIR_019': 50, 'CHIR_019C': 1000, 'CHIR_019SPNT': 900}[sample]
    Path('trim.json').write_text(json.dumps({'summary': {'before_filtering': {'total_reads': length * 2}, 'after_filtering': {'total_reads': length}}}))
    for directory, count in [('denovo', 10), ('ref', 20)]:
        Path(directory).mkdir()
        Path(directory, 'flagstat.txt').write_text(f'{count} + 0 primary mapped (90%)\\n')
    Path('final.tsv').write_text('sample\\tstatus\\treason\\ttotal_bases\\ttotal_contigs\\tcalled_bases\\teligible_called_bases\\tn_percent\\tcalled_genome_fraction\\n'
        + f'{sample}\\t{"PASS" if passed else "SKIPPED"}\\t{"PASS" if passed else "LOW_CALLED_GENOME_FRACTION"}\\t{length}\\t1\\t{length}\\t{length}\\t0\\t{length / 1000}\\n')
    Path('quast.tsv').write_text(f'Total length\\t{length}\\n# contigs\\t1\\nN50\\t{length}\\n')
    Path('gate.tsv').write_text(f'sample\\tassembly_path\\tstatus\\treason\\n{sample}\\tdenovo\\tSKIPPED\\tNO_READ_PAIRS\\n')
    for mate in ('r1', 'r2'):
        with gzip.open(f'{mate}.fastq.gz', 'wt') as handle:
            pass
    Path('kraken.out').touch()
    Path('kraken.report').touch()
    PY
    """
}

workflow {
    samples = ['CHIR_019', 'CHIR_019C', 'CHIR_019SPNT']
    FIXTURES(Channel.fromList(samples))
    EXTRACT_CHLAMYDIALES(FIXTURES.out.extraction)
    CHECK_ANNOTATION_COVERAGE(FIXTURES.out.metrics.map { id, trim, d, r, final_check, quast, gate -> tuple(id, quast) })
    base = FIXTURES.out.metrics.flatMap { id, trim, d, r, final_check, quast, gate ->
        def rows = [tuple(id, 'trim', trim), tuple(id, 'denovo_flagstat', d), tuple(id, 'ref_flagstat', r)]
        if (params.all_rejected) {
            rows << tuple(id, 'gate', gate)
        } else {
            rows << tuple(id, 'final', final_check)
            if (id != 'CHIR_019') rows << tuple(id, 'quast', quast)
        }
        rows
    }
    bundle = base.mix(EXTRACT_CHLAMYDIALES.out.counts.map { id, f -> tuple(id, 'scrub', f) })
        .mix(CHECK_ANNOTATION_COVERAGE.out.metrics.map { id, f -> tuple(id, 'annotation_check', f) })
        .collect(flat: false).map { records ->
            tuple(records.collect { [sample: it[0], kind: it[1]] }, records.collect { it[2] })
        }
    helper = Channel.value(file("${projectDir}/../bin/create_sample_summary.py"))
    SUMMARY_CSV(Channel.value(samples), bundle, helper, [mode: 'denovo', annotation_enabled: true])
    BATCH_SUMMARY(SUMMARY_CSV.out.csv, helper)
    SUMMARY_CSV.out.csv.map { f ->
        def lines = f.readLines()
        def fields = lines[0].split(',')
        def rows = lines.drop(1).collectEntries { line ->
            def values = line.split(',', -1)
            def row = [fields.toList(), values.toList()].transpose().collectEntries { k, v -> [k, v] }
            [(row.sample): row]
        }
        assert rows.keySet().sort() == samples.sort()
        rows.each { id, row ->
            assert row.scrubbed_reads == '0'
            assert row.denovo_refset_mapped_reads == '10'
            assert row.ref_mapped_reads == '20'
        }
        if (params.all_rejected) {
            assert rows.values().every { it.qc_status == 'SKIPPED' && it.qc_reason.contains('NO_READ_PAIRS') }
        } else {
            assert rows.CHIR_019.qc_status == 'SKIPPED'
            assert rows.CHIR_019C.total_length == '1000'
            assert rows.CHIR_019SPNT.total_length == '900'
            assert rows.CHIR_019C.annotation_status == 'NOT_COMPLETED'
            assert rows.CHIR_019.annotation_status == 'SKIPPED_COVERAGE'
        }
        'PASS: all-input sample summary, exact IDs, collision-safe staging and measured zero counts'
    }.view()
    BATCH_SUMMARY.out.report.map { f ->
        assert f.text.contains('Total input samples: 3')
        'PASS: batch summary includes skipped samples'
    }.view()
}
