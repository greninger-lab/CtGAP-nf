import csv
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

spec = importlib.util.spec_from_file_location('summary', Path(__file__).parents[1] / 'bin/create_sample_summary.py')
summary = importlib.util.module_from_spec(spec)
spec.loader.exec_module(summary)


class SampleSummaryTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.records = []

    def add(self, sample, kind, text):
        # Identical basenames in different directories model Nextflow's staging.
        directory = self.root / str(len(list(self.root.iterdir())))
        directory.mkdir()
        path = directory / 'report.txt'
        path.write_text(text)
        self.records.append(dict(sample=sample, kind=kind, path=str(path)))

    def final(self, sample, status='PASS', length=1000):
        self.add(sample, 'final',
                 'sample\tstatus\treason\ttotal_bases\ttotal_contigs\tcalled_bases\teligible_called_bases\tn_percent\tcalled_genome_fraction\n'
                 f'{sample}\t{status}\t{"PASS" if status == "PASS" else "LOW_CALLED_GENOME_FRACTION"}\t{length}\t1\t900\t900\t10\t0.9\n')

    def gate(self, sample, method, status='SKIPPED', reason='LOW_MAPPED_DEPTH'):
        self.add(sample, 'gate', f'sample\tassembly_path\tstatus\treason\n{sample}\t{method}\t{status}\t{reason}\n')

    def rows(self, samples, **kwargs):
        return {r['sample']: r for r in summary.build_rows(samples, self.records, **kwargs)}

    def test_prefix_samples_are_exact_and_missing_is_blank(self):
        self.add('CHIR_019C', 'quast', 'Total length\t1000\nN50\t900\n')
        self.add('CHIR_019SPNT', 'quast', 'Total length\t600\nN50\t300\n')
        rows = self.rows(['CHIR_019', 'CHIR_019C', 'CHIR_019SPNT'])
        self.assertEqual(rows['CHIR_019']['total_length'], '')
        self.assertEqual(rows['CHIR_019C']['total_length'], '1000')
        self.assertEqual(rows['CHIR_019SPNT']['total_length'], '600')
        self.assertEqual(rows['CHIR_019']['qc_status'], 'NOT_COMPLETED')

    def test_raw_trim_scrub_and_subsample_are_individual_reads(self):
        self.add('s', 'trim', json.dumps({'summary': {'before_filtering': {'total_reads': 100}, 'after_filtering': {'total_reads': 80}}}))
        self.add('s', 'scrub', 'r1_reads\tr2_reads\n15\t15\n')
        self.add('s', 'analysis', json.dumps({'summary': {'before_filtering': {'total_reads': 10}}}))
        row = self.rows(['s'])['s']
        self.assertEqual([row[f] for f in ('raw_reads', 'trimmed_reads', 'scrubbed_reads', 'analysis_reads')], [100, 80, 30, 10])

    def test_refset_total_and_best_reference_are_distinct(self):
        self.add('s', 'denovo_coverage', 'sample_name\t#rname\tnumreads\tcoverage\tmeandepth\ns\trefA\t50\t80\t9\ns\trefB\t100\t95\t4\n')
        self.add('s', 'denovo_flagstat', '160 + 2 mapped (90%)\n150 + 1 primary mapped (85%)\n')
        self.add('s', 'ref_coverage', '#rname\tnumreads\tcoverage\tmeandepth\nplurality\t180\t99\t20\n')
        self.add('s', 'ref_flagstat', '180 + 0 mapped (95%)\n')
        row = self.rows(['s'])['s']
        self.assertEqual(row['denovo_refset_mapped_reads'], 151)
        self.assertEqual(row['denovo_refset_best_reference'], 'refA')
        self.assertEqual(row['denovo_refset_best_reference_mapped_reads'], '50')
        self.assertEqual(row['ref_mapped_reads'], 180)
        self.assertEqual(row['ref_reference'], 'plurality')

    def test_all_paths_rejected_still_have_row_and_reason(self):
        self.gate('bad', 'denovo')
        self.gate('bad', 'reference-denovo', reason='NO_READ_PAIRS')
        row = self.rows(['bad'])['bad']
        self.assertEqual(row['qc_status'], 'SKIPPED')
        self.assertIn('NO_READ_PAIRS', row['qc_reason'])
        self.assertEqual(row['phylogeny_status'], 'NOT_RUN')
        self.assertEqual(row['n_percent'], '')

    def test_disabled_path_and_zero_counts(self):
        self.gate('empty', 'denovo', reason='NO_READ_PAIRS')
        self.add('empty', 'scrub', 'r1_reads\tr2_reads\n0\t0\n')
        row = self.rows(['empty'], mode='denovo', annotation_enabled=False)['empty']
        self.assertEqual(row['ref_guided_status'], 'DISABLED')
        self.assertEqual(row['qc_status'], 'SKIPPED')
        self.assertEqual(row['scrubbed_reads'], 0)
        self.assertEqual(row['annotation_status'], 'DISABLED')

    def test_final_failure_retains_quality_metrics(self):
        self.final('s', 'SKIPPED')
        row = self.rows(['s'])['s']
        self.assertEqual(row['qc_status'], 'SKIPPED')
        self.assertEqual(row['total_length'], '1000')
        self.assertEqual(row['n_percent'], '10')
        self.assertEqual(row['called_genome_percent'], 90)

    def test_quast_overrides_candidate_metrics_regardless_of_arrival_order(self):
        self.add('s', 'quast', 'Total length\t950\n# contigs\t2\nN50\t800\n')
        self.final('s')
        row = self.rows(['s'])['s']
        self.assertEqual(row['total_length'], '950')
        self.assertEqual(row['num_contigs'], '2')

    def test_tree_skipped_is_not_reported_as_included(self):
        self.final('s')
        self.add('', 'phylogeny', 'sequence\tcalled_percent\tstatus\ns\t95\tINCLUDED\n')
        self.add('', 'tree', '(no_tree)\n')
        row = self.rows(['s'])['s']
        self.assertEqual(row['phylogeny_status'], 'TREE_SKIPPED')
        self.assertEqual(row['phylogeny_called_percent'], '95')

    def test_tree_exclusion_and_actual_inclusion(self):
        self.final('low')
        self.final('good')
        self.add('', 'phylogeny', 'sequence\tcalled_percent\tstatus\nlow\t5\tEXCLUDED_LOW_CALLED_FRACTION\ngood\t99\tINCLUDED\n')
        self.add('', 'tree', '(good,reference);\n')
        rows = self.rows(['low', 'good'])
        self.assertEqual(rows['low']['phylogeny_status'], 'EXCLUDED')
        self.assertEqual(rows['good']['phylogeny_status'], 'INCLUDED')

    def test_annotation_completion_overrides_check(self):
        self.add('s', 'annotation', 'Bakta annotation completed\n')
        self.add('s', 'annotation_check', 'passes\tn50_percent\ntrue\t99\n')
        self.assertEqual(self.rows(['s'])['s']['annotation_status'], 'COMPLETE')

    def test_filter_and_typing_keep_correct_sample(self):
        self.add('s', 'filter', 'Outcome: FILTERED_HIGH_SEQUENCE_LOSS\nRetained called fraction: 0.5\n')
        self.add('s', 'blast', 'q\tJ_ref\t99.1\t100\t0\t0\t1\t100\t1\t100\t0\t200\n')
        self.add('s', 'mlst', 'sample\tST\ns\t9\n')
        self.add('s', 'plasmid', 'CT PLASMID DETECTED\nLength: 7500\n')
        row = self.rows(['s'])['s']
        self.assertEqual(row['filter_retained_called_percent'], 50)
        self.assertEqual(row['genotype'], 'J')
        self.assertEqual(row['mlst_st'], 'ST9')
        self.assertEqual(row['plasmid_length'], '7500')

    def test_duplicate_unknown_and_mismatched_samples_fail_loudly(self):
        self.add('s', 'method', 'denovo')
        self.add('s', 'method', 'reference-denovo')
        with self.assertRaisesRegex(ValueError, 'Duplicate summary metric'):
            self.rows(['s'])
        with self.assertRaisesRegex(ValueError, 'Unknown sample'):
            self.rows(['other'])
        with self.assertRaisesRegex(ValueError, 'Duplicate input'):
            self.rows(['s', 's'])
        self.records = []
        self.add('s', 'gate', 'sample\tassembly_path\tstatus\treason\nother\tdenovo\tPASS\tPASS\n')
        with self.assertRaisesRegex(ValueError, 'sample does not match'):
            self.rows(['s'])

    def test_batch_parses_column_names_and_ignores_failed_quality(self):
        self.final('pass', length=1000)
        self.final('fail', 'SKIPPED', length=50)
        rows = list(self.rows(['pass', 'fail']).values())
        # Round-trip through CSV, with a quoted comma in a reason.
        rows[1]['qc_reason'] = 'failed, review'
        path = self.root / 'summary.csv'
        with path.open('w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(reversed(summary.FIELDS)))
            writer.writeheader()
            writer.writerows(rows)
        with path.open() as handle:
            report = summary.batch_report(list(csv.DictReader(handle)))
        self.assertIn('Total input samples: 2', report)
        self.assertIn('Total length (bp): 1000 - 1000', report)
        self.assertIn('failed, review', report)


if __name__ == '__main__':
    unittest.main()
