import importlib.util
import tempfile
import unittest
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    'contig_filter', Path(__file__).resolve().parents[1] / 'bin/filter_assembly_contigs.py')
contig_filter = importlib.util.module_from_spec(spec)
spec.loader.exec_module(contig_filter)


def paf(name, length, start=0, end=None, identity=99, secondary=False):
    end = length if end is None else end
    block = end - start
    matches = int(block * identity / 100)
    cs = f':{matches}' + '*ca' * (block - matches)
    return (f'{name}\t{length}\t{start}\t{end}\t+\tref\t2000000\t0\t{block}\t'
            f'{int(block * identity / 100)}\t{block}\t60\ttp:A:{"S" if secondary else "P"}'
            f'\tcg:Z:{block}M\tcs:Z:{cs}\n')


class ContigFilterTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.assembly = self.root / 'assembly.fasta'
        self.paf = self.root / 'assembly.paf'
        self.filtered = self.root / 'filtered.fasta'
        self.backup = self.root / 'backup.fasta'
        self.report = self.root / 'report.txt'

    def prepare(self, lengths, alignments):
        self.assembly.write_text(''.join(f'>{name} description\n' + 'A' * length + '\n'
                                       for name, length in lengths))
        self.paf.write_text(''.join(alignments))
        return contig_filter.read_fasta(self.assembly)

    def run_filter(self, minimum=500):
        return contig_filter.filter_assembly(
            'sample', self.assembly, self.paf, 'reference', 90, 50, minimum,
            self.filtered, self.backup, self.report)

    def test_022c_tiny_fragments_do_not_defeat_fallback(self):
        # Reproduce the decisive 022C outcome: a rejected genome and 15 passing
        # fragments (116-217 bp), which previously replaced the whole assembly.
        fragments = [217, 202, 192, 179, 145, 137, 135, 134, 131, 123, 123, 122, 121, 120, 116]
        lengths = [('genome', 1048672)] + [(f'tiny{i}', n) for i, n in enumerate(fragments)]
        lengths += [('removed13', 125), ('removed7', 141), ('unaligned9', 136)]
        self.prepare(lengths, [paf(name, n, identity=89.5673 if name == 'genome' else 100)
                               for name, n in lengths[:16]] +
                     [paf('removed13', 125, identity=84), paf('removed7', 141, 0, 45, 100)])
        self.assertIn('ORIGINAL_RETAINED', self.run_filter())
        self.assertEqual(self.filtered.read_bytes(), self.assembly.read_bytes())
        self.assertEqual(self.backup.read_bytes(), self.assembly.read_bytes())
        report = self.report.read_text()
        self.assertIn('Kept contigs: 19', report)
        self.assertIn('Filter-passing contigs: 15', report)
        self.assertIn('Filtered size: 1051271 bp', report)
        self.assertIn('Removed: 0 bp', report)
        self.assertIn('REMOVE\tKEEP_FALLBACK', report)

    def test_base_aligned_genome_survives_and_contaminant_is_removed(self):
        self.prepare([('genome', 1000), ('contaminant', 800)], [paf('genome', 1000)])
        self.assertEqual(self.run_filter(), 'FILTERED_HIGH_SEQUENCE_LOSS')
        self.assertEqual([r[0] for r in contig_filter.read_fasta(self.filtered)], ['genome'])
        self.assertIn('Removed: 800 bp', self.report.read_text())

    def test_overlapping_blocks_cannot_inflate_coverage(self):
        records = self.prepare([('genome', 1000)], [paf('genome', 1000, 0, 300)] * 3)
        decision = contig_filter.assess(records, self.paf, 90, 50)[0]
        self.assertEqual(decision[3:], (30, 'REMOVE'))

    def test_secondary_mappings_do_not_rescue_low_coverage_contig(self):
        records = self.prepare([('genome', 1000)],
                               [paf('genome', 1000, 0, 300), paf('genome', 1000, secondary=True)])
        self.assertEqual(contig_filter.assess(records, self.paf, 90, 50)[0][3:], (30, 'REMOVE'))

    def test_gaps_reduce_coverage_without_reducing_aligned_identity(self):
        records = self.prepare([('scaffold', 1000)],
                               [paf('scaffold', 1000, 0, 300, 100),
                                paf('scaffold', 1000, 700, 1000, 100)])
        self.assertEqual(contig_filter.assess(records, self.paf, 90, 50)[0][2:], (100, 60, 'KEEP'))

    def test_old_approximate_paf_is_rejected(self):
        records = self.prepare([('genome', 1000)], [paf('genome', 1000).split('\tcg:')[0] + '\n'])
        with self.assertRaisesRegex(ValueError, 'minimap2 with -c'):
            contig_filter.assess(records, self.paf, 90, 50)

    def test_thresholds_and_eligible_length_are_inclusive(self):
        self.prepare([('genome', 500), ('contaminant', 700)],
                     [paf('genome', 500, 0, 250, 90)])
        self.assertEqual(self.run_filter(), 'FILTERED_HIGH_SEQUENCE_LOSS')
        self.assertEqual(self.run_filter(minimum=501), 'ORIGINAL_RETAINED_NO_ELIGIBLE_FILTERED_CONTIGS')

    def test_no_alignments_and_empty_assemblies_preserve_original(self):
        for lengths in ([('contig', 1000)], []):
            self.prepare(lengths, [])
            self.assertIn('ORIGINAL_RETAINED', self.run_filter())
            self.assertEqual(self.filtered.read_bytes(), self.assembly.read_bytes())

    def test_paf_length_mismatch_fails(self):
        records = self.prepare([('genome', 1000)], [paf('genome', 900)])
        with self.assertRaisesRegex(ValueError, 'Invalid PAF'):
            contig_filter.assess(records, self.paf, 90, 50)

    def test_large_insertions_do_not_reduce_base_identity(self):
        records = [('genome', '>genome', 'A' * 400 + 'N' * 200 + 'A' * 400)]
        self.paf.write_text('genome\t1000\t0\t1000\t+\tref\t800\t0\t800\t800\t1000\t60\tcg:Z:400M200I400M\tcs:Z:=' +
                            'a' * 400 + '+' + 'n' * 200 + '=' + 'a' * 400 + '\n')
        self.assertEqual(contig_filter.assess(records, self.paf, 90, 50)[0][2:], (100, 80, 'KEEP'))

    def test_ambiguous_aligned_bases_do_not_count_as_matches_or_coverage(self):
        records = [('genome', '>genome', 'ACGTNNACGT')]
        self.paf.write_text('genome\t10\t0\t10\t+\tref\t10\t0\t10\t8\t10\t60\tcg:Z:10M\tcs:Z:=acgtnnacgt\n')
        self.assertEqual(contig_filter.assess(records, self.paf, 90, 50)[0][2:], (100, 80, 'KEEP'))

    def test_reverse_alignment_coordinates_and_short_cs_tags(self):
        matches, paired, intervals = contig_filter.called_alignment(':3*ac+gg:2', 'AAACCGGG', 0, 8, '-')
        self.assertEqual((matches, paired), (5, 6))
        self.assertEqual(contig_filter.union_length(intervals), 6)
        self.assertEqual(sorted(intervals), [(0, 2), (4, 5), (5, 8)])

    def test_malformed_cs_tag_is_not_silently_accepted(self):
        for cs in (':4!', ':3', ''):
            with self.assertRaises(ValueError):
                contig_filter.called_alignment(cs, 'AAAA', 0, 4, '+')

    def test_substantial_sequence_loss_is_explicitly_reported(self):
        self.prepare([('genome', 2000), ('fragment', 500)], [paf('genome', 2000, identity=70), paf('fragment', 500)])
        self.assertEqual(self.run_filter(), 'FILTERED_HIGH_SEQUENCE_LOSS')
        self.assertIn('Retained called fraction: 0.2', self.report.read_text())


if __name__ == '__main__':
    unittest.main()
