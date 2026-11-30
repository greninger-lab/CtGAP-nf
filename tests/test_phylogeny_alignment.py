import importlib.util
import tempfile
import unittest
from pathlib import Path

spec = importlib.util.spec_from_file_location(
    'phylogeny_qc', Path(__file__).resolve().parents[1] / 'bin/prepare_phylogeny_alignment.py')
qc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(qc)


class PhylogenyAlignmentTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def prepare(self, text, minimum=0.8):
        alignment = self.root / 'input.fasta'
        alignment.write_text(text)
        return qc.prepare(alignment, self.root / 'filtered.fasta',
                          self.root / 'qc.tsv', self.root / 'qc.log', minimum_called_fraction=minimum)

    def test_all_missing_and_sparse_samples_are_excluded(self):
        rows = self.prepare('>CHIR_022\nNN--NN--\n>CHIR_030\nNNNNNNNA\n>good\nACGTACGT\n')
        self.assertEqual([r['status'] for r in rows],
                         ['EXCLUDED_NO_CALLED_BASES', 'EXCLUDED_LOW_CALLED_FRACTION', 'INCLUDED'])
        self.assertEqual((self.root / 'filtered.fasta').read_text(), '>good\nACGTACGT\n')
        self.assertEqual(rows[1]['called_percent'], 12.5)
        self.assertIn('EXCLUDED_NO_CALLED_BASES: CHIR_022', (self.root / 'qc.log').read_text())

    def test_multiline_lowercase_and_ambiguous_only_sequences(self):
        rows = self.prepare('>valid comment\naCg\nt-N\n>ambiguous\nRYSN--\n', minimum=0.5)
        self.assertEqual(rows[0]['called_bases'], 4)
        self.assertEqual(rows[0]['alignment_length'], 6)
        self.assertEqual(rows[1]['status'], 'EXCLUDED_NO_CALLED_BASES')
        self.assertEqual((self.root / 'filtered.fasta').read_text(), '>valid\nACGT-N\n')

    def test_empty_and_all_missing_inputs_create_empty_alignment_and_report(self):
        for text in ('', '>missing\nNN--\n', '>header_only\n'):
            self.prepare(text)
            self.assertEqual((self.root / 'filtered.fasta').read_text(), '')
            self.assertIn('Included sequences: 0', (self.root / 'qc.log').read_text())
            self.assertTrue((self.root / 'qc.tsv').read_text().startswith('sequence\t'))

    def test_original_alignment_is_unchanged(self):
        text = '>excluded\nNNNN\n>keep\nACGT\n'
        self.prepare(text)
        self.assertEqual((self.root / 'input.fasta').read_text(), text)

    def test_mismatched_lengths_are_rejected(self):
        with self.assertRaisesRegex(ValueError, 'different lengths'):
            self.prepare('>a\nACGT\n>b\nACG\n')

    def test_invalid_and_duplicate_headers_are_rejected(self):
        for text in ('ACGT\n', '>\nACGT\n', '>a\nACGT\n>a\nACGT\n'):
            with self.assertRaises(ValueError):
                self.prepare(text)

    def test_called_fraction_boundary_is_inclusive_and_configurable(self):
        rows = self.prepare('>boundary\nACGTNNACGT\n>below\nACGTNNNACG\n')
        self.assertEqual([row['status'] for row in rows], ['INCLUDED', 'EXCLUDED_LOW_CALLED_FRACTION'])
        rows = self.prepare('>sparse\nANNNNNNNNN\n', minimum=0.1)
        self.assertEqual(rows[0]['status'], 'INCLUDED_HIGH_MISSING_DATA')


if __name__ == '__main__':
    unittest.main()
