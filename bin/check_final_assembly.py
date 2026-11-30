#!/usr/bin/env python3
"""Require eligible contigs and sufficient called sequence for a genome draft."""

import argparse
import csv
import math
from pathlib import Path


def assess(sample, assembly, minimum_length, expected_size=1043000, min_called_fraction=0.8):
    lengths = []
    called_lengths = []
    n_bases = 0
    current = None
    current_called = 0
    with open(assembly) as handle:
        for line in handle:
            if line.startswith('>'):
                if current is not None:
                    lengths.append(current)
                    called_lengths.append(current_called)
                current = 0
                current_called = 0
            elif line.strip():
                if current is None:
                    raise ValueError(f'Sequence before the first FASTA header in {assembly}')
                sequence = ''.join(line.split()).upper()
                current += len(sequence)
                current_called += sum(sequence.count(base) for base in 'ACGT')
                n_bases += sequence.count('N')
    if current is not None:
        lengths.append(current)
        called_lengths.append(current_called)
    eligible = [length for length in lengths if length >= minimum_length]
    eligible_called = sum(called for length, called in zip(lengths, called_lengths) if length >= minimum_length)
    called_fraction = eligible_called / expected_size
    reason = ('NO_CONTIGS_ABOVE_MIN_LENGTH' if not eligible else
              'LOW_CALLED_GENOME_FRACTION' if called_fraction < min_called_fraction else 'PASS')
    return {
        'sample': sample,
        'status': 'PASS' if reason == 'PASS' else 'SKIPPED',
        'reason': reason,
        'minimum_contig_length': minimum_length,
        'total_contigs': len(lengths),
        'total_bases': sum(lengths),
        'longest_contig': max(lengths, default=0),
        'eligible_contigs': len(eligible),
        'eligible_bases': sum(eligible),
        'called_bases': sum(called_lengths),
        'eligible_called_bases': eligible_called,
        'expected_genome_size': expected_size,
        'minimum_called_fraction': min_called_fraction,
        'called_genome_fraction': round(called_fraction, 6),
        'n_percent': round(100 * n_bases / sum(lengths), 4) if sum(lengths) else 0,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sample', required=True)
    parser.add_argument('--assembly', required=True)
    parser.add_argument('--minimum-length', type=int, required=True)
    parser.add_argument('--expected-size', type=int, default=1043000)
    parser.add_argument('--min-called-fraction', type=float, default=0.8)
    parser.add_argument('--metrics', required=True)
    parser.add_argument('--error-report', required=True)
    args = parser.parse_args()
    if args.minimum_length <= 0:
        parser.error('--minimum-length must be positive')
    if args.expected_size <= 0 or not math.isfinite(args.min_called_fraction) or not 0 <= args.min_called_fraction <= 1:
        parser.error('Expected size must be positive and minimum called fraction must be between 0 and 1')
    result = assess(args.sample, args.assembly, args.minimum_length, args.expected_size, args.min_called_fraction)
    with open(args.metrics, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(result), delimiter='\t')
        writer.writeheader()
        writer.writerow(result)
    if result['status'] != 'PASS':
        Path(args.error_report).write_text(
            'CtGAP Final Assembly Error Report\n'
            '=================================\n'
            + ''.join(f'{key}: {value}\n' for key, value in result.items())
            + '\nThe assembly does not meet the final length/completeness requirements.\n'
            'Final QUAST and downstream analyses were skipped for this sample.\n'
            'Inspect the filtering report and the unfiltered assembly.\n'
        )
    print('true' if result['status'] == 'PASS' else 'false')


if __name__ == '__main__':
    main()
