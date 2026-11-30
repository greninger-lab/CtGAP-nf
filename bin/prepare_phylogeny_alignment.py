#!/usr/bin/env python3
"""Exclude alignment rows without called DNA bases and report per-sequence QC."""

import argparse
import csv
import math
from pathlib import Path


def prepare(alignment, filtered, metrics, report, minimum_called_fraction=0.8):
    records = []
    names = set()
    with open(alignment) as handle:
        for line in handle:
            if line.startswith('>'):
                header = line[1:].split()
                if not header or header[0] in names:
                    raise ValueError('Alignment headers must contain unique sequence names')
                name = header[0]
                names.add(name)
                records.append([name, []])
            elif line.strip():
                if not records:
                    raise ValueError('Alignment sequence before first FASTA header')
                records[-1][1].append(''.join(line.split()).upper())
    records = [(name, ''.join(parts)) for name, parts in records]
    if len({len(sequence) for _, sequence in records}) > 1:
        raise ValueError('Alignment sequences have different lengths')
    rows = []
    with open(filtered, 'w') as handle:
        for name, sequence in records:
            called = sum(sequence.count(base) for base in 'ACGT')
            percent = 100 * called / len(sequence) if sequence else 0
            status = ('EXCLUDED_NO_CALLED_BASES' if not called else
                      'EXCLUDED_LOW_CALLED_FRACTION' if called / len(sequence) < minimum_called_fraction else
                      'INCLUDED_HIGH_MISSING_DATA' if percent < 50 else 'INCLUDED')
            rows.append(dict(sequence=name, alignment_length=len(sequence),
                             called_bases=called, called_percent=round(percent, 4), status=status,
                             minimum_called_fraction=minimum_called_fraction))
            if status.startswith('INCLUDED'):
                handle.write(f'>{name}\n{sequence}\n')
    with open(metrics, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            'sequence', 'alignment_length', 'called_bases', 'called_percent', 'status', 'minimum_called_fraction'], delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    excluded = [row for row in rows if row['status'].startswith('EXCLUDED')]
    sparse = [row['sequence'] for row in rows if row['status'] == 'INCLUDED_HIGH_MISSING_DATA']
    Path(report).write_text(
        'Phylogeny Alignment QC\n'
        f'Minimum called alignment fraction: {minimum_called_fraction:g}\n'
        f'Input sequences: {len(rows)}\nIncluded sequences: {len(rows) - len(excluded)}\n'
        f'Excluded sequences: {len(excluded)}\n'
        + ''.join(f"{row['status']}: {row['sequence']} ({row['called_percent']:g}% called)\n" for row in excluded)
        + ''.join(f'WARNING: {name} retained with more than 50% missing/ambiguous bases\n' for name in sparse)
    )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('alignment', 'filtered', 'metrics', 'report'):
        parser.add_argument(f'--{name}', required=True)
    parser.add_argument('--minimum-called-fraction', type=float, default=0.8)
    args = parser.parse_args()
    if not math.isfinite(args.minimum_called_fraction) or not 0 <= args.minimum_called_fraction <= 1:
        parser.error('Minimum called fraction must be between 0 and 1')
    prepare(**vars(args))


if __name__ == '__main__':
    main()
