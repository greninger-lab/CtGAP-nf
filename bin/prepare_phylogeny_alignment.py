#!/usr/bin/env python3
"""Exclude alignment rows without called DNA bases and report per-sequence QC."""

import argparse
import csv
from pathlib import Path


def prepare(alignment, filtered, metrics, report):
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
                      'INCLUDED_HIGH_MISSING_DATA' if percent < 50 else 'INCLUDED')
            rows.append(dict(sequence=name, alignment_length=len(sequence),
                             called_bases=called, called_percent=round(percent, 4), status=status))
            if called:
                handle.write(f'>{name}\n{sequence}\n')
    with open(metrics, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            'sequence', 'alignment_length', 'called_bases', 'called_percent', 'status'], delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)
    excluded = [row['sequence'] for row in rows if row['status'] == 'EXCLUDED_NO_CALLED_BASES']
    sparse = [row['sequence'] for row in rows if row['status'] == 'INCLUDED_HIGH_MISSING_DATA']
    Path(report).write_text(
        'Phylogeny Alignment QC\n'
        f'Input sequences: {len(rows)}\nIncluded sequences: {len(rows) - len(excluded)}\n'
        f'Excluded sequences without A/C/G/T bases: {len(excluded)}\n'
        + ''.join(f'EXCLUDED_NO_CALLED_BASES: {name}\n' for name in excluded)
        + ''.join(f'WARNING: {name} retained with more than 50% missing/ambiguous bases\n' for name in sparse)
    )
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('alignment', 'filtered', 'metrics', 'report'):
        parser.add_argument(f'--{name}', required=True)
    prepare(**vars(parser.parse_args()))


if __name__ == '__main__':
    main()
