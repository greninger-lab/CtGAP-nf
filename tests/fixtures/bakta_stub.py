#!/usr/bin/env python3
"""Bakta stand-in: export renamed contigs without requiring an annotation DB."""

import sys
from pathlib import Path

prefix = sys.argv[sys.argv.index('--prefix') + 1]
locus = sys.argv[sys.argv.index('--locus') + 1] if '--locus' in sys.argv else 'contig'
records = []
for line in Path(sys.argv[-1]).read_text().splitlines():
    if line.startswith('>'):
        records.append('')
    else:
        records[-1] += line.strip()
Path(f'{prefix}.fna').write_text(''.join(
    f'>{locus}_{i}\n{sequence}\n' for i, sequence in enumerate(records, 1)))
Path(f'{prefix}.gbff').write_text(''.join(
    f'LOCUS       {locus}_{i} {len(sequence)} bp DNA\n'
    f'ACCESSION   {locus}_{i}\nORIGIN\n        1 {sequence.lower()}\n//\n'
    for i, sequence in enumerate(records, 1)))
for extension in ('gff3', 'faa', 'ffn', 'tsv', 'txt'):
    Path(f'{prefix}.{extension}').write_text('synthetic annotation\n')
