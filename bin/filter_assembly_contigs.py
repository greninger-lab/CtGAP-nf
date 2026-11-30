#!/usr/bin/env python3
"""Filter assembly contigs using base-aligned minimap2 PAF records."""

import argparse
import math
import re
import shutil


def read_fasta(path):
    records = []
    seen = set()
    with open(path) as handle:
        for line in handle:
            if line.startswith('>'):
                name = line[1:].split()[0]
                if name in seen:
                    raise ValueError(f'Duplicate FASTA identifier: {name}')
                seen.add(name)
                records.append([name, line.rstrip(), []])
            elif line.strip():
                if not records:
                    raise ValueError('Sequence before first FASTA header')
                records[-1][2].append(''.join(line.split()))
    return [(name, header, ''.join(parts)) for name, header, parts in records]


def union_length(intervals):
    total = 0
    end = 0
    for start, stop in sorted(intervals):
        total += max(0, stop - max(start, end))
        end = max(end, stop)
    return total


def called_alignment(cs, sequence, start, end, strand):
    """Count aligned called bases; ignore indels and ambiguous base pairs."""
    if strand == '-':
        sequence = sequence.translate(str.maketrans('ACGTacgt', 'TGCAtgca'))[::-1]
        position, stop = len(sequence) - end, len(sequence) - start
    elif strand == '+':
        position, stop = start, end
    else:
        raise ValueError('Invalid PAF strand')
    matches = substitutions = 0
    intervals = []
    consumed = 0
    pattern = r':[0-9]+|[=+\-][A-Za-z]+|\*[A-Za-z]{2}|~[A-Za-z]{2}[0-9]+[A-Za-z]{2}'
    for token in re.finditer(pattern, cs):
        if token.start() != consumed:
            raise ValueError('Malformed minimap2 cs tag')
        consumed = token.end()
        op, data = token.group()[0], token.group()[1:]
        if op in ':=':
            length = int(data) if op == ':' else len(data)
            bases = sequence[position:position+length] if op == ':' else data
            if len(bases) != length:
                raise ValueError('cs alignment extends beyond query sequence')
            for run in re.finditer('[ACGT]+', bases.upper()):
                a, b = position + run.start(), position + run.end()
                intervals.append((a, b) if strand == '+' else (len(sequence)-b, len(sequence)-a))
                matches += run.end() - run.start()
            position += length
        elif op == '*':
            if all(base in 'ACGT' for base in data.upper()):
                substitutions += 1
                intervals.append((position, position+1) if strand == '+' else
                                 (len(sequence)-position-1, len(sequence)-position))
            position += 1
        elif op == '+':
            position += len(data)
        # Deletions and splice gaps consume reference bases only.
    if consumed != len(cs) or position != stop:
        raise ValueError('cs tag does not describe the PAF query interval')
    return matches, matches + substitutions, intervals


def assess(records, paf, min_identity, min_coverage):
    lengths = {name: len(sequence) for name, _, sequence in records}
    sequences = {name: sequence for name, _, sequence in records}
    alignments = {}
    with open(paf) as handle:
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip().split('\t')
            if len(fields) < 12:
                raise ValueError('Malformed PAF record')
            # Secondary mappings must not inflate identity or coverage.
            if 'tp:A:S' in fields[12:]:
                continue
            cs = next((tag[5:] for tag in fields[12:] if tag.startswith('cs:Z:')), None)
            if cs is None or not any(tag.startswith('cg:Z:') for tag in fields[12:]):
                raise ValueError('PAF lacks base-level details; run minimap2 with -c --cs=long')
            name = fields[0]
            qlen, start, end = map(int, fields[1:4])
            matches, block_length = map(int, fields[9:11])
            if (name not in lengths or qlen != lengths[name] or
                    not 0 <= start < end <= qlen or
                    not 0 <= matches <= block_length or block_length <= 0):
                raise ValueError(f'Invalid PAF alignment for {name}')
            data = alignments.setdefault(name, [0, 0, []])
            called_matches, called_pairs, intervals = called_alignment(cs, sequences[name], start, end, fields[4])
            data[0] += called_matches
            data[1] += called_pairs
            data[2].extend(intervals)
    decisions = []
    for name, _, sequence in records:
        matches, block_length, intervals = alignments.get(name, (0, 0, []))
        identity = 100 * matches / block_length if block_length else 0
        coverage = 100 * union_length(intervals) / len(sequence) if sequence else 0
        status = ('KEEP' if identity >= min_identity and coverage >= min_coverage
                  else 'REMOVE' if name in alignments else 'REMOVE_NO_ALIGN')
        decisions.append((name, len(sequence), identity, coverage, status))
    return decisions


def filter_assembly(sample, assembly, paf, reference, min_identity, min_coverage,
                    minimum_length, filtered, backup, report, min_retained_fraction=0.8):
    records = read_fasta(assembly)
    decisions = assess(records, paf, min_identity, min_coverage)
    passing = {name for name, _, _, _, status in decisions if status == 'KEEP'}
    # A nonempty list of tiny fragments must not defeat the original-assembly
    # fallback. Use the same eligible-contig cutoff as CHECK_FINAL_ASSEMBLY.
    fallback = not any(name in passing and len(sequence) >= minimum_length
                       for name, _, sequence in records)
    kept = {name for name, _, _ in records} if fallback else passing
    shutil.copyfile(assembly, backup)
    if fallback:
        shutil.copyfile(assembly, filtered)
    else:
        with open(filtered, 'w') as handle:
            for name, header, sequence in records:
                if name in kept:
                    handle.write(f'{header}\n{sequence}\n')
    original_size = sum(len(sequence) for _, _, sequence in records)
    filtered_size = sum(len(sequence) for name, _, sequence in records if name in kept)
    original_called = sum(sum(sequence.upper().count(base) for base in 'ACGT') for _, _, sequence in records)
    filtered_called = sum(sum(sequence.upper().count(base) for base in 'ACGT') for name, _, sequence in records if name in kept)
    retained_fraction = filtered_called / original_called if original_called else 0
    substantial_loss = original_called > 0 and retained_fraction < min_retained_fraction
    outcome = ('ORIGINAL_RETAINED_NO_ELIGIBLE_FILTERED_CONTIGS' if fallback else 'FILTERED')
    if substantial_loss:
        outcome = 'FILTERED_HIGH_SEQUENCE_LOSS'
    with open(report, 'w') as handle:
        handle.write(
            'ASSEMBLY FILTERING REPORT\n=========================\n'
            f'Sample: {sample}\nReference: {reference}\n'
            f'Min identity: {min_identity:g}%\nMin coverage: {min_coverage:g}%\n'
            f'Min eligible contig length: {minimum_length} bp\n'
            'Identity metric: matching called bases / aligned called base pairs; indels and ambiguous pairs excluded\n'
            'Coverage metric: unique called query bases aligned / full contig length\n'
            f'Min retained called fraction: {min_retained_fraction:g}\n'
            f'Outcome: {outcome}\n\nRESULTS\n-------\n'
            f'Total contigs: {len(records)}\nKept contigs: {len(kept)}\n'
            f'Removed contigs: {len(records) - len(kept)}\n'
            f'Filter-passing contigs: {len(passing)}\n\n'
            f'Original size: {original_size} bp\nFiltered size: {filtered_size} bp\n'
            f'Removed: {original_size - filtered_size} bp\n\n'
            f'Original called bases: {original_called}\nFiltered called bases: {filtered_called}\n'
            f'Retained called fraction: {retained_fraction:.6g}\n\n'
            'CONTIG DETAILS\n--------------\n'
            'Contig\tLength\tIdentity\tCoverage\tStatus\tFinal_action\n'
        )
        for name, length, identity, coverage, status in decisions:
            action = 'KEEP_FALLBACK' if fallback else status
            handle.write(f'{name}\t{length}\t{identity:.6g}\t{coverage:.6g}\t{status}\t{action}\n')
    if fallback:
        print('WARNING: No filter-passing contig meets the final length cutoff; '
              'retaining original assembly. See filtering report.')
    if substantial_loss:
        print('WARNING: Substantial called sequence lost during filtering; '
              'inspect the unfiltered backup and final completeness check.')
    return outcome


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ('sample', 'assembly', 'paf', 'reference', 'filtered', 'backup', 'report'):
        parser.add_argument(f'--{option}', required=True)
    parser.add_argument('--min-identity', required=True, type=float)
    parser.add_argument('--min-coverage', required=True, type=float)
    parser.add_argument('--minimum-length', required=True, type=int)
    parser.add_argument('--min-retained-fraction', default=0.8, type=float)
    args = parser.parse_args()
    if any(not math.isfinite(value) or not 0 <= value <= 100
           for value in (args.min_identity, args.min_coverage)):
        parser.error('Identity and coverage thresholds must be between 0 and 100')
    if args.minimum_length <= 0:
        parser.error('Minimum length must be positive')
    if not math.isfinite(args.min_retained_fraction) or not 0 <= args.min_retained_fraction <= 1:
        parser.error('Retained fraction must be between 0 and 1')
    filter_assembly(**vars(args))


if __name__ == '__main__':
    main()
