#!/usr/bin/env python3
"""Combine explicitly sample-keyed task outputs into an all-input sample report."""

import argparse
import csv
import json
import re
from collections import Counter
from datetime import datetime
from pathlib import Path
from statistics import median


FIELDS = [
    'sample', 'genotype', 'genotype_identity', 'mlst_st', 'assembly_method',
    'total_length', 'num_contigs', 'n50', 'gc_percent', 'plasmid_status', 'plasmid_length',
    'qc_status', 'qc_reason', 'raw_reads', 'trimmed_reads', 'scrubbed_reads', 'analysis_reads',
    'denovo_status', 'denovo_reason', 'ref_guided_status', 'ref_guided_reason',
    'denovo_refset_mapped_reads', 'denovo_refset_best_reference',
    'denovo_refset_best_reference_mapped_reads', 'denovo_refset_best_reference_mean_depth',
    'denovo_refset_best_reference_coverage_percent',
    'ref_mapped_reads', 'ref_reference', 'ref_mean_depth', 'ref_coverage_percent',
    'called_bases', 'eligible_called_bases', 'called_genome_percent', 'n_percent',
    'filter_outcome', 'filter_retained_called_percent',
    'phylogeny_status', 'phylogeny_reason', 'phylogeny_called_percent', 'annotation_status',
]

COLUMN_NOTES = '''CtGAP all-sample summary
One row per original input sample, including skipped samples. Blank means unavailable;
zero is a measured zero. Counts are individual reads (R1 + R2), not read pairs.
raw_reads / trimmed_reads: before / after initial fastp trimming.
scrubbed_reads: Chlamydiales-extracted reads before optional subsampling.
analysis_reads: cleaned reads actually supplied to downstream analysis after subsampling.
denovo_status / ref_guided_status: depth/read gate outcome, not final assembly success.
denovo_refset_*: reads aligned to the combined reference set, NOT the de novo assembly.
denovo_refset_mapped_reads: primary mapped reads across the entire reference set.
denovo_refset_best_reference_*: metrics for the reference with greatest mean depth;
its mapped reads are distinct from the total across the set.
ref_*: cleaned reads aligned to the single reference used by both assembly depth gates.
ref_mapped_reads: primary mapped reads. Mean depth is in x; coverage is percent of
reference positions covered by at least one read. Neither is assembly completeness.
total_length / num_contigs / n50 / gc_percent: final QUAST metrics when available;
for rejected final candidates, length and contigs describe the checked FASTA instead.
n_percent: Ns / all bases in the checked final candidate (including short contigs).
called_bases: A/C/G/T bases in all final candidate contigs.
eligible_called_bases: called bases in contigs meeting the minimum contig length.
called_genome_percent: eligible called bases / configured expected genome size * 100;
can exceed 100 with duplication or insertions. It is not mapped reference breadth.
filter_retained_called_percent: filtered / original called bases * 100.
phylogeny_called_percent: called A/C/G/T / SKA alignment length * 100.
phylogeny_status: actual tree inclusion; TREE_SKIPPED means no tree was generated.
annotation_status: COMPLETE, SKIPPED_COVERAGE, NOT_RUN, DISABLED, or NOT_COMPLETED.
qc_status: PASS, SKIPPED (with reason), or NOT_COMPLETED (required output unavailable).
Genotype, MLST and plasmid values are retained only when their outputs exist.
'''


def tsv(path):
    with open(path) as handle:
        return list(csv.DictReader(handle, delimiter='\t'))


def percent(value):
    return round(float(value) * 100, 4)


def mapped_reads(path):
    """Prefer primary mapped; legacy Bowtie2 flagstat lacks this line."""
    text = Path(path).read_text()
    for label in ('primary mapped', 'mapped'):
        match = re.search(rf'^(\d+) \+ (\d+) {label} \(', text, re.M)
        if match:
            return int(match[1]) + int(match[2])
    return ''


def coverage(path, prefix):
    rows = tsv(path)
    if not rows:
        return {}
    best = max(rows, key=lambda r: (float(r['meandepth']), r['#rname']))
    values = {
        f'{prefix}reference': best['#rname'],
        f'{prefix}mean_depth': best['meandepth'],
        f'{prefix}coverage_percent': best['coverage'],
    }
    if prefix == 'denovo_refset_best_reference_':
        values[f'{prefix}mapped_reads'] = best['numreads']
        # The reference-name column has no repeated "reference" suffix.
        values['denovo_refset_best_reference'] = values.pop(f'{prefix}reference')
    return values


def parse_output(row, kind, path):
    if kind == 'trim':
        summary = json.loads(Path(path).read_text())['summary']
        row.update(raw_reads=summary['before_filtering']['total_reads'],
                   trimmed_reads=summary['after_filtering']['total_reads'])
    elif kind == 'scrub':
        counts = tsv(path)[0]
        row['scrubbed_reads'] = int(counts['r1_reads']) + int(counts['r2_reads'])
    elif kind == 'analysis':
        row['analysis_reads'] = json.loads(Path(path).read_text())['summary']['before_filtering']['total_reads']
    elif kind == 'method':
        row['assembly_method'] = Path(path).read_text().strip()
    elif kind in ('denovo_coverage', 'ref_coverage'):
        row.update(coverage(path, 'ref_' if kind == 'ref_coverage' else 'denovo_refset_best_reference_'))
    elif kind in ('denovo_flagstat', 'ref_flagstat'):
        row['ref_mapped_reads' if kind == 'ref_flagstat' else 'denovo_refset_mapped_reads'] = mapped_reads(path)
    elif kind == 'gate':
        gate = tsv(path)[0]
        if gate['sample'] != row['sample']:
            raise ValueError('Coverage check sample does not match manifest')
        prefix = 'denovo' if gate['assembly_path'] == 'denovo' else 'ref_guided'
        row[f'{prefix}_status'] = gate['status']
        row[f'{prefix}_reason'] = gate['reason']
    elif kind == 'final':
        final = tsv(path)[0]
        if final['sample'] != row['sample']:
            raise ValueError('Final check sample does not match manifest')
        row.update(qc_status=final['status'], qc_reason=final['reason'],
                   total_length=final['total_bases'], num_contigs=final['total_contigs'])
        for field in ('called_bases', 'eligible_called_bases', 'n_percent'):
            row[field] = final[field]
        row['called_genome_percent'] = percent(final['called_genome_fraction'])
    elif kind == 'quast':
        names = {'Total length': 'total_length', '# contigs': 'num_contigs',
                 'N50': 'n50', 'GC (%)': 'gc_percent'}
        with open(path) as handle:
            for fields in csv.reader(handle, delimiter='\t'):
                if len(fields) > 1 and fields[0] in names:
                    row[names[fields[0]]] = fields[1].replace(',', '')
    elif kind == 'blast':
        with open(path) as handle:
            hits = [fields for fields in csv.reader(handle, delimiter='\t') if len(fields) >= 12]
        if hits:
            best = max(hits, key=lambda fields: float(fields[11]))
            match = re.match(r'([A-Za-z]+)_', best[1])
            row['genotype'] = match[1] if match else ''
            row['genotype_identity'] = best[2]
    elif kind == 'mlst':
        lines = [line.strip().split('\t') for line in Path(path).read_text().splitlines() if line.strip()]
        if len(lines) > 1 and len(lines[1]) > 1:
            st = lines[1][1]
            if st not in ('', '-', 'NA', 'ST'):
                row['mlst_st'] = st if st.startswith('ST') else f'ST{st}'
    elif kind == 'plasmid':
        text = Path(path).read_text()
        for marker, status in [('CT PLASMID DETECTED', 'DETECTED'),
                               ('NO PLASMID DETECTED', 'NOT_DETECTED'),
                               ('NO VALID CT PLASMID', 'NO_VALID')]:
            if marker in text:
                row['plasmid_status'] = status
                if status == 'DETECTED':
                    match = re.search(r'Length:\s*(\d+)', text)
                    row['plasmid_length'] = match[1] if match else ''
                break
    elif kind == 'filter':
        values = dict(line.split(': ', 1) for line in Path(path).read_text().splitlines() if ': ' in line)
        row['filter_outcome'] = values['Outcome']
        row['filter_retained_called_percent'] = percent(values['Retained called fraction'])
    elif kind == 'annotation_check':
        row['annotation_status'] = 'NOT_COMPLETED' if tsv(path)[0]['passes'] == 'true' else 'SKIPPED_COVERAGE'
    elif kind == 'annotation':
        row['annotation_status'] = 'COMPLETE'
    else:
        raise ValueError(f'Unknown summary input kind: {kind}')


def build_rows(samples, records, mode='auto', annotation_enabled=True):
    if len(set(samples)) != len(samples):
        raise ValueError('Duplicate input sample IDs')
    indexed = {sample: [] for sample in samples}
    phylogeny = {}
    tree_present = False
    seen = set()
    for record in records:
        sample, kind, path = record['sample'], record['kind'], record['path']
        if kind == 'phylogeny':
            phylogeny = {r['sequence']: r for r in tsv(path)}
        elif kind == 'tree':
            tree_present = Path(path).read_text().strip() not in ('', '(no_tree)')
        else:
            if sample not in indexed:
                raise ValueError(f'Unknown sample in summary manifest: {sample}')
            key = (sample, kind, tsv(path)[0]['assembly_path'] if kind == 'gate' else '')
            if key in seen:
                raise ValueError(f'Duplicate summary metric: {key}')
            seen.add(key)
            indexed[sample].append(record)
    result = []
    # QUAST overrides final-candidate fallback metrics; annotation overrides its gate.
    priority = {'final': 1, 'quast': 2, 'annotation_check': 1, 'annotation': 2}
    for sample in sorted(samples):
        row = dict.fromkeys(FIELDS, '')
        row.update(sample=sample, qc_status='NOT_COMPLETED', qc_reason='NO_FINAL_ASSEMBLY_CHECK',
                   denovo_status='DISABLED' if mode == 'reference-denovo' else 'NOT_COMPLETED',
                   ref_guided_status='DISABLED' if mode == 'denovo' else 'NOT_COMPLETED',
                   annotation_status='NOT_RUN' if annotation_enabled else 'DISABLED')
        for record in sorted(indexed[sample], key=lambda r: priority.get(r['kind'], 0)):
            parse_output(row, record['kind'], record['path'])
        if row['qc_status'] == 'NOT_COMPLETED':
            enabled = [prefix for prefix in ('denovo', 'ref_guided') if row[f'{prefix}_status'] != 'DISABLED']
            if enabled and all(row[f'{prefix}_status'] == 'SKIPPED' for prefix in enabled):
                row['qc_status'] = 'SKIPPED'
                row['qc_reason'] = '; '.join(f"{prefix}: {row[f'{prefix}_reason']}" for prefix in enabled)
        sequence_name = sample.replace('#', '_').replace(':', '_').split()[0]
        phy = phylogeny.get(sequence_name)
        if row['qc_status'] != 'PASS':
            row.update(phylogeny_status='NOT_RUN', phylogeny_reason='ASSEMBLY_QC_NOT_PASSED')
        elif phy:
            row['phylogeny_called_percent'] = phy['called_percent']
            if phy['status'].startswith('INCLUDED'):
                row.update(phylogeny_status='INCLUDED' if tree_present else 'TREE_SKIPPED',
                           phylogeny_reason=phy['status'] if tree_present else 'NO_TREE_GENERATED')
            else:
                row.update(phylogeny_status='EXCLUDED', phylogeny_reason=phy['status'])
        else:
            row.update(phylogeny_status='NOT_COMPLETED', phylogeny_reason='NO_ALIGNMENT_QC_ROW')
        result.append(row)
    return result


def batch_report(rows):
    lines = ['CtGAP-nf BATCH ANALYSIS SUMMARY', f'Generated: {datetime.now():%Y-%m-%d %H:%M:%S}',
             f'Total input samples: {len(rows)}', '']
    for title, field in [('SAMPLE QC OUTCOMES', 'qc_status'), ('PHYLOGENY OUTCOMES', 'phylogeny_status'),
                         ('GENOTYPE DISTRIBUTION', 'genotype'), ('ASSEMBLY METHOD SELECTION', 'assembly_method'),
                         ('PLASMID DETECTION', 'plasmid_status')]:
        lines.append(title)
        for value, count in Counter(row[field] or 'Unavailable' for row in rows).most_common():
            lines.append(f'  {value}: {count} samples')
        lines.append('')
    lines.append('ASSEMBLY QUALITY METRICS (QC passing samples)')
    for field, label in [('total_length', 'Total length (bp)'), ('n50', 'N50 (bp)'), ('num_contigs', 'Contigs')]:
        values = [float(row[field]) for row in rows if row['qc_status'] == 'PASS' and row[field] != '']
        if values:
            lines.append(f'  {label}: {min(values):g} - {max(values):g} (median: {median(values):g})')
    lines.extend(['', 'SAMPLES REQUIRING REVIEW'])
    for row in rows:
        if row['qc_status'] != 'PASS' or row['phylogeny_status'] != 'INCLUDED':
            lines.append(f"  {row['sample']}: {row['qc_status']} ({row['qc_reason']}); "
                         f"phylogeny {row['phylogeny_status']} ({row['phylogeny_reason']})")
    lines.extend(['', 'Full per-sample data: ctgap_all_samples.csv',
                  'Column definitions: ctgap_summary_columns.txt'])
    return '\n'.join(lines) + '\n'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest')
    parser.add_argument('--batch-from-csv')
    args = parser.parse_args()
    if args.batch_from_csv:
        with open(args.batch_from_csv) as handle:
            rows = list(csv.DictReader(handle))
        Path('ctgap_batch_summary.txt').write_text(batch_report(rows))
    else:
        manifest = json.loads(Path(args.manifest).read_text())
        rows = build_rows(**manifest)
        with open('ctgap_all_samples_summary.csv', 'w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS)
            writer.writeheader()
            writer.writerows(rows)
        Path('ctgap_summary_columns.txt').write_text(COLUMN_NOTES)


if __name__ == '__main__':
    main()
