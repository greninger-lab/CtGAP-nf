nextflow.enable.dsl = 2
params.outdir = 'annotation-mapping-test-output'
params.all_rejected = false
params.annotation_enabled = true
params.annotation_min_coverage = 90
params.ct_reference_size = 2000
params.bakta_db = 'unused-test-db'
params.bakta_genus = 'Chlamydia'
params.bakta_species = 'trachomatis'
params.bakta_gram = '-'

include { CHECK_ANNOTATION_COVERAGE; BAKTA_ANNOTATE } from '../modules/local/annotate'
include { ANNOTATION_BOWTIE_ALIGN; ANNOTATION_SAMTOOLS_SORT } from '../modules/local/annotation_mapping'

process GENERATE {
    input:
    val sample_id
    output:
    tuple val(sample_id), path('assembly.fasta'), emit: assembly
    tuple val(sample_id), path('quast.tsv'), emit: quast
    tuple val(sample_id), path('r1.fastq.gz'), path('r2.fastq.gz'), emit: reads
    script:
    def n50 = sample_id == 'passing' && !params.all_rejected ? 2000 : 500
    """
    python3 - <<'PY'
    import gzip, random
    from pathlib import Path
    rng = random.Random(123)
    sequences = [''.join(rng.choice('ACGT') for _ in range(2000)) for _ in range(2)]
    Path('assembly.fasta').write_text(''.join(f'>original_{i}\\n{s}\\n' for i,s in enumerate(sequences)))
    Path('quast.tsv').write_text('Assembly\\ttest\\nN50\\t${n50}\\n')
    with gzip.open('r1.fastq.gz', 'wt') as r1, gzip.open('r2.fastq.gz', 'wt') as r2:
        for i, sequence in enumerate(sequences):
            for j, start in enumerate((100, 600, 1200)):
                forward = sequence[start:start+150]
                reverse = sequence[start+250:start+400].translate(str.maketrans('ACGT','TGCA'))[::-1]
                r1.write(f'@read{i}_{j}/1\\n{forward}\\n+\\n' + 'I'*150 + '\\n')
                r2.write(f'@read{i}_{j}/2\\n{reverse}\\n+\\n' + 'I'*150 + '\\n')
    PY
    """
}

process VERIFY_BAM {
    input:
    tuple val(sample_id), path(bam), path(bai), path(fna), path(gbk)
    output:
    val sample_id
    script:
    """
    samtools quickcheck '${bam}'
    samtools view -H '${bam}' > header.sam
    samtools idxstats '${bam}' > idxstats.tsv
    samtools view '${bam}' '${sample_id}_contig_2' > second_contig.sam
    python3 - <<'PY'
    from pathlib import Path
    header = Path('header.sam').read_text()
    assert 'SO:coordinate' in header
    fasta_names = [line[1:].split()[0] for line in Path('${fna}').read_text().splitlines() if line.startswith('>')]
    genbank_names = [line.split()[1] for line in Path('${gbk}').read_text().splitlines() if line.startswith('LOCUS')]
    bam_names = [field[3:] for line in header.splitlines() if line.startswith('@SQ') for field in line.split('\\t') if field.startswith('SN:')]
    assert fasta_names == genbank_names == bam_names == ['${sample_id}_contig_1', '${sample_id}_contig_2']
    assert 'original_' not in header
    stats = [line.split('\\t') for line in Path('idxstats.tsv').read_text().splitlines() if not line.startswith('*')]
    assert all(int(row[1]) == 2000 and int(row[2]) == 6 for row in stats), stats
    assert len(Path('second_contig.sam').read_text().splitlines()) == 6
    assert Path('${bai}').stat().st_size > 0
    PY
    """
}

workflow {
    GENERATE(Channel.of('passing', 'rejected'))
    if (params.annotation_enabled) {
        CHECK_ANNOTATION_COVERAGE(GENERATE.out.quast)
        passing = CHECK_ANNOTATION_COVERAGE.out.result
            .filter { id, passes -> passes == 'true' }
            .map { id, passes -> tuple(id) }
        BAKTA_ANNOTATE(GENERATE.out.assembly.join(passing))
        ANNOTATION_BOWTIE_ALIGN(BAKTA_ANNOTATE.out.fna.join(GENERATE.out.reads))
        ANNOTATION_SAMTOOLS_SORT(ANNOTATION_BOWTIE_ALIGN.out.aligned)
        VERIFY_BAM(ANNOTATION_SAMTOOLS_SORT.out.bam.join(BAKTA_ANNOTATE.out.fna).join(BAKTA_ANNOTATE.out.gbk))
        verified = VERIFY_BAM.out
    } else {
        verified = Channel.empty()
    }
    verified.toList().map { ids ->
        assert ids == (params.annotation_enabled && !params.all_rejected ? ['passing'] : [])
        'PASS: only annotated samples receive BAMs, with all contigs matching GenBank and a usable index'
    }.view()
}
