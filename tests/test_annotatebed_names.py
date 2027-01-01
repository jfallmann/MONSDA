"""AnnotateBed.pl must annotate features on sequences with '_' in the name.

The script stores names with '_' replaced by '=' internally. The GTF parser
did not apply that and the interval lookup used the restored name, so e.g.
RefSeq names (NC_000913.3) came out unannotated without any error.
"""

import gzip
import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / 'scripts' / 'Universal' / 'AnnotateBed.pl'
MODULES = ('PerlIO::gzip', 'Set::IntervalTree', 'FindBin::Real')


def _perl():
    # MONSDA_TEST_PERL: perl of an env built from envs/perl.yaml, the test env has none of the modules
    perl = os.environ.get('MONSDA_TEST_PERL') or shutil.which('perl')
    if perl is None:
        pytest.skip('missing perl')
    for module in MODULES:
        if subprocess.run([perl, f'-M{module}', '-e', '1'], capture_output=True).returncode:
            pytest.skip(f'missing perl module {module}')
    return perl


GTF = '{chrom}\ttest\tgene\t101\t200\t.\t+\t.\tgene_id "geneA"; gene_name "A";\n'
GFF = '##gff-version 3\n{chrom}\ttest\tgene\t101\t200\t.\t+\t.\tID=gene:geneA;Name=A\n'


@pytest.mark.parametrize('chrom', ['NC_000913.3', 'chrUn_KI270302v1', 'chr1', '1'])
@pytest.mark.parametrize('suffix,template', [('gtf', GTF), ('gff3', GFF)])
def test_annotatebed_matches_names_with_underscore(tmp_path, chrom, suffix, template):
    perl = _perl()
    bed = tmp_path / 'peaks.bed.gz'
    with gzip.open(bed, 'wt') as fh:
        fh.write(f'{chrom}\t120\t180\tpeak_1\t10\t+\n')
        fh.write(f'{chrom}\t5000\t5100\tpeak_2\t10\t+\n')
    anno = tmp_path / f'anno.{suffix}.gz'
    with gzip.open(anno, 'wt') as fh:
        fh.write(template.format(chrom=chrom))

    run = subprocess.run(
        [perl, str(SCRIPT), '-b', str(bed), '-a', str(anno)],
        capture_output=True,
        text=True,
        cwd=tmp_path,
    )
    assert run.returncode == 0, run.stderr
    lines = [line.split('\t') for line in run.stdout.splitlines()]
    assert len(lines) == 2
    by_start = {line[1]: line for line in lines}
    # the script reports sequence names without a leading 'chr'
    expected = chrom[3:] if chrom.startswith('chr') else chrom
    assert {line[0] for line in lines} == {expected}
    assert 'geneA' in '\t'.join(by_start['120'])
    # column 4 names the overlapping feature, also for ids that are not ENSEMBL gene ids
    assert by_start['120'][3] == 'geneA'
    assert by_start['5000'][3] == 'peak_2'
    assert 'geneA' not in '\t'.join(by_start['5000'])


def test_annotatebed_prints_each_record_once(tmp_path):
    """Records were printed once per sequence in the BED file."""
    perl = _perl()
    chroms = ['chr1', 'chr2', 'chr10', 'NC_000913.3']
    bed = tmp_path / 'peaks.bed.gz'
    with gzip.open(bed, 'wt') as fh:
        for i, chrom in enumerate(chroms):
            fh.write(f'{chrom}\t120\t180\tpeak_{i}\t10\t+\n')
    anno = tmp_path / 'anno.gtf.gz'
    with gzip.open(anno, 'wt') as fh:
        for chrom in chroms[:2]:
            fh.write(GTF.format(chrom=chrom))

    run = subprocess.run(
        [perl, str(SCRIPT), '-b', str(bed), '-a', str(anno)],
        capture_output=True,
        text=True,
        cwd=tmp_path,
    )
    assert run.returncode == 0, run.stderr
    lines = [line.split('\t') for line in run.stdout.splitlines()]
    assert sorted(line[0] for line in lines) == ['1', '10', '2', 'NC_000913.3']
    annotated = {line[0] for line in lines if 'geneA' in line}
    assert annotated == {'1', '2'}


@pytest.mark.parametrize('coords', [[], ['-w', '1']])
def test_a_peak_without_annotation_keeps_its_strand(tmp_path, coords):
    """Column 6 is the strand of the feature, and that of the peak where there is none."""
    perl = _perl()
    bed = tmp_path / 'peaks.bed.gz'
    with gzip.open(bed, 'wt') as fh:
        fh.write(''.join(f'1\t{start}\t{start + 50}\tX\t10\t{strand}\t0.01\n'
                         for start, strand in ((120, '+'), (130, '-'), (5000, '+'), (6000, '-'), (7000, '.'))))
    anno = tmp_path / 'anno.gtf'
    anno.write_text(GTF.format(chrom='1') + GTF.format(chrom='1').replace('\t+\t', '\t-\t').replace('101\t200', '901\t950'))

    run = subprocess.run([perl, str(SCRIPT), '-b', str(bed), '-a', str(anno), *coords],
                         capture_output=True, text=True, cwd=tmp_path)
    assert run.returncode == 0, run.stderr
    lines = [line.split('\t') for line in run.stdout.splitlines()]
    assert {(x[1], x[3], x[5]) for x in lines} == {
        ('120', 'geneA', '+'), ('130', 'X', '-'), ('5000', 'X', '+'), ('6000', 'X', '-'), ('7000', 'X', '.')}
