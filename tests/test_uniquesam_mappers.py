"""UniqueSam_woPicard.sh must keep uniquely mapped reads for every mapper.

bowtie2 writes no NH tag, so the generic NH:i:1 filter left the unique SAM
(and every BAM made from it) empty without any error. For bowtie2 a read is
unique if it is aligned (AS:i) and has no second alignment (no XS:i).
"""

import gzip
import os
import shutil
import stat
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / 'scripts' / 'Shells' / 'UniqueSam_woPicard.sh'

HEADER = '@HD\tVN:1.5\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@PG\tID:mapper\n'


def _read(name, flag, pos, tags):
    fields = [name, str(flag), 'chr1' if pos else '*', str(pos), '42' if pos else '0',
              '10M' if pos else '*', '*', '0', '0', 'ACGTACGTAC', 'IIIIIIIIII']
    return '\t'.join(fields + tags) + '\n'


BOWTIE2 = [
    _read('unique', 0, 100, ['AS:i:0', 'XN:i:0', 'NM:i:0', 'YT:Z:UU']),
    _read('multi', 0, 200, ['AS:i:0', 'XS:i:0', 'XN:i:0', 'NM:i:0', 'YT:Z:UU']),
    _read('unmapped', 4, 0, ['YT:Z:UU']),
]
BWA = [
    _read('unique', 0, 100, ['NM:i:0', 'AS:i:10', 'XS:i:0']),
    _read('multi', 0, 200, ['NM:i:0', 'AS:i:10', 'XS:i:10', 'XA:Z:chr1,+300,10M,0;']),
    _read('split', 0, 400, ['NM:i:0', 'AS:i:10', 'SA:Z:chr1,500,+,5S5M,60,0;']),
]
NHTAG = [
    _read('unique', 0, 100, ['NH:i:1', 'HI:i:1']),
    _read('multi', 0, 200, ['NH:i:2', 'HI:i:1']),
]


@pytest.fixture
def toolpath(tmp_path):
    """PATH with samtools and pigz; small stand-ins where the env has neither."""
    if shutil.which('bash') is None:
        pytest.skip('missing bash')
    shim = tmp_path / 'bin'
    shim.mkdir()
    if shutil.which('samtools') is None:
        # the script only uses `samtools view -H <file>`
        tool = shim / 'samtools'
        tool.write_text('#!/bin/bash\ngrep "^@" "${@: -1}"\n')
        tool.chmod(tool.stat().st_mode | stat.S_IEXEC)
    if shutil.which('pigz') is None:
        tool = shim / 'pigz'
        tool.write_text('#!/bin/bash\ngzip -c\n')
        tool.chmod(tool.stat().st_mode | stat.S_IEXEC)
    return str(shim) + os.pathsep + os.environ['PATH']


def _unique(tmp_path, toolpath, combo, records, mapperarg=None, compressed=True):
    indir = tmp_path / 'MAPPED' / combo
    indir.mkdir(parents=True)
    sam = indir / ('s1_mapped_sorted.sam.gz' if compressed else 's1_mapped_sorted.sam')
    if compressed:
        with gzip.open(sam, 'wt') as fh:
            fh.write(HEADER + ''.join(records))
    else:
        sam.write_text(HEADER + ''.join(records))
    out = tmp_path / 'unique.sam.gz'
    cmd = ['bash', str(SCRIPT), str(sam.relative_to(tmp_path)), str(out), '1']
    if mapperarg:
        cmd.append(mapperarg)
    result = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True,
                            env=dict(os.environ, PATH=toolpath))
    assert result.returncode == 0, result.stderr
    with gzip.open(out, 'rt') as fh:
        lines = fh.read().splitlines()
    # the header of the input is kept; a real samtools adds its own @PG line
    header = [line for line in lines if line.startswith('@')]
    assert header[:3] == HEADER.splitlines()
    assert all(line.startswith('@PG') for line in header[3:])
    return [line.split('\t')[0] for line in lines if not line.startswith('@')]


@pytest.mark.parametrize('compressed', [True, False])
def test_bowtie2_keeps_aligned_reads_without_second_alignment(tmp_path, toolpath, compressed):
    assert _unique(tmp_path, toolpath, 'fastqc-bowtie2-picard', BOWTIE2, compressed=compressed) == ['unique']


def test_bowtie2_named_as_argument(tmp_path, toolpath):
    # Nextflow stages the file without the mapper in its path and names the mapper
    assert _unique(tmp_path, toolpath, 'work', BOWTIE2, mapperarg='bowtie2') == ['unique']


def test_bwa_filter_unchanged(tmp_path, toolpath):
    assert _unique(tmp_path, toolpath, 'fastqc-bwa-picard', BWA) == ['unique']


def test_nh_tag_filter_unchanged(tmp_path, toolpath):
    assert _unique(tmp_path, toolpath, 'fastqc-star-picard', NHTAG) == ['unique']


# --------------------------------------------------------------------------- #
# mapper named by the caller
# --------------------------------------------------------------------------- #

def _aln(name, flag, pos, tags, mapq=42):
    unmapped = bool(flag & 4)
    fields = [name, str(flag), '*' if unmapped else 'chr1', str(pos), '0' if unmapped else str(mapq),
              '*' if unmapped else '10M', '*', '0', '0', 'ACGTACGTAC', 'IIIIIIIIII']
    return '\t'.join(fields + tags) + '\n'


def _run(tmp_path, toolpath, combo, records, *args, compressed=True):
    """(return code, stderr, [(name, flag), ...] of the unique file) of a call with the
    arguments after the thread number"""
    indir = tmp_path / 'MAPPED' / combo
    indir.mkdir(parents=True, exist_ok=True)
    sam = indir / ('s1_mapped_sorted.sam.gz' if compressed else 's1_mapped_sorted.sam')
    if compressed:
        with gzip.open(sam, 'wt') as fh:
            fh.write(HEADER + ''.join(records))
    else:
        sam.write_text(HEADER + ''.join(records))
    out = indir / 's1_mapped_sorted_unique.sam.gz'
    cmd = ['bash', str(SCRIPT), str(sam.relative_to(tmp_path)), str(out.relative_to(tmp_path)), '1', *args]
    result = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True,
                            env=dict(os.environ, PATH=toolpath))
    body = []
    if out.exists():
        with gzip.open(out, 'rt') as fh:
            lines = fh.read().splitlines()
        header = [line for line in lines if line.startswith('@')]
        assert header[:3] == HEADER.splitlines()
        body = [(line.split('\t')[0], int(line.split('\t')[1])) for line in lines if not line.startswith('@')]
    # nothing but the input and the output is left in the directory
    assert {p.name for p in indir.iterdir()} <= {sam.name, out.name}
    return result.returncode, result.stderr, body


def test_mapper_argument_wins_over_the_path(tmp_path, toolpath):
    """A condition or sample with bwa or minimap in its name selected the filter of that
    mapper: bowtie2 output below such a path went through unfiltered."""
    for combo, records, mapper in (('fastqc-bowtie2-picard/ID/bwa_test', BOWTIE2, 'bowtie2'),
                                   ('fastqc-bowtie2-picard/ID/minimap_test', BOWTIE2, 'bowtie2'),
                                   ('fastqc-star-picard/ID/bwa_test', NHTAG, 'star'),
                                   ('fastqc-star-picard/ID/bowtie2_test', NHTAG, 'star'),
                                   ('fastqc-bwa-picard/ID/minimap_test', BWA, 'bwa')):
        rc, err, body = _run(tmp_path / mapper / combo.replace('/', '_'), toolpath, combo, records, mapper)
        assert rc == 0, err
        assert [name for name, _ in body] == ['unique'], (combo, mapper)
    # without the argument the path is all there is: unchanged, the first match decides
    rc, err, body = _run(tmp_path / 'guess', toolpath, 'fastqc-bowtie2-picard/ID/bwa_test', BOWTIE2)
    assert rc == 0, err
    assert [name for name, _ in body] == ['unique', 'multi', 'unmapped']
