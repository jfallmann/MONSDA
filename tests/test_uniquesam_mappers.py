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
# mapper named by the caller, and pairs of paired-end data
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
    if result.returncode == 0:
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


# tags and MAPQ of a unique alignment, of a multi-mapped one and of an unmapped read, per branch
BRANCHES = {
    'bwa': dict(unique=(['NM:i:0', 'AS:i:10', 'XS:i:0'], 42), multi=(['NM:i:0', 'AS:i:10', 'XA:Z:chr1,+300,10M,0;'], 0),
                unmapped=['AS:i:0', 'XS:i:0'], unmapped_passes=True),
    'bwa2': dict(unique=(['NM:i:0', 'AS:i:10', 'XS:i:0'], 42), multi=(['NM:i:0', 'SA:Z:chr1,500,+,5S5M,60,0;'], 42),
                 unmapped=['AS:i:0', 'XS:i:0'], unmapped_passes=True),
    'minimap': dict(unique=(['NM:i:0', 'tp:A:P'], 60), multi=(['NM:i:0', 'tp:A:P'], 3),
                    unmapped=[], unmapped_passes=False),
    'bowtie2': dict(unique=(['AS:i:0', 'XN:i:0', 'YT:Z:CP'], 42), multi=(['AS:i:0', 'XS:i:0', 'XN:i:0', 'YT:Z:CP'], 1),
                    unmapped=['YT:Z:UP'], unmapped_passes=False),
    'star': dict(unique=(['NH:i:1', 'HI:i:1'], 255), multi=(['NH:i:2', 'HI:i:1'], 3),
                 unmapped=['NH:i:0'], unmapped_passes=False),
    'hisat2': dict(unique=(['NH:i:1'], 60), multi=(['NH:i:4'], 1),
                   unmapped=['YT:Z:UP'], unmapped_passes=False),
}

# name, flag, position, kind; in the order of a coordinate sorted file
PAIRS = [
    ('both', 99, 100, 'unique'),            # both mates unique: the pair stays
    ('onemulti', 99, 110, 'unique'),        # second mate multi-mapped
    ('bothmulti', 99, 120, 'multi'),
    ('mateunmapped', 73, 130, 'unique'),    # second mate unmapped, its line is in the file
    ('matemissing', 73, 140, 'unique'),     # second mate unmapped and not written
    ('disc', 65, 150, 'unique'),            # not a proper pair, both mates unique: stays
    ('firstmulti', 99, 160, 'multi'),       # first mate multi-mapped
    ('twice', 65, 170, 'unique'),           # two alignments of the first mate, none of the second
    ('twice', 2113, 180, 'unique'),
    ('nomate', 0, 190, 'unique'),           # a read without the flag of a mate
    ('both', 147, 300, 'unique'),
    ('onemulti', 147, 310, 'multi'),
    ('bothmulti', 147, 320, 'multi'),
    ('disc', 129, 350, 'unique'),
    ('firstmulti', 147, 360, 'unique'),
    ('mateunmapped', 133, 0, 'unmapped'),
]


def _pair_records(branch):
    spec = BRANCHES[branch]
    records = []
    for name, flag, pos, kind in PAIRS:
        if kind == 'unmapped':
            records.append(_aln(name, flag, pos, spec['unmapped']))
        else:
            tags, mapq = spec[kind]
            records.append(_aln(name, flag, pos, tags, mapq))
    return records


def _line_filter(branch):
    """what the filter of the branch keeps when every alignment is decided on its own"""
    passes = BRANCHES[branch]['unmapped_passes']
    return [(name, flag) for name, flag, _, kind in PAIRS if kind == 'unique' or (kind == 'unmapped' and passes)]


# the script picks its reader (zcat or cat) by the name of the input, apart from the filter of
# the mapper: every mapper with a packed input, one of them with a plain one
@pytest.mark.parametrize('branch,compressed', [(x, True) for x in sorted(BRANCHES)] + [('bwa', False)])
def test_pairs_are_unique_only_when_both_mates_are(tmp_path, toolpath, branch, compressed):
    """Paired-end data: one mate multi-mapped, both multi-mapped, one unmapped (with and
    without its line in the file) remove the whole pair, for every filter of the script.
    The alignments that stay keep their order."""
    rc, err, body = _run(tmp_path, toolpath, 'work', _pair_records(branch), branch, 'pairs', compressed=compressed)
    assert rc == 0, err
    assert body == [('both', 99), ('disc', 65), ('both', 147), ('disc', 129)]
    removed = len(_line_filter(branch)) - 4
    assert f'mate is not uniquely mapped (or the read itself is unmapped): {removed}\n' in err


# the default of the fifth argument is one line of the script, apart from the filter of the
# mapper: every mapper with `reads`, one of them without the argument
@pytest.mark.parametrize('branch,mode', [(x, 'reads') for x in sorted(BRANCHES)] + [('bwa', None)])
def test_reads_mode_decides_every_alignment_on_its_own(tmp_path, toolpath, branch, mode):
    """Without the fifth argument and with `reads` the output is that of the line filter, as
    up to 1.6.3: single-end data, and paired-end data with UNIQUEPAIRS off."""
    args = [branch] + ([mode] if mode else [])
    rc, err, body = _run(tmp_path, toolpath, 'work', _pair_records(branch), *args)
    assert rc == 0, err
    assert body == _line_filter(branch)
    assert 'paired-end' not in err


def test_pairs_mode_guesses_the_mapper_from_the_path_without_a_name(tmp_path, toolpath):
    # mode as fourth argument, e.g. a caller with an empty mapper variable
    rc, err, body = _run(tmp_path, toolpath, 'fastqc-bowtie2-picard', _pair_records('bowtie2'), 'pairs')
    assert rc == 0, err
    assert body == [('both', 99), ('disc', 65), ('both', 147), ('disc', 129)]


def test_unknown_mode_is_an_error(tmp_path, toolpath):
    rc, err, _ = _run(tmp_path, toolpath, 'work', _pair_records('bwa'), 'bwa', 'paired')
    assert rc != 0
    assert "has to be pairs or reads, got 'paired'" in err


def test_pairs_mode_without_alignments(tmp_path, toolpath):
    for sub, records in (('none', []), ('nounique', [_aln('m', 99, 100, ['NH:i:2']), _aln('m', 147, 200, ['NH:i:2'])])):
        rc, err, body = _run(tmp_path / sub, toolpath, 'work', records, 'star', 'pairs')
        assert rc == 0, err
        assert body == []


def test_pairs_mode_compares_read_names_as_text(tmp_path, toolpath):
    """Read names that look like numbers: awk compared them as numbers, so the single mates
    7 and 7.0 and 7.00 (and integers that differ after the 15th digit) were one read name and
    stayed as a complete pair."""
    nh = ['NH:i:1']
    records = [_aln('7.0', 65, 100, nh), _aln('7.00', 129, 110, nh), _aln('7', 129, 120, nh),
               _aln('12345678901234567890', 65, 130, nh), _aln('12345678901234567891', 129, 140, nh),
               _aln('007', 65, 150, nh), _aln('007', 129, 160, nh)]
    rc, err, body = _run(tmp_path, toolpath, 'work', records, 'star', 'pairs')
    assert rc == 0, err
    assert body == [('007', 65), ('007', 129)]
    assert 'unmapped): 5\n' in err


def test_pairs_mode_needs_the_primary_alignment_of_both_mates(tmp_path, toolpath):
    """A supplementary (2048) or secondary (256) alignment that passes the filter is no mate:
    without the primary alignment of its read the pair goes, with it the pair stays and keeps
    the alignments that passed."""
    tp = ['tp:A:P']
    minimap = [_aln('lost', 65, 100, tp, 20), _aln('lost', 2113, 500, tp, 60), _aln('lost', 129, 110, tp, 60),
               _aln('kept', 65, 200, tp, 60), _aln('kept', 2113, 600, tp, 60), _aln('kept', 129, 210, tp, 60),
               _aln('part', 65, 300, tp, 60), _aln('part', 2113, 700, tp, 20), _aln('part', 129, 310, tp, 60)]
    rc, err, body = _run(tmp_path / 'minimap', toolpath, 'work', minimap, 'minimap', 'pairs')
    assert rc == 0, err
    assert body == [('kept', 65), ('kept', 2113), ('kept', 129), ('part', 65), ('part', 129)]
    bwa = [_aln('lost', 65, 100, ['XA:Z:chr1,+500,10M,0;']), _aln('lost', 321, 500, ['NM:i:0']),
           _aln('lost', 129, 110, ['NM:i:0']), _aln('kept', 65, 200, ['NM:i:0']), _aln('kept', 129, 210, ['NM:i:0'])]
    rc, err, body = _run(tmp_path / 'bwa', toolpath, 'work', bwa, 'bwa', 'pairs')
    assert rc == 0, err
    assert body == [('kept', 65), ('kept', 129)]


@pytest.mark.parametrize('command,mapper', [('sort', 'star'), ('perl', 'minimap')])
def test_a_command_that_fails_in_a_pipe_fails_the_script(tmp_path, toolpath, command, mapper):
    """Only the status of the last command, and of the one that reads the input, was looked at:
    a file without the lines of the other commands was the result, with exit status 0."""
    tool = tmp_path / 'bin' / command
    tool.write_text('#!/bin/bash\nexit 3\n')
    tool.chmod(0o755)
    rc, err, body = _run(tmp_path, toolpath, 'work', NHTAG, mapper, 'reads')
    assert rc != 0
    assert 'ERROR: UniqueSam_woPicard.sh: could not write' in err


@pytest.mark.parametrize('mode,message', [('pairs', 'could not work out the complete pairs'),
                                          ('reads', 'could not write the unique alignments')])
def test_an_unreadable_or_truncated_input_fails(tmp_path, toolpath, mode, message):
    """Reads mode ended with the exit status of pigz alone: half a gzip file gave a partial
    unique file and exit status 0."""
    import random

    rng = random.Random(3)
    whole = tmp_path / 'whole.sam.gz'
    with gzip.open(whole, 'wt') as fh:
        fh.write(HEADER + ''.join(_aln(f'r{i}', 65 + 64 * (i % 2), rng.randrange(1, 900), ['NH:i:1'])
                                  for i in range(4000)))
    data = whole.read_bytes()
    for sub, content in (('nogzip', b'no gzip'), ('truncated', data[:len(data) // 2])):
        indir = tmp_path / sub / 'MAPPED' / 'work'
        indir.mkdir(parents=True)
        (indir / 's1_mapped_sorted.sam.gz').write_bytes(content)
        result = subprocess.run(['bash', str(SCRIPT), 'MAPPED/work/s1_mapped_sorted.sam.gz', 'MAPPED/work/out.sam.gz', '1',
                                 'star', mode], cwd=tmp_path / sub, capture_output=True, text=True,
                                env=dict(os.environ, PATH=toolpath))
        assert result.returncode != 0, sub
        assert ('could not read the header' if sub == 'nogzip' else message) in result.stderr, sub
        assert sorted(p.name for p in indir.iterdir() if p.name != 'out.sam.gz') == ['s1_mapped_sorted.sam.gz']


def test_pairs_mode_matches_a_reference_on_many_reads(tmp_path, toolpath):
    """4000 read names in file order of their alignments; the line numbers that are skipped
    in the second pass cross several powers of ten."""
    import random

    rng = random.Random(7)
    alignments = []
    for i in range(4000):
        name = f'r{i}'
        kinds = rng.choice([('u', 'u'), ('u', 'u'), ('u', 'u'), ('u', 'm'), ('m', 'u'), ('m', 'm'), ('u', None), (None, 'u')])
        for mate, kind in zip((1, 2), kinds):
            if kind is None:
                continue
            flag = (99 if mate == 1 else 147)
            alignments.append((rng.randrange(1, 900), name, flag, kind))
    alignments.sort(key=lambda x: x[0])
    records = [_aln(name, flag, pos, ['NH:i:1'] if kind == 'u' else ['NH:i:3']) for pos, name, flag, kind in alignments]
    complete = {}
    for _, name, flag, kind in alignments:
        if kind == 'u':
            complete.setdefault(name, set()).add(flag)
    expected = [(name, flag) for _, name, flag, kind in alignments if kind == 'u' and len(complete[name]) == 2]
    rc, err, body = _run(tmp_path, toolpath, 'work', records, 'star', 'pairs')
    assert rc == 0, err
    assert body == expected
    assert len(expected) > 2000


def test_a_read_group_option_in_the_program_line_does_not_repeat_header_lines(tmp_path, toolpath):
    # bwa writes the option -R into the CL field of its @PG line, so that line holds the text
    # '@RG' as well; every header line of the input has to be copied once
    header = ('@HD\tVN:1.5\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:lane1\tSM:s1\n'
              '@PG\tID:mapper\tCL:mapper mem -R @RG\\tID:lane1\\tSM:s1 ref.fa @HD @SQ\n')
    indir = tmp_path / 'MAPPED' / 'bwa'
    indir.mkdir(parents=True)
    sam = indir / 's1_mapped_sorted.sam.gz'
    with gzip.open(sam, 'wt') as fh:
        fh.write(header + ''.join(BWA))
    out = indir / 's1_mapped_sorted_unique.sam.gz'
    result = subprocess.run(['bash', str(SCRIPT), str(sam.relative_to(tmp_path)), str(out.relative_to(tmp_path)), '1'],
                            cwd=tmp_path, capture_output=True, text=True, env=dict(os.environ, PATH=toolpath))
    assert result.returncode == 0, result.stderr
    with gzip.open(out, 'rt') as fh:
        copied = [line for line in fh.read().splitlines() if line.startswith('@')]
    assert copied[:4] == header.splitlines()
    assert all(line.startswith('@PG\tID:samtools') for line in copied[4:])
