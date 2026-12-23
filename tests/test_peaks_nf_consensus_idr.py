"""PeakConsensus, PeakIDR and PeakIDRSummary of the Nextflow MACS templates, run with Nextflow.

The processes and their channel functions are taken from ``workflows/peakconsensus.nf`` and
``workflows/peakidr.nf`` and called as the workflow of ``workflows/macs{2,3}.nf`` calls
them, on peak files that stand for the output of FindPeaks. ``PeakConsensus.py`` and
``PeakQCSummary.py`` run for real, ``idr`` is the fake of ``test_peak_idr.py`` (it also
writes the plot of ``--plot``). The shells of the Snakemake rules run on the same input in
a second directory. What both engines write has to be the same: the published paths, file
contents, logs and the calls of idr.

So this checks the scripts and the wiring of the channels, not the real idr.
"""

import gzip
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

smk_utils = pytest.importorskip("snakemake.utils")

import test_peak_consensus as smkcons  # noqa: E402
import test_peak_idr as smkidr  # noqa: E402

from MONSDA.Workflows import nf_paramize  # noqa: E402

# every test of this file starts Nextflow
pytestmark = pytest.mark.engine

REPO = Path(__file__).resolve().parents[1]
WORKFLOWS = REPO / "workflows"
# macs2.nf and macs2.smk are the templates of macs3 up to the name of the tool and
# MACS3_NUM_THREADS, compared as whole files in test_peaks_nf_parity.py
# (test_macs2_template_is_the_macs3_template): one run, for macs3
TOOLS = ["macs3"]
TYPES = ["sorted", "sorted_unique"]

PREFIX = """def get_always(parameter){
    return params.containsKey(parameter) ? params[parameter] : null
}
BINS = get_always('BINS')
COMBO = 'map'
SCOMBO = 'map/TOOL'
PEAKSENV = 'TOOL'
LONGSAMPLES = []
PEAKTYPES = ['sorted', 'sorted_unique']
PEAKIDR = get_always('PEAKIDR') ?: null
"""

# FindPeaks.out.peak of the template: (sample key, type, peak file) for the samples of the
# parameter PEAKFILES
PEAKS_CHANNEL = """    peaks = Channel.fromList(get_always('PEAKFILES').split(',') as List).flatMap{ sample ->
        return PEAKTYPES.collect{ type -> tuple(sample, type, file("${workflow.workDir}/../PEAKS/${SCOMBO}/${sample}_peak_${type}.bed.gz")) }
    }
"""

# as idr with --plot: a picture next to the result, <output file>.png
FAKE_IDR = smkidr.FAKE_IDR.replace(
    "        *) shift ;;", "        --plot) plot=1; shift ;;\n        *) shift ;;"
).replace(
    '        echo "Number of reported peaks',
    '        if [[ -n "${plot:-}" ]]; then echo picture > "$out.png"; fi\n        echo "Number of reported peaks',
)
assert FAKE_IDR.count("plot") == 3, FAKE_IDR

# sample key -> group of SETTINGS GROUPS and number of peaks (one fewer for sorted_unique)
SAMPLES = {
    # one group over two conditions, the same sample name in both
    "A/ip1": ("g", 25),
    "A/ip2": ("g", 30),
    "B/ip1": ("g", 22),
    # a sample with fewer than 20 peaks
    "B/few": ("k", 5),
    "B/ok": ("k", 40),
    # one sample with narrow and one with broad peaks, a label with a blank
    "C/broad": ("m n", 20),
    "C/narrow": ("m n", 20),
    # a label that starts with a dash
    "D/b1": ("-dox", 21),
    "D/b2": ("-dox", 24),
    # FindPeaks writes an empty file for a BAM without reads; a label the shell would expand
    "E/empty": ("$x", None),
    # no group
    "E/single": ("", 3),
}
OPTS = "--plot --idr-threshold 0.1"
# the replicate pairs as nf_peak_idr writes them: name, a, b, ptype, opts
PAIRS = [
    ("_dox/D_b1_vs_D_b2", "D/b1", "D/b2", "broadPeak", ""),
    ("g/A_ip1_vs_A_ip2", "A/ip1", "A/ip2", "narrowPeak", OPTS),
    ("g/A_ip1_vs_B_ip1", "A/ip1", "B/ip1", "narrowPeak", OPTS),
    ("g/A_ip2_vs_B_ip1", "A/ip2", "B/ip1", "narrowPeak", OPTS),
    ("k/B_few_vs_B_ok", "B/few", "B/ok", "narrowPeak", ""),
    ("m_n/C_broad_vs_C_narrow", "C/broad", "C/narrow", "", ""),
]


def _label(sample):
    return re.sub(r"[^A-Za-z0-9_]", "_", sample)


def _peak(tool, sample, bamtype):
    return f"PEAKS/map/{tool}/{sample}_peak_{bamtype}.bed.gz"


def _prefix(tool, bamtype):
    return f"PEAKS/map/{tool}/CONSENSUS/consensus_{bamtype}"


def _conslog(tool, bamtype):
    return f"LOGS/map/{tool}/PEAKS/{tool}/peakconsensus_{bamtype}.log"


def _idr(tool, pair, bamtype, ext="idr.txt.gz"):
    return f"PEAKS/map/{tool}/IDR/{pair}_{bamtype}.{ext}"


def _idrlog(tool, pair, bamtype):
    return f"LOGS/map/{tool}/PEAKS/{tool}/IDR/{pair}_{bamtype}.log"


def _table(tool, bamtype):
    return f"PEAKS/map/{tool}/IDR/idr_{bamtype}_mqc.tsv"


def _tablelog(tool, bamtype):
    return f"LOGS/map/{tool}/PEAKS/{tool}/peakidr_{bamtype}.log"


def _tree(root, tool, samples):
    """Input of a run: the published peak files of FindPeaks below root. The peak file
    is a link to the file MACS wrote next to it, an empty file for a BAM without reads."""
    for sample, (_, number) in samples.items():
        for bamtype in TYPES:
            path = root / _peak(tool, sample, bamtype)
            path.parent.mkdir(parents=True, exist_ok=True)
            if number is None:
                path.write_bytes(gzip.compress(b""))
                continue
            count = number - (1 if bamtype == "sorted_unique" else 0)
            macs = path.with_name(path.name.replace(".bed.gz", "_peaks.narrowPeak.gz"))
            smkidr._write_peaks(macs, ([1000] * 5 + [100] * count)[:count])
            path.symlink_to(macs.name)


@pytest.fixture
def bindir(tmp_path):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    path = tmp_path / "bin"
    path.mkdir()
    (path / "idr").write_text(FAKE_IDR)
    (path / "idr").chmod(0o755)
    return path


def _env(bindir, calls, extra=None):
    env = dict(os.environ, FAKE_CALLS=str(calls), **(extra or {}))
    if "FAKE_IDR" not in (extra or {}):
        env.pop("FAKE_IDR", None)
    # python3 of the rules is the interpreter of the tests
    env["PATH"] = str(bindir) + os.pathsep + os.path.dirname(sys.executable) + os.pathsep + env["PATH"]
    return env


def _consensus_meta(samples, minreps=2):
    """PEAKCONSENSUS as nf_peak_consensus writes it."""
    names = sorted(samples)
    return {
        "samples": names, "labels": [_label(x) for x in names],
        "groups": [samples[x][0].replace(",", "_") for x in names], "minreps": minreps,
    }


def _idr_meta(pairs):
    """PEAKIDRPAIRS as nf_peak_idr writes it."""
    return {"pairs": [dict(zip(("name", "a", "b", "ptype", "opts"), x)) for x in pairs]}


# --------------------------------------------------------------------------- #
# Snakemake: the shells of the rules, as test_peak_consensus.py and test_peak_idr.py
# --------------------------------------------------------------------------- #


def _smk(root, cmd, env):
    # Snakemake runs the shell of a rule in bash strict mode
    return subprocess.run(["bash", "-c", "set -euo pipefail; " + cmd], cwd=root, env=env, capture_output=True,
                          text=True, timeout=60)


def _smk_consensus(root, bindir, tool, bamtype, samples, minreps=2):
    meta = _consensus_meta(samples, minreps)
    (root / _conslog(tool, bamtype)).parent.mkdir(parents=True, exist_ok=True)
    cmd = smk_utils.format(
        smkcons._rule_shell(),
        params=SimpleNamespace(
            bins=str(REPO / "scripts"), peaks=",".join(_peak(tool, x, bamtype) for x in meta["samples"]),
            samples=",".join(meta["labels"]), groups=",".join(meta["groups"]), minreps=minreps,
            prefix=_prefix(tool, bamtype)),
        log=_conslog(tool, bamtype), threads=1)
    return _smk(root, cmd, _env(bindir, root / "calls" / "consensus.txt"))


def _smk_idr(root, bindir, tool, pair, bamtype, extra=None):
    name, a, b, ptype, opts = pair
    out, log = _idr(tool, name, bamtype), _idrlog(tool, name, bamtype)
    txt = root / _idr(tool, name, bamtype, "idr.txt")
    for path in (out, log):
        (root / path).parent.mkdir(parents=True, exist_ok=True)
    cmd = smk_utils.format(
        smkidr._shell("PeakIDR"),
        input=SimpleNamespace(a=_peak(tool, a, bamtype), b=_peak(tool, b, bamtype)),
        output=SimpleNamespace(idr=out, ilog=_idr(tool, name, bamtype, "idr.log"), txt=str(txt.relative_to(root))),
        params=SimpleNamespace(ptype=ptype, opts=opts),
        wildcards=SimpleNamespace(pair=name, type=bamtype),
        log=log, threads=1)
    calls = root / "calls" / "idr" / f"{name}_{bamtype}.txt"
    calls.parent.mkdir(parents=True, exist_ok=True)
    if calls.exists():
        calls.unlink()
    proc = _smk(root, cmd, _env(bindir, calls, extra))
    # temp() of the rule
    if proc.returncode == 0:
        txt.unlink()
    return proc, calls


def _smk_table(root, bindir, tool, bamtype, pairs):
    for path in (_table(tool, bamtype), _tablelog(tool, bamtype)):
        (root / path).parent.mkdir(parents=True, exist_ok=True)
    cmd = smk_utils.format(
        smkidr._shell("PeakIDRSummary"),
        input=SimpleNamespace(idr=" ".join(_idr(tool, x[0], bamtype) for x in sorted(pairs))),
        output=SimpleNamespace(tab=_table(tool, bamtype)),
        params=SimpleNamespace(bins=str(REPO / "scripts")),
        wildcards=SimpleNamespace(type=bamtype), log=_tablelog(tool, bamtype), threads=1)
    return _smk(root, cmd, _env(bindir, root / "calls" / "table.txt"))


def _snakemake(root, bindir, tool, samples, pairs, minreps=2, extra=None):
    """All jobs of the run; pairs is None without IDR."""
    for bamtype in TYPES:
        proc = _smk_consensus(root, bindir, tool, bamtype, samples, minreps)
        assert proc.returncode == 0, proc.stderr
        if pairs is None:
            continue
        for pair in pairs:
            proc, _ = _smk_idr(root, bindir, tool, pair, bamtype, extra)
            assert proc.returncode == 0, (pair, proc.stderr)
        proc = _smk_table(root, bindir, tool, bamtype, pairs)
        assert proc.returncode == 0, proc.stderr


# --------------------------------------------------------------------------- #
# Nextflow
# --------------------------------------------------------------------------- #


def _source(tool):
    header = (WORKFLOWS / "header.nf").read_text()
    helpers = header[header.index("//Post-processing sub-workflows run once"):header.index("//Params from CL")]
    macs = (WORKFLOWS / f"{tool}.nf").read_text()
    # the calls as the workflow of the template makes them
    calls = re.search(r"\n(    PeakConsensus\(.*?\n    \}\n)", macs, flags=re.S).group(1)
    assert calls.count("\n") == 6 and "PeakIDRSummary(peak_idr_tables(" in calls, calls
    assert calls.count("FindPeaks.out.peak") == 2, calls
    workflow = "\nworkflow {\n" + PEAKS_CHANNEL + calls.replace("FindPeaks.out.peak", "peaks") + "}\n"
    return (PREFIX.replace("TOOL", tool) + helpers + (WORKFLOWS / "peakconsensus.nf").read_text()
            + (WORKFLOWS / "peakidr.nf").read_text() + workflow)


def _nextflow(root, bindir, tool, samples, pairs, minreps=2, extra=None, files=None, consensus=True, resume=False):
    """pairs is None without IDR; files are the samples FindPeaks has a peak file for."""
    workflow = root / "peaks.nf"
    workflow.write_text(nf_paramize(_source(tool)))
    args = ["--BINS", str(REPO / "scripts"), "--PEAKFILES", ",".join(sorted(samples) if files is None else files)]
    if consensus:
        args += ["--PEAKCONSENSUS", json.dumps(_consensus_meta(samples, minreps))]
    if pairs is not None:
        args += ["--PEAKIDR", "enabled", "--PEAKIDRPAIRS", json.dumps(_idr_meta(pairs))]
    env = _env(bindir, "calls.txt", extra)
    env["JAVA_TOOL_OPTIONS"] = "-XX:-UseContainerSupport"
    return subprocess.run(
        ["nextflow", "run", str(workflow), "-ansi-log", "false", "-work-dir", str(root / "work")]
        + (["-resume"] if resume else []) + args,
        cwd=root, capture_output=True, text=True, timeout=600, env=env,
    )


def _scripts(root, marker):
    return [x for x in (root / "work").glob("*/*/.command.sh") if marker in x.read_text()]


def _task_calls(root, marker):
    """Tool calls of the task whose script holds marker; the fake idr writes them to
    calls.txt in the work directory of the task."""
    found = _scripts(root, marker)
    assert len(found) == 1, (marker, found)
    calls = found[0].parent / "calls.txt"
    return calls.read_text().splitlines() if calls.exists() else []


def _tasks(root):
    return len(list((root / "work").glob("*/*/.command.sh")))


def _published(root, tops=("PEAKS", "LOGS")):
    """Published files below root: path -> link target, or None for a file."""
    return {
        str(p.relative_to(root)): (os.readlink(p) if p.is_symlink() else None)
        for top in tops for p in (root / top).rglob("*") if p.is_symlink() or p.is_file()
    }


def _content(path):
    """Content of a published file; of a gzip file what it holds, the name and the time
    in its header differ."""
    data = path.read_bytes()
    return gzip.decompress(data) if path.name.endswith(".gz") else data


def _gz_lines(path):
    return gzip.decompress(path.read_bytes()).decode().splitlines()


def _assert_same(nf, smk):
    published, expected = _published(nf), _published(smk)
    assert sorted(published) == sorted(expected)
    assert published == expected
    for path in published:
        assert _content(nf / path) == _content(smk / path), path
    return published


@pytest.mark.parametrize("tool", TOOLS)
def test_nextflow_writes_what_snakemake_writes(tmp_path, bindir, tool):
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, tool, SAMPLES)
    _snakemake(smk, bindir, tool, SAMPLES, PAIRS)
    result = _nextflow(nf, bindir, tool, SAMPLES, PAIRS)
    assert result.returncode == 0, result.stdout + result.stderr

    # same paths, same content, the logs as well
    published = _assert_same(nf, smk)
    inputs = set()
    for sample, (_, number) in SAMPLES.items():
        for bamtype in TYPES:
            inputs.add(_peak(tool, sample, bamtype))
            if number is not None:
                inputs.add(_peak(tool, sample, bamtype).replace(".bed.gz", "_peaks.narrowPeak.gz"))
    assert inputs <= set(published)
    written = set(published) - inputs
    expected = set()
    for bamtype in TYPES:
        expected |= {_prefix(tool, bamtype) + ext for ext in (".bed.gz", ".saf", ".gtf.gz", ".boolean.tsv.gz")}
        expected |= {_conslog(tool, bamtype), _table(tool, bamtype), _tablelog(tool, bamtype)}
        for name, _, _, ptype, opts in PAIRS:
            expected |= {_idr(tool, name, bamtype), _idr(tool, name, bamtype, "idr.log"), _idrlog(tool, name, bamtype)}
            if "--plot" in opts:
                # no output of the Snakemake rule, but idr leaves it next to the result
                expected.add(_idr(tool, name, bamtype, "idr.txt.png"))
    assert written == expected
    # the result before gzip is temp() in Snakemake and not published by Nextflow
    assert not [x for x in published if x.endswith(".idr.txt")]
    # regular files, nothing links into the work directory
    assert all(published[x] is None for x in written)
    assert 2 + 2 * len(PAIRS) + 2 == _tasks(nf) == 16

    # PeakConsensus: one set per BAM type from the samples of all conditions
    names = sorted(SAMPLES)
    for bamtype, peaks, kept in (("sorted", 210, 25), ("sorted_unique", 200, 24)):
        prefix = _prefix(tool, bamtype)
        assert (nf / _conslog(tool, bamtype)).read_text() == (
            f"PeakConsensus: 11 samples, {peaks} peaks read, {kept} consensus peaks (minreps 2)\n")
        table = _gz_lines(nf / (prefix + ".boolean.tsv.gz"))
        # the columns are the labels in the order of the samples, A/ip1 and B/ip1 are two
        assert table[0].split("\t") == ["peak_id"] + [_label(x) for x in names]
        assert len(table) == kept + 1 == len(_gz_lines(nf / (prefix + ".bed.gz"))) + 1
        assert len((nf / (prefix + ".saf")).read_text().splitlines()) == kept + 1
        # first interval: every sample with peaks; interval 22 (23 for sorted): no B/ip1
        first = dict(zip(table[0].split("\t")[1:], table[1].split("\t")[1:]))
        assert first == {_label(x): ("0" if SAMPLES[x][1] is None else "1") for x in names}
        late = dict(zip(table[0].split("\t")[1:], table[kept - 2].split("\t")[1:]))
        assert (late["A_ip1"], late["A_ip2"], late["B_ip1"], late["B_ok"], late["B_few"]) == ("1", "1", "0", "1", "0")
        # the script got the files of the rule, the labels and the groups as they are
        script = _scripts(nf, f"--prefix '{prefix}' ")
        assert len(script) == 1
        text = script[0].read_text()
        assert "--peaks='" + ",".join(_peak(tool, x, bamtype) for x in names) + "' " in text
        assert "--groups='g,g,k,g,k,m n,m n,-dox,-dox,$x,' --minreps 2 " in text

    # PeakIDR: idr on the two peak files of the pair, as the rule calls it
    for bamtype in TYPES:
        for pair in PAIRS:
            name, a, b, ptype, opts = pair
            calls = _task_calls(nf, f'" > {_idrlog(tool, name, bamtype)};')
            smkcalls = smk / "calls" / "idr" / f"{name}_{bamtype}.txt"
            assert calls == (smkcalls.read_text().splitlines() if smkcalls.exists() else []), (name, bamtype)
            log = (nf / _idrlog(tool, name, bamtype)).read_text()
            result = _gz_lines(nf / _idr(tool, name, bamtype))
            if name.startswith(("k/", "m_n/")):
                assert calls == [] and result == []
                reason = ("fewer than 20 peaks in a sample" if name.startswith("k/")
                          else "one sample has narrow and one has broad peaks")
                assert log.endswith(f"IDR skipped for {name}: {reason}\n")
                assert (nf / _idr(tool, name, bamtype, "idr.log")).read_text() == f"IDR skipped for {name}: {reason}\n"
                continue
            txt = _idr(tool, name, bamtype, "idr.txt")
            assert calls == [
                f"idr --samples {_peak(tool, a, bamtype)} {_peak(tool, b, bamtype)} --input-file-type {ptype} "
                f"--rank signal.value --output-file {txt} --log-output-file {_idr(tool, name, bamtype, 'idr.log')}"
                + (" " + opts if opts else "")]
            count = SAMPLES[a][1] - (1 if bamtype == "sorted_unique" else 0)
            assert len(result) == count
            assert log == f"IDR of {name}: {count} peaks in {_peak(tool, a, bamtype)}, " \
                          f"{SAMPLES[b][1] - (1 if bamtype == 'sorted_unique' else 0)} peaks in {_peak(tool, b, bamtype)}\n"
            assert (nf / _idr(tool, name, bamtype, "idr.txt.png")).exists() == ("--plot" in opts)

    # PeakIDRSummary: one row per pair in the order of the pairs, named without the group
    for bamtype in TYPES:
        rows = [x for x in (nf / _table(tool, bamtype)).read_text().splitlines() if not x.startswith("#")]
        minus = 1 if bamtype == "sorted_unique" else 0
        assert rows == [
            smkidr.COLUMNS,
            f"D_b1_vs_D_b2\t{21 - minus}\t5", f"A_ip1_vs_A_ip2\t{25 - minus}\t5", f"A_ip1_vs_B_ip1\t{25 - minus}\t5",
            f"A_ip2_vs_B_ip1\t{30 - minus}\t5", "B_few_vs_B_ok\t0\t0", "C_broad_vs_C_narrow\t0\t0"]
        assert (nf / _tablelog(tool, bamtype)).read_text() == ""


def test_changed_settings_take_effect_in_a_resumed_run(tmp_path, bindir):
    """A second run of the directory with -resume, after CONSENSUS got minreps=1 and the
    tool option IDR of one pair changed. Snakemake runs a job again when its params change.
    Nextflow has to do the same: what a task needs to know is its input, so the tasks that
    are concerned run again and the others come from the cache. Then IDR is switched off:
    nothing runs, and what was written stays, as with Snakemake."""
    tool = "macs3"
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, tool, SAMPLES)
    _snakemake(smk, bindir, tool, SAMPLES, PAIRS)
    result = _nextflow(nf, bindir, tool, SAMPLES, PAIRS)
    assert result.returncode == 0, result.stdout + result.stderr
    _assert_same(nf, smk)
    assert _tasks(nf) == 16
    assert len(_gz_lines(nf / (_prefix(tool, "sorted") + ".bed.gz"))) == 25

    # the jobs Snakemake runs again: both consensus sets, the pair of group -dox for both
    # BAM types and the two tables, an input of them is new
    pairs = [(name, a, b, ptype, "--soft-idr-threshold 0.2" if name.startswith("_dox/") else opts)
             for name, a, b, ptype, opts in PAIRS]
    for bamtype in TYPES:
        proc = _smk_consensus(smk, bindir, tool, bamtype, SAMPLES, minreps=1)
        assert proc.returncode == 0, proc.stderr
        proc, _ = _smk_idr(smk, bindir, tool, pairs[0], bamtype)
        assert proc.returncode == 0, proc.stderr
        proc = _smk_table(smk, bindir, tool, bamtype, pairs)
        assert proc.returncode == 0, proc.stderr
    result = _nextflow(nf, bindir, tool, SAMPLES, pairs, minreps=1, resume=True)
    assert result.returncode == 0, result.stdout + result.stderr
    _assert_same(nf, smk)
    assert _tasks(nf) == 16 + 2 + 2 + 2
    # every interval a sample of a group has, B/ok has 40
    assert len(_gz_lines(nf / (_prefix(tool, "sorted") + ".bed.gz"))) == 40
    assert "(minreps 1)" in (nf / _conslog(tool, "sorted")).read_text()
    assert _task_calls(nf, "--soft-idr-threshold 0.2 >> " + _idrlog(tool, "_dox/D_b1_vs_D_b2", "sorted"))[0].endswith(
        " --soft-idr-threshold 0.2")

    # IDR switched off
    before = _published(nf)
    result = _nextflow(nf, bindir, tool, SAMPLES, None, minreps=1, resume=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert _tasks(nf) == 22
    assert _published(nf) == before
    _assert_same(nf, smk)


def test_without_idr_only_the_consensus_is_built(tmp_path, bindir):
    tool = "macs3"
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, tool, SAMPLES)
    _snakemake(smk, bindir, tool, SAMPLES, None)
    result = _nextflow(nf, bindir, tool, SAMPLES, None)
    assert result.returncode == 0, result.stdout + result.stderr
    published = _assert_same(nf, smk)
    assert not [x for x in published if "/IDR/" in x]
    assert _tasks(nf) == 2


def test_idr_without_pairs_writes_the_tables(tmp_path, bindir):
    """IDR is switched on, but no group has two samples: no pair, and one table per BAM
    type with its header only. One sample is one staged peak file, not a list of files."""
    tool = "macs3"
    samples = {"A/ip1": SAMPLES["A/ip1"]}
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, tool, samples)
    _snakemake(smk, bindir, tool, samples, [])
    result = _nextflow(nf, bindir, tool, samples, [])
    assert result.returncode == 0, result.stdout + result.stderr
    published = _assert_same(nf, smk)
    assert _tasks(nf) == 4
    for bamtype in TYPES:
        assert _table(tool, bamtype) in published and _tablelog(tool, bamtype) in published
        lines = (nf / _table(tool, bamtype)).read_text().splitlines()
        assert lines[0] == f"# id: 'peak_idr_{bamtype}'" and lines[-1] == smkidr.COLUMNS and len(lines) == 5
    # a group of one sample keeps its peaks
    assert len(_gz_lines(nf / (_prefix(tool, "sorted") + ".bed.gz"))) == 25
    assert sorted(x for x in published if "/IDR/" in x and x.startswith("PEAKS/")) == sorted(
        _table(tool, x) for x in TYPES)


def test_pair_that_idr_refuses_after_merging_is_skipped_by_both_engines(tmp_path, bindir):
    tool = "macs3"
    samples = {x: SAMPLES[x] for x in ("A/ip1", "A/ip2")}
    pairs = [PAIRS[1]]
    extra = {"FAKE_IDR": "fewmerged"}
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, tool, samples)
    _snakemake(smk, bindir, tool, samples, pairs, extra=extra)
    result = _nextflow(nf, bindir, tool, samples, pairs, extra=extra)
    assert result.returncode == 0, result.stdout + result.stderr
    _assert_same(nf, smk)
    name = pairs[0][0]
    line = f"IDR skipped for {name}: fewer than 20 peaks left after merging the two samples\n"
    for bamtype in TYPES:
        assert _gz_lines(nf / _idr(tool, name, bamtype)) == []
        assert (nf / _idr(tool, name, bamtype, "idr.log")).read_text() == line
        log = (nf / _idrlog(tool, name, bamtype)).read_text()
        assert "at least 20 peaks post-merge" in log and log.endswith(line)
        assert len(_task_calls(nf, f'" > {_idrlog(tool, name, bamtype)};')) == 1
        assert (nf / _table(tool, bamtype)).read_text().splitlines()[-1] == "A_ip1_vs_A_ip2\t0\t0"


# --------------------------------------------------------------------------- #
# Errors stop the run
# --------------------------------------------------------------------------- #


def test_failing_idr_stops_both_engines(tmp_path, bindir):
    """Any other failure of idr fails the rule. The log of a failed Nextflow task is not
    published, its content is shown with the error instead."""
    tool = "macs3"
    samples = {x: SAMPLES[x] for x in ("A/ip1", "A/ip2")}
    pairs = [PAIRS[1]]
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, tool, samples)
    proc, _ = _smk_idr(smk, bindir, tool, pairs[0], "sorted", {"FAKE_IDR": "fail"})
    assert proc.returncode == 1
    assert "boom" in (smk / _idrlog(tool, pairs[0][0], "sorted")).read_text()
    result = _nextflow(nf, bindir, tool, samples, pairs, extra={"FAKE_IDR": "fail"})
    assert result.returncode != 0, result.stdout + result.stderr
    assert "PeakIDR" in result.stdout + result.stderr
    # idr writes to the log of the rule only, the script shows the log of a failed task
    assert "boom" in result.stdout + result.stderr
    logs = [x for bamtype in TYPES for x in (nf / "work").glob(f"*/*/{_idrlog(tool, pairs[0][0], bamtype)}")]
    assert logs
    for log in logs:
        assert "boom" in log.read_text() and "skipped" not in log.read_text()
    assert not (nf / "PEAKS" / "map" / tool / "IDR").exists()
    assert not [x for x in _published(nf, tops=("LOGS",)) if "/IDR/" in x or "peakidr_" in x]


def test_unreadable_peak_file_stops_both_engines(tmp_path, bindir):
    """PeakConsensus.py stops on a line without coordinates, the message names the file as
    the rule knows it. Nothing is published."""
    tool = "macs3"
    samples = {x: SAMPLES[x] for x in ("A/ip1", "A/ip2")}
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, tool, samples)
        for bamtype in TYPES:
            bad = root / _peak(tool, "A/ip2", bamtype)
            bad.unlink()
            bad.write_bytes(gzip.compress(b"chr1\tstart\tend\n"))
    message = f"ERROR: {_peak(tool, 'A/ip2', 'sorted')}:1: no chromosome, start and end in the first three columns"
    proc = _smk_consensus(smk, bindir, tool, "sorted", samples)
    assert proc.returncode == 1
    assert (smk / _conslog(tool, "sorted")).read_text().startswith(message)
    result = _nextflow(nf, bindir, tool, samples, None)
    assert result.returncode != 0, result.stdout + result.stderr
    assert "PeakConsensus" in result.stdout + result.stderr
    # the task of either BAM type can be the one that stops the run
    output = result.stdout + result.stderr
    assert message in output or message.replace("_sorted.", "_sorted_unique.") in output, output
    assert not (nf / "PEAKS" / "map" / tool / "CONSENSUS").exists()
    assert not (nf / "LOGS").exists()


def test_run_without_the_consensus_parameter_stops(tmp_path, bindir):
    """The samples, groups and minreps are never guessed in the template."""
    nf = tmp_path / "nf"
    _tree(nf, "macs3", {"A/ip1": SAMPLES["A/ip1"]})
    result = _nextflow(nf, bindir, "macs3", {"A/ip1": SAMPLES["A/ip1"]}, None, consensus=False)
    assert result.returncode != 0, result.stdout + result.stderr
    assert "peak_run_meta: parameter 'PEAKCONSENSUS' is not set" in result.stdout + result.stderr
    assert _tasks(nf) == 0


@pytest.mark.parametrize("files,found", [
    # a sample of the set without peak file
    (["A/ip1"], "[A/ip1]"),
    # a peak file of a sample that is not in the set
    (["A/ip1", "A/ip2", "B/ip1"], "[A/ip1, A/ip2, B/ip1]"),
])
def test_consensus_is_never_built_from_other_samples_than_the_set(tmp_path, bindir, files, found):
    tool = "macs3"
    samples = {x: SAMPLES[x] for x in ("A/ip1", "A/ip2")}
    nf = tmp_path / "nf"
    _tree(nf, tool, {x: SAMPLES[x] for x in set(files) | set(samples)})
    result = _nextflow(nf, bindir, tool, samples, None, files=files)
    assert result.returncode != 0, result.stdout + result.stderr
    assert re.search(r"peak_consensus_inputs: files of type sorted(_unique)? for " + re.escape(found)
                     + r", expected for \[A/ip1, A/ip2\]", result.stdout + result.stderr), result.stdout + result.stderr
    assert not (nf / "PEAKS" / "map" / tool / "CONSENSUS").exists()


def test_pair_of_a_sample_without_peak_file_stops_the_run(tmp_path, bindir):
    """A pair that cannot be built is an error, not a table with fewer rows, also when it
    is the only pair and no result arrives at all."""
    tool = "macs3"
    samples = {x: SAMPLES[x] for x in ("A/ip1", "A/ip2")}
    nf = tmp_path / "nf"
    _tree(nf, tool, samples)
    pairs = [("g/A_ip1_vs_B_ip1", "A/ip1", "B/ip1", "narrowPeak", "")]
    result = _nextflow(nf, bindir, tool, samples, pairs)
    assert result.returncode != 0, result.stdout + result.stderr
    assert re.search(r"peak_idr_tables: files of type sorted(_unique)? for \[\], expected for \[g/A_ip1_vs_B_ip1\]",
                     result.stdout + result.stderr), result.stdout + result.stderr
    assert not (nf / "PEAKS" / "map" / tool / "IDR").exists()
