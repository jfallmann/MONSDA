"""FilterPeakBam and FindPeaks of the Nextflow MACS templates, run with Nextflow.

The processes are taken from ``workflows/peakfilter.nf`` and ``workflows/macs{2,3}.nf`` and
run in a small workflow on the helpers of ``header.nf``, with the fake ``samtools``,
``bedtools`` and peak caller of ``test_peak_filter.py`` and ``test_findpeaks_shell.py``
(a text file stands for a BAM). The shells of the Snakemake rules run on the same input
in a second directory. What both engines write has to be the same: the published paths,
links, file contents, logs and the calls of the tools.

So this checks the scripts and the wiring of the channels, not the real tools.
"""

import gzip
import json
import os
import re
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

smk_utils = pytest.importorskip("snakemake.utils")

import test_findpeaks_shell as smkfind  # noqa: E402
import test_peak_filter as smkfilter  # noqa: E402

from MONSDA.Workflows import nf_paramize  # noqa: E402

# every test of this file starts Nextflow
pytestmark = pytest.mark.engine

REPO = Path(__file__).resolve().parents[1]
WORKFLOWS = REPO / "workflows"
# macs2.nf and macs2.smk are the templates of macs3 up to the name of the tool and
# MACS3_NUM_THREADS, compared as whole files in test_peaks_nf_parity.py
# (test_macs2_template_is_the_macs3_template): one run, for macs3
TOOLS = ["macs3"]

PREFIX = """def get_always(parameter){
    return params.containsKey(parameter) ? params[parameter] : null
}
BINS = get_always('BINS')
COMBO = 'map'
SCOMBO = 'map/TOOL'
PEAKSENV = 'TOOL'
PEAKSBIN = 'fakemacs'
PEAKSAMPLES = get_always('PEAKSAMPLES').split(',')
LONGSAMPLES = PEAKSAMPLES
PEAKTYPES = ['sorted']
"""

HEADER = smkfilter.HEADER
BAM = smkfilter.BAM
ONLY_BLACK = HEADER + "r3\t0\tchr2\tblack\n"

# sample key -> BAM, index next to it, FILTER, BLACKLIST and read layout of the sample
CASES = {
    # no FILTER, no BLACKLIST: links to the mapped BAM and its index
    "A/s1": {},
    "A/link": {},
    # no index next to the mapped BAM: the link is indexed
    "A/noindex": {"index": False},
    # same sample name in a second condition
    "B/s1": {"filter": "-q 30"},
    "B/filter": {"filter": "-q 30 -F 1804"},
    # one argument of samtools with blanks and characters of the shell
    "B/quoted": {"filter": "-e 'mapq >= 30 && !flag.dup'"},
    "C/black": {"blacklist": "GENOMES/bl.bed"},
    "C/blackgz": {"filter": "-q 30", "blacklist": "GENOMES/bl.bed.gz"},
    # a chromosome of the blacklist that the BAM does not have is named in the log
    "C/partly": {"blacklist": "GENOMES/partly.bed"},
    # no read left
    "D/nothing": {"bam": ONLY_BLACK, "blacklist": "GENOMES/bl.bed"},
    "D/empty": {"bam": ONLY_BLACK, "blacklist": "GENOMES/bl.bed"},
    # paired-end: whole pairs only
    "E/paired": {"bam": smkfilter.PAIRED, "filter": "-q 30", "blacklist": "GENOMES/chr1.bed", "layout": "paired"},
}

# PEAKSAMPLES: 'ip' or 'ip:control'
ENTRIES = [
    "A/s1:B/s1",          # control with the file name of the IP
    "A/noindex",          # no control
    "B/filter:A/link",
    "B/quoted",
    "C/black:D/nothing",  # control without reads
    "C/blackgz",
    "C/partly:A/link",    # one control for several IPs
    "D/empty:A/link",     # IP without reads
    "E/paired:A/link",
]
IPS = [x.split(":")[0] for x in ENTRIES]
CONTROL = {x.split(":")[0]: x.split(":")[1] for x in ENTRIES if ":" in x}
FORMAT = {ip: "BAMPE" if ip == "E/paired" else "BAM" for ip in IPS}
# FINDPEAKS of the conditions
FINDPEAKS = {"A": "-g 1", "B": "-g 2 -q 0.1", "C": "-g 3 --broad", "D": "-g 4", "E": "-g 5"}

BLACKLISTS = {
    "GENOMES/bl.bed": "chr2\t0\t100\n",
    "GENOMES/bl.bed.gz": "chr2\t0\t100\n",
    "GENOMES/partly.bed": "chrUn_other\t0\t100\nchr2\t5\t10\n",
    "GENOMES/chr1.bed": "chr1\t0\t100\n",
    "GENOMES/other.bed": "2\t0\t100\n",
}


def _cond(sample):
    return sample.rsplit("/", 1)[0]


def _name(sample):
    return sample.rsplit("/", 1)[1]


def _mapped(sample):
    return f"MAPPED/map/{sample}_mapped_sorted.bam"


def _filtered(tool, sample):
    return f"PEAKS/map/{tool}/FILTERED/{sample}_mapped_sorted.bam"


def _filterlog(tool, sample):
    return f"LOGS/map/{tool}/{sample}/PEAKS/{tool}/filterpeakbam_sorted.log"


def _peak(tool, sample):
    return f"PEAKS/map/{tool}/{sample}_peak_sorted.bed.gz"


def _peaklog(tool, sample):
    return f"LOGS/map/{tool}/{sample}/PEAKS/{tool}/findpeaks_macs_sorted.log"


def _tree(root, cases):
    """Input of a run: mapped BAMs, blacklists and TMP below root."""
    (root / "TMP").mkdir(parents=True)
    for sample, case in cases.items():
        bam = root / _mapped(sample)
        bam.parent.mkdir(parents=True, exist_ok=True)
        bam.write_text(case.get("bam", BAM))
        if case.get("index", True):
            Path(str(bam) + ".bai").write_text("index")
    for name, content in BLACKLISTS.items():
        path = root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        if name.endswith(".gz"):
            with gzip.open(path, "wt") as fh:
                fh.write(content)
        else:
            path.write_text(content)


@pytest.fixture
def bindir(tmp_path):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    path = tmp_path / "bin"
    path.mkdir()
    for name, script in (("samtools", smkfilter.FAKE_SAMTOOLS), ("bedtools", smkfilter.FAKE_BEDTOOLS),
                         ("fakemacs", smkfind.FAKE_MACS)):
        (path / name).write_text(script)
        (path / name).chmod(0o755)
    return path


def _env(bindir, calls, extra=None):
    env = dict(os.environ, FAKE_CALLS=str(calls), **(extra or {}))
    for name in ("MACS3_NUM_THREADS", "FAKE_FAIL", "FAKE_NOTHING", "FAKE_PEAK"):
        if name not in (extra or {}):
            env.pop(name, None)
    env["PATH"] = str(bindir) + os.pathsep + env["PATH"]
    return env


# --------------------------------------------------------------------------- #
# Snakemake: the shells of the rules, as test_peak_filter.py and test_findpeaks_shell.py
# --------------------------------------------------------------------------- #


def _smk(root, cmd, env):
    # Snakemake runs the shell of a rule in bash strict mode
    return subprocess.run(["bash", "-c", "set -euo pipefail; " + cmd], cwd=root, env=env, capture_output=True, text=True)


def _smk_filter(root, bindir, tool, sample, case, extra=None):
    out, log = _filtered(tool, sample), _filterlog(tool, sample)
    for path in (out, log):
        (root / path).parent.mkdir(parents=True, exist_ok=True)
    cmd = smk_utils.format(
        smkfilter._shell(),
        input=SimpleNamespace(bam=_mapped(sample), blacklist=case.get("blacklist", "")),
        output=SimpleNamespace(bam=out, bai=out + ".bai"),
        params=SimpleNamespace(
            filter=case.get("filter", ""),
            layout=case.get("layout", "single"),
            link=os.path.relpath(_mapped(sample), os.path.dirname(out)),
            bins=str(REPO / "scripts"),
        ),
        log=log,
        threads=1,
    )
    calls = root / "calls" / "filter" / (sample + ".txt")
    calls.parent.mkdir(parents=True, exist_ok=True)
    return _smk(root, cmd, _env(bindir, calls, extra)), calls


def _smk_find(root, bindir, tool, sample, ppara):
    out, log = _peak(tool, sample), _peaklog(tool, sample)
    for path in (out, log):
        (root / path).parent.mkdir(parents=True, exist_ok=True)
    # Snakemake removes the declared output of a job before it runs
    if (root / out).is_symlink() or (root / out).exists():
        (root / out).unlink()
    control = _filtered(tool, CONTROL[sample]) if sample in CONTROL else ""
    cmd = smk_utils.format(
        smkfind._shell(tool),
        input=SimpleNamespace(bam=_filtered(tool, sample), control=control),
        output=SimpleNamespace(peak=out),
        params=SimpleNamespace(
            pairing=f"-c {control}" if control else "",
            ppara=ppara,
            peak="fakemacs",
            outdir=os.path.dirname(out),
            outname=_name(sample) + "_peak_sorted",
            peakext="broadPeak" if "--broad" in ppara.split() else "narrowPeak",
            mapmode=FORMAT[sample],
        ),
        log=log,
        threads=1,
    )
    calls = root / "calls" / "find" / (sample + ".txt")
    calls.parent.mkdir(parents=True, exist_ok=True)
    if calls.exists():
        calls.unlink()
    return _smk(root, cmd, _env(bindir, calls)), calls


def _snakemake(root, bindir, tool, findpeaks):
    """All jobs of the run: every BAM is filtered, then peaks are called for the IPs."""
    for sample, case in CASES.items():
        proc, _ = _smk_filter(root, bindir, tool, sample, case)
        assert proc.returncode == 0, (sample, proc.stderr)
    for sample in IPS:
        proc, _ = _smk_find(root, bindir, tool, sample, findpeaks[_cond(sample)])
        assert proc.returncode == 0, (sample, proc.stderr)


# --------------------------------------------------------------------------- #
# Nextflow
# --------------------------------------------------------------------------- #


def _source(tool):
    header = (WORKFLOWS / "header.nf").read_text()
    helpers = header[header.index("//Post-processing sub-workflows run once"):header.index("//Params from CL")]
    macs = (WORKFLOWS / f"{tool}.nf").read_text()
    find = "process FindPeaks{" + macs.split("process FindPeaks{")[1].split("\nprocess ")[0]
    # the two calls as the workflow of the template makes them
    calls = re.search(r"\n(    FilterPeakBam\(.*?\n    \}\)\n)", macs, flags=re.S).group(1)
    assert calls.count("\n") == 4 and "FindPeaks(peak_call_inputs(" in calls, calls
    # without the ChIP QC, whose template is no part of this workflow: it adds the BAMs of
    # samples that are neither IP nor control, see test_peaks_nf_qc.py
    assert calls.count(".mix(peak_qc_filter_inputs())") == 1, calls
    calls = calls.replace(".mix(peak_qc_filter_inputs())", "")
    workflow = "\nworkflow {\n" + calls + "}\n"
    return PREFIX.replace("TOOL", tool) + helpers + (WORKFLOWS / "peakfilter.nf").read_text() + find + workflow


def _meta(cases, ips):
    """PEAKBAMS as nf_peak_bams writes it: empty values are left out, IPs have a format."""
    meta = {}
    for sample, case in cases.items():
        entry = {key: case[key] for key in ("filter", "blacklist") if case.get(key)}
        entry["layout"] = case.get("layout", "single")
        if sample in ips:
            entry["format"] = {"sorted": FORMAT.get(sample, "BAM")}
        meta[sample] = entry
    return meta


def _nextflow(root, bindir, tool, entries, cases, findpeaks, extra=None, meta=None, resume=False):
    workflow = root / "peaks.nf"
    workflow.write_text(nf_paramize(_source(tool)))
    ips = [x.split(":")[0] for x in entries]
    args = [
        "--BINS", str(REPO / "scripts"),
        "--PEAKSAMPLES", ",".join(entries),
        "--PEAKBAMS", json.dumps(_meta(cases, ips) if meta is None else meta),
        f"--{tool}_condparams", json.dumps({cond: {"FINDPEAKS": opt} for cond, opt in findpeaks.items()}),
    ]
    env = _env(bindir, "calls.txt", extra)
    env["JAVA_TOOL_OPTIONS"] = "-XX:-UseContainerSupport"
    return subprocess.run(
        ["nextflow", "run", str(workflow), "-ansi-log", "false", "-work-dir", str(root / "work")]
        + (["-resume"] if resume else []) + args,
        cwd=root, capture_output=True, text=True, timeout=600, env=env,
    )


def _task_calls(root, marker):
    """Tool calls of the task whose script holds marker; the fake tools write them to
    calls.txt in the work directory of the task."""
    found = [x.parent for x in (root / "work").glob("*/*/.command.sh") if marker in x.read_text()]
    assert len(found) == 1, (marker, found)
    calls = found[0] / "calls.txt"
    return calls.read_text().splitlines() if calls.exists() else []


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


def _records(path):
    return [x.split("\t")[0] for x in path.read_text().splitlines() if not x.startswith("@")]


def _smk_call_as_nextflow(call):
    """A call of the peak caller by the Snakemake rule as the Nextflow task makes it: the
    BAMs are staged (the control below control/), MACS writes into the task directory."""
    words = call.split()
    for i, word in enumerate(words):
        if word == "-t":
            words[i + 1] = os.path.basename(words[i + 1])
        elif word == "-c":
            words[i + 1] = "control/" + os.path.basename(words[i + 1])
        elif word == "--outdir":
            words[i + 1] = "."
    return " ".join(words)


@pytest.mark.parametrize("tool", TOOLS)
def test_nextflow_writes_what_snakemake_writes(tmp_path, bindir, tool):
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, CASES)
    _snakemake(smk, bindir, tool, FINDPEAKS)
    result = _nextflow(nf, bindir, tool, ENTRIES, CASES, FINDPEAKS)
    assert result.returncode == 0, result.stdout + result.stderr

    # same paths, same links
    published, expected = _published(nf), _published(smk)
    assert sorted(published) == sorted(expected)
    assert published == expected
    # one filtered BAM with index and log per sample, one peak file and log per IP
    for sample in CASES:
        assert {_filtered(tool, sample), _filtered(tool, sample) + ".bai", _filterlog(tool, sample)} <= set(published)
    for sample in IPS:
        assert {_peak(tool, sample), _peaklog(tool, sample)} <= set(published)
    assert len([x for x in published if x.endswith("_peak_sorted.bed.gz")]) == len(IPS)
    # same content, the logs as well
    for path in published:
        assert _content(nf / path) == _content(smk / path), path

    # FilterPeakBam: relative links without FILTER and BLACKLIST, the run directory can be moved
    for sample in ("A/s1", "A/link"):
        out = nf / _filtered(tool, sample)
        assert published[_filtered(tool, sample)] == "../../../../../" + _mapped(sample)
        assert published[_filtered(tool, sample) + ".bai"] == "../../../../../" + _mapped(sample) + ".bai"
        assert out.resolve() == (nf / _mapped(sample)).resolve()
        assert (nf / _filterlog(tool, sample)).read_text() == f"no FILTER and no BLACKLIST, linking {_mapped(sample)}\n"
    assert published[_filtered(tool, "A/noindex")] and published[_filtered(tool, "A/noindex") + ".bai"] is None
    # the mapped BAMs are untouched
    for sample, case in CASES.items():
        assert (nf / _mapped(sample)).read_text() == case.get("bam", BAM) and not (nf / _mapped(sample)).is_symlink()
    assert _records(nf / _filtered(tool, "B/filter")) == ["r1", "r3"]
    assert _records(nf / _filtered(tool, "C/blackgz")) == ["r1"]
    assert (nf / _filtered(tool, "D/nothing")).read_text() == HEADER
    assert "nothing is removed for them: chrUn_other" in (nf / _filterlog(tool, "C/partly")).read_text()
    # paired-end: the mates of the alignments that FILTER and the blacklist removed are gone
    paired = (nf / _filtered(tool, "E/paired")).read_text()
    assert paired.startswith(HEADER)
    assert [tuple(x.split("\t")[:2]) for x in paired.splitlines() if not x.startswith("@")] == [
        ("p1", "99"), ("p1", "147"), ("p4", "99"), ("p4", "147"), ("p4", "2147")]
    assert smkfilter.PAIRLOG.format(3) in (nf / _filterlog(tool, "E/paired")).read_text().splitlines()
    assert smkfilter.PAIRLOG.format(3) not in (nf / _filterlog(tool, "B/filter")).read_text()
    for sample, case in CASES.items():
        log = (nf / _filterlog(tool, sample)).read_text()
        if case.get("filter") or case.get("blacklist"):
            # the log names the files of the config, not the staged ones
            assert log.startswith(
                f"filtering {_mapped(sample)}, FILTER: {case.get('filter', '')}, BLACKLIST: {case.get('blacklist', '')}\n"
            ), log

    # the tools were called as by the rule; the two ends of a pipe start in any order and
    # bedtools reads the intervals of the blacklist from the temporary directory of the job
    for sample, case in CASES.items():
        calls = _task_calls(nf, f"> {_filterlog(tool, sample)};")
        smkcalls = (smk / "calls" / "filter" / (sample + ".txt"))
        smkcalls = smkcalls.read_text().splitlines() if smkcalls.exists() else []
        calls, smkcalls = ([re.sub(r" -b TMP/filterpeakbam\.\w+/", " -b TMP/", x) for x in found]
                           for found in (calls, smkcalls))
        assert sorted(calls) == sorted(smkcalls), sample
        assert (" -b TMP/blacklist.bed" in " ".join(calls)) == bool(case.get("blacklist")), sample
    quoted = _task_calls(nf, f"> {_filterlog(tool, 'B/quoted')};")
    assert quoted[0] == f"samtools view -b -e mapq >= 30 && !flag.dup {_mapped('B/quoted')}"

    # FindPeaks: options of the condition, format of the sample, the control of the IP
    threads = "threads=1" if tool == "macs3" else "threads=unset"
    for sample in IPS:
        calls = _task_calls(nf, f'"File {_filtered(tool, sample)} empty"')
        smkcalls = smk / "calls" / "find" / (sample + ".txt")
        smkcalls = smkcalls.read_text().splitlines() if smkcalls.exists() else []
        macs = [x for x in calls if x.startswith(("callpeak", "threads="))]
        assert macs == [_smk_call_as_nextflow(x) for x in smkcalls if x.startswith(("callpeak", "threads="))], sample
        # both look at the reads of the IP first and of the control if there is one
        assert len([x for x in calls if x.startswith("samtools view")]) == len(
            [x for x in smkcalls if x.startswith("samtools view")]), sample
        if sample != "D/empty":
            assert macs[1] == threads, sample
    name = "s1_mapped_sorted.bam"
    assert _task_calls(nf, f'"File {_filtered(tool, "A/s1")} empty"')[-2:] == [
        f"callpeak -t {name} -c control/{name} --outdir . -n s1_peak_sorted -f BAM -g 1", threads]
    assert [x for x in _task_calls(nf, f'"File {_filtered(tool, "E/paired")} empty"') if x.startswith("callpeak")] == [
        "callpeak -t paired_mapped_sorted.bam -c control/link_mapped_sorted.bam --outdir . -n paired_peak_sorted "
        "-f BAMPE -g 5"]
    # a control without reads is no control, the log says so
    assert [x for x in _task_calls(nf, f'"File {_filtered(tool, "C/black")} empty"') if x.startswith("callpeak")] == [
        "callpeak -t black_mapped_sorted.bam --outdir . -n black_peak_sorted -f BAM -g 3 --broad"]
    assert (f"WARNING: control {_filtered(tool, 'D/nothing')} has no reads, calling {_filtered(tool, 'C/black')} "
            "WITHOUT control\n" in (nf / _peaklog(tool, "C/black")).read_text())
    # an IP without reads gets an empty peak file and no call
    assert not [x for x in _task_calls(nf, f'"File {_filtered(tool, "D/empty")} empty"') if x.startswith("callpeak")]
    assert _content(nf / _peak(tool, "D/empty")) == b""
    assert (nf / _peaklog(tool, "D/empty")).read_text() == f"File {_filtered(tool, 'D/empty')} empty\n"
    # the peak file is a link to the file of MACS next to it, narrowPeak or broadPeak
    assert published[_peak(tool, "A/s1")] == "s1_peak_sorted_peaks.narrowPeak.gz"
    assert published[_peak(tool, "C/black")] == "black_peak_sorted_peaks.broadPeak.gz"
    assert _content(nf / _peak(tool, "A/s1")) == b"chr1\t1\t10\tpeak\n"
    assert sorted(x.name for x in (nf / f"PEAKS/map/{tool}/C").iterdir()) == sorted(
        f"{n}_peak_sorted{suffix}" for n in ("black", "blackgz", "partly")
        for suffix in (".bed.gz", "_peaks.broadPeak.gz", "_peaks.xls"))


def _tasks(root):
    return len(list((root / "work").glob("*/*/.command.sh")))


def test_changed_settings_take_effect_in_a_resumed_run(tmp_path, bindir):
    """A second run of the directory with -resume, after FINDPEAKS of condition A got
    --broad and A/noindex a FILTER. Snakemake runs a job again when its params change.
    Nextflow has to do the same: the settings of a sample are inputs of its tasks, so
    the tasks of the changed samples run again and the others come from the cache.
    MACS writes narrowPeak and summits or broadPeak, the files of the earlier run are no
    declared outputs: Snakemake removes them in the shell, Nextflow has to remove the
    published ones, or the narrowPeak of the first run stays next to the broadPeak."""
    tool = "macs3"
    cases = {x: dict(CASES[x]) for x in ("A/s1", "B/s1", "A/noindex", "B/quoted")}
    entries = ["A/s1:B/s1", "A/noindex", "B/quoted"]
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, cases)

    def check(options, kind):
        published = _published(nf)
        assert published == _published(smk)
        for path in published:
            assert _content(nf / path) == _content(smk / path), path
        names = sorted(x.name for x in (nf / f"PEAKS/map/{tool}/A").iterdir())
        assert names == sorted(
            f"{n}_peak_sorted{suffix}" for n in ("s1", "noindex") for suffix in [".bed.gz", "_peaks.xls"] + kind)
        assert published[_peak(tool, "A/s1")] == "s1_peak_sorted" + kind[0]
        assert _content(nf / _peak(tool, "A/s1")) == b"chr1\t1\t10\tpeak\n"
        # condition B keeps its options
        assert published[_peak(tool, "B/quoted")] == "quoted_peak_sorted_peaks.narrowPeak.gz"
        for sample, case in cases.items():
            assert (nf / _mapped(sample)).read_text() == case.get("bam", BAM), sample

    # first run
    for sample, case in cases.items():
        proc, _ = _smk_filter(smk, bindir, tool, sample, case)
        assert proc.returncode == 0, proc.stderr
    for sample in ("A/s1", "A/noindex", "B/quoted"):
        proc, _ = _smk_find(smk, bindir, tool, sample, FINDPEAKS[_cond(sample)])
        assert proc.returncode == 0, proc.stderr
    result = _nextflow(nf, bindir, tool, entries, cases, FINDPEAKS)
    assert result.returncode == 0, result.stdout + result.stderr
    check(FINDPEAKS, ["_peaks.narrowPeak.gz", "_summits.bed"])
    assert _published(nf)[_filtered(tool, "A/noindex")] is not None
    assert _tasks(nf) == 7

    # second run: the jobs Snakemake runs again
    broad = dict(FINDPEAKS, A="-g 1 --broad")
    cases["A/noindex"]["filter"] = "-q 30"
    for path in (_filtered(tool, "A/noindex"), _filtered(tool, "A/noindex") + ".bai"):
        (smk / path).unlink()
    proc, _ = _smk_filter(smk, bindir, tool, "A/noindex", cases["A/noindex"])
    assert proc.returncode == 0, proc.stderr
    for sample in ("A/s1", "A/noindex"):
        proc, _ = _smk_find(smk, bindir, tool, sample, broad["A"])
        assert proc.returncode == 0, proc.stderr
    result = _nextflow(nf, bindir, tool, entries, cases, broad, resume=True)
    assert result.returncode == 0, result.stdout + result.stderr
    check(broad, ["_peaks.broadPeak.gz"])
    # the link became a filtered BAM
    assert _published(nf)[_filtered(tool, "A/noindex")] is None
    assert _records(nf / _filtered(tool, "A/noindex")) == ["r1", "r3"]
    assert _published(nf)[_filtered(tool, "A/s1")] == "../../../../../" + _mapped("A/s1")
    # one BAM filtered again, the peaks of the two IPs of A called again, the rest is cached
    assert _tasks(nf) == 7 + 3


# --------------------------------------------------------------------------- #
# Errors stop the run
# --------------------------------------------------------------------------- #

FAILURES = {
    # a blacklist that shares no chromosome name with the BAM would remove nothing
    "chromosomes": ({"blacklist": "GENOMES/other.bed"}, None, "ERROR: no blacklist chromosome found in BAM header"),
    # an argument that changes what samtools view writes
    "nobam": ({"filter": "-c"}, None,
              "ERROR: no valid BAM after filtering MAPPED/map/A/s1_mapped_sorted.bam, FILTER has to select reads"),
    # samtools fails and bedtools at the end of the pipe does not. Snakemake runs a shell
    # with pipefail, Nextflow runs bash -ue: without the pipefail of the script the task
    # would go on to the check of the BAM
    "pipe": ({"filter": "-q 30", "blacklist": "GENOMES/bl.bed"}, {"FAKE_FAIL": "samtools", "FAKE_NOTHING": "1"}, None),
    "bedtools": ({"blacklist": "GENOMES/bl.bed"}, {"FAKE_FAIL": "bedtools"}, None),
}


@pytest.mark.parametrize("failure", sorted(FAILURES))
def test_failures_of_the_filter_stop_both_engines(tmp_path, bindir, failure):
    case, extra, message = FAILURES[failure]
    tool = "macs3"
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, {"A/s1": case})
    proc, smkcalls = _smk_filter(smk, bindir, tool, "A/s1", case, extra)
    assert proc.returncode != 0
    result = _nextflow(nf, bindir, tool, ["A/s1"], {"A/s1": case}, FINDPEAKS, extra)
    assert result.returncode != 0, result.stdout + result.stderr
    assert "FilterPeakBam" in result.stdout + result.stderr
    if message:
        assert message in proc.stderr
        assert message in result.stdout + result.stderr
        # and in the log of the task, a failed task publishes nothing
        logs = list((nf / "work").glob(f"*/*/{_filterlog(tool, 'A/s1')}"))
        assert len(logs) == 1 and message in logs[0].read_text()
    else:
        # stopped where the pipe failed
        calls = _task_calls(nf, f"> {_filterlog(tool, 'A/s1')};")
        for done in (calls, smkcalls.read_text().splitlines()):
            assert [x for x in done if x.startswith("samtools view -b")], done
            assert not [x for x in done if x.startswith(("samtools quickcheck", "samtools index"))], done
    assert not (nf / "PEAKS").exists()


def test_blacklist_that_does_not_exist_stops_the_run(tmp_path, bindir):
    """An input of the Snakemake rule, a missing one stops the workflow before any job."""
    nf = tmp_path / "nf"
    case = {"blacklist": "GENOMES/nosuch.bed"}
    _tree(nf, {"A/s1": case})
    result = _nextflow(nf, bindir, "macs3", ["A/s1"], {"A/s1": case}, FINDPEAKS)
    assert result.returncode != 0, result.stdout + result.stderr
    assert "nosuch.bed" in result.stdout + result.stderr
    assert not (nf / "PEAKS").exists() and not list((nf / "work").glob("*/*/.command.sh"))


def test_sample_without_entry_in_peakbams_stops_the_run(tmp_path, bindir):
    """The values of a sample are never taken from another sample or left empty."""
    nf = tmp_path / "nf"
    _tree(nf, {"A/s1": {}, "B/s1": {}})
    result = _nextflow(nf, bindir, "macs3", ["A/s1:B/s1"], {"A/s1": {}, "B/s1": {}}, FINDPEAKS,
                       meta={"A/s1": {"layout": "single", "format": {"sorted": "BAM"}}})
    assert result.returncode != 0, result.stdout + result.stderr
    assert "sample_meta: no entry for sample 'B/s1' in PEAKBAMS" in result.stdout + result.stderr
