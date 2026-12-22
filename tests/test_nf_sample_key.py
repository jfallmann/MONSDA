"""Sample key helpers of workflows/header.nf, run with Nextflow.

A post-processing sub-workflow covers all conditions, so its processes carry the
sample key '<condition path>/<sample>' and publish with it. This runs the helpers
of header.nf in a small workflow with the same sample name in two conditions, the
option lookup per condition and the GenerateTrack process of the macs templates.
"""

import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

import MONSDA.Params as mp
from MONSDA.Workflows import nf_paramize

# every test of this file starts Nextflow
pytestmark = pytest.mark.engine

REPO = Path(__file__).resolve().parents[1]
HEADER = REPO / "workflows" / "header.nf"

PREFIX = """def get_always(parameter){
    return params.containsKey(parameter) ? params[parameter] : null
}
LONGSAMPLES = get_always('LONGSAMPLES').split(',')
SCOMBO = 'map/tool'
"""

WORKFLOW = """
process Publish{
    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename -> "OUT/${SCOMBO}/${sample}_result.txt"}

    input:
    tuple val(sample), path(x)

    output:
    tuple val(sample), path("*_result.txt")

    script:
    def on = name_of(sample)+'_result.txt'
    \"\"\"
    cat $x > $on
    \"\"\"
}

workflow {
    Publish(sample_inputs("MAPPED/map", "_in*.txt"))
    Publish.out.map{ sample, f -> "KEY "+sample+" COND "+cond_of(sample)+" NAME "+name_of(sample) }.view()
}
"""


def _helpers():
    text = HEADER.read_text()
    return text[text.index("//Post-processing sub-workflows run once"):text.index("//Params from CL")]


def _nextflow(tmp_path, source, args):
    workflow = tmp_path / "samplekey.nf"
    workflow.write_text(nf_paramize(source))
    return subprocess.run(
        # plain log: with the ANSI log the println lines can end up on either stream
        ["nextflow", "run", str(workflow), "-ansi-log", "false", "-work-dir", str(tmp_path / "work")] + args,
        cwd=tmp_path, capture_output=True, text=True, timeout=300,
        env={**os.environ, "JAVA_TOOL_OPTIONS": "-XX:-UseContainerSupport"},
    )


def _run(tmp_path, samples):
    return _nextflow(tmp_path, PREFIX + _helpers() + WORKFLOW, ["--LONGSAMPLES", ",".join(samples)])


@pytest.fixture
def mapped(tmp_path):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    for sample, content in (("A/x/s1", "a\n"), ("B/s1", "b\n")):
        infile = tmp_path / "MAPPED" / "map" / f"{sample}_in.txt"
        infile.parent.mkdir(parents=True)
        infile.write_text(content)
    return tmp_path


def test_same_sample_name_in_two_conditions_is_published_per_condition(mapped):
    result = _run(mapped, ["A/x/s1", "B/s1"])
    assert result.returncode == 0, result.stdout + result.stderr
    out = mapped / "OUT" / "map" / "tool"
    assert (out / "A" / "x" / "s1_result.txt").read_text() == "a\n"
    assert (out / "B" / "s1_result.txt").read_text() == "b\n"
    published = sorted(str(p.relative_to(mapped)) for p in (mapped / "OUT").rglob("*") if p.is_file())
    assert published == ["OUT/map/tool/A/x/s1_result.txt", "OUT/map/tool/B/s1_result.txt"]
    assert "KEY A/x/s1 COND A/x NAME s1" in result.stdout + result.stderr
    assert "KEY B/s1 COND B NAME s1" in result.stdout + result.stderr


def test_sample_without_input_file_is_an_error(mapped):
    result = _run(mapped, ["A/x/s1", "B/s2"])
    assert result.returncode != 0, result.stdout + result.stderr
    assert "sample_files: no file found for sample 'B/s2'" in result.stdout + result.stderr


# --------------------------------------------------------------------------- #
# sample_params: tool options of the condition of a sample
# --------------------------------------------------------------------------- #

OPTIONS_WORKFLOW = """
workflow {
    Channel.fromList(LONGSAMPLES as List).map{ sample -> "OPT "+sample+" ["+sample_params('tool', 'FINDPEAKS', sample)+"]" }.view()
}
"""

CONDPARAMS = {"A/x": {"FINDPEAKS": "-q 0.05 --broad"}, "B": {"FINDPEAKS": "-q 0.1"}, "C": {}}


def _options(tmp_path, samples, args):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    return _nextflow(tmp_path, PREFIX + _helpers() + OPTIONS_WORKFLOW,
                     ["--LONGSAMPLES", ",".join(samples), "--tool_params_FINDPEAKS", "-q 1"] + args)


def test_options_come_from_the_condition_of_the_sample(tmp_path):
    result = _options(tmp_path, ["A/x/s1", "B/s1", "C/s1"], ["--tool_condparams", json.dumps(CONDPARAMS)])
    assert result.returncode == 0, result.stdout + result.stderr
    assert "OPT A/x/s1 [-q 0.05 --broad]" in result.stdout + result.stderr
    assert "OPT B/s1 [-q 0.1]" in result.stdout + result.stderr
    # a condition without the option gets none, not the one of the first condition
    assert "OPT C/s1 []" in result.stdout + result.stderr


def test_options_without_condition_map_are_the_global_ones(tmp_path):
    result = _options(tmp_path, ["A/x/s1", "B/s1"], [])
    assert result.returncode == 0, result.stdout + result.stderr
    assert "OPT A/x/s1 [-q 1]" in result.stdout + result.stderr and "OPT B/s1 [-q 1]" in result.stdout + result.stderr


def test_options_of_an_unknown_condition_are_an_error(tmp_path):
    result = _options(tmp_path, ["D/s1"], ["--tool_condparams", json.dumps(CONDPARAMS)])
    assert result.returncode != 0, result.stdout + result.stderr
    assert "sample_params: no tool options for condition 'D'" in result.stdout + result.stderr


# --------------------------------------------------------------------------- #
# GenerateTrack of the macs templates: one task, one GenerateTrackDb.py call per sample
# --------------------------------------------------------------------------- #

TRACK_PREFIX = """def get_always(parameter){
    return params.containsKey(parameter) ? params[parameter] : null
}
BINS = get_always('BINS')
SCOMBO = 'map/tool'
SETS = 'A/x'
PEAKSENV = 'macs3'
HUBGENOME = 'GENOMES/g'
PEAKHUB = 'A_x-B'
"""

TRACK_WORKFLOW = """
workflow {
    GenerateTrack(Channel.value([['A/x/s1', 'sorted'], ['B/s1', 'sorted']]))
}
"""

FAKE_TRACKDB = """import os, sys
lines = [x.split('\\t')[0] for x in sys.stdin.read().splitlines()]
uid = sys.argv[sys.argv.index('-i') + 1]
fail = os.environ.get('FAKE_TRACKDB_FAIL')
if fail and any(fail in x for x in lines):
    sys.exit(3)
with open(uid + 'trackdb.txt', 'a') as out:
    out.write(''.join('bigDataUrl ' + x + '\\n' for x in lines))
"""


def _generatetrack(tmp_path, tool, fail=None, bins=None):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    text = (REPO / "workflows" / f"{tool}.nf").read_text()
    process = "process GenerateTrack{" + text.split("process GenerateTrack{")[1].split("\nworkflow ")[0]
    script = tmp_path / "bins" / "Analysis" / "GenerateTrackDb.py"
    script.parent.mkdir(parents=True)
    script.write_text(FAKE_TRACKDB)
    bins = bins or tmp_path / "bins"
    workflow = tmp_path / "samplekey.nf"
    workflow.write_text(nf_paramize(TRACK_PREFIX + process + TRACK_WORKFLOW))
    env = {**os.environ, "JAVA_TOOL_OPTIONS": "-XX:-UseContainerSupport"}
    env.pop("FAKE_TRACKDB_FAIL", None)
    if fail:
        env["FAKE_TRACKDB_FAIL"] = fail
    return subprocess.run(
        ["nextflow", "run", str(workflow), "-work-dir", str(tmp_path / "work"),
         "--BINS", str(bins)],
        cwd=tmp_path, capture_output=True, text=True, timeout=300, env=env,
    )


@pytest.mark.parametrize("tool", ["macs2", "macs3"])
def test_generatetrack_publishes_hub_markers_and_logs(tmp_path, tool):
    result = _generatetrack(tmp_path, tool)
    assert result.returncode == 0, result.stdout + result.stderr
    published = sorted(
        str(p.relative_to(tmp_path)) for d in ("TRACKS", "LOGS") for p in (tmp_path / d).rglob("*") if p.is_file()
    )
    assert published == sorted([
        f"LOGS/map/tool/A/x/s1/PEAKS/{tool}/peaktrack_sorted.log",
        f"LOGS/map/tool/B/s1/PEAKS/{tool}/peaktrack_sorted.log",
        "TRACKS/PEAKS/map/tool/A/x/s1_peak_sorted.fw.bw.trackdone",
        "TRACKS/PEAKS/map/tool/A/x/s1_peak_sorted.re.bw.trackdone",
        "TRACKS/PEAKS/map/tool/trackdb.txt",
        "TRACKS/PEAKS/map/tool/B/s1_peak_sorted.fw.bw.trackdone",
        "TRACKS/PEAKS/map/tool/B/s1_peak_sorted.re.bw.trackdone",
    ])
    urls = (tmp_path / "TRACKS/PEAKS/map/tool/trackdb.txt").read_text().split()
    assert "TRACKS/PEAKS/map/tool/A/x/s1_peak_sorted.fw.bw" in urls
    assert "TRACKS/PEAKS/map/tool/B/s1_peak_sorted.re.bw" in urls


HUBFILES = ("trackdb.txt", "genomes.txt", "hub.txt")


@pytest.mark.parametrize("tool", ["macs2", "macs3"])
def test_generatetrack_writes_the_hub_of_snakemake(tmp_path, tool):
    """The real GenerateTrackDb.py, once through the Nextflow process and once through
    the commands of the Snakemake rule (given in another sample order): the three hub
    files are the same byte for byte and name one hub for both conditions."""
    bins = REPO / "scripts"
    nfdir = tmp_path / "nf"
    nfdir.mkdir()
    result = _generatetrack(nfdir, tool, bins=bins)
    assert result.returncode == 0, result.stdout + result.stderr
    smkdir = tmp_path / "smk"
    (smkdir / "LOGS").mkdir(parents=True)
    calls = mp.peak_track_calls(["B/s1", "A/x/s1"], ["sorted"], "map/tool", tool, str(bins), "GENOMES/g", "A_x-B")
    run = subprocess.run(["bash", "-ue", "-c", calls], cwd=smkdir, capture_output=True, text=True)
    assert run.returncode == 0, run.stdout + run.stderr
    hub = "TRACKS/PEAKS/map/tool"
    for name in HUBFILES:
        assert (nfdir / hub / name).read_bytes() == (smkdir / hub / name).read_bytes(), name
    assert sorted(p.name for p in (nfdir / hub).glob("*.txt")) == sorted(HUBFILES)
    assert (nfdir / hub / "hub.txt").read_text() == (
        "hub A_x-B\nshortLabel A_x-B\nlongLabel PEAKS map/tool A_x-B\n"
        f"genomesFile {hub}/genomes.txt\nemail is@egal.com\n"
    )
    assert (nfdir / hub / "genomes.txt").read_text() == f"genome GENOMES/g\ntrackDb {hub}/trackdb.txt\n"
    urls = [x.split()[1] for x in (nfdir / hub / "trackdb.txt").read_text().splitlines() if x.startswith("bigDataUrl")]
    assert urls == [f"{hub}/{s}_peak_sorted.{d}.bw" for s in ("A/x/s1", "B/s1") for d in ("fw", "re")]
    # same sample name in two conditions: the track names carry the condition
    stanzas = (nfdir / hub / "trackdb.txt").read_text().splitlines()
    tracks = [x.split()[1] for x in stanzas if x.startswith("track ")]
    assert tracks == [
        "A_x_s1_peak_sorted", "A_x_s1_peak_sorted_fw", "A_x_s1_peak_sorted_re",
        "B_s1_peak_sorted", "B_s1_peak_sorted_fw", "B_s1_peak_sorted_re",
    ]
    assert len(set(tracks)) == len(tracks)
    assert [x.split()[1] for x in stanzas if x.startswith("parent ")] == [
        "A_x_s1_peak_sorted", "A_x_s1_peak_sorted", "B_s1_peak_sorted", "B_s1_peak_sorted",
    ]
    # labels name the condition as well
    assert [x.split()[1] for x in stanzas if x.startswith("shortLabel ")] == [
        "A_x_s1_peak_sorted"] * 3 + ["B_s1_peak_sorted"] * 3
    assert all("/A/x/s1_peak_sorted." in x or "/B/s1_peak_sorted." in x for x in stanzas if x.startswith("longLabel "))


@pytest.mark.parametrize("failing", ["A/x/s1", "B/s1"])
def test_generatetrack_fails_when_the_call_of_any_sample_fails(tmp_path, failing):
    # the call for A/x/s1 is not the last one, its failure was ignored before
    result = _generatetrack(tmp_path, "macs3", fail=failing)
    assert result.returncode != 0, result.stdout + result.stderr
    assert not (tmp_path / "TRACKS").exists()
