"""The call of a Nextflow workflow: a run with very many samples does not fit into the arguments of a process"""

import json
import shlex
import shutil
import subprocess

import pytest

pytest.importorskip("snakemake.utils")

import MONSDA.RunMONSDA as mr  # noqa: E402

NAMES = ",".join(f"E/wt/sample{i:04d}" for i in range(20000))
PARAMS = {"MAXTHREAD": 4, "SAMPLES": NAMES, "LONGSAMPLES": NAMES, "STRANDED": "", "PAIRED": "paired",
          "DEREPS": f"'-r {NAMES} -c wt,ko'", "PEAKBAMS": shlex.quote(json.dumps({"a": NAMES})), "IP": None}
TOOL = f"--MAPPINGENV star --MAPPINGBIN STAR  --star_params_MAP {shlex.quote('--outFilter 1 -e ' + repr('mapq >= 30') + ' ')}"


def _given(call):
    """the parameters of a call as the shell passes them, and those of its file"""
    words = shlex.split(call)
    words = words[words.index("-w") + 2:]
    read = {}
    if "-params-file" in words:
        at = words.index("-params-file")
        with open(words[at + 1]) as handle:
            read = json.load(handle)
        del words[at:at + 2]
    assert words[:1] == ["-with-conda"]
    for i, word in enumerate(words):
        if word.startswith("--") and " " not in word:
            value = words[i + 1:i + 2] or ["--"]
            assert word[2:] not in read
            read[word[2:]] = None if value[0].startswith("--") and " " not in value[0] else value[0]
    return read


def test_a_call_that_is_too_long_reads_the_long_values_from_a_file(tmp_path, monkeypatch):
    job = [str(tmp_path / "x_subflow.nf"), "x.json", TOOL, PARAMS]
    path = tmp_path / "x_subflow_params.json"
    call = mr._nextflow_call(job, "/work/NextFlowWork", ["-with-conda"])
    assert len(call) < 2000 and f" -params-file {path} " in call
    assert sorted(json.loads(path.read_text())) == ["DEREPS", "LONGSAMPLES", "PEAKBAMS", "SAMPLES"]
    got = _given(call)
    assert got["SAMPLES"] == NAMES and json.loads(got["PEAKBAMS"]) == {"a": NAMES}
    assert got["star_params_MAP"] == "--outFilter 1 -e 'mapq >= 30' "
    path.unlink()
    monkeypatch.setattr(mr, "ARG_LIMIT", 10**9)
    whole = mr._nextflow_call(job, "/work/NextFlowWork", ["-with-conda"])
    assert not path.exists() and "-params-file" not in whole
    assert _given(whole) == got


@pytest.mark.engine
def test_nextflow_reads_the_same_parameters_from_the_call_and_the_file(tmp_path, monkeypatch):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow is not on PATH")
    monkeypatch.chdir(tmp_path)
    (tmp_path / "x_subflow.nf").write_text(
        "workflow { file(\"${launchDir}/seen.json\").text = groovy.json.JsonOutput.toJson(params) }\n")

    def call_of(params):
        return mr._nextflow_call([str(tmp_path / "x_subflow.nf"), "", TOOL, params], str(tmp_path / "work"), [])

    def seen(params):
        call = call_of(params)
        done = subprocess.run(call, shell=True, capture_output=True, text=True)
        assert done.returncode == 0, done.stdout + done.stderr
        return "-params-file" in call, json.loads((tmp_path / "seen.json").read_text())

    _, got = seen(PARAMS)
    assert got["SAMPLES"] == NAMES and got["DEREPS"] == f"-r {NAMES} -c wt,ko"
    # the longest call without a file: the start script of Nextflow needs more room than the call itself
    longest = "x" * (mr.ARG_LIMIT - 1 - len(call_of({"A": ""})))
    assert len(call_of({"A": longest})) == mr.ARG_LIMIT - 1
    in_file, got = seen({"A": longest})
    assert in_file is False and got["A"] == longest
    short = {x: y.replace(NAMES, NAMES[:5000]) if isinstance(y, str) else y for x, y in PARAMS.items()}
    whole = seen(short)
    monkeypatch.setattr(mr, "ARG_LIMIT", 1000)
    assert whole[0] is False and seen(short) == (True, whole[1])
