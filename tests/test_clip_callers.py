"""The CLIP peak callers peaks, piranha and scyphy: the shell text of their rules, in both engines."""

import gzip
import subprocess
from types import SimpleNamespace

import pytest

from test_template_errors import WORKFLOWS, _gz, _scripts, _smk_shell

CALLERS = ["peaks", "piranha", "scyphy"]

# What bedtools bamtobed prints for a fragment of an RNA of the plus strand: a mate has the suffix
# /1 or /2, a single-end read has none
FORWARD, REVERSE = "chr1\t100\t130\tr{}\t60\t+\n", "chr1\t170\t200\tr{}\t60\t-\n"
READS = {
    ("single", "fr"): FORWARD.format(""),
    ("single", "rf"): REVERSE.format(""),
    ("paired", "fr"): FORWARD.format("/1") + REVERSE.format("/2"),
    ("paired", "rf"): FORWARD.format("/2") + REVERSE.format("/1"),
}


def _bash(script, cwd):
    result = subprocess.run(["bash", "-uec", script], cwd=cwd, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return result


def _nf_script(tool, process, number=0, **values):
    """A script of a process, its variables filled by name."""
    script = [x for name, x in _scripts(WORKFLOWS / f"{tool}.nf") if name == process][number]
    for name, value in dict({"{task.cpus}": 1, "{sortmem}": 1}, **values).items():
        script = script.replace(f"${name}", str(value))
    return script


@pytest.mark.parametrize("layout,stranded", READS)
@pytest.mark.parametrize("engine", ["smk", "nf"])
@pytest.mark.parametrize("tool", CALLERS)
def test_reads_get_the_strand_of_the_rna(tmp_path, tool, engine, layout, stranded):
    (tmp_path / "TMP").mkdir()
    (tmp_path / "reads").write_text(READS[layout, stranded])
    if engine == "smk":
        script = _smk_shell(f"{tool}.smk", "BamToBed", int(stranded == "rf"), input=["r.bam"], output=["r.bed.gz"],
                            log="log", params=SimpleNamespace(sortmem=1))[-1]
    else:
        script = _nf_script(tool, "BamToBed", int(stranded != "rf"), bam="r.bam", fo="r.bed.gz", ol="log")
    _bash("bedtools(){ cat reads; }; " + script, tmp_path)
    assert {x.split("\t")[5] for x in _gz(tmp_path / "r.bed.gz").splitlines()} == {"+"}


@pytest.mark.parametrize("engine", ["smk", "nf"])
def test_every_peak_of_piranha_is_kept(tmp_path, engine):
    """Piranha prints no header, and a line without a p-value is no peak."""
    (tmp_path / "TMP").mkdir()
    with gzip.open(tmp_path / "pre.bed.gz", "wt") as handle:
        handle.write("chr1\t1\t2\t1:1\t1\t+\t1\n")
    peaks = "chr1\t100\t200\tX\t9\t+\t0.001\nchr1\t500\t600\tX\t7\t-\t0.002\n"
    (tmp_path / "peaks").write_text(peaks + "chr1\t700\t800\tX\t1\t-\tnan\n")
    if engine == "smk":
        script = _smk_shell(
            "piranha.smk", "FindPeaks", threads=1, log="log", input=SimpleNamespace(pre="pre.bed.gz"),
            params=SimpleNamespace(peak="Piranha", ppara="", sortmem=1),
            output=SimpleNamespace(peak="peak.bed.gz", srt="srt.tmp", found="found.tmp"))[-1]
    else:
        script = _nf_script("piranha", "FindPeaks", PEAKSBIN="Piranha", PEAKSPARAMS="", bed="pre.bed.gz",
                            of="peak.bed.gz", ol="log")
    _bash("Piranha(){ cat peaks; }; " + script, tmp_path)
    assert _gz(tmp_path / "peak.bed.gz") == peaks


@pytest.mark.parametrize("damaged", ["", "map_re_rev"])
def test_scyphy_tracks_of_a_sample_without_reads_on_a_strand(tmp_path, damaged):
    """bedGraphToBigWig stops at an empty file; a file that can not be read stops the rule."""
    names = ["fw", "re"] + [f"map_{strand}{kind}" for kind in ("", "_ext", "_rev") for strand in ("fw", "re")]
    for name in names:
        with gzip.open(tmp_path / name, "wt") as handle:
            handle.write("" if "re" in name.split("_") else "chr1\t1\t2\t3\n")
    if damaged:
        (tmp_path / damaged).write_bytes((tmp_path / "fw").read_bytes()[:-9])
    script = _smk_shell(
        "scyphy.smk", "PeakToTRACKS", log="log", input=SimpleNamespace(fas="sizes", **{x: x for x in names}),
        output=SimpleNamespace(**{x: f"{x}.bw" for x in names}, **{f"t{x.replace('_', '', 1)}": f"{x}.tmp" for x in names}))[-1]
    done = subprocess.run(["bash", "-euo", "pipefail", "-c", 'bedGraphToBigWig(){ [[ -s $1 ]] && cp "$1" "$3"; }; ' + script],
                          cwd=tmp_path, capture_output=True, text=True)
    assert (done.returncode != 0) == bool(damaged), done.stderr
    if not damaged:
        assert (tmp_path / "map_fw_rev.bw").read_text() == "chr1\t1\t2\t3\n"
        assert _gz(tmp_path / "map_re.bw") == ""


@pytest.mark.parametrize("env,pin,reason", [
    ("piranha", "bamtools =2.5.1", "conda takes an old build of piranha 1.2.1 next to a later version, which can not start"),
    ("scyphy", "bamtools =2.5.1", "as for piranha"),
    ("scyphy", "setuptools =80.9.0", "pyfaidx 0.7.0 imports pkg_resources, which setuptools 82 and later do not have"),
])
def test_a_pin_the_tools_need_is_kept(env, pin, reason):
    """An environment that solves is not enough: with other versions of these the tool does not start."""
    pins = (WORKFLOWS.parent / "envs" / f"{env}.yaml").read_text().splitlines()
    assert f"  - {pin}" in pins, reason
