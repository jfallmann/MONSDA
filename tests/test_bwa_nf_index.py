"""The index build of the Nextflow bwa template (process bwa_idx of bwa.nf), run with Nextflow.

The binary of ``"bwa": "bwa mem"`` reaches the template as ``bwa_mem``. The process is taken
from ``workflows/bwa.nf`` with the globals of the template, written as MONSDA writes a
workflow (``nf_paramize`` folds the assignments of a global into one) and run on a genome
with a fake ``bwa`` that records its arguments and, as the real one, knows no command
``mem index``. ``nextflow lint`` and ``-preview`` do not render the script of a process, so
only a run shows the call.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

from MONSDA.Workflows import nf_paramize

REPO = Path(__file__).resolve().parents[1]
WORKFLOWS = REPO / "workflows"

PREFIX = """def get_always(parameter){
    return params.containsKey(parameter) ? params[parameter] : null
}
THREADS = 1
COMBO = 'map'
CONDITION = 'A'
"""

WORKFLOW = """
workflow {
    bwa_idx(Channel.fromPath(MAPREF))
}
"""

# bwa: 'index' writes the files of an index, 'mem' needs an index that exists
FAKE_BWA = r"""#!/usr/bin/env bash
echo "bwa $*" >> "$FAKE_CALLS"
case "$1" in
    index)
        shift
        while [[ $# -gt 1 ]]; do case "$1" in -p) prefix=$2; shift 2 ;; -a) shift 2 ;; *) shift ;; esac; done
        for ext in amb ann bwt pac sa; do echo "index of $1" > "$prefix.$ext"; done ;;
    mem) echo "[E::bwa_idx_load_from_disk] fail to locate the index files" >&2; exit 1 ;;
    *) echo "[main] unrecognized command '$1'" >&2; exit 1 ;;
esac
"""

UIDXNAME = "bwa_0123abcd"
REFDIR = "GENOMES/Ecoli"


def _source():
    template = (WORKFLOWS / "bwa.nf").read_text()
    # the globals of the template and its processes up to the one that maps
    return PREFIX + template.split("process bwa_mapping{")[0] + WORKFLOW


@pytest.fixture
def bindir(tmp_path):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    path = tmp_path / "bin"
    path.mkdir()
    (path / "bwa").write_text(FAKE_BWA)
    (path / "bwa").chmod(0o755)
    return path


def _nextflow(root, bindir, binary, options=""):
    (root / REFDIR).mkdir(parents=True)
    (root / REFDIR / "genome.fa.gz").write_text(">chr1\nACGT\n")
    (root / "bwa.nf").write_text(nf_paramize(_source()))
    args = ["--MAPPINGENV", "bwa", "--MAPPINGBIN", binary, "--MAPPINGIDX", str(root / REFDIR / "INDICES" / "bwa.idx"),
            "--MAPPINGUIDX", f"{REFDIR}/INDICES/{UIDXNAME}", "--MAPPINGUIDXNAME", UIDXNAME,
            "--MAPPINGREF", f"{REFDIR}/genome.fa.gz", "--MAPPINGREFDIR", REFDIR, "--MAPPINGPREFIX", "bwa"]
    if options:
        args += ["--bwa_params_INDEX", options]
    env = dict(os.environ, FAKE_CALLS=str(root / "calls.txt"), JAVA_TOOL_OPTIONS="-XX:-UseContainerSupport")
    env["PATH"] = str(bindir) + os.pathsep + env["PATH"]
    return subprocess.run(
        ["nextflow", "run", str(root / "bwa.nf"), "-ansi-log", "false", "-work-dir", str(root / "work")] + args,
        cwd=root, capture_output=True, text=True, timeout=600, env=env)


@pytest.mark.parametrize("binary,options", [("bwa_mem", ""), ("bwa_mem", "-a is"), ("bwa", "")])
@pytest.mark.engine
def test_index_is_built_with_the_first_word_of_the_binary(tmp_path, bindir, binary, options):
    """'bwa mem index -p ...' was the call for "bwa": "bwa mem": the run stopped in its first
    task unless the index was there already."""
    root = tmp_path / "nf"
    root.mkdir()
    result = _nextflow(root, bindir, binary, options)
    assert result.returncode == 0, result.stdout + result.stderr
    assert (root / "calls.txt").read_text().splitlines() == [
        " ".join(f"bwa index -p {UIDXNAME}/bwa {options} genome.fa.gz".split())]
    # the index is published where the mapping looks for it, with the link of the mapper
    index = root / REFDIR / "INDICES" / UIDXNAME
    assert sorted(x.name for x in index.iterdir()) == ["bwa.amb", "bwa.ann", "bwa.bwt", "bwa.pac", "bwa.sa"]
    assert (index / "bwa.bwt").read_text() == "index of genome.fa.gz\n"
    link = root / REFDIR / "INDICES" / "bwa.idx"
    assert link.is_symlink() and os.readlink(link) == UIDXNAME


def test_generated_workflow_names_the_two_binaries():
    """What MONSDA writes: the binary of the mapping with a blank, the one of the index build
    as its first word."""
    lines = nf_paramize(_source()).splitlines()
    assert "params.gIDXBIN = params.gMAPBIN.tokenize('_ ')[0]" in lines
    mapbin = [x for x in lines if x.startswith("params.gMAPBIN = ")]
    assert len(mapbin) == 1 and mapbin[0].endswith("MAPBIN = MAPBIN.replace('_', ' '); return MAPBIN }()")
