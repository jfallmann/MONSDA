"""A command that fails stops the run, wherever it stands in a pipe.

Nextflow runs a script with ``bash -ue``: without ``set -o pipefail`` in the script a mapper that
was killed left a SAM file with the reads so far, and the run went on. Snakemake sets pipefail for
every rule. What is no error is handled at the command: ``grep`` without a hit ends with 1, and
``zcat file | head -c 1`` with 141 for a file that holds something.
"""

import ast
import gzip
import os
import re
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from MONSDA.Workflows import nf_paramize

WORKFLOWS = Path(__file__).resolve().parents[1] / "workflows"
# the templates of the run summary and of MultiQC are changed on their own
LATER = re.compile(r"(premultiqc|multiqc|multiqc_rustqc|summary)\.(nf|smk)|(fastqc|rastqc)_\w*\.smk")
# no step of MONSDA uses it
UNUSED = {"annotatebed.smk"}


def _templates(ext):
    return [x for x in sorted(WORKFLOWS.glob(f"*.{ext}")) if not LATER.fullmatch(x.name) and x.name not in UNUSED]


def _scripts(path):
    """(process, script as bash gets it) of each script block of a Nextflow template."""
    for process, body in re.findall(r"^process\s+(\w+)\s*\{(.*?)^\}", path.read_text(), flags=re.S | re.M):
        for script in re.findall(r'"""(.*?)"""', body, flags=re.S):
            yield process, re.sub(r"\\([\\$\"'])", r"\1", script).strip()


def _without_strings(script):
    """A '|' in the pattern of a command is no pipe."""
    script = re.sub(r"'[^']*'", "''", script)
    return re.sub(r'"[^"$]*"', '""', script)


def test_every_nextflow_script_with_a_pipe_stops_at_an_error_in_it():
    found = set()
    for path in _templates("nf"):
        for process, script in _scripts(path):
            commands = _without_strings(script)
            if re.search(r"(?<!\|)\|(?!\|)", commands):
                found.add(process)
                assert commands.startswith("set -o pipefail"), (path.name, process)
            assert "set +" not in commands, (path.name, process)
    assert {"star_mapping", "sortsam", "featurecount", "FindPeaks", "NormalizeBedg", "sam2bam"} <= found


def test_no_flatmap_hides_the_message_of_an_error():
    """What a function of a template throws in a flatMap ends the run with 'Unexpected error
    [InvocationTargetException]'; in a map the message is shown."""
    texts = {path.name: path.read_text() for path in WORKFLOWS.glob("*.nf")}
    throwing = {name for text in texts.values()
                for name, body in re.findall(r"^def (\w+)\(.*?\{\n(.*?)^\}", text, flags=re.S | re.M) if "throw new" in body}
    assert {"sample_files", "sample_meta"} <= throwing
    for name, text in texts.items():
        for rest in text.split(".flatMap{")[1:]:
            # up to the brace that closes it
            closure = next(rest[:i] for i in range(len(rest)) if rest[:i].count("}") > rest[:i].count("{"))
            assert not throwing & set(re.findall(r"(\w+)\(", closure)), name


def test_no_snakemake_rule_switches_the_error_handling_off():
    for path in _templates("smk"):
        rules = "\n".join(x for x in path.read_text().splitlines() if not x.lstrip().startswith("#"))
        assert "set +" not in rules, path.name


@pytest.mark.parametrize("ext", ["nf", "smk"])
def test_no_command_runs_in_a_process_substitution(ext):
    """The shell does not wait for >(...) and does not see an error in it, nor one in <(...):
    the next rule could read an incomplete file. printf of a variable cannot fail."""
    for path in _templates(ext):
        rules = "\n".join(x for x in path.read_text().splitlines() if not x.lstrip().startswith("#"))
        assert not re.search(r"\s>\((?!\?)|\s<\((?!printf )", rules), path.name


SAM = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n"
READ = "r1\t0\tchr1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n"
# a mapper that maps the text in $FAKE_SAM and is killed then if $FAKE_KILL is set, the calls of
# samtools in the two scripts, and pigz
FAKES = {
    "bwa": 'printf "%s" "$FAKE_SAM"; if [[ -n "$FAKE_KILL" ]]; then kill -9 $$; fi\n',
    "samtools": r'''case "$*" in
    "view -h -F 4 -U "*) tee "$6" ;;
    "view -H "*) zcat "$3" | sed -n '/^@/p' ;;
    "view "*) zcat "$2" | sed '/^@/d' ;;
    collate*|"fastq -n "*.bam) : ;;
    fastq*) for f in "${@:5}"; do [[ $f != *.gz ]] || gzip < /dev/null > $f; done ;;
    *) exit 2 ;;
esac
''',
    "pigz": "gzip -c\n",
}


@pytest.fixture
def run(tmp_path, monkeypatch):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    for name, text in FAKES.items():
        (bindir / name).write_text("#!/usr/bin/env bash\n" + text)
        (bindir / name).chmod(0o755)
    monkeypatch.setenv("PATH", str(bindir) + os.pathsep + os.environ["PATH"])

    def call(cmd, sam, kill=""):
        return subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True, timeout=600, env=dict(
            os.environ, FAKE_SAM=sam, FAKE_KILL=kill, JAVA_TOOL_OPTIONS="-XX:-UseContainerSupport"))
    return call


def _gz(path):
    with gzip.open(path, "rt") as handle:
        return handle.read()


def _smk_shell(template, rule, number=0, **values):
    """The shell of a rule, filled as Snakemake does, with its strict mode."""
    smk_utils = pytest.importorskip("snakemake.utils")
    body = re.split(rf"rule {rule}:", (WORKFLOWS / template).read_text())[number + 1]
    shell = re.search(r"shell:\s*(\".*\")", body).group(1)
    return ["bash", "-c", "set -euo pipefail; " + smk_utils.format(ast.literal_eval(shell), **values)]


@pytest.mark.parametrize("paired", [True, False])
def test_killed_mapper_stops_the_snakemake_rule(tmp_path, run, paired):
    cmd = _smk_shell(
        "bwa.smk", "mapping", 0 if paired else 1, threads=1, log="log",
        params=SimpleNamespace(mapp="bwa mem", mpara=""),
        input=SimpleNamespace(index="idx", uidx="idx", r1="r1", r2="r2", query="r1"),
        output=SimpleNamespace(mapped="mapped.sam.gz", unmapbam="unmapped.bam", unmapped="un.fastq.gz",
                               unmapped1="un1.fastq.gz", unmapped2="un2.fastq.gz"))
    assert run(cmd, SAM + READ, kill="yes").returncode != 0
    # a sample without reads is no error
    result = run(cmd, SAM)
    assert result.returncode == 0, result.stderr
    assert _gz(tmp_path / "mapped.sam.gz") == SAM
    for name in ["un1.fastq.gz", "un2.fastq.gz"] if paired else ["un.fastq.gz"]:
        assert _gz(tmp_path / name) == ""


@pytest.mark.parametrize("template", ["bwameth.smk", "salmonalign.smk"])
def test_mapper_that_fails_for_a_sample_without_reads(tmp_path, run, template):
    """Only the error of an empty sample is none."""
    (tmp_path / "bin/mapper").write_text('#!/usr/bin/env bash\nprintf "%s" "$FAKE_SAM"; exit 1\n')
    (tmp_path / "bin/mapper").chmod(0o755)
    cmd = _smk_shell(
        template, "mapping", threads=1, log="log",
        params=SimpleNamespace(mapp="mapper", mpara="", stranded="", outdir="out"),
        input=SimpleNamespace(uidx="idx", r1="r1.gz", r2="r2.gz", q1="r1.gz", q2="r2.gz"),
        output=SimpleNamespace(mapped="mapped.sam.gz", unmapbam="unmapped.bam", unmapped1="un1.fastq.gz",
                               unmapped2="un2.fastq.gz"))
    for reads, stops in (("@r1\nA\n+\nI\n", True), ("", False)):
        with gzip.open(tmp_path / "r1.gz", "wt") as handle:
            handle.write(reads)
        result = run(cmd, SAM)
        assert (result.returncode != 0) == stops, result.stderr
    assert _gz(tmp_path / "mapped.sam.gz") == SAM


def _nf_mapping():
    """bwa_mapping of bwa.nf and sortsam of mapping.nf, as a workflow of their own."""
    header, bwa, mapping = ((WORKFLOWS / x).read_text() for x in ("header.nf", "bwa.nf", "mapping.nf"))
    sort_reads = header[header.index("def sort_reads("):]
    return nf_paramize(
        "def get_always(parameter){\n    return params.containsKey(parameter) ? params[parameter] : null\n}\n"
        "THREADS = 1\nCOMBO = 'map'\nCONDITION = 'A'\nPAIRED = 'paired'\nMAPPINGPAIRED = 'paired'\n"
        + sort_reads[:sort_reads.index("\n}\n") + 3]
        + "".join(re.search(rf"^def {x}\(.*?^\}}\n", header, flags=re.S | re.M).group(0) for x in ("file_stem", "sample_stem", "get_sortmem"))
        + bwa.split("workflow MAPPING{")[0] + mapping.split("process sam2bam{")[0]
        + "\nworkflow {\n    bwa_mapping(Channel.of([file('idx'), file('s_R1_trimmed.fastq.gz'), "
          "file('s_R2_trimmed.fastq.gz')]))\n    sortsam(bwa_mapping.out.maps)\n}\n")


@pytest.mark.engine
def test_killed_mapper_stops_the_nextflow_run(tmp_path, run):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    (tmp_path / "map.nf").write_text(_nf_mapping())
    (tmp_path / "test.config").write_text("executor.memory = '32 GB'\n")
    for name in ("idx", "s_R1_trimmed.fastq.gz", "s_R2_trimmed.fastq.gz"):
        (tmp_path / name).write_text("")
    cmd = ["nextflow", "run", "map.nf", "-ansi-log", "false", "-work-dir", str(tmp_path / "work"), "-c", "test.config",
           "--MAPPINGENV", "bwa", "--MAPPINGBIN", "bwa_mem", "--MAPPINGIDX", "bwa.idx", "--MAPPINGUIDX", "bwa.idx",
           "--MAPPINGUIDXNAME", "bwa_0", "--MAPPINGREF", "ref.fa.gz", "--MAPPINGREFDIR", ".", "--MAPPINGPREFIX", "bwa"]
    result = run(cmd, SAM + READ, kill="yes")
    assert result.returncode != 0
    assert "terminated with an error exit status (137)" in result.stdout + result.stderr
    # a sample without reads goes through
    result = run(cmd, SAM)
    assert result.returncode == 0, result.stdout + result.stderr
    assert _gz(tmp_path / "MAPPED/map/A/s_mapped_sorted.sam.gz") == SAM
    assert _gz(tmp_path / "UNMAPPED/map/A/s_R1_unmapped.fastq.gz") == ""


@pytest.mark.parametrize("error,stops", [
    ("ERROR: Failed to split responses, smallest response accounts for more than 99% of the data", False),
    ("ERROR: could not open file", True),
    ("", None),
])
def test_piranha_without_different_read_counts_finds_no_peaks_and_any_other_error_stops(tmp_path, run, error, stops):
    (tmp_path / "TMP").mkdir()
    with gzip.open(tmp_path / "s_prepeak.bed.gz", "wt") as handle:
        handle.write("chr1\t1\t2\tr1\t1\t+\n")
    tool = tmp_path / "bin" / "Piranha"
    tool.write_text("#!/usr/bin/env bash\n" + (
        f"echo '{error}' >&2; exit 1\n" if error else "printf 'chr1\\t1\\t2\\tX\\t1\\t+\\t0.1\\nchr1\\t5\\t9\\tX\\t1\\t+\\t0.1\\n'\n"))
    tool.chmod(0o755)
    cmd = _smk_shell(
        "piranha.smk", "FindPeaks", threads=1, log="log", input=SimpleNamespace(pre="s_prepeak.bed.gz"),
        params=SimpleNamespace(peak="Piranha", ppara="-b 100", sortmem=1),
        output=SimpleNamespace(peak="peak.bed.gz", srt="srt.tmp", found="found.tmp"))
    result = run(cmd, "")
    if stops:
        assert result.returncode != 0 and error in result.stderr
        return
    assert result.returncode == 0, result.stderr
    warning = "WARNING: no peaks in s_prepeak.bed.gz, Piranha found no difference between the read counts: too few reads, or no bin size (option -b)"
    assert (warning in (tmp_path / "log").read_text()) == (stops is False)
    assert bool(_gz(tmp_path / "peak.bed.gz")) == (stops is None)


@pytest.mark.parametrize("tool", ["bowtie2", "hisat2"])
def test_no_index_is_built_from_a_damaged_genome_file(tmp_path, run, tool):
    builder = tmp_path / "bin" / f"{tool}-build"
    builder.write_text('#!/usr/bin/env bash\ntouch built\n')
    builder.chmod(0o755)
    cmd = _smk_shell(
        f"{tool}.smk", "generate_index", threads=1, log="log", input=SimpleNamespace(fa="genome.fa.gz"),
        output=SimpleNamespace(idx="idx", uidx="uidx", tmp="tmp.fa", idxfile="idxfile"),
        params=SimpleNamespace(indexer=tool, ipara="", lnkidx="uidx", pref="pref"))
    data = gzip.compress(os.urandom(5000).hex().encode())
    for content, stops in ((data[:3000], True), (data, False)):
        (tmp_path / "genome.fa.gz").write_bytes(content)
        result = run(cmd, "")
        assert (result.returncode != 0) == stops, result.stderr
        assert (tmp_path / "built").exists() != stops


@pytest.mark.parametrize("rule", ["count_fastq", "count_trimmed_fastq"])
@pytest.mark.parametrize("damaged", ["r1", "r2"])
def test_reads_of_a_damaged_file_are_not_counted(tmp_path, run, rule, damaged):
    data = gzip.compress(b"".join(b"@r\n%s\n+\nI\n" % os.urandom(8).hex().encode() for _ in range(500)))
    cmd = _smk_shell("countreads.smk", rule, log="log", input=SimpleNamespace(r1="r1.gz", r2="r2.gz"),
                     output=SimpleNamespace(r1="r1.count", r2="r2.count"))
    for read in ("r1", "r2"):
        (tmp_path / f"{read}.gz").write_bytes(data[:3000] if read == damaged else data)
    assert run(cmd, "").returncode != 0
    (tmp_path / f"{damaged}.gz").write_bytes(data)
    assert run(cmd, "").returncode == 0
    assert [(tmp_path / f"{read}.count").read_text() for read in ("r1", "r2")] == ["500\n"] * 2


def test_no_loop_with_several_commands_stands_before_an_and():
    """bash ignores the error of a command in such a loop, whatever stands before it."""
    for path in _templates("smk") + _templates("nf"):
        found = re.search(r"\bdo\b(?:(?!\bdone\b)[^;\n])*;(?:(?!\bdone\b)[^\n])*;\s*done\b[^;|\n]*(?:&&|\|\|)", path.read_text())
        assert not found, (path.name, found.group(0))
