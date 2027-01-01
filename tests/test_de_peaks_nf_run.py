"""DE on consensus peaks with Nextflow, run against Snakemake on the same config.

MONSDA generates the DE sub-workflows of peak mode (DE.COUNTON "peaks") of one config for
both engines, ``make_post`` and ``nf_make_post``, and both are run as MONSDA runs them:
``snakemake -s <sub-workflow> --configfile <sub-config>`` and ``nextflow run <sub-workflow>``
with the parameters of the job. They read the same files of a PEAKS run (filtered BAMs,
consensus set). ``featureCounts``, ``samtools`` and ``Rscript`` are fakes that write what
the real tools write, ``build_count_table.py``, ``filter_significant.py`` and
``RmdCreator.py`` run for real. What both engines leave in the run directory has to be the
same: paths, file contents, logs and the calls of the tools.

So this checks the generation, the scripts and the wiring of the channels, not the real
tools. ``test_de_peaks_nf_parity.py`` compares the templates.
"""

import gzip
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("snakemake.utils")

import test_de_on_peaks as dep  # noqa: E402

import MONSDA.Params as mp  # noqa: E402
import MONSDA.Workflows as mw  # noqa: E402

# every test of this file starts Nextflow
pytestmark = pytest.mark.engine

REPO = Path(__file__).resolve().parents[1]
TOOLS = ["deseq2", "edger"]
PEAKDIR = "PEAKS/star/macs3"
BAMTYPE = "sorted_unique"
SAMPLES = ["A/ip1", "A/ip2", "B/ip1", "B/ip2"]
SAF = dep.SAF_HEADER + "peak_000001\tchr1\t11\t60\t+\npeak_000002\tchr1\t101\t250\t+\npeak_000003\tchr2\t5\t90\t+\n"

# as DESEQ2.R and EDGER.R: Rscript --no-environ --no-restore --no-save <script> <anno>
# <counts> <gtf> <outdir> <comparisons> <combo> <cores> <options>. Writes the outputs of the
# rules below <outdir> and a file the rules do not name next to them; the result tables hold
# a row per peak of the count table. FAKE_R: fail (R stops), noresult (the result table of
# the last comparison is not written), fixedbcv (EDGER.R tested the first comparison with a
# fixed BCV and wrote the file that says so next to its tables).
FAKE_R = r"""#!/usr/bin/env bash
echo "Rscript MONSDA_POSTDE=${MONSDA_POSTDE:-unset} $*" >> "$FAKE_CALLS"
args=("$@")
script=${args[3]}; anno=${args[4]}; counts=${args[5]}; gtf=${args[6]}; outdir=${args[7]}
cmp=${args[8]}; combi=${args[9]}; options=${args[11]:-}
case "$script" in *DESEQ2.R) tool=DESEQ2 ;; *EDGER.R) tool=EDGER ;; *) echo "fake Rscript: $script?" >&2; exit 2 ;; esac
echo "fake $tool on $(zcat "$counts" | tail -n +2 | wc -l) peaks, $(zcat "$anno" | wc -l) samples" >&2
zcat -f "$gtf" > /dev/null || exit 1
[[ "$gtf" == /* ]] || { echo "fake Rscript: $gtf is no absolute path" >&2; exit 1; }
if [[ "${FAKE_R:-}" == fail ]]; then echo "Error in fake R: boom" >&2; exit 1; fi
norm=""; if [[ "$options" == *controlgenes=* ]]; then norm=_norm; fi
table() { zcat "$counts" | awk 'BEGIN{OFS="\t"; print "GeneID", "log2FoldChange", "padj"} NR > 1 {print $1, (NR == 2) ? 3 : ((NR == 4) ? -3 : 0), (NR == 3) ? 0.5 : 0.01}' | gzip > "$1"; }
counts=$(readlink -f "$counts")
cd "$outdir" || exit 1
pre=DE_${tool}_${combi}
echo session | gzip > ${pre}_SESSION.gz
IFS=, read -ra comps <<< "$cmp"
last=$(( ${#comps[@]} - 1 ))
for i in "${!comps[@]}"; do
    name=${comps[$i]%%:*}
    echo picture > Figures/${pre}_${name}_figure_Volcano.pdf
    if [[ "${FAKE_R:-}" == noresult && $i -eq $last ]]; then continue; fi
    if [[ $tool == DESEQ2 ]]; then
        echo picture > Figures/${pre}_${name}_figure_MA.png
        table Tables/${pre}_${name}_table_results${norm}.tsv.gz
        table Tables/${pre}_${name}_table_results_noshrink.tsv.gz
    else
        echo picture > Figures/${pre}_${name}_figure_MD.png
        table Tables/${pre}_${name}_table_results${norm}.tsv.gz
        table Tables/${pre}_${name}_table_resultsPValueSorted${norm}.tsv.gz
        table Tables/${pre}_${name}_table_resultsLogFCsorted.tsv.gz
        if [[ "${FAKE_R:-}" == fixedbcv && $i -eq 0 ]]; then echo "WARNING: DE without replicates, comparison ${name}" > Tables/${pre}_${name}_table_WARNING_no_replicates_pvalues_not_valid.txt; fi
    fi
done
if [[ $tool == DESEQ2 ]]; then
    for x in PCA VST-and-log2 heatmap1 heatmap2 heatmap3 heatmap-samplebysample; do echo picture > Figures/${pre}_DataSet_figure_$x.png; done
    for x in rld vsd; do echo table | gzip > Tables/${pre}_DataSet_table_$x.tsv.gz; done
    echo plots > Rplots.pdf
else
    for x in MDS BCV QLDisp Correlation; do echo picture > Figures/${pre}_DataSet_figure_AllConditions$x.png; done
    echo table | gzip > Tables/${pre}_DataSet_table_AllConditionsNormalized.tsv.gz
fi
"""


def _config(quant_b="-O --fraction", de_option="", comparisons=None):
    """A and B with two IPs each and their input; B is paired-end in the PEAKS run and has
    a QUANT option of its own."""
    config = dep.cfg()
    config["BINS"] = str(REPO / "scripts")
    config["PEAKS"]["SEQUENCING"] = "single"
    config["PEAKS"]["B"]["macs3"]["SEQUENCING"] = "paired"
    config["DE"]["COMPARABLE"] = comparisons or {"A-vs-B": [["g"], ["h"]], "B-vs-A": [["h"], ["g"]]}
    for tool in TOOLS:
        config["DE"]["B"][tool]["OPTIONS"]["QUANT"] = quant_b
        for cond in "AB":
            config["DE"][cond][tool]["OPTIONS"]["DE"] = de_option
    return config


def _tree(root, saf=SAF):
    """The files of the PEAKS run DE reads: filtered BAMs and the consensus set."""
    for sample in SAMPLES:
        bam = root / PEAKDIR / "FILTERED" / f"{sample}_mapped_{BAMTYPE}.bam"
        bam.parent.mkdir(parents=True, exist_ok=True)
        bam.write_text("bam of " + sample + "\n")
    cons = root / PEAKDIR / "CONSENSUS"
    cons.mkdir(parents=True, exist_ok=True)
    if saf is not None:
        (cons / f"consensus_{BAMTYPE}.saf").write_text(saf)
    (cons / f"consensus_{BAMTYPE}.gtf.gz").write_bytes(gzip.compress(b'chr1\tx\texon\t11\t60\t.\t+\t.\tgene_id "peak_000001";\n'))


def _fake_featurecounts():
    """The featureCounts of test_de_on_peaks with its command in the head of the count
    table, as the real one writes it: the table shows the options it was counted with."""
    first = 'echo "featureCounts $*" >> "$FAKE_CALLS"\n'
    head = "printf '# Program:featureCounts\\n'"
    assert dep.FAKE_FC.count(first) == 1 and dep.FAKE_FC.count(head) == 1
    return dep.FAKE_FC.replace(first, first + 'cmdline="$*"\n').replace(
        head, "printf '# Program:featureCounts; Command:%s\\n' \"$cmdline\"")


@pytest.fixture
def bindir(tmp_path):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    if not shutil.which("snakemake"):
        pytest.skip("snakemake not on PATH")
    path = tmp_path / "bin"
    path.mkdir()
    for tool, script in (("featureCounts", _fake_featurecounts()), ("samtools", dep.FAKE_SAMTOOLS), ("Rscript", FAKE_R)):
        (path / tool).write_text(script)
        (path / tool).chmod(0o755)
    return path


def _env(bindir, calls, extra=None):
    env = dict(os.environ, FAKE_CALLS=str(calls), **(extra or {}))
    for name in ("FAKE_R", "FAKE_READS", "FAKE_SAMTOOLS_FAIL"):
        if name not in (extra or {}):
            env.pop(name, None)
    # python3 of the rules is the interpreter of the tests
    env["PATH"] = str(bindir) + os.pathsep + os.path.dirname(sys.executable) + os.pathsep + env["PATH"]
    return env


def _generate(config, root, monkeypatch, engine):
    """The DE sub-workflows of the config for one engine, as RunMONSDA asks for them:
    {tool: job}."""
    dep._fastq(root, monkeypatch)
    # the templates of the checkout or of the installed package, whichever the tests run against
    monkeypatch.setattr(mw, "workflowpath", str(REPO / "workflows"))
    monkeypatch.setattr(mw, "envpath", str(REPO / "envs") + os.sep)
    conditions = mp.get_conditions(config)
    _pre, sub, _post = mw.get_processes(config)
    combos = mw.get_combo(sub, config, conditions)
    samples = mp.get_samples_postprocess(config, "DE")
    if engine == "smk":
        mp.create_skeleton("SubSnakes", None)
        jobs = mw.make_post("DE", config, samples, conditions, "SubSnakes", "INFO", combinations=combos)
    else:
        mp.create_skeleton("SubFlows", None)
        jobs = mw.nf_make_post("DE", config, samples, conditions, "SubFlows", "INFO", combinations=combos)
    assert jobs and len(jobs) == 2, jobs
    ret = {("deseq2" if "_DE_deseq2_" in os.path.basename(job[0]) else "edger"): job for job in jobs}
    assert sorted(ret) == TOOLS
    return ret


def _snakemake(root, bindir, job, extra=None):
    """The call of JOBS/MONSDA.commands without the conda options: the tools are on PATH."""
    smko, confo = job
    return subprocess.run(
        ["snakemake", "-j", "2", "-s", smko, "--configfile", confo, "--directory", ".", "--printshellcmds",
         "--show-failed-logs"],
        cwd=root, env=_env(bindir, root / "calls.txt", extra), capture_output=True, text=True, timeout=600)


def _nextflow(root, bindir, job, extra=None, resume=False, drop=None):
    """The call of JOBS/MONSDA.commands. The tasks of the counting ask for 16 GB, which the
    machine of the tests may not have: 15 GB is what the one of the CI has."""
    nfo, _confo, tpl, para = job
    para = {key: val for key, val in para.items() if key != drop}
    pars = " ".join("--{!s} {!s}".format(key, val) for (key, val) in para.items())
    (root / "test.config").write_text(
        "executor.memory = '15 GB'\nprocess { withName: 'featurecount.*|count_mappers' { memory = '1 GB' } }\n")
    env = _env(bindir, "calls.txt", extra)
    env["JAVA_TOOL_OPTIONS"] = "-XX:-UseContainerSupport"
    cmd = (f"nextflow run {nfo} -w {root}/work -ansi-log false -c {root}/test.config "
           + ("-resume " if resume else "") + f"{pars} {tpl}")
    return subprocess.run(["bash", "-c", cmd], cwd=root, env=env, capture_output=True, text=True, timeout=900)


def _published(root, tool):
    """What a run leaves for the tool: path -> content. Of a gzip file what it holds; the
    run directory and the time of a log line differ between two runs. RmdCreator.py names
    the file of its log handler in a debug line: LOGS/MONSDA.log below the directory it
    runs in, for Nextflow the work directory of the task."""
    combo = f"star/{tool}_DE"
    found = {}
    for top in (f"DE/{combo}", f"LOGS/{combo}", "REPORTS"):
        for path in sorted((root / top).rglob("*")):
            # the snippets of both tools are below REPORTS
            if not path.is_file() or (top == "REPORTS" and path.name != f"{tool}_DE.Rmd"):
                continue
            data = path.read_bytes()
            if path.name.endswith(".gz"):
                data = gzip.decompress(data)
            text = data.decode().replace(str(root), "<RUN>")
            text = re.sub(r"<FileHandler <RUN>/work/\w\w/\w+/LOGS/MONSDA\.log ", "<FileHandler <RUN>/LOGS/MONSDA.log ", text)
            found[str(path.relative_to(root))] = re.sub(r"(?m)^\d\d-\d\d \d\d:\d\d ", "", text)
    return found


def _calls(lines, root):
    """Calls of the fake tools, sorted. R gets the absolute path of the consensus GTF, below
    the run directory or the work directory of the task."""
    return sorted(re.sub(r" /\S+/(PEAKS/\S+\.gtf\.gz) ", r" <ABS>/\1 ", x) for x in lines)


def _smk_calls(root):
    path = root / "calls.txt"
    return _calls(path.read_text().splitlines() if path.exists() else [], root)


def _nf_calls(root):
    lines = []
    for path in (root / "work").glob("*/*/calls.txt"):
        lines += path.read_text().splitlines()
    return _calls(lines, root)


def _tasks(root, marker=""):
    return [x for x in (root / "work").glob("*/*/.command.sh") if marker in x.read_text()]


def _expected(tool, comparisons, norm=""):
    """The files of a run of the tool below the run directory."""
    combo = f"star/{tool}_DE"
    de, logs, name = f"DE/{combo}/", f"LOGS/{combo}/", ("DE_DESEQ2_star" if tool == "deseq2" else "DE_EDGER_star")
    files = {de + f"Featurecounts/{x}_mapped_{BAMTYPE}.counts.gz" + ext for x in SAMPLES for ext in ("", ".summary")}
    files |= {logs + f"{x}/DE/{tool}/featurecounts_{tool}_unique.log" for x in SAMPLES}
    files |= {de + f"Tables/star_{x}.gz" for x in ("COUNTS", "ANNOTATION", "SampleDict")}
    files |= {logs + f"DE/{tool}/" + x for x in ("star_prepare_count_table.log", "create_summary_snippet.log")}
    files |= {de + name + "_SESSION.gz", f"REPORTS/SUMMARY/RmdSnippets/{combo}.Rmd"}
    for comp in comparisons:
        files |= {de + f"Tables/{x}{name}_{comp}_table_results{norm}.tsv.gz" for x in ("", "Sig_", "SigUP_", "SigDOWN_")}
        files.add(de + f"Figures/{name}_{comp}_figure_Volcano.pdf")
    if tool == "deseq2":
        files |= {logs + "DE/deseq2/run_deseq2.log", logs + "DE/deseq2/filter_deseq2.log", de + "Rplots.pdf"}
        files |= {de + f"Figures/{name}_DataSet_figure_{x}.png"
                  for x in ("PCA", "VST-and-log2", "heatmap1", "heatmap2", "heatmap3", "heatmap-samplebysample")}
        files |= {de + f"Tables/{name}_DataSet_table_{x}.tsv.gz" for x in ("rld", "vsd")}
        for comp in comparisons:
            files |= {de + f"Figures/{name}_{comp}_figure_MA.png", de + f"Tables/{name}_{comp}_table_results_noshrink.tsv.gz"}
    else:
        files |= {logs + "DE/edger/run_edger.log", logs + "DE/edger/filter_edgerDE.log"}
        files |= {de + f"Figures/{name}_DataSet_figure_AllConditions{x}.png" for x in ("MDS", "BCV", "QLDisp", "Correlation")}
        files.add(de + f"Tables/{name}_DataSet_table_AllConditionsNormalized.tsv.gz")
        for comp in comparisons:
            files |= {de + f"Figures/{name}_{comp}_figure_MD.png",
                      de + f"Tables/{name}_{comp}_table_resultsPValueSorted{norm}.tsv.gz",
                      de + f"Tables/{name}_{comp}_table_resultsLogFCsorted.tsv.gz"}
    return files


def _both(tmp_path, bindir, monkeypatch, config, extra=None, saf=SAF, tools=TOOLS):
    """Generate and run the config with both engines, returns the two run directories, the
    jobs and the finished processes of every tool."""
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    smkjobs = _generate(config, smk, monkeypatch, "smk")
    nfjobs = _generate(config, nf, monkeypatch, "nf")
    for root in (nf, smk):
        _tree(root, saf)
    runs = {}
    for tool in tools:
        runs[tool] = (_snakemake(smk, bindir, smkjobs[tool], extra), _nextflow(nf, bindir, nfjobs[tool], extra))
    return nf, smk, nfjobs, smkjobs, runs


def _assert_same(nf, smk, tool):
    published, expected = _published(nf, tool), _published(smk, tool)
    assert sorted(published) == sorted(expected)
    for path in published:
        assert published[path] == expected[path], path
    return published


@pytest.mark.parametrize("de_option,norm", [("", ""), ("controlgenes=spike.txt", "_norm")], ids=["plain", "spike"])
def test_nextflow_writes_what_snakemake_writes(tmp_path, bindir, monkeypatch, de_option, norm):
    config = _config(de_option=de_option)
    nf, smk, nfjobs, _smkjobs, runs = _both(tmp_path, bindir, monkeypatch, config)
    for tool in TOOLS:
        smkrun, nfrun = runs[tool]
        assert smkrun.returncode == 0, smkrun.stdout + smkrun.stderr
        assert nfrun.returncode == 0, nfrun.stdout + nfrun.stderr
        # the template of peak mode, with what MONSDA resolved for the run
        nfo, _confo, tpl, para = nfjobs[tool]
        text = Path(nfo).read_text()
        assert "process featurecount_unique{" in text and "def de_peak_meta(){" in text
        assert f"process featurecount_{'deseq' if tool == 'deseq2' else 'edger'}{{" not in text
        assert "DEPEAKS" in para and "DEREPS" not in para
        assert f"--DEENV {tool}_DE --DEBIN Analysis/DE/{tool.upper()}.R" in tpl

        # same paths, same content, the logs as well
        published = _assert_same(nf, smk, tool)
        assert set(published) == _expected(tool, ["A-vs-B", "B-vs-A"], norm)
        # regular files, nothing links into the work directory
        assert not [x for x in published if (nf / x).is_symlink()]
        assert len(_tasks(nf)) == 2 * (4 + 4)

    # the tools were called as by Snakemake: per sample with the QUANT option of its
    # condition and the read layout of the PEAKS run, R once per tool
    calls = _nf_calls(nf)
    assert calls == _smk_calls(smk)
    for tool in TOOLS:
        prefix = f"DE/star/{tool}_DE/Featurecounts"
        for sample in SAMPLES:
            bam = f"{PEAKDIR}/FILTERED/{sample}_mapped_{BAMTYPE}.bam"
            options = "-O" if sample.startswith("A/") else "-O --fraction -p --countReadPairs"
            assert (f"featureCounts -T 2 {options} -s 0 -F SAF -a {PEAKDIR}/CONSENSUS/consensus_{BAMTYPE}.saf "
                    f"-o {prefix}/{sample}_tmp.counts {bam}") in calls, (tool, sample)
            assert calls.count(f"samtools view -c -@ 2 {bam}") == 2
        script = "DESEQ2.R" if tool == "deseq2" else "EDGER.R"
        tables = f"DE/star/{tool}_DE/Tables/star_"
        assert (f"Rscript MONSDA_POSTDE=0 --no-environ --no-restore --no-save {REPO}/scripts/Analysis/DE/{script} "
                f"{tables}ANNOTATION.gz {tables}COUNTS.gz <ABS>/{PEAKDIR}/CONSENSUS/consensus_{BAMTYPE}.gtf.gz "
                f"DE/star/{tool}_DE A-vs-B:g-vs-h,B-vs-A:h-vs-g star 1 {de_option}") in calls, tool
    assert len(calls) == 2 * (4 + 4 + 1)

    for tool in TOOLS:
        combo = f"star/{tool}_DE"
        # the count table: a column per DE sample in the order of the replicates, no input
        with gzip.open(nf / f"DE/{combo}/Tables/star_COUNTS.gz", "rt") as fh:
            rows = [x.split("\t") for x in fh.read().splitlines()]
        assert rows[0] == ["", "g_1", "g_2", "h_1", "h_2"]
        assert [x[0] for x in rows[1:]] == ["peak_000001", "peak_000002", "peak_000003"]
        # the arguments file of the task is the one get_reps_file writes for Snakemake
        args = _tasks(nf, "build_count_table.py @TMP/reps_DE_")
        assert len(args) == 2
        name = re.search(r"@(TMP/reps_DE_\w+\.args) ", [x for x in args if f"/{tool}_DE/" in x.read_text()][0].read_text()).group(1)
        task = [x for x in args if f"/{tool}_DE/" in x.read_text()][0].parent
        assert (task / name).read_text() == (smk / name).read_text()
        assert (task / name).read_text().splitlines()[0] == "-r=" + ",".join(
            f"DE/{combo}/Featurecounts/{x}_mapped_{BAMTYPE}.counts.gz" for x in SAMPLES)
        # the filter: one row is up and one down, of the three peaks
        name = "DE_DESEQ2_star" if tool == "deseq2" else "DE_EDGER_star"
        for comp in ("A-vs-B", "B-vs-A"):
            for kind, peaks in (("Sig", ["peak_000001", "peak_000003"]), ("SigUP", ["peak_000001"]), ("SigDOWN", ["peak_000003"])):
                with gzip.open(nf / f"DE/{combo}/Tables/{kind}_{name}_{comp}_table_results{norm}.tsv.gz", "rt") as fh:
                    assert [x.split("\t")[0] for x in fh.read().splitlines()[1:]] == peaks, (tool, comp, kind)
        # the snippet names the published results by their absolute paths
        rmd = (nf / f"REPORTS/SUMMARY/RmdSnippets/{combo}.Rmd").read_text()
        assert f"{nf}/DE/{combo}/Figures/{name}_A-vs-B_figure_Volcano.pdf" in rmd
        assert str(nf / "work") not in rmd


def test_changed_option_takes_effect_in_a_resumed_run(tmp_path, bindir, monkeypatch):
    """A second run of the directory with -resume after the tool option QUANT of one
    condition changed. Snakemake runs the count jobs of that condition again and what
    follows them. Nextflow has to do the same: the option is an input of the task. Only
    one tool is run: -resume continues the last run of the directory."""
    tool = "deseq2"
    nf, smk, nfjobs, smkjobs, runs = _both(tmp_path, bindir, monkeypatch, _config(), tools=[tool])
    for run in runs[tool]:
        assert run.returncode == 0, run.stdout + run.stderr
    _assert_same(nf, smk, tool)
    assert len(_tasks(nf, f"/{tool}_DE/")) == 8
    first = _published(nf, tool)

    config = _config(quant_b="-O --largestOverlap")
    smkjob = _generate(config, smk, monkeypatch, "smk")[tool]
    nfjob = _generate(config, nf, monkeypatch, "nf")[tool]
    run = _snakemake(smk, bindir, smkjob)
    assert run.returncode == 0, run.stdout + run.stderr
    run = _nextflow(nf, bindir, nfjob, resume=True)
    assert run.returncode == 0, run.stdout + run.stderr
    _assert_same(nf, smk, tool)
    # the two samples of B are counted again, the tables, R, the filter and the snippet follow
    assert len(_tasks(nf, f"/{tool}_DE/")) == 8 + 2 + 4
    again = [x for x in _nf_calls(nf) if x.startswith("featureCounts ") and "--largestOverlap" in x]
    assert len(again) == 2 and all("/B/ip" in x for x in again)
    assert _nf_calls(nf) == _smk_calls(smk)

    # and the option changed back: Snakemake runs the jobs again, Nextflow has the tasks of
    # the first run and has to publish their files over the ones of the second run
    changed = _published(nf, tool)
    smkjob = _generate(_config(), smk, monkeypatch, "smk")[tool]
    nfjob = _generate(_config(), nf, monkeypatch, "nf")[tool]
    run = _snakemake(smk, bindir, smkjob)
    assert run.returncode == 0, run.stdout + run.stderr
    run = _nextflow(nf, bindir, nfjob, resume=True)
    assert run.returncode == 0, run.stdout + run.stderr
    assert len(_tasks(nf, f"/{tool}_DE/")) == 8 + 2 + 4
    table = f"DE/star/{tool}_DE/Featurecounts/B/ip1_mapped_sorted_unique.counts.gz"
    assert "--largestOverlap" in changed[table] and "--largestOverlap" not in first[table]
    assert _published(nf, tool)[table] == first[table]
    _assert_same(nf, smk, tool)


@pytest.mark.parametrize("saf", [dep.SAF_HEADER, ""], ids=["header", "nothing"])
def test_empty_consensus_set_stops_both_engines(tmp_path, bindir, monkeypatch, saf):
    nf, smk, _nfjobs, _smkjobs, runs = _both(tmp_path, bindir, monkeypatch, _config(), saf=saf)
    for tool in TOOLS:
        smkrun, nfrun = runs[tool]
        assert smkrun.returncode != 0 and nfrun.returncode != 0
        assert dep.EMPTY in smkrun.stdout + smkrun.stderr
        assert dep.EMPTY in nfrun.stdout + nfrun.stderr
        assert "featurecount_unique" in nfrun.stdout + nfrun.stderr
        assert not (nf / "DE").exists() and not (nf / "REPORTS").exists()
    assert not [x for x in _nf_calls(nf) if x.startswith(("featureCounts", "Rscript"))]
    assert not [x for x in _smk_calls(smk) if x.startswith(("featureCounts", "Rscript"))]


def test_bam_without_reads_stops_both_engines(tmp_path, bindir, monkeypatch):
    nf, smk, _nfjobs, _smkjobs, runs = _both(tmp_path, bindir, monkeypatch, _config(), extra={"FAKE_READS": "0"})
    for tool in TOOLS:
        smkrun, nfrun = runs[tool]
        assert smkrun.returncode != 0 and nfrun.returncode != 0
        # the message names the sample in the form DE.EXCLUDE takes, the one of the BAM
        message = re.compile(r"ERROR: no reads in " + re.escape(PEAKDIR) + r"/FILTERED/([AB]/ip[12])_mapped_" + BAMTYPE
                             + r"\.bam, list the sample ([AB]/ip[12]) in DE\.EXCLUDE")
        for run in (smkrun, nfrun):
            found = message.search(run.stdout + run.stderr)
            assert found and found.group(1) == found.group(2), run.stdout + run.stderr
        assert not (nf / "DE").exists()
    assert not [x for x in _nf_calls(nf) if x.startswith(("featureCounts", "Rscript"))]


def test_failing_r_stops_both_engines(tmp_path, bindir, monkeypatch):
    """R writes to the log of the rule only. The log of a failed Nextflow task is not
    published, its content is shown with the error instead."""
    nf, smk, _nfjobs, _smkjobs, runs = _both(tmp_path, bindir, monkeypatch, _config(), extra={"FAKE_R": "fail"})
    for tool in TOOLS:
        smkrun, nfrun = runs[tool]
        assert smkrun.returncode != 0 and nfrun.returncode != 0
        assert "Error in fake R: boom" in (smk / f"LOGS/star/{tool}_DE/DE/{tool}/run_{tool}.log").read_text()
        assert "Error in fake R: boom" in nfrun.stdout + nfrun.stderr
        assert f"run_{tool}" in nfrun.stdout + nfrun.stderr
        # the count tables are there, nothing of R, the filter or the snippet
        combo = f"star/{tool}_DE"
        assert (nf / f"DE/{combo}/Tables/star_COUNTS.gz").is_file()
        assert not (nf / f"DE/{combo}/Figures").exists() and not (nf / "REPORTS").exists()
        assert not (nf / f"LOGS/{combo}/DE/{tool}/run_{tool}.log").exists()
        assert not list((nf / f"DE/{combo}/Tables").glob("*DE_*"))


def test_file_of_a_comparison_tested_with_a_fixed_bcv_is_kept_and_marks_it_in_the_summary(tmp_path, bindir, monkeypatch):
    """DE without replicates: EDGER.R writes a file next to the tables of a comparison it
    tested with a fixed BCV, and no rule names it. Both engines keep it. The snippet of the
    summary marks that comparison and no other: RmdCreator.py finds the file next to the
    tables. The rule runs after the R script has written it. The task of Nextflow names the
    tables where they are published and does not wait for the file, so its snippet and the
    log of the snippet are not compared here."""
    nf, smk, _nfjobs, _smkjobs, runs = _both(tmp_path, bindir, monkeypatch, _config(), extra={"FAKE_R": "fixedbcv"}, tools=["edger"])
    smkrun, nfrun = runs["edger"]
    assert smkrun.returncode == 0, smkrun.stdout + smkrun.stderr
    assert nfrun.returncode == 0, nfrun.stdout + nfrun.stderr
    published, expected = _published(nf, "edger"), _published(smk, "edger")
    marker = "DE/star/edger_DE/Tables/DE_EDGER_star_A-vs-B_table_WARNING_no_replicates_pvalues_not_valid.txt"
    assert set(published) == set(expected) == _expected("edger", ["A-vs-B", "B-vs-A"]) | {marker}
    name = "REPORTS/SUMMARY/RmdSnippets/star/edger_DE.Rmd"
    for path in set(published) - {name, "LOGS/star/edger_DE/DE/edger/create_summary_snippet.log"}:
        assert published[path] == expected[path], path
    snippet = expected[name]
    assert snippet.count("NOT valid statistics") == 1 and snippet.count("WARNING") == 2
    marked, other = snippet.index("#### A-vs-B "), snippet.index("#### B-vs-A ")
    note = snippet.index("**WARNING: DE without replicates, the p-values and the FDR of this comparison are NOT valid statistics.**")
    assert marked < note < snippet.index(f"```\n<RUN>/{marker}\n```") < snippet.index("##### FIGURES", marked) < other
    # the snippet of Nextflow is this one, or the one without the box
    box = snippet[snippet.index("<div "):snippet.index("</div>\n\n") + len("</div>\n\n")]
    assert published[name] in (snippet, snippet.replace(box, ""))


def test_missing_result_table_fails_the_r_task(tmp_path, bindir, monkeypatch):
    """An output of the rule that R did not write fails the job in Snakemake. The process
    names the outputs of the rule one by one, so it fails as well and nothing is filtered."""
    nf, smk, _nfjobs, _smkjobs, runs = _both(tmp_path, bindir, monkeypatch, _config(), extra={"FAKE_R": "noresult"})
    for tool in TOOLS:
        smkrun, nfrun = runs[tool]
        assert smkrun.returncode != 0 and nfrun.returncode != 0
        assert "MissingOutputException" in smkrun.stdout + smkrun.stderr
        output = nfrun.stdout + nfrun.stderr
        assert f"run_{tool}" in output and "B-vs-A_table_results" in output, output
        assert not _tasks(nf, "filter_significant.py") and not (nf / "REPORTS").exists()


def test_run_without_the_files_of_the_peaks_run_stops(tmp_path, bindir, monkeypatch):
    """DE reads the consensus set of a finished PEAKS run, it is not built here."""
    nf, smk, _nfjobs, _smkjobs, runs = _both(tmp_path, bindir, monkeypatch, _config(), saf=None)
    for tool in TOOLS:
        smkrun, nfrun = runs[tool]
        assert smkrun.returncode != 0 and nfrun.returncode != 0
        assert "MissingInputException" in smkrun.stdout + smkrun.stderr
        assert f"consensus_{BAMTYPE}.saf" in smkrun.stdout + smkrun.stderr
        assert f"consensus_{BAMTYPE}.saf" in nfrun.stdout + nfrun.stderr
    assert not _tasks(nf) and not (nf / "DE").exists()


def test_run_without_the_parameter_of_peak_mode_stops(tmp_path, bindir, monkeypatch):
    """Samples, layouts, options and comparisons are never guessed in the template."""
    nf = tmp_path / "nf"
    jobs = _generate(_config(), nf, monkeypatch, "nf")
    _tree(nf)
    for tool in TOOLS:
        assert json.loads(jobs[tool][3]["DEPEAKS"].strip("'"))["samples"] == SAMPLES
        result = _nextflow(nf, bindir, jobs[tool], drop="DEPEAKS")
        assert result.returncode != 0, result.stdout + result.stderr
        assert "de_peak_meta: parameter 'DEPEAKS' is not set" in result.stdout + result.stderr
    assert not _tasks(nf)
