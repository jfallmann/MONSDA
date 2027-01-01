"""The summary report: what the snippet of an analysis names (RmdCreator.py), how the snippets
become one report (SummaryReport.py), and the saved call of the summary workflow.
"""

import gzip
import html
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

import MONSDA  # noqa: E402
import MONSDA.RunMONSDA as mr  # noqa: E402
import test_analysis_sets as tas  # noqa: E402
import test_de_peaks_nf_run as dnr  # noqa: E402
from test_analysis_sets_nf import FAKE_SUMMARY, bindir  # noqa: E402,F401

ANALYSIS = REPO / "scripts" / "Analysis"
COMP = "a-vs-b"
# a gene whose name has characters that R, a shell, a URL or Snakemake read
GENE = 'Pol{lambda}<b>*1"a%41.2'

# What the script of a tool leaves behind for one comparison, by group and kind. A * marks what
# the Snakemake rule hands to RmdCreator.py, the other files only lie next to it.
ALL4 = "AllConditionsMDS.png* AllConditionsBCV.png* AllConditionsQLDisp.png* AllConditionsCorrelation.png*"
WRITTEN = {
    "deseq2_DE": {
        ("DataSet", "figure"): "PCA.png* VST-and-log2.png* heatmap1.png* heatmap-samplebysample.png* RUV_k_selection.png",
        ("DataSet", "table"): "rld.tsv.gz* vsd.tsv.gz* cpm.tsv.gz tpm.tsv.gz ruv_k_selection.tsv",
        (COMP, "figure"): "MA.png* Volcano.pdf* PCA.png",
        (COMP, "table"): "results.tsv.gz* results_noshrink.tsv.gz rld.tsv.gz vsd.tsv.gz",
        (COMP, "sig"): "results.tsv.gz*",
    },
    "edger_DE": {
        ("DataSet", "figure"): ALL4, ("DataSet", "table"): "AllConditionsNormalized.tsv.gz* cpm.tsv.gz tpm.tsv.gz",
        (COMP, "figure"): "MD.png* Volcano.pdf* MDS.png BCV.png QLDisp.png",
        (COMP, "table"): "results.tsv.gz* resultsPValueSorted.tsv.gz* resultsLogFCsorted.tsv.gz Normalized.tsv.gz",
        (COMP, "sig"): "results.tsv.gz*",
    },
    "dexseq_DEU": {
        (COMP, "figure"): "DispEsts.png* plotMA.png*", (COMP, "table"): "results.tsv.gz*",
        (COMP, "sig"): "results.tsv.gz*", (COMP, "list"): "sigGroupsFigures.tsv*",
        **{(f"{COMP}_{n}", "figure"): "transcripts.png" for n in range(1, 13)},
    },
    "edger_DEU": {
        ("DataSet", "figure"): ALL4, ("DataSet", "table"): "AllConditionsNormalized.tsv.gz*",
        (f"{COMP}_DataSet", "figure"): "MDS.png BCV.png QLDisp.png", (f"{COMP}_DataSet", "table"): "Normalized.tsv.gz",
        (COMP, "figure"): "MD.png*", (COMP, "table"): "results.tsv.gz*", (COMP, "sig"): "results.tsv.gz*",
    },
    "edger_DAS": {
        ("DataSet", "figure"): ALL4, ("DataSet", "table"): "AllConditionsNormalized.tsv.gz",
        (f"{COMP}_DataSet", "figure"): "MDS.png", (f"{COMP}_DataSet", "table"): "Normalized.tsv.gz",
        (COMP, "table"): "resultsGeneTest.tsv.gz* resultsSimesTest.tsv.gz* resultsDiffSpliceExonTest.tsv.gz*",
        (COMP, "sig"): "resultsDiffSpliceExonTest.tsv.gz*", (COMP, "list"): "topSpliceSimes.tsv*",
        (f"{COMP}_{GENE}", "figure"): "transcripts.png",
    },
    "diego_DAS": {(COMP, "figure"): "dendrogram.png* dendrogram.pdf", (COMP, "table"): "results.csv*"},
    "dexseq_DTU": {(COMP, "table"): "results.tsv.gz*"},
    "drimseq_DTU": {
        (COMP, "figure"): "FeatPerGene.png* Precision.png* PValues.png* LibrarySize.png",
        (COMP, "table"): "transcripts.tsv.gz* genes.tsv.gz* proportions.tsv.gz* genewise-precision.tsv.gz filtering_summary.tsv",
        (COMP, "sig"): "transcripts.tsv.gz* genes.tsv.gz*", (COMP, "list"): "sigGeneFigures.tsv* sigTranscriptFigures.tsv*",
        (f"{COMP}_g1", "figure"): "plotProportions_props.png lineplot.png",
        (f"{COMP}_g1_t1", "figure"): "lineplot_transcript.png",
    },
    "spit_DTU": {
        (COMP, "figure"): "PValues.png* Wasserstein.png*", (COMP, "table"): "transcripts.tsv.gz* genes.tsv.gz* ifs.tsv.gz*",
        (COMP, "sig"): "transcripts.tsv.gz* genes.tsv.gz*",
    },
}


def _write_results(root, name):
    """The results of the analysis <tool>_<step> below the run directory, returns the files and
    those the Snakemake rule names."""
    tool, step = name.split("_")
    top, files, declared = root / step / "star" / name, [], []
    written = dict(WRITTEN[name])
    if name != "diego_DAS":
        written["", "session"] = "SESSION.gz*"
    for (group, kind), entries in written.items():
        for entry in entries.split():
            base = f"{step}_{tool.upper()}_star_"
            names = {"session": [f"{base}SESSION.gz"], "sig": [f"{x}_{base}{group}_table_" for x in ("Sig", "SigUP", "SigDOWN")]}.get(
                kind, [f"{base}{group}_{kind}_"])
            for file in names:
                file += "" if kind == "session" else entry.rstrip("*")
                path = top / {"session": "", "figure": "Figures", "list": "Figures"}.get(kind, "Tables") / file
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("x\n")
                files.append(path)
                declared += [path] if entry.endswith("*") else []
    # the list names the figures of its features as the script saw them: below its output directory
    for path in [x for x in files if "_list_" in x.name]:
        features = [x.name for x in files if f"_{COMP}_" in x.name and not x.name.split(f"_{COMP}_")[1].startswith(("figure", "table", "list", "DataSet"))]
        if "sigTranscript" in path.name or "sigGeneF" in path.name:
            features = [x for x in features if ("_transcript" in x) == ("sigTranscript" in path.name)]
        rows = [f"id{i}\tname{i}\tDIR/Figures/{x}" for i, x in enumerate(features, 1)]
        path.write_text("\n".join(["geneID\tgeneName\tfile", *rows, ""]))
    return files, declared


def _snippet(cwd, name, files, output="out.Rmd", directory=None):
    done = subprocess.run(
        [sys.executable, str(ANALYSIS / "RmdCreator.py"), "--files", *[str(x) for x in files],
         "--dir", directory or f"{name.split('_')[1]}/star/{name}", "--output", output, "--env", name],
        cwd=cwd, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    return (Path(cwd) / output).read_text()


def _shown(snippet):
    """The figures a snippet shows."""
    return [json.loads(x) for x in re.findall(r'(?m)^show_figure\((".+")\)$', snippet)]


def _sections(snippet):
    """heading of a tab (level 4) -> its text"""
    parts = re.split(r"(?m)^#### (.+?)(?: \{\.tabset\})? *$", snippet)
    return dict(zip(parts[1::2], parts[2::2]))


# --------------------------------------------------------------------------- #
# What the report names
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("name", sorted(WRITTEN))
def test_snippet_names_every_result_and_is_the_same_with_both_engines(tmp_path, name):
    """Snakemake hands over the files its rule declares, by their path in the run directory,
    Nextflow all files of the analysis in the directory of a task. The snippet names every
    result once, by its path below the run directory."""
    files, declared = _write_results(tmp_path, name)
    snippet = _snippet(tmp_path, name, [x.relative_to(tmp_path) for x in declared])
    task = tmp_path / "work"
    task.mkdir()
    for path in files:
        shutil.copy(path, task / path.name)
    assert _snippet(task, name, [x.name for x in files[::-1]]) == snippet

    named = re.findall(r"(?m)^(D\w+/star/\S+)$", snippet)
    session = [x for x in files if x.name.endswith("SESSION.gz")]
    assert sorted(named) == sorted(str(x.relative_to(tmp_path)) for x in files if x not in session)
    for path in session:
        assert str(path.relative_to(tmp_path)) in _sections(snippet)["SESSION"]
    tabs = [COMP] + ["DataSet"] * (("DataSet", "figure") in WRITTEN[name]) + ["SESSION"] * len(session)
    assert list(_sections(snippet)) == tabs


def test_snippet_says_what_a_table_is(tmp_path):
    """The Sig tables have the name of the full table behind a prefix: each one is named, the
    full table is the one called results."""
    _files, declared = _write_results(tmp_path, "edger_DE")
    tables = _sections(_snippet(tmp_path, "edger_DE", declared))[COMP].split("##### TABLES")[1]
    entries = re.findall(r"\*\*(.+?)\*\*.*\n\n```\n(\S+)\n```", tables)
    top, name = "DE/star/edger_DE/Tables/", f"DE_EDGER_star_{COMP}_table_"
    assert entries[:4] == [(f"{x} results".strip(), f"{top}{x}{'_' if x else ''}{name}results.tsv.gz") for x in ("", "Sig", "SigUP", "SigDOWN")]
    assert [x[0] for x in entries[4:]] == ["resultsLogFCsorted", "resultsPValueSorted", "Normalized"]


def test_snippet_shows_the_figures_of_ten_features_of_a_list(tmp_path):
    """Figures of single genes come from the list the script wrote, with the name of the gene.
    The first ten are shown, the others named. A figure of an earlier run that is in no list
    and a table of a comparison that is not in the config any more are no results."""
    files, declared = _write_results(tmp_path, "dexseq_DEU")
    for file in (f"Figures/DEU_DEXSEQ_star_{COMP}_77_figure_transcripts.png", "Tables/DEU_DEXSEQ_star_c-vs-d_table_results.tsv.gz"):
        (tmp_path / "DEU/star/dexseq_DEU" / file).write_text("old\n")
    section = _sections(_snippet(tmp_path, "dexseq_DEU", declared))
    assert list(section) == [COMP, "SESSION"] and "_77_figure" not in section[COMP]
    section = section[COMP].split("###### sigGroupsFigures")[1].split("##### TABLES")[0]
    assert re.findall(r"\*\*(id\d+ : name\d+)\*\*", section) == [f"id{i} : name{i}" for i in range(1, 13)]
    assert _shown(section) == [f"DEU/star/dexseq_DEU/Figures/DEU_DEXSEQ_star_{COMP}_{n}_figure_transcripts.png" for n in range(1, 11)]
    # no significant gene: the list is empty or has its header only
    for text in ("", "geneID\tdxr1ID\tfile\n"):
        next(x for x in files if "_list_" in x.name).write_text(text)
        assert "no figure of a single feature" in _snippet(tmp_path, "dexseq_DEU", declared)


def test_figure_of_a_feature_is_shown_with_its_own_comparison_only(tmp_path):
    """The figure of the second feature of a-vs-b has the name of the comparison a-vs-b_2, its
    list says whose it is."""
    files, declared = _write_results(tmp_path, "dexseq_DEU")
    top, name = tmp_path / "DEU/star/dexseq_DEU", f"DEU_DEXSEQ_star_{COMP}_2_"
    other = [top / "Tables" / f"{name}table_results.tsv.gz", top / "Figures" / f"{name}figure_plotMA.png", top / "Figures" / f"{name}list_sigGroupsFigures.tsv"]
    for path in other:
        path.write_text("")
    feature = f"DEU/star/dexseq_DEU/Figures/{name}figure_transcripts.png"
    for given in (declared, files):
        section = _sections(_snippet(tmp_path, "dexseq_DEU", given + other))
        assert list(section) == [COMP, f"{COMP}_2", "SESSION"]
        assert _shown(section[f"{COMP}_2"]) == [str(other[1].relative_to(tmp_path))] and feature not in section[f"{COMP}_2"]
        assert feature in _shown(section[COMP])
    # a figure of an earlier run that is in no list any more
    next(x for x in files if "_list_" in x.name).write_text("")
    assert feature not in _snippet(tmp_path, "dexseq_DEU", declared + other)


@pytest.mark.parametrize("name", ["HLA-DRB1*01", "a`r 1`", "_x_", "a~b~ ^2^ $x$", "[a](b) <i>", "a--b...", "#1", "\\(x\\)"])
def test_title_of_a_feature_is_its_name(tmp_path, name):
    """No character of a name has a meaning for markdown, the title reads as the name."""
    files, declared = _write_results(tmp_path, "edger_DAS")
    figures = next(x for x in files if "_list_" in x.name)
    figures.write_text(figures.read_text().replace("name1", name))
    title = re.search(r"(?m)^\*\*(id1 : .*)\*\*$", _snippet(tmp_path, "edger_DAS", declared))[1]
    assert html.unescape(title) == f"id1 : {name}"
    assert not re.search(r"[*`~^$<>\[\]()\\]|--|\.\.|\b_|_\b|#(?!\d+;)", title), title


def test_tab_of_an_analysis_without_mapping_has_a_name(tmp_path):
    """DTU quantifies the reads itself: without MAPPING the combination is empty."""
    table = Path("DTU/dexseq_DTU/Tables/DTU_DEXSEQ__a-vs-b_table_results.tsv.gz")
    snippet = _snippet(tmp_path, "dexseq_DTU", [table], directory="DTU/dexseq_DTU")
    assert re.findall(r"(?m)^##+ (.*?) ?\{", snippet) == ["DEXSEQ", "no MAPPING", COMP]


def test_figure_with_two_files_is_shown_once_as_png(tmp_path):
    _files, declared = _write_results(tmp_path, "diego_DAS")
    assert _shown(_snippet(tmp_path, "diego_DAS", declared)) == [f"DAS/star/diego_DAS/Figures/DAS_DIEGO_star_{COMP}_figure_dendrogram.png"]


# --------------------------------------------------------------------------- #
# One report from the snippets
# --------------------------------------------------------------------------- #


def _assemble(cwd, *snippets):
    done = subprocess.run([sys.executable, str(ANALYSIS / "SummaryReport.py"), "--output", "summary.Rmd", "--snippets", *map(str, snippets)],
                          cwd=cwd, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    return (Path(cwd) / "summary.Rmd").read_text(), done.stderr


def test_report_has_the_snippets_in_a_fixed_order(tmp_path):
    """One heading per step, below it one per tool and set, below that the combinations."""
    paths = []
    for combo, names in (("hisat2", ["deseq2_DE-sigma"]), ("star", ["deseq2_DE-sigma", "deseq2_DE-tau", "dexseq_DEU", "edger_DE-sigma"])):
        for name in names:
            step = "Differential Exon Usage" if name.endswith("DEU") else "Differential Gene Expression"
            paths.append(tmp_path / combo / f"{name}.Rmd")
            paths[-1].parent.mkdir(exist_ok=True)
            paths[-1].write_text(f"# {step} {{.tabset}}\n\n## {name} {{.tabset}}\n\n### {combo} {{.tabset}}\n\ntext of {name}\n\n")
    rmd, _log = _assemble(tmp_path, *paths)
    assert rmd.startswith((ANALYSIS / "SUMMARY" / "header_summary.Rmd").read_text())
    assert re.findall(r"(?m)^#+ (.+) \{\.tabset\}$", rmd) == [
        "Differential Gene Expression", "deseq2_DE-sigma", "hisat2", "star", "deseq2_DE-tau", "star", "edger_DE-sigma", "star",
        "Differential Exon Usage", "dexseq_DEU", "star"]
    assert rmd.count("text of ") == 5
    # an analysis without a snippet stops nothing
    rmd, log = _assemble(tmp_path)
    assert "# Differential" not in rmd and "WARNING" in log


# --------------------------------------------------------------------------- #
# The call of the summary
# --------------------------------------------------------------------------- #


def _save(config, root, monkeypatch, engine, options=()):
    """The calls of JOBS/MONSDA.commands that --save writes."""
    tas._fastq(root, monkeypatch, config)
    monkeypatch.chdir(root)
    (root / "config.json").write_text(json.dumps(dict(config, VERSION=MONSDA.__version__)))
    run = mr.run_nextflow if engine == "nf" else mr.run_snakemake
    run("config.json", ".", False, 2, None, "INFO", save=True, optionalargs=list(options))
    return [x for x in (root / "JOBS/MONSDA.commands").read_text().splitlines() if x.strip()]


@pytest.mark.parametrize("engine", ["smk", "nf"])
def test_saved_calls_end_with_the_summary(tmp_path, monkeypatch, tree_paths, engine):
    """The summary workflow and its call are written before any analysis ran."""
    config = tas.with_de(tas.cfg(workflows="MAPPING"), counton=None)
    calls = _save(config, tmp_path, monkeypatch, engine)
    script = "summary_subflow.nf" if engine == "nf" else "summary_subsnake.smk"
    assert [script in x for x in calls] == [False] * (len(calls) - 1) + [True], calls
    assert any("_DE_deseq2_" in x for x in calls)
    assert json.loads((tmp_path / ("SubFlows" if engine == "nf" else "SubSnakes") / "summary_subconfig.json").read_text())["SUMMARYCOMBOS"] == ["star"]
    assert not (tmp_path / "REPORTS").exists()


@pytest.mark.parametrize("engine,option", [("smk", "--use-apptainer"), ("nf", "-with-apptainer")])
def test_report_is_assembled_outside_of_the_containers(tmp_path, monkeypatch, tree_paths, engine, option):
    """Its step has no image: the script is that of MONSDA, not the one inside the images."""
    _save(tas.with_de(tas.cfg(workflows="MAPPING"), counton=None), tmp_path, monkeypatch, engine, [option])
    bins = {x.name: json.loads(x.read_text())["BINS"] for x in tmp_path.glob("Sub*/*_subconfig.json")}
    assert (Path(bins.pop("summary_subconfig.json")) / "Analysis/SummaryReport.py").is_file()
    assert set(bins.values()) == {mr.CONTAINER_BINS}


def _call(root, bindir, call):
    return subprocess.run(["bash", "-c", call.split(" --use-conda")[0] if "snakemake" in call else f"{call} -c {dnr.small_machine(root)}"],
                          cwd=root, env=dnr._env(bindir, root / "calls.txt"), capture_output=True, text=True, timeout=600)


@pytest.mark.parametrize("engine", ["smk", pytest.param("nf", marks=pytest.mark.engine)])
def test_saved_summary_call_writes_the_report_of_the_snippets_it_finds(tmp_path, bindir, monkeypatch, tree_paths, engine):
    """The snippets are read when the saved call runs. Every figure the report shows is there
    or the run ends with its name. A snippet or a figure with other content of the same size is
    a new report, for Nextflow with -resume as well."""
    config = tas.with_de(tas.cfg(workflows="MAPPING"), counton=None)
    call = _save(config, tmp_path, monkeypatch, engine, ["-resume"] if engine == "nf" else [])[-1]
    page = tmp_path / "REPORTS/SUMMARY/SUMMARY.html"
    done = _call(tmp_path, bindir, call)
    assert done.returncode == 0, done.stdout + done.stderr
    assert "# Differential" not in page.read_text()

    figures = {}
    for name in ("deseq2_DE", "edger_DAS"):
        files, _declared = _write_results(tmp_path, name)
        snippet = _snippet(tmp_path, name, files, output=f"REPORTS/SUMMARY/RmdSnippets/star/{name}.Rmd")
        figures[name] = _shown(snippet)
    done = _call(tmp_path, bindir, call)
    assert done.returncode == 0, done.stdout + done.stderr
    report = page.read_text()
    assert re.findall(r"(?m)^##? (.*) \{", report) == ["Differential Gene Expression", "DESEQ2", "Differential Alternative Splicing", "EDGER"]
    assert re.findall(r"(?m)^shown (.*)$", report) == figures["deseq2_DE"] + figures["edger_DAS"]
    assert any(GENE in x for x in figures["edger_DAS"])
    assert (tmp_path / "REPORTS/SUMMARY/summary.Rmd").is_file()
    for log in ("assemble_rmd.log", "make_rmd.log"):
        assert (tmp_path / "LOGS/REPORTS/SUMMARY/SUMMARY/summary" / log).is_file()

    (tmp_path / figures["edger_DAS"][0]).write_text("y\n")
    done = _call(tmp_path, bindir, call)
    assert done.returncode == 0 and f"shown {figures['edger_DAS'][0]}\ny\n" in page.read_text(), done.stdout + done.stderr

    path = tmp_path / "REPORTS/SUMMARY/RmdSnippets/star/deseq2_DE.Rmd"
    path.write_text(path.read_text().replace(f"#### {COMP} ", "#### b-vs-a "))
    done = _call(tmp_path, bindir, call)
    assert done.returncode == 0 and "#### b-vs-a " in page.read_text(), done.stdout + done.stderr

    missing = tmp_path / figures["edger_DAS"][0]
    missing.unlink()
    done = _call(tmp_path, bindir, call)
    assert done.returncode != 0 and missing.name in done.stdout + done.stderr


# DESEQ2.R and EDGER.R: script, samples, counts, annotation, directory, comparison and combination
FAKE_DE = r"""
while [[ "$1" == --* ]]; do shift; done
name=DE_$(basename "$1" .R)_${7/#none/}_${6%%:*}
printf 'GeneID\tlog2FoldChange\tlogFC\tpadj\tFDR\ng1\t3\t3\t0.01\t0.01\n' | gzip | tee "Tables/${name}_table_results.tsv.gz" > "Tables/${name}_table_resultsPValueSorted.tsv.gz"
echo picture > "Figures/${name}_figure_MA.png"; echo session | gzip > "${name%_*}_SESSION.gz"
"""


@pytest.mark.engine
def test_analysis_without_mapping_is_in_the_report(tmp_path, bindir, monkeypatch, tree_paths):
    """Only DE in WORKFLOWS, the BAM files are there: both tools have a directory and a snippet
    of their own with Nextflow, the last saved call finds them."""
    config = tas.with_de(tas.cfg(workflows="DE"), counton=None)
    config.update(WORKFLOWS="DE", BINS=str(REPO / "scripts"))
    del config["MAPPING"], config["PEAKS"]
    for cond in ("wt", "ko"):
        config["SETTINGS"][tas.ID][cond].update(SAMPLES=[f"{cond}1", f"{cond}2"], GROUPS=[cond, cond])
    calls = _save(config, tmp_path, monkeypatch, "nf")
    (bindir / "Rscript").write_text(FAKE_SUMMARY + FAKE_DE)
    (tmp_path / "GENOMES").mkdir(exist_ok=True)
    (tmp_path / "GENOMES/ref.gtf.gz").write_bytes(gzip.compress(b'chr1\tx\texon\t11\t60\t.\t+\t.\tgene_id "g1";\n'))
    for cond in ("wt", "ko"):
        for name in config["SETTINGS"][tas.ID][cond]["SAMPLES"]:
            bam = tmp_path / "MAPPED" / tas.ID / cond / f"{name}_mapped_sorted_unique.bam"
            bam.parent.mkdir(parents=True, exist_ok=True)
            bam.write_text(f"bam of {cond}/{name}\n")
    for call in calls:
        done = _call(tmp_path, bindir, call)
        assert done.returncode == 0, done.stdout + done.stderr
    report = (tmp_path / "REPORTS/SUMMARY/SUMMARY.html").read_text()
    assert re.findall(r"(?m)^#{2,4} (.*) \{", report) == [x for tool in ("DESEQ2", "EDGER") for x in (tool, "no MAPPING", "wt-vs-ko")]
    for tool in ("deseq2", "edger"):
        assert f"DE/{tool}_DE/Tables/Sig_DE_{tool.upper()}__wt-vs-ko_table_results.tsv.gz" in (tmp_path / "REPORTS/SUMMARY/summary.Rmd").read_text()
