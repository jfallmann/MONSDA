"""R scripts of the differential analyses and their shared ``_lib.R``.

The text checks run everywhere. The checks that run R need an ``Rscript``: the
one named by ``MONSDA_TEST_RSCRIPT``, else the one on PATH, and they skip
without one. Base R is enough for them unless a test names a package, which
then has to be installed for that ``Rscript`` (the test skips otherwise).
"""

import os
import shutil
import subprocess
import textwrap
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"
LIB = SCRIPTS / "lib" / "_lib.R"
ANALYSIS = SCRIPTS / "Analysis"

# the scripts that load _lib.R
LIB_USERS = [
    "DE/DESEQ2.R",
    "DE/EDGER.R",
    "DE/EDGER_no_rep.R",
    "DAS/EDGER.R",
    "DEU/DEXSEQ.R",
    "DEU/EDGER.R",
    "DTU/DEXSEQ.R",
    "DTU/DRIMSEQ.R",
]
DE_SCRIPTS = ["DE/DESEQ2.R", "DE/EDGER.R", "DE/EDGER_no_rep.R"]
MDS_SCRIPTS = ["DE/EDGER.R", "DAS/EDGER.R", "DEU/EDGER.R"]

RSCRIPT = os.environ.get("MONSDA_TEST_RSCRIPT") or shutil.which("Rscript")
needs_r = pytest.mark.skipif(
    RSCRIPT is None,
    reason="no Rscript: set MONSDA_TEST_RSCRIPT or activate an R environment",
)


def _rscript(args, cwd=None, env=None):
    return subprocess.run(
        [RSCRIPT, "--no-environ", "--no-restore", "--no-save"] + [str(x) for x in args],
        capture_output=True,
        text=True,
        cwd=cwd,
        env=env,
    )


def _r_has(pkg):
    if RSCRIPT is None:
        return False
    res = _rscript(["-e", f'cat(requireNamespace("{pkg}", quietly = TRUE))'])
    return res.returncode == 0 and res.stdout.strip().endswith("TRUE")


def _said(res):
    """what the R code of a test reported: its lines that start with ``>> ``

    Everything else on stdout is not from the test, a site profile can print
    at startup.
    """
    return [x[3:].strip() for x in res.stdout.splitlines() if x.startswith(">> ")]


def _run_r(tmp_path, code, name="check.R"):
    """run R code that has ``lib`` (path of _lib.R) and ``out`` (tmp dir) set"""
    script = tmp_path / name
    script.write_text(
        f'lib <- "{LIB}"\nout <- "{tmp_path}"\nsource(lib)\n' + textwrap.dedent(code)
    )
    return _rscript([script], cwd=tmp_path)


# --------------------------------------------------------------------------- #
# which _lib.R a script loads
# --------------------------------------------------------------------------- #


def _lib_block(script):
    """the lines of a script that find and load _lib.R"""
    lines = (ANALYSIS / script).read_text().splitlines()
    end = lines.index("source(libp)")
    start = min(
        i
        for i, line in enumerate(lines[:end])
        if line.startswith(("libp <-", "postde_args <-"))
    )
    return "\n".join(lines[start : end + 1]) + "\n"


def test_every_script_loads_the_lib_the_same_way():
    blocks = {_lib_block(script) for script in LIB_USERS}
    assert len(blocks) == 1


def _lib_layout(tmp_path, with_tree_lib=True, with_installed_lib=True):
    """a script in scripts/Analysis/DE of a tree next to an installed MONSDA

    The script is only the block that loads the lib, both copies of the lib
    say which one they are.
    """
    script = tmp_path / "tree" / "scripts" / "Analysis" / "DE" / "LOAD.R"
    script.parent.mkdir(parents=True)
    script.write_text(_lib_block("DE/DESEQ2.R"))
    if with_tree_lib:
        lib = tmp_path / "tree" / "scripts" / "lib" / "_lib.R"
        lib.parent.mkdir(parents=True)
        lib.write_text('cat(">> LIB of the tree\\n")\n')
    conda = tmp_path / "conda"
    (conda / "bin").mkdir(parents=True)
    if with_installed_lib:
        lib = conda / "envs" / "monsda" / "share" / "MONSDA" / "scripts" / "lib" / "_lib.R"
        lib.parent.mkdir(parents=True)
        lib.write_text('cat(">> LIB of the installed MONSDA\\n")\n')
    env = dict(os.environ, CONDA_EXE=str(conda / "bin" / "conda"))
    return script, env


@needs_r
def test_lib_next_to_the_script_wins_over_an_installed_one(tmp_path):
    """a checkout or a newer MONSDA must not run with the lib of the release
    that happens to be installed in the conda env named monsda"""
    script, env = _lib_layout(tmp_path)
    res = _rscript([script], env=env)
    assert res.returncode == 0, res.stderr
    assert _said(res) == ["LIB of the tree"]


@needs_r
def test_lib_next_to_a_linked_script_is_the_one_of_the_link_target(tmp_path):
    """the generated workflows call the script through a link to the scripts
    directory"""
    script, env = _lib_layout(tmp_path)
    link = tmp_path / "link"
    link.symlink_to(script.parents[2], target_is_directory=True)
    res = _rscript([link / "Analysis" / "DE" / "LOAD.R"], env=env)
    assert res.returncode == 0, res.stderr
    assert _said(res) == ["LIB of the tree"]


@needs_r
def test_installed_lib_is_the_fallback_for_a_script_without_its_lib(tmp_path):
    script, env = _lib_layout(tmp_path, with_tree_lib=False)
    res = _rscript([script], env=env)
    assert res.returncode == 0, res.stderr
    assert _said(res) == ["LIB of the installed MONSDA"]


@needs_r
def test_script_without_any_lib_stops_with_a_message(tmp_path):
    script, env = _lib_layout(tmp_path, with_tree_lib=False, with_installed_lib=False)
    res = _rscript([script], env=env)
    assert res.returncode != 0
    assert "_lib.R not found" in res.stderr


# --------------------------------------------------------------------------- #
# packages
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("script", DE_SCRIPTS)
def test_de_scripts_ask_for_no_package_their_env_does_not_ship(script):
    """GenomeInfoDb is in neither DE env (rtracklayer imports Seqinfo there)
    and no function of it is called: the require only put a warning into
    every log"""
    assert "GenomeInfoDb" not in (ANALYSIS / script).read_text()
    for env in ("deseq2_DE.yaml", "edger_DE.yaml"):
        assert "genomeinfodb" not in (REPO / "envs" / env).read_text().lower()


# --------------------------------------------------------------------------- #
# legend of the MDS plot
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("script", MDS_SCRIPTS)
def test_mds_legend_is_drawn_outside_the_plot_region(script):
    text = (ANALYSIS / script).read_text()
    assert 'legend("topright"' not in text
    reserve = text.index("legend_cex <- reserve_legend_margin(")
    plot = text.index("plotMDS(dge, col = as.numeric(dge$samples$group), pch = 16")
    legend = text.index("legend_in_margin(", plot)
    assert reserve < plot < legend
    assert "cex = legend_cex)" in text[legend : text.index("\n", legend)]


@needs_r
def test_legend_in_margin_covers_no_point(tmp_path):
    """the legend starts at the right edge of the plot region and ends on the
    device, also for a point in the top right corner"""
    res = _run_r(
        tmp_path,
        """
        groups <- c("aerobic", "anaerobic")
        pdf(file.path(out, "mds.pdf"), width = 6.3, height = 4)
        legend_cex <- reserve_legend_margin(groups, cex = 0.8)
        plot(c(-0.4, -0.35, 0.3, 0.45), c(0.2, -0.15, -0.25, 0.23), pch = 16)
        l <- legend_in_margin(groups, col = 1:2, pch = 16, cex = legend_cex)
        usr <- par("usr")
        cat(">> cex", legend_cex, "\\n")
        cat(">> left_of_region", l$rect$left < usr[2], "\\n")
        cat(">> on_device", grconvertX(l$rect$left + l$rect$w, "user", "ndc") <= 1, "\\n")
        cat(">> top", isTRUE(all.equal(l$rect$top, usr[4])), "\\n")
        invisible(dev.off())
        """,
    )
    assert res.returncode == 0, res.stderr
    assert _said(res) == [
        "cex 0.8",
        "left_of_region FALSE",
        "on_device TRUE",
        "top TRUE",
    ]


@needs_r
def test_legend_margin_leaves_room_for_the_plot(tmp_path):
    """labels that are longer than the figure or more than it has lines get a
    smaller legend, the plot is still drawn"""
    res = _run_r(
        tmp_path,
        """
        for (groups in list(strrep("x", 300), paste0("group", 1:200))) {
            pdf(file.path(out, "mds.pdf"), width = 6.3, height = 4)
            legend_cex <- reserve_legend_margin(groups, cex = 0.8)
            plot(1:4, 1:4, pch = 16)
            legend_in_margin(groups, col = seq_along(groups), pch = 16, cex = legend_cex)
            cat(">>", legend_cex < 0.8, par("mai")[4] <= 0.4 * par("din")[1] + 1e-8, "\\n")
            invisible(dev.off())
        }
        """,
    )
    assert res.returncode == 0, res.stderr
    assert _said(res) == ["TRUE TRUE", "TRUE TRUE"]


# --------------------------------------------------------------------------- #
# sample correlation heatmap (DE, DEU and DAS)
# --------------------------------------------------------------------------- #


def _r_can_png():
    if RSCRIPT is None:
        return False
    res = _rscript(["-e", 'cat(">>", capabilities("png"), "\\n")'])
    return res.returncode == 0 and _said(res) == ["TRUE"]


needs_png = pytest.mark.skipif(
    not _r_can_png(), reason="no Rscript with a png device"
)

HEATMAP = """
set.seed(1)
samples <- function(n) {
    m <- matrix(rpois(300 * n, 100), ncol = n) + rpois(300, 80) * rep(c(0, 1), length.out = n)[col(matrix(0, 300, n))]
    colnames(m) <- paste0(rep(c("aerobic", "anaerobic"), length.out = n), "_", ceiling(seq_len(n) / 2))
    log2(m + 1)
}
heatmap <- function(m, group) {
    png <- file.path(out, "heatmap.png")
    unlink(png)
    r <- tryCatch(
        {
            cmat <- plot_sample_correlation_heatmap(m, png, group = group, title = "Sample-to-sample Pearson correlation (log2 CPM)")
            paste(nrow(cmat), ncol(cmat), file.exists(png) && file.size(png) > 1000, is.null(dev.list()))
        },
        error = function(e) paste("ERROR:", conditionMessage(e))
    )
    cat(">>", r, "\\n")
}
"""


@needs_png
@pytest.mark.parametrize("n", [2, 3, 4, 70])
def test_correlation_heatmap_is_drawn(tmp_path, n):
    """two samples (one replicate a group) gave 'figure margins too large',
    with and without the strip of the groups, and so did more samples than
    get a dendrogram when no group was given"""
    res = _run_r(
        tmp_path,
        HEATMAP
        + f"""
m <- samples({n})
heatmap(m, rep(c("aerobic", "anaerobic"), length.out = {n}))
heatmap(m, NULL)
""",
    )
    assert res.returncode == 0, res.stderr
    assert _said(res) == [f"{n} {n} TRUE TRUE"] * 2


@needs_png
def test_correlation_heatmap_keeps_the_names_of_two_samples(tmp_path):
    res = _run_r(
        tmp_path,
        HEATMAP
        + """
cmat <- plot_sample_correlation_heatmap(samples(2), file.path(out, "two.png"), group = c("a", "b"))
cat(">>", rownames(cmat), colnames(cmat), isTRUE(all.equal(unname(diag(cmat)), c(1, 1))), "\\n")
""",
    )
    assert res.returncode == 0, res.stderr
    assert _said(res) == ["aerobic_1 anaerobic_1 aerobic_1 anaerobic_1 TRUE"]


@needs_png
def test_correlation_heatmap_with_a_sample_without_variance(tmp_path):
    """a sample with the same value for every feature has no correlation: the
    samples are then not clustered, the figure is still drawn"""
    res = _run_r(
        tmp_path,
        HEATMAP
        + """
m <- samples(4)
m[, 2] <- 5
heatmap(m, c("a", "a", "b", "b"))
""",
    )
    assert res.returncode == 0, res.stderr
    assert _said(res) == ["4 4 TRUE TRUE"]


def test_correlation_heatmap_gives_the_group_strip_a_panel_of_its_own():
    """the strip was drawn over the whole top panel (par(new = TRUE)) and
    covered the title and the dendrogram"""
    text = LIB.read_text()
    start = text.index("plot_sample_correlation_heatmap <- function(")
    body = text[start : text.index("\n}\n", start)]
    assert "new = TRUE" not in body
    assert "hclust(" in body and body.count("hclust(") == 1


@pytest.mark.parametrize("script", ["DE/EDGER.R", "DE/EDGER_no_rep.R"])
def test_edger_scripts_write_the_dataset_figures_of_the_rule(script):
    """the rule of the workflow waits for these figures whichever of the two
    scripts DE.TOOLS names. The script for data without replicates did not
    write the correlation heatmap, its run ended with a missing output"""
    import re

    rule = (REPO / "workflows" / "edger_DE.smk").read_text()
    figures = set(re.findall(r"_DataSet_figure_(\w+\.png)", rule))
    assert "AllConditionsCorrelation.png" in figures
    text = (ANALYSIS / script).read_text()
    assert {x for x in figures if f'"{x}"' not in text} == set()


# --------------------------------------------------------------------------- #
# DESeq2 on count tables without a dispersion trend, figures of small tables
# --------------------------------------------------------------------------- #

needs_deseq2 = pytest.mark.skipif(
    not _r_has("DESeq2"), reason="no Rscript with DESeq2 (see MONSDA_TEST_RSCRIPT)"
)

# replicates that agree within the counting noise: every gene-wise dispersion
# estimate is at the minimum and DESeq2 cannot fit the trend
NO_TREND = """
suppressPackageStartupMessages(library(DESeq2))
set.seed(7)
n <- 60
a <- round(runif(n, 20, 600))
b <- round(a * 2^rnorm(n))
counts <- cbind(a1 = a, a2 = a + rep(c(0, 1), length.out = n), b1 = b, b2 = b + rep(c(1, 0), length.out = n))
rownames(counts) <- paste0("peak", seq_len(n))
storage.mode(counts) <- "integer"
meta <- data.frame(condition = factor(c("a", "a", "b", "b")), row.names = colnames(counts))
dds <- DESeqDataSetFromMatrix(counts, meta, ~condition)
"""


@needs_deseq2
def test_deseq_falls_back_to_the_gene_wise_dispersions(tmp_path):
    res = _run_r(
        tmp_path,
        NO_TREND
        + """
plain <- tryCatch(DESeq(dds, quiet = TRUE), error = function(e) conditionMessage(e))
cat(">> plain", is.character(plain) && grepl(DESEQ_NO_TREND, plain, fixed = TRUE), "\\n")
fit <- deseq_or_genewise(dds, label = "a-vs-b", quiet = TRUE, betaPrior = FALSE)
r <- results(fit, contrast = c("condition", "b", "a"))
cat(">> rows", nrow(r), sum(is.finite(r$log2FoldChange)), sum(is.finite(r$pvalue)), "\\n")
cat(">> dispersions", isTRUE(all.equal(dispersions(fit), mcols(fit)$dispGeneEst)), "\\n")
cat(">> lfc", cor(r$log2FoldChange, log2((counts[, "b1"] + 1) / (counts[, "a1"] + 1))) > 0.99, "\\n")
cat(">> transformations", all(is.finite(assay(rlogTransformation(fit, blind = FALSE)))), all(is.finite(assay(varianceStabilizingTransformation(fit, blind = FALSE)))), "\\n")
""",
    )
    assert res.returncode == 0, res.stderr
    assert _said(res) == [
        "plain TRUE",
        "rows 60 60 60",
        "dispersions TRUE",
        "lfc TRUE",
        "transformations TRUE TRUE",
    ]
    warnings = [x for x in res.stderr.splitlines() if x.startswith("WARNING: ")]
    assert len(warnings) == 1
    assert "could not fit the dispersion trend of a-vs-b" in warnings[0]
    assert "gene-wise estimates are taken as the final dispersions" in warnings[0]


@needs_deseq2
def test_deseq_with_a_trend_is_the_plain_call(tmp_path):
    """a table on which the trend is fitted gets the result it always got"""
    res = _run_r(
        tmp_path,
        """
suppressPackageStartupMessages(library(DESeq2))
set.seed(3)
dds <- makeExampleDESeqDataSet(n = 400, m = 6, betaSD = 1)
plain <- results(DESeq(dds, quiet = TRUE, betaPrior = FALSE))
guarded <- results(deseq_or_genewise(dds, label = "A-vs-B", quiet = TRUE, betaPrior = FALSE))
cat(">> identical", identical(as.data.frame(plain), as.data.frame(guarded)), "\\n")
""",
    )
    assert res.returncode == 0, res.stderr
    assert _said(res) == ["identical TRUE"]
    assert "WARNING: " not in res.stderr


@needs_deseq2
def test_other_deseq_errors_are_passed_on(tmp_path):
    """only the missing trend has a fallback: a design without replicates
    still stops with the message of DESeq2"""
    res = _run_r(
        tmp_path,
        NO_TREND
        + """
one <- dds[, c("a1", "b1")]
one$condition <- droplevels(one$condition)
r <- tryCatch(deseq_or_genewise(one, quiet = TRUE), error = function(e) conditionMessage(e))
cat(">> error", is.character(r) && grepl("same number of samples and coefficients", r), "\\n")
""",
    )
    assert res.returncode == 0, res.stderr
    assert _said(res) == ["error TRUE"]
    assert "WARNING: " not in res.stderr


@needs_png
def test_figure_that_cannot_be_drawn_is_a_placeholder_with_a_warning(tmp_path):
    res = _run_r(
        tmp_path,
        """
good <- file.path(out, "good.png")
bad <- file.path(out, "bad.png")
ok <- figure_or_placeholder(good, plot(1:10), "Scatter plot", width = 400, height = 300)
cat(">> good", ok, file.size(good) > 500, is.null(dev.list()), "\\n")
ok <- figure_or_placeholder(bad, stop("Viewport has zero dimension(s)"), "PCA of all conditions", width = 400, height = 300)
cat(">> bad", ok, file.size(bad) > 500, is.null(dev.list()), "\\n")
ok <- figure_or_placeholder(file.path(out, "bad.pdf"), stop("no points"), "Volcano plot", device = grDevices::pdf, width = 7, height = 5)
cat(">> pdf", ok, file.size(file.path(out, "bad.pdf")) > 500, is.null(dev.list()), "\\n")
cat(">> after", "the script goes on", "\\n")
""",
    )
    assert res.returncode == 0, res.stderr
    assert _said(res) == [
        "good TRUE TRUE TRUE",
        "bad FALSE TRUE TRUE",
        "pdf FALSE TRUE TRUE",
        "after the script goes on",
    ]
    warnings = [x for x in res.stderr.splitlines() if x.startswith("WARNING: ")]
    assert warnings == [
        f"WARNING: PCA of all conditions could not be drawn (Viewport has zero dimension(s)), {tmp_path}/bad.png is a placeholder",
        f"WARNING: Volcano plot could not be drawn (no points), {tmp_path}/bad.pdf is a placeholder",
    ]


def test_deseq2_script_fits_with_the_fallback_and_guards_its_figures():
    text = (ANALYSIS / "DE" / "DESEQ2.R").read_text()
    # the fit of all conditions, of a comparison and of a spike-in branch
    assert text.count("deseq_or_genewise(") == 3
    assert "DESeq(" not in text.replace("deseq_or_genewise(", "")
    # every figure the script opens a device for
    assert "png(" not in text and "pdf(" not in text and "dev.off()" not in text
    assert text.count("figure_or_placeholder(\n") == 11
    # fewer than 30 features: no index beyond the table
    assert "[1:30]" not in text


# --------------------------------------------------------------------------- #
# DE without replicates: a test with a fixed BCV is said in the log and next
# to the result tables
# --------------------------------------------------------------------------- #

MARKER = "WARNING_no_replicates_pvalues_not_valid.txt"
NOT_VALID = (
    "The dispersion is assumed and not estimated from the data, so the p-values "
    "and the FDR are not valid statistics: they depend on the BCV that was chosen. "
    "Use them for ranking and exploration only, a real test needs replicates."
)


def _between(text, start, end):
    begin = text.index(start)
    return text[begin : text.index(end, begin)]


def _warned(stream):
    """the lines of a log that start a warning block or are a warning line"""
    return [x for x in stream.splitlines() if x.startswith("WARNING: ")]


def test_edger_fallback_is_announced_and_computes_as_before():
    text = (ANALYSIS / "DE" / "EDGER.R").read_text()
    # the test of the fallback itself
    assert "FALLBACK_BCV <- 0.4" in text
    assert "qlf <- exactTest(dge, pair = c(B[1], A[1]), dispersion = FALLBACK_BCV^2, prior.count = 2)" in text
    # where it is taken, and a comparison that is tested with an estimated
    # dispersion drops the marker of an earlier run
    taken = _between(text, "no_rep <- no_residual_df(design)", "## create file BCV-plot")
    order = [taken.index(x) for x in ("fixed_bcv_taken <- c(fixed_bcv_taken, contrast_name)", "} else {", "clear_fixed_bcv_marker(marker)", "estimateDisp(")]
    assert order == sorted(order)
    # marker file, block and R warning where the result table of the comparison
    # is written: a comparison that is skipped has no tables and gets none of them
    assert text.count("announce_fixed_bcv(") == 1 and "write_fixed_bcv_marker(" not in text
    _written_with_the_result_table(text, "announce_fixed_bcv(contrast_name, sampleData, A, B,")
    # the line it printed named a condition the script does not test
    assert "at least one group has no replicates" not in text


def _written_with_the_result_table(text, call):
    """``call`` stands after the result table is written, in the tryCatch of the
    comparison, and a marker without table is dropped after it"""
    order = [
        text.index(x)
        for x in (
            "\n    tryCatch({",
            '"table", "results.tsv.gz", sep = "_")',
            call,
            "# create sorted results Tables",
            "Skipping this contrast",
            "drop_fixed_bcv_marker_without_table(marker)",
        )
    ]
    assert order == sorted(order)


def test_edger_no_rep_says_at_its_start_and_end_that_it_is_a_workaround():
    text = (ANALYSIS / "DE" / "EDGER_no_rep.R").read_text()
    lines = text.splitlines()
    calls = [i for i, x in enumerate(lines) if x.startswith("no_rep_notice(")]
    assert [lines[i] for i in calls] == ["no_rep_notice()", "no_rep_notice(fixed_bcv_markers, fixed_bcv_skipped)"]
    assert calls[0] < lines.index("### SCRIPT")
    assert calls[1] > max(i for i, x in enumerate(lines) if x.startswith("save.image("))
    # the marker of a comparison is written with its result table
    assert text.count("write_fixed_bcv_marker(") == 1
    _written_with_the_result_table(text, "write_fixed_bcv_marker(marker, contrast_name, sampleData, A, B,")


def test_marker_reaches_the_results_of_both_engines_and_is_no_table(tmp_path):
    """The workflows do not declare the marker. Snakemake leaves what the script
    writes into its output directory, the Nextflow processes collect and publish
    by name: the name has to match what they take as a table of the run and must
    not match what is filtered, read by the summary or shown in the snippet."""
    import fnmatch
    import sys

    assert f'paste("Tables/DE", "EDGER", combi, contrast_name, "table", "{MARKER}", sep = "_")' in LIB.read_text()
    name = f"DE_EDGER_star_wt-vs-ko_table_{MARKER}"
    process = _between((REPO / "workflows" / "edger_DE.nf").read_text(), "process run_edger{", "process filter_significant{")
    assert 'path "*_table*", emit: tbls' in process and fnmatch.fnmatchcase(name, "*_table*")
    assert 'if (filename.indexOf("_table") > 0)' in process and name.index("_table") > 0
    assert 'path "*_table_results*.tsv.gz", emit: result_tbls' in process
    assert not fnmatch.fnmatchcase(name, "*_table_results*.tsv.gz")
    peaks = (REPO / "workflows" / "edger_DE_peaks.nf").read_text()
    assert 'path "DE/${SCOMBO}/Tables/DE_EDGER_*", emit: tables' in peaks and name.startswith("DE_EDGER_")
    assert "/Tables/*.tsv.gz" in (REPO / "workflows" / "summary.nf").read_text() and not name.endswith(".tsv.gz")
    # the Nextflow process hands every table it collected to the snippet: the
    # marker is not shown as a table of its comparison, the snippet marks the
    # comparison with it, wherever it stands among the files
    tables = "/x/DE/star/edger_DE/Tables"
    table = f"{tables}/DE_EDGER_star_wt-vs-ko_table_results.tsv.gz"
    figure = "/x/DE/star/edger_DE/Figures/DE_EDGER_star_wt-vs-ko_figure_MD.png"
    snippets = [
        _snippet(tmp_path / str(i), files)
        for i, files in enumerate(([table, figure], [f"{tables}/{name}", table, figure], [table, figure, f"{tables}/{name}"]))
    ]
    assert table in snippets[0] and "WARNING" not in snippets[0]
    assert snippets[1] == snippets[2] == _with_note(snippets[0], "wt-vs-ko", f"{tables}/{name}")


def _snippet(outdir, files):
    """the summary snippet RmdCreator.py writes for the result files of an edgeR run"""
    import sys

    out = outdir / "edger_DE.Rmd"
    done = subprocess.run(
        [sys.executable, str(ANALYSIS / "RmdCreator.py"), "--files", *[str(x) for x in files], "--output", str(out), "--env", "edger_DE"],
        cwd=outdir.parent, capture_output=True, text=True,
    )
    assert done.returncode == 0 and out.is_file(), done.stderr
    return out.read_text()


def _with_note(snippet, comparison, marker):
    """``snippet`` with the box on a test with a fixed BCV below the heading of
    ``comparison`` and nothing else changed"""
    heading = f"#### {comparison}  {{.tabset}} \n\n"
    assert snippet.count(heading) == 1
    note = (
        '<div style="border: 2px solid #b22222; background-color: #fdf0ef; padding: 0.5em 1em; margin: 1em 0;">\n\n'
        "**WARNING: DE without replicates, the p-values and the FDR of this comparison are NOT valid statistics.**\n\n"
        f"This comparison was tested with a fixed BCV. {NOT_VALID} This holds for the tables and the volcano plot shown here "
        "and for the tables of the significant features. The comparison, its samples and the BCV are named in the file\n\n"
        f"```\n{marker}\n```\n\n</div>\n\n"
    )
    return snippet.replace(heading, heading + note)


def test_summary_marks_a_comparison_whose_marker_lies_next_to_its_tables(tmp_path):
    """Snakemake: the rule hands the snippet its declared inputs, and the marker
    is not one of them. The script wrote it into the directory of the tables."""
    tables = tmp_path / "DE" / "star" / "edger_DE" / "Tables"
    tables.mkdir(parents=True)
    files = [tables.parent / "DE_EDGER_star_SESSION.gz"]
    for comparison in ("a-vs-b", "c_vs_d"):
        files.append(tables.parent / "Figures" / f"DE_EDGER_star_{comparison}_figure_Volcano.pdf")
        files += [tables / f"{x}DE_EDGER_star_{comparison}_table_results.tsv.gz" for x in ("", "Sig_", "SigUP_", "SigDOWN_")]
    plain = _snippet(tmp_path / "plain", files)
    assert "WARNING" not in plain and "fixed BCV" not in plain
    marker = tables / f"DE_EDGER_star_c_vs_d_table_{MARKER}"
    marker.write_text("WARNING: DE without replicates, comparison c_vs_d\n")
    marked = _snippet(tmp_path / "marked", files)
    assert marked == _with_note(plain, "c_vs_d", marker)
    # the other comparison of the run carries no note
    assert marked.count("NOT valid statistics") == 1
    # a marker of another run directory does not mark this one
    (tmp_path / "other").mkdir()
    (tmp_path / "other" / marker.name).write_text("of another run\n")
    marker.unlink()
    assert _snippet(tmp_path / "unmarked", files) == plain


@needs_r
def test_fixed_bcv_announcement_is_block_warning_and_marker(tmp_path):
    res = _run_r(
        tmp_path,
        """
        meta <- data.frame(condition = factor(c("wt", "ko", "ko")), row.names = c("s1", "s2", "s3"))
        dir.create(file.path(out, "Tables"))
        setwd(out)
        marker <- fixed_bcv_marker_path("star", "ko-vs-wt")
        cat(">> marker", marker, "\\n")
        cat(">> groups", describe_groups(meta, "ko", "wt"), "\\n")
        msg <- announce_fixed_bcv("ko-vs-wt", meta, "ko", "wt", "fallback of EDGER.R, edgeR exactTest", 0.4, marker, more = "One more line.")
        cat(">> message", msg, "\\n")
        cat(">> marker_is", readLines(marker)[c(1, 3, 4, 5, 6)] == c(paste0("WARNING: ", msg), "Comparison: ko-vs-wt", "Groups: ko: 2 samples (s2, s3), wt: 1 sample (s1)", "Test: fallback of EDGER.R, edgeR exactTest with a fixed BCV of 0.4 (dispersion 0.16)", "One more line."), "\\n")
        clear_fixed_bcv_marker(marker)
        cat(">> cleared", !file.exists(marker), "\\n")
        clear_fixed_bcv_marker(marker)
        """,
    )
    assert res.returncode == 0, res.stderr
    message = "DE without replicates, comparison ko-vs-wt (ko: 2 samples, wt: 1 sample): fallback of EDGER.R, edgeR exactTest with a fixed BCV of 0.4. " + NOT_VALID
    assert _said(res) == [
        f"marker Tables/DE_EDGER_star_ko-vs-wt_table_{MARKER}",
        "groups ko: 2 samples, wt: 1 sample",
        f"message {message}",
        "marker_is TRUE TRUE TRUE TRUE TRUE",
        "cleared TRUE",
    ]
    title = "WARNING: DE WITHOUT REPLICATES, the p-values and the FDR of comparison ko-vs-wt are NOT valid statistics"
    # the block is in the output and in the log, between two bars
    for stream in (res.stdout, res.stderr):
        lines = stream.splitlines()
        assert _warned(stream) == [title]
        at = lines.index(title)
        assert lines[at - 1] == "#" * 78 and "#" * 78 in lines[at + 1 :]
        assert f"    Tables/DE_EDGER_star_ko-vs-wt_table_{MARKER}" in lines[at + 1 :]
    # and R prints it as a warning: the one-line message is nowhere else in the
    # log, the block wraps its lines. The header R puts above it is not looked
    # at, R translates it ("Warning message:", "Warnmeldung:", ...)
    assert res.stderr.count(message) == 1 and message not in "\n".join(_block_lines(res.stderr))
    assert res.stderr.count("Removing Tables/") == 1


def _block_lines(stream):
    """the lines of a log between the bars of its warning blocks, bars included"""
    lines = stream.splitlines()
    bars = [i for i, x in enumerate(lines) if x == "#" * 78]
    assert len(bars) % 2 == 0
    return [x for a, b in zip(bars[::2], bars[1::2]) for x in lines[a : b + 1]]


@needs_r
def test_marker_of_a_skipped_comparison_stays_only_next_to_its_table(tmp_path):
    res = _run_r(
        tmp_path,
        """
        dir.create(file.path(out, "Tables"))
        setwd(out)
        marker <- fixed_bcv_marker_path("star", "a-vs-b")
        table <- "Tables/DE_EDGER_star_a-vs-b_table_results.tsv.gz"
        writeLines("of an earlier run", marker)
        writeLines("of an earlier run", table)
        drop_fixed_bcv_marker_without_table(marker)
        cat(">> kept_next_to_its_table", file.exists(marker), "\\n")
        invisible(file.remove(table))
        drop_fixed_bcv_marker_without_table(marker)
        cat(">> dropped_without_table", !file.exists(marker), "\\n")
        drop_fixed_bcv_marker_without_table(marker)
        cat(">> skipped", fixed_bcv_skipped_line(c("a-vs-b", "c-vs-d"), "Why."), "\\n")
        cat(">> none_skipped", length(fixed_bcv_skipped_line(character(0), "Why.")), "\\n")
        """,
    )
    assert res.returncode == 0, res.stderr
    assert _said(res) == [
        "kept_next_to_its_table TRUE",
        "dropped_without_table TRUE",
        "skipped Skipped in this run, no result tables and no marker file written: a-vs-b, c-vs-d. Why.",
        "none_skipped 0",
    ]
    assert res.stderr.count(f"Removing Tables/DE_EDGER_star_a-vs-b_table_{MARKER} of an earlier run, this comparison was skipped") == 1


# the packages EDGER.R and EDGER_no_rep.R load, all of envs/edger_DE.yaml
EDGER_PACKAGES = ("edgeR", "RUVSeq", "rtracklayer", "EnhancedVolcano", "BiocParallel", "dplyr", "png")


def _r_has_all(pkgs):
    if RSCRIPT is None:
        return False
    # installed is enough to ask for, loading them all takes seconds
    names = ", ".join(f'"{x}"' for x in pkgs)
    res = _rscript(["-e", f'cat(">>", all(nzchar(vapply(c({names}), function(x) system.file(package = x), character(1)))), "\\n")'])
    return res.returncode == 0 and _said(res) == ["TRUE"]


needs_edger = pytest.mark.skipif(
    not _r_has_all(EDGER_PACKAGES),
    reason="no Rscript with the packages of envs/edger_DE.yaml (see MONSDA_TEST_RSCRIPT)",
)


def _run_de_script(root, script, groups, comparisons, options="", postde=False, leftovers=()):
    """run a DE script as rule run_edger calls it, on a tiny experiment

    ``groups`` maps a condition to its number of samples. The run directory has
    the layout of a MONSDA run, the result is the finished process and the
    directory of the tables. ``postde`` sets what the rule sets with DE.POSTDE
    enabled, ``leftovers`` are files an earlier run left in the tables directory.
    """
    import gzip
    import random

    rng = random.Random(11)
    samples = [(f"{group}_{i + 1}", group) for group, n in groups.items() for i in range(n)]
    up = set(list(groups)[::2])
    rows = ["\t" + "\t".join(x[0] for x in samples)]
    gtf = []
    for k in range(300):
        level = rng.randint(60, 900)
        counts = []
        for _, group in samples:
            mean = level * (4 if k < 40 and group in up else 1)
            counts.append(str(max(1, round(rng.gauss(mean, 0.15 * mean)))))
        rows.append(f"gene{k + 1}\t" + "\t".join(counts))
        gtf.append(f'chr1\ttest\tgene\t{2000 * k + 1}\t{2000 * k + 1000}\t.\t+\t.\tgene_id "gene{k + 1}"; gene_name "gene{k + 1}";')
    (root / "COUNTS").write_text("\n".join(rows) + "\n")
    (root / "genes.gtf").write_text("\n".join(gtf) + "\n")
    with gzip.open(root / "ANNOTATION.gz", "wt") as fh:
        fh.write("".join(f"{name}\t{group}\tpaired\t1\n" for name, group in samples))
    for sub in ("Tables", "Figures"):
        (root / "DE" / "star" / sub).mkdir(parents=True)
    for name in leftovers:
        (root / "DE" / "star" / "Tables" / name).write_text("of an earlier run\n")
    res = _rscript(
        [ANALYSIS / script, "ANNOTATION.gz", "COUNTS", "genes.gtf", "DE/star", comparisons, "star", 1, options],
        cwd=root,
        env={**os.environ, "MONSDA_POSTDE": "1" if postde else "0"},
    )
    return res, root / "DE" / "star" / "Tables"


def _header(table):
    import gzip

    with gzip.open(table, "rt") as fh:
        return fh.readline().rstrip("\n").split("\t")


@pytest.fixture(scope="module")
def edger_run(tmp_path_factory):
    """EDGER.R on groups of 1, 1, 2 and 2 samples: one comparison without and
    one with replicates in the same run"""
    return _run_de_script(
        tmp_path_factory.mktemp("edger"), "DE/EDGER.R", {"A": 1, "B": 1, "C": 2, "D": 2}, "AvsB:A-vs-B,DvsC:D-vs-C"
    )


@pytest.fixture(scope="module")
def edger_no_rep_run(tmp_path_factory):
    return _run_de_script(
        tmp_path_factory.mktemp("edger_no_rep"), "DE/EDGER_no_rep.R", {"A": 1, "B": 1}, "AvsB:A-vs-B", "bcv=0.1"
    )


@pytest.fixture(scope="module")
def edger_postde_run(tmp_path_factory):
    """the run of ``edger_run`` with DE.POSTDE enabled, into a directory in which
    an earlier run left the marker of AvsB without its tables"""
    return _run_de_script(
        tmp_path_factory.mktemp("edger_postde"), "DE/EDGER.R", {"A": 1, "B": 1, "C": 2, "D": 2}, "AvsB:A-vs-B,DvsC:D-vs-C",
        postde=True, leftovers=[f"DE_EDGER_star_AvsB_table_{MARKER}"],
    )


@needs_edger
def test_edger_fallback_writes_the_warning_and_the_marker(edger_run):
    res, tables = edger_run
    assert res.returncode == 0, res.stderr[-3000:]
    marker = tables / f"DE_EDGER_star_AvsB_table_{MARKER}"
    assert marker.is_file()
    text = marker.read_text().splitlines()
    message = "DE without replicates, comparison AvsB (A: 1 sample, B: 1 sample): fallback of EDGER.R, edgeR exactTest with a fixed BCV of 0.4. " + NOT_VALID
    assert text[0] == "WARNING: " + message
    assert "Groups: A: 1 sample (A_1), B: 1 sample (B_1)" in text
    # before the first comparison, where the result table of the fallback is
    # written and as the last lines, in the output and in the log (stderr, the
    # log of the rule)
    titles = [
        "WARNING: DE WITHOUT REPLICATES, 1 of 2 comparison(s) will be tested with a fixed BCV of 0.4",
        "WARNING: DE WITHOUT REPLICATES, the p-values and the FDR of comparison AvsB are NOT valid statistics",
        "WARNING: DE WITHOUT REPLICATES, 1 of 2 comparison(s) were tested with a fixed BCV of 0.4",
    ]
    assert _warned(res.stdout) == titles and _warned(res.stderr) == titles
    assert res.stderr.rstrip().splitlines()[-1] == "#" * 78
    assert "Skipped" not in res.stderr
    # the R warning, among the warnings of the run
    assert message in res.stderr
    # the result tables are the ones of every comparison: same files, same columns
    names = {x.name for x in tables.iterdir() if "_AvsB_" in x.name} - {marker.name}
    assert names == {f"DE_EDGER_star_AvsB_table_{x}.tsv.gz" for x in ("Normalized", "results", "resultsLogFCsorted", "resultsPValueSorted")}
    assert _header(tables / "DE_EDGER_star_AvsB_table_results.tsv.gz") == _header(tables / "DE_EDGER_star_DvsC_table_results.tsv.gz")


@needs_edger
def test_edger_comparison_with_replicates_has_no_warning_and_no_marker(edger_run):
    res, tables = edger_run
    assert res.returncode == 0, res.stderr[-3000:]
    assert (tables / "DE_EDGER_star_DvsC_table_results.tsv.gz").is_file()
    assert [x.name for x in tables.iterdir() if "WARNING" in x.name] == [f"DE_EDGER_star_AvsB_table_{MARKER}"]
    for stream in (res.stdout, res.stderr):
        lines = stream.splitlines()
        bars = [i for i, x in enumerate(lines) if x == "#" * 78]
        assert len(bars) == 6
        blocks = "\n".join("\n".join(lines[a : b + 1]) for a, b in zip(bars[::2], bars[1::2]))
        assert "AvsB" in blocks and "DvsC" not in blocks
    assert "DvsC" not in "\n".join(x for x in res.stderr.splitlines() if "replicates" in x or "BCV" in x)


@needs_edger
def test_edger_no_rep_writes_the_warning_and_the_marker(edger_no_rep_run):
    res, tables = edger_no_rep_run
    assert res.returncode == 0, res.stderr[-3000:]
    marker = tables / f"DE_EDGER_star_AvsB_table_{MARKER}"
    assert marker.is_file()
    text = marker.read_text().splitlines()
    assert text[0] == (
        "WARNING: DE without replicates, comparison AvsB (A: 1 sample, B: 1 sample): EDGER_no_rep.R, "
        "the workaround for data without replicates, with a fixed BCV of 0.1. " + NOT_VALID
    )
    # at the start and at the end, in the output and in the log; the comparison in between
    title = "WARNING: DE WITHOUT REPLICATES, EDGER_no_rep.R is a workaround, its p-values and FDR are NOT valid statistics"
    assert _warned(res.stdout) == [title, title]
    assert _warned(res.stderr) == [
        title,
        f"WARNING: comparison AvsB is tested with a fixed BCV of 0.1, its p-values and FDR are not valid statistics, see Tables/{marker.name}",
        title,
    ]
    # the R warning, after each of the two blocks; it names the BCV that was used
    said = (
        "EDGER_no_rep.R is a workaround for data without any replicate: every comparison is tested with "
        "a fixed BCV of 0.1 (DE option bcv, default 0.2), no dispersion is estimated. " + NOT_VALID
    )
    # (only the text of the script is looked at, R translates the header above it)
    assert res.stderr.count(said) == 2 and said not in "\n".join(_block_lines(res.stderr))
    assert res.stderr.rstrip().endswith(said)
    assert f"    Tables/{marker.name}" in res.stderr.splitlines()
    assert _header(tables / "DE_EDGER_star_AvsB_table_results.tsv.gz") == ["Gene_ID", "Coordinates", "Gene", "logCPM", "log2FoldChange", "pvalue", "padj"]


@needs_edger
def test_edger_fallback_skipped_with_postde_has_no_marker_and_is_named_as_skipped(edger_postde_run):
    """With DE.POSTDE enabled EDGER.R skips a comparison without replicates:
    PostDE refuses its design. No result table, so no marker and no statement
    on tables: the log says at its start and at its end that it was skipped."""
    res, tables = edger_postde_run
    assert res.returncode == 0, res.stderr[-3000:]
    assert "Error while processing contrast AvsB: design has no residual degrees of freedom. Skipping this contrast." in res.stderr
    # the comparison with replicates is written, of the other one only what is
    # written before the test
    assert (tables / "DE_EDGER_star_DvsC_table_results.tsv.gz").is_file()
    assert {x.name for x in tables.iterdir() if "_AvsB_" in x.name} == {"DE_EDGER_star_AvsB_table_Normalized.tsv.gz"}
    # no marker, the one of the earlier run is gone as well
    assert not [x.name for x in tables.iterdir() if "WARNING" in x.name]
    assert res.stderr.count(f"Removing Tables/DE_EDGER_star_AvsB_table_{MARKER} of an earlier run, this comparison was skipped") == 1
    titles = [
        "WARNING: DE WITHOUT REPLICATES, 1 of 2 comparison(s) have no replicates and will be SKIPPED",
        "WARNING: DE WITHOUT REPLICATES, 1 of 2 comparison(s) have no replicates and were SKIPPED",
    ]
    assert _warned(res.stdout) == titles and _warned(res.stderr) == titles
    blocks = _block_lines(res.stderr)
    assert "  Skipped in this run, no result tables and no marker file written: AvsB." in blocks
    assert "Marker file" not in "\n".join(blocks) and "DvsC" not in "\n".join(blocks)
    assert res.stderr.rstrip().splitlines()[-1] == "#" * 78
    # no R warning on a test that was not made
    assert "DE without replicates, comparison AvsB" not in res.stderr


# --------------------------------------------------------------------------- #
# the log of the DE script: Nextflow publishes it where the rule of Snakemake
# writes it
# --------------------------------------------------------------------------- #


def _save_as(process):
    """what the ``saveAs`` closure of a Nextflow process answers for a file name:
    its conditions in their order, the target of the first one that holds. A line
    of the closure that is no such condition is an error, not a line left out."""
    import re

    rules = []
    for line in _between(process, "saveAs: {filename ->", "\n    }").splitlines()[1:]:
        if not line.strip() or line.strip().startswith("//"):
            continue
        found = re.fullmatch(r'\s*(?:else\s+)?if\s*\(\s*filename(?:\.indexOf\("(?P<part>[^"]+)"\)\s*>\s*0|\s*==\s*"(?P<name>[^"]+)")\s*\)\s*"(?P<target>[^"]+)"\s*', line)
        assert found, f"saveAs: line not understood: {line!r}"
        rules.append(found.groupdict())

    def answer(filename):
        for rule in rules:
            if (rule["name"] == filename) if rule["name"] is not None else (filename.find(rule["part"]) > 0):
                return rule["target"]
        return None

    return answer


# The processes of <tool>_DE.nf that write a file "log": the start of the name of the
# process and the rule of <tool>_DE.smk it follows.
# This reads the templates only; the run of the generated workflows is not part of the suite.
DE_NF_LOGS = [
    pytest.param("run_{tool}", "run_{tool}", id="run"),
    pytest.param("decompress_annotation_", "decompress_annotation", id="annotation"),
    pytest.param("filter_significant", "filter_significant", id="filter"),
    pytest.param("create_summary_snippet", "create_summary_snippet", id="snippet"),
]


@pytest.mark.parametrize("tool", ["edger", "deseq2"])
@pytest.mark.parametrize("process, rule", DE_NF_LOGS)
def test_nextflow_publishes_the_log_of_a_de_task_where_snakemake_writes_it(tool, process, rule):
    import re

    start = r"\nprocess " + process.format(tool=tool) + r"\w*\s*\{"
    found = re.search(start + r".*?(?=\nprocess |\nworkflow )", (REPO / "workflows" / f"{tool}_DE.nf").read_text(), re.S)
    assert found, process
    process = found.group(0)
    # the task writes its log into a file of this name and hands it on
    assert re.search(r"2>>?\s*log\b", process) and re.search(r'path\s+"log"\s*,\s*emit:\s*log\b', process)
    target = _save_as(process)("log")
    # the same file as the log of the rule
    found = re.search(r"rule " + rule.format(tool=tool) + r':.*?\n\s*log:\s*(?:expand\(\s*)?"([^"]+)"', (REPO / "workflows" / f"{tool}_DE.smk").read_text(), re.S)
    assert found and found.group(1).startswith(f"LOGS/{{combo}}/DE/{tool}/")
    assert target == found.group(1).replace("{combo}", "${SCOMBO}")
    # and as DE on consensus peaks publishes it, where that mode has the process
    peaks = (REPO / "workflows" / f"{tool}_DE_peaks.nf").read_text()
    assert not re.search(start, peaks) or re.search(r'path\s+"' + re.escape(target) + r'"\s*,\s*emit:\s*log\b', peaks)
    # the tables keep their place, a table can have "log" in its name
    if '"_table"' in process:
        assert _save_as(process)(f"DE_{tool.upper()}_star_A-vs-B_table_scaling.log") == "DE/${SCOMBO}/Tables/${file(filename).getName()}"


# --------------------------------------------------------------------------- #
# DE without replicates, DESEQ2.R: no fallback, the script stops with the error
# of DESeq2. The log says so before it happens.
# --------------------------------------------------------------------------- #

DESEQ2_NO_REP = (
    "DESeq2 estimates the dispersion from the replicates and has no test for a design with as many "
    "coefficients as samples: DESeq() stops there with an error, and DESEQ2.R has no fallback with "
    "an assumed dispersion. A test needs replicates."
)
DESEQ2_ERROR = "The design matrix has the same number of samples and coefficients to fit"


@needs_r
def test_what_deseq2_says_without_replicates(tmp_path):
    res = _run_r(
        tmp_path,
        """
        meta <- data.frame(condition = factor(c("wt", "ko", "ko", "x")), row.names = c("s1", "s2", "s3", "s4"))
        cat(">> groups", describe_all_groups(meta), "\\n")
        cat(">> one_each", no_residual_df(model.matrix(~condition, data = droplevels(meta[c(1, 4), , drop = FALSE]))), "\\n")
        cat(">> one_and_two", no_residual_df(model.matrix(~condition, data = droplevels(meta[1:3, , drop = FALSE]))), "\\n")
        cat(">> first", deseq2_stop_line(c("a", "b", "c"), 1), "\\n")
        cat(">> middle", deseq2_stop_line(c("a", "b", "c"), 2), "\\n")
        cat(">> last", deseq2_stop_line(c("a", "b", "c"), 3), "\\n")
        cat(">> statement", DESEQ2_NO_REP_STATEMENT, "\\n")
        """,
    )
    assert res.returncode == 0, res.stderr
    stops = "The run stops with the error of DESeq2 at comparison "
    assert _said(res) == [
        "groups ko: 2 samples, wt: 1 sample, x: 1 sample",
        "one_each TRUE",
        "one_and_two FALSE",
        f"first {stops}a. Comparison(s) tested before it: none. Not run after it: b, c. No session file is written.",
        f"middle {stops}b. Comparison(s) tested before it: a. Not run after it: c. No session file is written.",
        f"last {stops}c. Comparison(s) tested before it: a, b. Not run after it: none. No session file is written.",
        f"statement {DESEQ2_NO_REP}",
    ]


# the packages DESEQ2.R loads, all of envs/deseq2_DE.yaml
DESEQ2_PACKAGES = (
    "DESeq2", "ggrepel", "ggplot2", "rtracklayer", "RUVSeq", "dplyr", "apeglm", "EnhancedVolcano", "BiocParallel",
    "RColorBrewer", "gplots", "png",
)
needs_deseq2_script = pytest.mark.skipif(
    not _r_has_all(DESEQ2_PACKAGES),
    reason="no Rscript with the packages of envs/deseq2_DE.yaml (see MONSDA_TEST_RSCRIPT)",
)


@pytest.fixture(scope="module")
def deseq2_mixed_run(tmp_path_factory):
    """DESEQ2.R on groups of 1, 1, 2 and 2 samples: a comparison with replicates,
    one of two single samples, and one more with replicates after it"""
    return _run_de_script(
        tmp_path_factory.mktemp("deseq2_mixed"), "DE/DESEQ2.R", {"A": 1, "B": 1, "C": 2, "D": 2},
        "DvsC:D-vs-C,AvsB:A-vs-B,CvsD:C-vs-D",
    )


@pytest.fixture(scope="module")
def deseq2_no_rep_run(tmp_path_factory):
    return _run_de_script(tmp_path_factory.mktemp("deseq2_no_rep"), "DE/DESEQ2.R", {"A": 1, "B": 1}, "AvsB:A-vs-B")


@needs_deseq2_script
def test_deseq2_stops_at_a_comparison_without_replicates_and_says_so_before(deseq2_mixed_run):
    res, tables = deseq2_mixed_run
    # it stops: the error of DESeq2, no session file, nothing of the comparisons after it
    assert res.returncode != 0
    assert DESEQ2_ERROR in res.stderr
    assert not list(tables.parent.glob("*SESSION*"))
    results = {x.name for x in tables.iterdir() if "_table_results" in x.name}
    assert results == {"DE_DESEQ2_star_DvsC_table_results.tsv.gz", "DE_DESEQ2_star_DvsC_table_results_noshrink.tsv.gz"}
    # no table with statistics that are not valid, so no marker file
    assert not [x.name for x in tables.iterdir() if "WARNING" in x.name]
    # in the first lines and where it stops, in the output and in the log (stderr,
    # the log of the rule)
    titles = [
        "WARNING: DE WITHOUT REPLICATES, 1 of 3 comparison(s) have no replicates: DESEQ2.R will STOP at AvsB",
        "WARNING: DE WITHOUT REPLICATES, comparison AvsB has no replicates: DESEQ2.R STOPS here",
    ]
    assert _warned(res.stdout) == titles and _warned(res.stderr) == titles
    lines = res.stderr.splitlines()
    first, last = (lines.index(x) for x in titles)
    fit = min(i for i, x in enumerate(lines) if x.startswith("estimating size factors"))
    error = min(i for i, x in enumerate(lines) if DESEQ2_ERROR in x)
    assert first < fit < last < error
    blocks = _block_lines(res.stderr)
    assert "  Comparison(s) without replicates, one sample per group: AvsB" in blocks
    assert "  Groups: A: 1 sample (A_1), B: 1 sample (B_1)" in blocks
    said = " ".join(x.strip() for x in blocks)
    assert said.count(DESEQ2_NO_REP) == 2
    assert said.count("The run stops with the error of DESeq2 at comparison AvsB. Comparison(s) tested before it: DvsC. Not run after it: CvsD. No session file is written.") == 2
    # the R warning, which R prints with the error
    warning = "DE without replicates, comparison AvsB (A: 1 sample, B: 1 sample): DESEQ2.R stops. " + DESEQ2_NO_REP
    assert res.stderr.count(warning) == 1 and lines.index(next(x for x in lines if warning in x)) > error


@needs_deseq2_script
def test_deseq2_stops_without_any_replicate_and_says_so_before(deseq2_no_rep_run):
    res, tables = deseq2_no_rep_run
    assert res.returncode != 0
    assert DESEQ2_ERROR in res.stderr
    assert not [x.name for x in tables.iterdir() if "_table_results" in x.name or "WARNING" in x.name]
    title = "WARNING: DE WITHOUT REPLICATES, no group has replicates: DESEQ2.R cannot test and will STOP"
    assert _warned(res.stdout) == [title] and _warned(res.stderr) == [title]
    lines = res.stderr.splitlines()
    assert lines.index(title) < min(i for i, x in enumerate(lines) if DESEQ2_ERROR in x)
    blocks = _block_lines(res.stderr)
    assert "  Groups: A: 1 sample, B: 1 sample" in blocks
    assert DESEQ2_NO_REP in " ".join(x.strip() for x in blocks)
    warning = "DE without replicates, no group has replicates (A: 1 sample, B: 1 sample): DESEQ2.R stops at the fit of all conditions. " + DESEQ2_NO_REP
    assert res.stderr.count(warning) == 1
