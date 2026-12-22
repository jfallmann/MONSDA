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
