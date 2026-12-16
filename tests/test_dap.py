"""Table based DAP step (differential abundance of proteins / phosphosites).

Covers the condition tree split (table leaves vs. read data leaves), the DAP
config validation, generation of both engines, that adding a DAP leaf leaves
the read data sub-workflows untouched, and the stdlib helper scripts. The R
backends run only if an Rscript with limma, vsn and MsCoreUtils is on PATH.
"""

import copy
import csv
import glob
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("snakemake")

from snakemake.common.configfile import load_configfile  # noqa: E402

import MONSDA  # noqa: E402
import MONSDA.Params as mp  # noqa: E402
import MONSDA.RunMONSDA as mr  # noqa: E402
import MONSDA.Workflows as mw  # noqa: E402
from MONSDA.extras.DAP import DAPConfigError, DEP2_REF, dap_jobs  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "tests" / "data"
SCRIPTS = REPO / "scripts" / "Analysis" / "DAP"
LEVELS = ["1_hpf", "3_hpf", "6_hpf", "24_hpf"]


@pytest.fixture(autouse=True)
def _repo_template_paths(monkeypatch):
    monkeypatch.setattr(mw, "workflowpath", str(REPO / "workflows"))
    monkeypatch.setattr(mw, "envpath", str(REPO / "envs") + os.sep)
    monkeypatch.setattr(mw, "binpath", str(REPO / "scripts"))
    monkeypatch.setattr(
        mw, "normalize_container_version", lambda version=None: "VERSION"
    )


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    """tmp_path holding the DAP fixture tables as DAP/, cwd set to it."""
    os.symlink(DATA / "DAP", tmp_path / "DAP")
    monkeypatch.chdir(tmp_path)
    return tmp_path


def _dap_cfg():
    cfg = load_configfile(str(DATA / "config_DAP_test.json"))
    cfg["VERSION"] = MONSDA.__version__
    return cfg


def _opts(cfg, tool="limma"):
    return cfg["DAP"]["Zebrafish"]["Proteomics"][tool]["OPTIONS"]


def _touch(directory, *names):
    directory.mkdir(parents=True, exist_ok=True)
    for name in names:
        (directory / name).write_bytes(b"")


def _qc_cfg(with_dap):
    """Read data leaf Test (2 samples, QC) plus optionally a proteomics leaf
    with 12 TMT channels, i.e. a different number of replicates."""
    cfg = {
        "WORKFLOWS": "QC,DAP" if with_dap else "QC",
        "BINS": "",
        "MAXTHREADS": "2",
        "VERSION": MONSDA.__version__,
        "SETTINGS": {
            "Test": {
                "SAMPLES": ["S1", "S10"],
                "GROUPS": ["A", "B"],
                "SEQUENCING": "paired",
                "REFERENCE": "",
                "DECOY": "",
                "ANNOTATION": {"GTF": "", "GFF": ""},
                "IP": "",
                "TYPES": "",
                "BATCHES": "",
                "INDEX": "",
                "PREFIX": "",
            }
        },
        "QC": {
            "TOOLS": {"fastqc": "fastqc"},
            "Test": {"fastqc": {"OPTIONS": {"QC": "", "MULTI": ""}}},
        },
    }
    if with_dap:
        dap = _dap_cfg()
        cfg["SETTINGS"]["Proteomics"] = dap["SETTINGS"]["Zebrafish"]["Proteomics"]
        cfg["DAP"] = {
            k: v for k, v in dap["DAP"].items() if k in ("TOOLS", "COMPARABLE", "CUTOFFS")
        }
        cfg["DAP"]["TOOLS"] = {"limma": "limma"}
        cfg["DAP"]["Proteomics"] = {"limma": dap["DAP"]["Zebrafish"]["Proteomics"]["limma"]}
    return cfg


# --------------------------------------------------------------- Params ---


def test_resolve_massspec_defaults_to_tmt():
    assert mp.resolve_massspec(None) == ("TMT", [])
    assert mp.resolve_massspec("") == ("TMT", [])
    assert mp.resolve_massspec("tmt, MS3") == ("TMT", ["MS3"])


@pytest.mark.parametrize("value", ["LFQ", "DIA", "SILAC"])
def test_resolve_massspec_rejects_unsupported(value):
    with pytest.raises(ValueError, match="not yet supported"):
        mp.resolve_massspec(value)


def test_table_leaf_is_excluded_from_read_data_conditions(tmp_path, monkeypatch):
    _touch(tmp_path / "FASTQ" / "Test", "S1_R1.fastq.gz", "S1_R2.fastq.gz",
           "S10_R1.fastq.gz", "S10_R2.fastq.gz")
    os.symlink(DATA / "DAP", tmp_path / "DAP")
    monkeypatch.chdir(tmp_path)
    plain, mixed = _qc_cfg(False), _qc_cfg(True)

    assert mp.table_conditions(plain) == []
    assert mp.table_conditions(mixed) == [("Proteomics",)]
    assert mp.get_conditions(mixed) == mp.get_conditions(plain) == [("Test",)]
    assert mp.get_conditions(mixed, table=True) == [("Proteomics",)]
    assert mp.get_conditions(plain, table=True) == []
    assert list(mp.sequencing_keysets(mixed)) == list(mp.sequencing_keysets(plain))
    assert sorted(mp.get_samples(mixed)) == sorted(mp.get_samples(plain))
    assert sorted(mp.get_samples(mixed)) == sorted(
        f"Test/{s}_{r}" for s in ("S1", "S10") for r in ("R1", "R2")
    )


def test_get_processes_runs_dap_as_postprocessing():
    pre, sub, post = mw.get_processes(_qc_cfg(True))
    assert "DAP" in post
    assert "DAP" not in pre and "DAP" not in sub


# ----------------------------------------------------------- validation ---


def test_dap_jobs_stage_one_config_per_tool(workdir):
    jobs = dap_jobs(_dap_cfg(), "SubSnakes")
    assert [(j["condition"], j["toolenv"]) for j in jobs] == [
        (("Zebrafish", "Proteomics"), "limma"),
        (("Zebrafish", "Proteomics"), "dep2"),
    ]
    limma = jobs[0]
    assert limma["outdir"] == "DAP/limma/Zebrafish/Proteomics"
    assert limma["logdir"] == "LOGS/DAP/limma/Zebrafish/Proteomics"
    assert limma["arms"] == ["proteome", "phospho"]
    assert limma["site_arms"] == ["phospho"]
    assert limma["cluster_arms"] == ["phospho"]
    assert limma["kinase_arms"] == ["phospho"]

    leaf = json.loads(Path(limma["config"]).read_text())
    assert leaf["tool"] == "limma" and leaf["massspec"]["chemistry"] == "TMT"
    assert leaf["levels"] == LEVELS
    assert [r["label"] for r in leaf["design"]][:4] == [
        "1_hpf_rep1", "1_hpf_rep2", "1_hpf_rep3", "3_hpf_rep1",
    ]
    assert {r["batch"] for r in leaf["design"]} == {"1"}
    names = [c["name"] for c in leaf["test"]["contrasts"]]
    assert names[0] == "1_hpf_vs_3_hpf" and len(names) == 6
    assert leaf["arms"]["phospho"]["protein_arm"] == "proteome"
    assert leaf["dep2_ref"] == DEP2_REF
    # inputs are referenced by absolute path, not copied
    assert os.path.isabs(leaf["arms"]["proteome"]["table"])
    assert os.path.isfile(leaf["arms"]["proteome"]["table"])


def test_staged_config_path_changes_with_input(workdir, tmp_path):
    first = dap_jobs(_dap_cfg(), "SubSnakes")[0]["config"]
    again = dap_jobs(_dap_cfg(), "SubSnakes")[0]["config"]
    assert first == again
    cfg = _dap_cfg()
    _opts(cfg)["FILTER"]["fraction"] = 0.5
    assert dap_jobs(cfg, "SubSnakes")[0]["config"] != first


def _break(cfg, what):
    o = _opts(cfg)
    d = _opts(cfg, "dep2")
    leaf = cfg["SETTINGS"]["Zebrafish"]["Proteomics"]
    if what == "fastq_step":
        cfg["MAPPING"] = {"TOOLS": {"star": "STAR"},
                          "Zebrafish": {"Proteomics": {"star": {"OPTIONS": {}}}}}
    elif what == "sequencing":
        leaf["SEQUENCING"] = "paired"
    elif what == "massspec":
        leaf["MASSSPEC"] = "LFQ"
    elif what == "template":
        o["ARMS"]["proteome"]["intensity_template"] = "Abundance.{sample}"
    elif what == "levels":
        o["LEVELS"] = LEVELS[:3]
    elif what == "dep2_subtract":
        d["ARMS"]["phospho"]["protein_correction"] = "subtract"
    elif what == "dep2_pooled":
        cfg["DAP"]["COMPARABLE"] = {"early_vs_late": [["1_hpf", "3_hpf"], ["24_hpf"]]}
    elif what == "omnipath_organism":
        o["KINASE"].update({"network": "omnipath", "allow_network": True, "organism": "zebrafish"})
    elif what == "omnipath_network":
        o["KINASE"].update({"network": "omnipath", "allow_network": False})
    elif what == "cluster_k":
        o["CLUSTER"]["k"] = 1
    elif what == "sum":
        o["ARMS"]["proteome"]["duplicate_policy"] = "sum"
    elif what == "arm_name":
        o["ARMS"]["bad-name"] = o["ARMS"].pop("proteome")
    elif what == "enrich_organism":
        o["ENRICHMENT"]["organism"] = None
    return cfg


@pytest.mark.parametrize(
    "what, message",
    [
        ("fastq_step", "also configured for MAPPING"),
        ("sequencing", "remove SEQUENCING"),
        ("massspec", "not yet supported"),
        ("template", "intensity columns missing"),
        ("levels", "LEVELS"),
        ("dep2_subtract", "only implemented for the limma tool"),
        ("dep2_pooled", "single group contrasts only"),
        ("omnipath_organism", "human kinase-substrate network"),
        ("omnipath_network", "allow_network"),
        ("cluster_k", "CLUSTER.k"),
        ("sum", "never sum"),
        ("arm_name", "arm names"),
        ("enrich_organism", "ENRICHMENT.organism"),
    ],
)
def test_dap_validation_errors(workdir, what, message):
    with pytest.raises(DAPConfigError, match=re.escape(message)):
        dap_jobs(_break(_dap_cfg(), what))


def test_dap_listed_without_section():
    cfg = _qc_cfg(False)
    cfg["WORKFLOWS"] = "QC,DAP"
    with pytest.raises(DAPConfigError, match="no DAP section"):
        dap_jobs(cfg)


def test_dep2_commit_is_pinned_consistently():
    """DEP2 is GitHub only, every installer has to use the same commit."""
    assert re.fullmatch(r"[0-9a-f]{40}", DEP2_REF)
    for f in (SCRIPTS / "install_dep2.R", REPO / "envs" / "dep2_DAP.post-deploy.sh"):
        pins = set(re.findall(r"\b[0-9a-f]{40}\b", f.read_text()))
        assert pins == {DEP2_REF}, f


def test_dap_envs_pin_every_r_package_the_scripts_call():
    """Every pkg:: namespace in the DAP R scripts is pinned in the tool envs:
    shared code paths in both, the DEP2 only ones in dep2_DAP."""
    base = {"base", "graphics", "grDevices", "grid", "methods", "stats", "tools", "utils"}
    dep2_only = {"DEP2", "MSnbase", "remotes", "SummarizedExperiment"}
    used = set()
    for f in SCRIPTS.glob("*.R"):
        used |= set(re.findall(r"\b([A-Za-z][A-Za-z0-9.]*)::", f.read_text()))
    assert {"ggplot2", "ggrepel"} <= used

    def pinned(pkg, env):
        text = (REPO / "envs" / f"{env}.yaml").read_text().lower()
        return any(
            re.search(rf"^\s*-\s*{prefix}{re.escape(pkg.lower())}=", text, re.M)
            for prefix in ("r-", "bioconductor-")
        )

    for pkg in sorted(used - base):
        envs = ["dep2_DAP"] if pkg in dep2_only else ["limma_DAP", "dep2_DAP"]
        for env in envs:
            if pkg == "DEP2":  # GitHub only, installed by install_dep2.R
                continue
            assert pinned(pkg, env), f"{pkg} is used by the DAP scripts but not pinned in {env}.yaml"


# ----------------------------------------------------------- generation ---


@pytest.mark.parametrize("engine", ["snakemake", "nextflow"])
def test_dap_only_config_generates_without_fastq(workdir, engine):
    configfile = workdir / "config_dap.json"
    configfile.write_text(json.dumps(_dap_cfg()))
    run = mr.run_snakemake if engine == "snakemake" else mr.run_nextflow
    run(str(configfile), ".", True, 2, False, "INFO", save=True, optionalargs=[])
    assert not (workdir / "FASTQ").exists()

    commands = [
        c for c in (workdir / "JOBS" / "MONSDA.commands").read_text().splitlines() if c.strip()
    ]
    assert len(commands) == 2, commands
    for tool, cmd in zip(("limma", "dep2"), commands):
        if engine == "snakemake":
            smk = workdir / "SubSnakes" / f"Zebrafish_Proteomics_DAP_{tool}_subsnake.smk"
            conf = workdir / "SubSnakes" / f"Zebrafish_Proteomics_DAP_{tool}_subconfig.json"
            assert smk.name in cmd and conf.name in cmd
            text = smk.read_text()
            assert "include:" not in text
            assert re.search(r"^rule dap_arm:", text, re.M)
            # dap_base.smk is shared, the tool template switches the install on
            assert f"DAPINSTALL = {tool == 'dep2'}" in text
            assert f'conda:  "{REPO / "envs"}/"+DAPENV+".yaml"' in text
            sub = json.loads(conf.read_text())["DAP"]
            assert sub["ENV"] == f"{tool}_DAP" and os.path.isfile(sub["CONFIG"])
        else:
            nf = workdir / "SubFlows" / f"Zebrafish_Proteomics_DAP_{tool}_subflow.nf"
            assert nf.name in cmd
            text = nf.read_text()
            assert "include {" not in text and "workflow.onComplete" not in text
            assert re.search(r"^workflow DAP\{", text, re.M)
            assert re.search(r"^workflow \{\n    DAP\(dummy\(\)\)", text, re.M)
            assert f"params.gDAPINSTALL = {'true' if tool == 'dep2' else 'false'}" in text
            for key in ("DAPCONFIG", "DAPARMS proteome,phospho", "DAPSITEARMS phospho",
                        f"DAPENV {tool}_DAP", "DAPENRICH true"):
                assert f"--{key}" in cmd, (key, cmd)


def _outputs(root, subdir):
    """Generated files of the read data steps, DAP ones excluded."""
    out = {}
    for p in sorted(Path(root, subdir).rglob("*")):
        rel = p.relative_to(root)
        if p.is_file() and "DAP" not in str(rel):
            out[str(rel)] = p.read_text()
    cmds = Path(root, "JOBS", "MONSDA.commands").read_text().splitlines()
    out["commands"] = [c for c in cmds if c.strip() and "_DAP_" not in c]
    return out


@pytest.mark.parametrize("engine", ["snakemake", "nextflow"])
def test_dap_leaf_leaves_read_data_workflows_untouched(tmp_path, monkeypatch, engine):
    results = {}
    for with_dap in (False, True):
        root = tmp_path / ("mixed" if with_dap else "plain")
        _touch(root / "FASTQ" / "Test", "S1_R1.fastq.gz", "S1_R2.fastq.gz",
               "S10_R1.fastq.gz", "S10_R2.fastq.gz")
        os.symlink(DATA / "DAP", root / "DAP")
        configfile = root / "config.json"
        configfile.write_text(json.dumps(_qc_cfg(with_dap)))
        monkeypatch.chdir(root)
        run = mr.run_snakemake if engine == "snakemake" else mr.run_nextflow
        run(str(configfile), ".", True, 2, False, "INFO", save=True, optionalargs=[])
        subdir = "SubSnakes" if engine == "snakemake" else "SubFlows"
        results[with_dap] = _outputs(root, subdir)
        if with_dap:
            assert glob.glob(f"{subdir}/Proteomics_DAP_limma_sub*")
    plain, mixed = results[False], results[True]
    assert plain["commands"]
    norm = lambda d: json.loads(json.dumps(d).replace("/mixed/", "/plain/"))  # noqa: E731
    assert norm(mixed) == plain


def test_generated_dap_snakemake_dag(workdir):
    snakemake = shutil.which("snakemake")
    if not snakemake:
        pytest.skip("snakemake executable not on PATH")
    configfile = workdir / "config_dap.json"
    configfile.write_text(json.dumps(_dap_cfg()))
    mr.run_snakemake(str(configfile), ".", True, 2, False, "INFO", save=True, optionalargs=[])
    expected = {"limma": 10, "dep2": 11}
    for tool, njobs in expected.items():
        res = subprocess.run(
            [snakemake, "-n", "--quiet", "rules",
             "-s", f"SubSnakes/Zebrafish_Proteomics_DAP_{tool}_subsnake.smk",
             "--configfile", f"SubSnakes/Zebrafish_Proteomics_DAP_{tool}_subconfig.json",
             "--directory", "."],
            capture_output=True, text=True,
        )
        assert res.returncode == 0, res.stdout + res.stderr
        total = re.search(r"^total\s+(\d+)", res.stdout + res.stderr, re.M)
        assert total and int(total.group(1)) == njobs, res.stdout + res.stderr


# -------------------------------------------------------------- scripts ---


def _fixture_peptides():
    with open(DATA / "DAP" / "peptideResult.txt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def test_site_positions_places_every_fixture_site(tmp_path):
    out, report = tmp_path / "sites.tsv", tmp_path / "report.txt"
    res = subprocess.run(
        [sys.executable, str(SCRIPTS / "site_positions.py"),
         "--fasta", str(DATA / "DAP" / "targets.fasta"),
         "--peptides", str(DATA / "DAP" / "peptideResult.txt"),
         "--annotation", str(DATA / "DAP" / "annotation.tsv"),
         "--allow-il", "--out", str(out), "--report", str(report)],
        capture_output=True, text=True,
    )
    assert res.returncode == 0, res.stderr
    peps = _fixture_peptides()
    assert any(p["Annotated.Sequence"].startswith("[") for p in peps)  # PD flanks present
    with open(out) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert {r["peptide_id"] for r in rows} == {p["pepG"] for p in peps}
    assert all(r["residue_check"] == "ok" for r in rows), [r for r in rows if r["residue_check"] != "ok"][:3]
    net = {line.split("\t")[1] for line in (DATA / "DAP" / "kinase_network.tsv").read_text().splitlines()[1:]}
    assert net <= {r["gene_site_id"] for r in rows}


def test_dap_summary_counts(tmp_path):
    tables = tmp_path / "Tables"
    tables.mkdir()
    rows = [
        {"name": "a", "significant": "TRUE", "c1_log2FC": "2", "c1_significant": "TRUE"},
        {"name": "b", "significant": "TRUE", "c1_log2FC": "-1.5", "c1_significant": "TRUE"},
        {"name": "c", "significant": "FALSE", "c1_log2FC": "0.1", "c1_significant": "FALSE"},
    ]
    with gzip.open(tables / "DAP_x_results.tsv.gz", "wt") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    out = tmp_path / "summary.tsv"
    res = subprocess.run(
        [sys.executable, str(SCRIPTS / "dap_summary.py"), "--outdir", str(tmp_path),
         "--arms", "x", "--out", str(out)],
        capture_output=True, text=True,
    )
    assert res.returncode == 0, res.stderr
    got = list(csv.DictReader(out.open(), delimiter="\t"))
    assert got[0]["contrast"] == "ANY" and got[0]["n_significant"] == "2"
    c1 = next(r for r in got if r["contrast"] == "c1")
    assert (c1["n_features"], c1["n_significant"], c1["n_up"], c1["n_down"]) == ("3", "2", "1", "1")


# -------------------------------------------------------------------- R ---

DAP_R_PACKAGES = ("jsonlite", "readr", "dplyr", "ggplot2", "ggrepel", "limma", "vsn", "MsCoreUtils", "imputeLCMD")


@pytest.fixture
def dap_rscript(tmp_path):
    rscript = shutil.which("Rscript")
    if not rscript:
        pytest.skip("Rscript not found on PATH")
    probe = (
        "pkgs <- c(" + ", ".join(repr(p) for p in DAP_R_PACKAGES) + ")\n"
        "missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]\n"
        "if (length(missing) > 0) cat('MISSING:', paste(missing, collapse = ' '), '\\n')\n"
    )
    res = subprocess.run([rscript, "-e", probe], capture_output=True, text=True)
    if "MISSING:" in res.stdout:
        pytest.skip("R packages for the DAP limma backend missing: " + res.stdout.split("MISSING:", 1)[1].strip())
    return rscript


def test_run_limma_matches_plain_limma(workdir, dap_rscript):
    cfg = _dap_cfg()
    cfg["DAP"]["TOOLS"] = {"limma": "limma"}
    del cfg["DAP"]["Zebrafish"]["Proteomics"]["dep2"]
    job = dap_jobs(cfg, "SubSnakes")[0]
    out = workdir / "out"
    res = subprocess.run(
        [dap_rscript, str(SCRIPTS / "run_limma.R"), "--config", job["config"],
         "--arm", "proteome", "--outdir", str(out)],
        capture_output=True, text=True,
    )
    assert res.returncode == 0, res.stdout + res.stderr
    check = workdir / "check.R"
    check.write_text(
        """
args <- commandArgs(trailingOnly = TRUE)
leaf <- jsonlite::fromJSON(args[1], simplifyVector = FALSE)
res <- readr::read_tsv(args[2], show_col_types = FALSE)
norm <- readr::read_tsv(args[3], show_col_types = FALSE)
labels <- vapply(leaf$design, function(r) r$label, "")
cond <- factor(vapply(leaf$design, function(r) r$condition, ""), levels = unlist(leaf$levels))
m <- as.matrix(norm[, labels]); rownames(m) <- norm$name
design <- model.matrix(~ 0 + cond); colnames(design) <- make.names(levels(cond))
ct <- vapply(leaf$test$contrasts, function(x) paste0(make.names(x$A[[1]]), " - ", make.names(x$B[[1]])), "")
fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(m, design),
                                          limma::makeContrasts(contrasts = ct, levels = design)))
res <- res[match(rownames(m), res$name), ]
worst <- 0
for (i in seq_along(ct)) {
    nm <- leaf$test$contrasts[[i]]$name
    tt <- limma::topTable(fit, coef = i, number = Inf, sort.by = "none")
    worst <- max(worst, abs(tt$logFC - res[[paste0(nm, "_log2FC")]]),
                 abs(tt$adj.P.Val - res[[paste0(nm, "_padj")]]))
}
cat("MAXDIFF", worst, "\\n")
"""
    )
    res = subprocess.run(
        [dap_rscript, str(check), job["config"],
         str(out / "Tables" / "DAP_proteome_results.tsv.gz"),
         str(out / "Tables" / "DAP_proteome_normalized.tsv.gz")],
        capture_output=True, text=True,
    )
    assert res.returncode == 0, res.stdout + res.stderr
    worst = float(res.stdout.split("MAXDIFF", 1)[1].split()[0])
    assert worst < 1e-6, res.stdout
    # the simulated profiles: changing proteins significant, flat ones not
    truth = {r["id"]: r["kind"] for r in csv.DictReader(open(DATA / "DAP" / "truth.tsv"), delimiter="\t")
             if r["arm"] == "proteome"}
    with open(DATA / "DAP" / "proteinResult.txt") as fh:
        contaminants = {r["Master"] for r in csv.DictReader(fh, delimiter="\t") if r["Contaminant"] == "True"}
    assert contaminants
    with gzip.open(out / "Tables" / "DAP_proteome_results.tsv.gz", "rt") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    # PD writes True/False, readr reads that as logical: still filtered
    assert not contaminants & {r["accession"] for r in rows}
    for r in rows:
        assert (r["significant"] == "TRUE") == (truth[r["accession"]] != "flat"), r["name"]
