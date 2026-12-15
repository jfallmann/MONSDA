"""DAP (proteomics) support of the web and the terminal configurator.

Proteomics conditions are SETTINGS leaves with MASSSPEC. They only get the
table step DAP, all FASTQ based steps only the other leaves, and the DAP
sections both configurators write validate with MONSDA's own DAP check once
the table paths are filled in. Configs without MASSSPEC leaves come out as
before.
"""

import copy
import importlib
import json
import os
import sys
from pathlib import Path

import pytest

pytest.importorskip("snakemake")

import snakemake.common.configfile as configfile  # noqa: E402

import MONSDA.Params as mp  # noqa: E402
from MONSDA import web_configurator as wc  # noqa: E402
from MONSDA.extras.DAP import OPTION_DEFAULTS, dap_jobs  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "tests" / "data"
TEMPLATE = REPO / "configs" / "template_base_commented.json"

_ORIGINAL_LOAD_CONFIGFILE = configfile.load_configfile


def _load_repo_template(_):
    return _ORIGINAL_LOAD_CONFIGFILE(str(TEMPLATE))


configfile.load_configfile = _load_repo_template
_original_argv = sys.argv
sys.argv = [sys.argv[0]]
configurator = importlib.import_module("MONSDA.Configurator")
sys.argv = _original_argv
configfile.load_configfile = _ORIGINAL_LOAD_CONFIGFILE
configurator.load_configfile = _ORIGINAL_LOAD_CONFIGFILE


def _proteomics_leaf():
    """Proteomics leaf of the DAP fixture (12 TMT channels, 4 time points)."""
    cfg = json.loads((DATA / "config_DAP_test.json").read_text())
    return cfg["SETTINGS"]["Zebrafish"]["Proteomics"]


def _mixed_settings():
    return {
        "Zebrafish": {
            "RNAseq": {
                "SAMPLES": ["S1", "S2", "S3", "S4"],
                "GROUPS": ["1_hpf", "1_hpf", "3_hpf", "3_hpf"],
                "SEQUENCING": "paired",
            },
            "Proteomics": _proteomics_leaf(),
        }
    }


def _fill_fixture_tables(dap_block):
    """What the user does after the configurator: point the arm at a table."""
    for tool, toolconf in dap_block["Zebrafish"]["Proteomics"].items():
        arm = toolconf["OPTIONS"]["ARMS"]["proteome"]
        arm["table"] = "DAP/proteinResult.txt"
        arm["intensity_template"] = "protAb.{sample}"
        arm["accession_col"] = "Master"


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    os.symlink(DATA / "DAP", tmp_path / "DAP")
    monkeypatch.chdir(tmp_path)
    return tmp_path


def _build(settings, workflows, tools=None, **kw):
    req = wc.BuildConfigRequest(
        config_name="t",
        output_dir=".",
        workflows=list(workflows),
        tools=tools or {},
        maxthreads="4",
        settings=settings,
        **kw,
    )
    return wc.build_config(req)


# --- template ----------------------------------------------------------------


def test_template_dap_section_matches_the_dap_schema():
    template = json.loads(TEMPLATE.read_text())
    dap = template["DAP"]
    assert set(dap["TOOLS"]) == {"limma", "dep2"}
    assert dap["COMPARABLE"] == {}
    for tool in ("limma", "dep2"):
        assert set(dap[tool]["OPTIONS"]) == set(OPTION_DEFAULTS)
        assert set(dap[tool]["comment"]) == set(OPTION_DEFAULTS)
    comments = template["SETTINGS"]["comment"]
    assert "MASSSPEC" in comments and "SAMPLES" in comments
    assert "CHANNELS" not in comments  # prompt text only, never a config key
    assert "DAP" in template["comment"]["WORKFLOWS"]


def test_configurator_constants_follow_params():
    assert configurator.table_workflows == list(mp.TABLE_STEPS)
    assert configurator.massspec_chemistries == list(mp.MASSSPEC_SUPPORTED)


# --- samplesheet ---------------------------------------------------------------


def test_samplesheet_massspec_column_makes_table_leaf(tmp_path):
    sheet = tmp_path / "sheet.csv"
    sheet.write_text(
        "CONDITION,SAMPLE,GROUP,SEQUENCING,REFERENCE,BATCH,MASSSPEC\n"
        "Zf/RNAseq,S1,a,paired,g.fa,,\n"
        "Zf/RNAseq,S2,b,,,,\n"
        "Zf/Proteomics,126,a,,,1,TMT\n"
        "Zf/Proteomics,127N,b,,,1,\n"
    )
    settings = mp.samplesheet_to_settings(str(sheet))
    assert settings["Zf"]["Proteomics"] == {
        "SAMPLES": ["126", "127N"],
        "GROUPS": ["a", "b"],
        "BATCHES": ["1", "1"],
        "MASSSPEC": "TMT",
    }
    assert settings["Zf"]["RNAseq"]["SEQUENCING"] == "paired"
    assert "MASSSPEC" not in settings["Zf"]["RNAseq"]


@pytest.mark.parametrize(
    ("rows", "message"),
    [
        ("Zf/P,126,a,,LFQ\n", "not yet supported"),
        ("Zf/P,126,a,paired,TMT\n", "sets SEQUENCING and MASSSPEC"),
        ("Zf/P,126,a,,\nZf/P,127N,a,,TMT\n", "first row"),
    ],
)
def test_samplesheet_massspec_errors(tmp_path, rows, message):
    sheet = tmp_path / "sheet.csv"
    sheet.write_text("CONDITION,SAMPLE,GROUP,SEQUENCING,MASSSPEC\n" + rows)
    with pytest.raises(ValueError, match=message):
        mp.samplesheet_to_settings(str(sheet))


# --- web configurator ----------------------------------------------------------


def test_web_routes_leaves_by_massspec():
    cfg = _build(
        _mixed_settings(),
        ["MAPPING", "DE", "DAP"],
        {"MAPPING": ["star"], "DE": ["deseq2"], "DAP": ["limma"]},
    )
    assert list(cfg["MAPPING"]["Zebrafish"]) == ["RNAseq"]
    assert list(cfg["DE"]["Zebrafish"]) == ["RNAseq"]
    assert list(cfg["DAP"]["Zebrafish"]) == ["Proteomics"]
    assert cfg["DAP"]["TOOLS"] == {"limma": "limma"}
    opts = cfg["DAP"]["Zebrafish"]["Proteomics"]["limma"]["OPTIONS"]
    assert opts["LEVELS"] == ["1_hpf", "3_hpf", "6_hpf", "24_hpf"]
    assert "SEQUENCING" not in cfg["SETTINGS"]["Zebrafish"]["Proteomics"]


def test_web_without_massspec_leaves_is_unchanged():
    settings = {"Exp": {"WT": {"SAMPLES": ["s1"], "GROUPS": ["g"]}, "KO": {"SAMPLES": ["s2"], "GROUPS": ["k"]}}}
    template = wc.strip_comments(wc.load_template())
    cfg = _build(settings, ["MAPPING"], {"MAPPING": ["star"]})
    expected = wc.build_workflow_block(
        "MAPPING", template["MAPPING"], [["Exp", "WT"], ["Exp", "KO"]], ["star"]
    )
    assert cfg["MAPPING"] == expected


@pytest.mark.parametrize(
    ("settings", "workflows", "message"),
    [
        ({"Zf": {"R": {"SAMPLES": ["s"], "SEQUENCING": "paired"}}}, ["DAP"], "needs at least one proteomics condition"),
        ({"Zf": {"P": {"SAMPLES": ["126"], "MASSSPEC": "TMT"}}}, ["MAPPING"], "needs at least one sequencing condition"),
        ({"Zf": {"P": {"SAMPLES": ["126"], "MASSSPEC": "LFQ"}}}, ["DAP"], "not yet supported"),
        ({"Zf": {"P": {"SAMPLES": ["126"], "MASSSPEC": "TMT", "SEQUENCING": "paired"}}}, ["DAP"], "sets SEQUENCING and MASSSPEC"),
    ],
)
def test_web_rejects_invalid_proteomics_setups(settings, workflows, message):
    with pytest.raises(wc.HTTPException) as err:
        _build(settings, workflows)
    assert err.value.status_code == 400
    assert message in err.value.detail


def test_web_dap_config_validates_after_filling_tables(workdir):
    cfg = _build({"Zebrafish": {"Proteomics": _proteomics_leaf()}}, ["DAP"])
    cfg["VERSION"] = "x"
    _fill_fixture_tables(cfg["DAP"])
    jobs = dap_jobs(cfg)
    assert sorted(j["toolenv"] for j in jobs) == ["dep2", "limma"]
    assert all(j["arms"] == ["proteome"] for j in jobs)
    # and MONSDA itself sees the leaf as table leaf, not as FASTQ leaf
    assert mp.table_conditions(cfg) == [("Zebrafish", "Proteomics")]


def test_web_create_project_skips_proteomics_leaves(tmp_path):
    settings = _mixed_settings()
    req = wc.ProjectRequest(
        project_dir=str(tmp_path),
        project_name="proj",
        condition_files=[
            wc.ConditionFiles(condition="Zebrafish/RNAseq", sequencing="paired"),
            wc.ConditionFiles(condition="Zebrafish/Proteomics", sequencing="paired"),
        ],
        settings=settings,
    )
    wc.create_project(req)
    assert (tmp_path / "proj" / "FASTQ" / "Zebrafish" / "RNAseq").is_dir()
    assert not (tmp_path / "proj" / "FASTQ" / "Zebrafish" / "Proteomics").exists()
    assert "SEQUENCING" not in settings["Zebrafish"]["Proteomics"]
    assert settings["Zebrafish"]["RNAseq"]["SEQUENCING"].startswith("paired")


def test_web_ui_handles_proteomics_conditions():
    html = wc.root()
    assert 'id="dapNote"' in html
    assert "card.dataset.table === '1'" in html


def test_web_samplesheet_errors_are_client_errors(tmp_path):
    sheet = tmp_path / "sheet.csv"
    sheet.write_text("CONDITION,SAMPLE,GROUP,MASSSPEC\nZf/P,126,a,LFQ\n")
    with pytest.raises(wc.HTTPException) as err:
        wc.parse_samplesheet(wc.SamplesheetRequest(samplesheet_path=str(sheet)))
    assert err.value.status_code == 400


# --- terminal configurator -----------------------------------------------------


@pytest.fixture
def cli(monkeypatch):
    """Fresh PROJECT with the repo template loaded and a scripted guide.

    Answers are looked up by a substring of the question; unknown questions
    get '' (accept the prefilled default).
    """
    project = configurator.PROJECT()
    guide = configurator.GUIDE()
    monkeypatch.setattr(configurator, "project", project, raising=False)
    monkeypatch.setattr(configurator, "guide", guide, raising=False)
    monkeypatch.setattr(configurator, "pickle_unfinished", lambda _: None)
    monkeypatch.setattr(configurator, "show_settings", lambda: None)
    monkeypatch.setattr(configurator, "intro", lambda _config: None)
    configurator.prepare_project(json.loads(TEMPLATE.read_text()), None)
    answers = {}
    asked = []

    def display(options=None, question=None, proof=None, spec=None, whitespace=False):
        asked.append(question)
        for key, value in answers.items():
            if key in (question or ""):
                configurator.guide.answer = value
                return
        configurator.guide.answer = ""

    monkeypatch.setattr(configurator.guide, "display", display)
    monkeypatch.setattr(configurator.guide, "clear", lambda *_: None)
    return project, answers, asked


def _tree(project, conditions):
    for cond in conditions:
        configurator.setInDict(project.conditionsDict, cond, {})
        configurator.setInDict(project.settingsDict, cond, {})


def test_cli_asks_for_proteomics_conditions_only_next_to_fastq_steps(cli):
    project, answers, asked = cli
    conds = [["Zf", "RNAseq"], ["Zf", "Proteomics"]]
    project.workflowsDict["MAPPING"]
    project.workflowsDict["DAP"]
    answers["proteomics conditions"] = "2"
    configurator.select_table_conditions(conds)
    assert project.tableConditions == ["Zf:Proteomics"]

    project.tableConditions = []
    del project.workflowsDict["MAPPING"]
    asked.clear()
    configurator.select_table_conditions(conds)
    assert project.tableConditions == ["Zf:RNAseq", "Zf:Proteomics"]
    assert asked == []


def test_cli_table_settings(cli):
    project, answers, _ = cli
    _tree(project, [["Zf", "Proteomics"]])
    project.tableConditions = ["Zf:Proteomics"]
    answers["TMT channel ids"] = "126,127N,127C,128N"
    answers["groups your samples belong to"] = "1_hpf,1_hpf,3_hpf,3_hpf"
    configurator.set_table_settings(["Zf", "Proteomics"])
    leaf = project.settingsDict["Zf"]["Proteomics"]
    assert leaf["SAMPLES"] == ["126", "127N", "127C", "128N"]
    assert leaf["MASSSPEC"] == "TMT"
    assert leaf["GROUPS"] == ["1_hpf", "1_hpf", "3_hpf", "3_hpf"]
    assert "BATCHES" not in leaf and "SEQUENCING" not in leaf


def test_cli_table_settings_keep_samplesheet_values(cli):
    project, _, asked = cli
    project.settingsDict["Zebrafish"]["Proteomics"] = copy.deepcopy(_proteomics_leaf())
    configurator.set_table_settings(["Zebrafish", "Proteomics"])
    assert project.settingsDict["Zebrafish"]["Proteomics"] == _proteomics_leaf()
    assert asked == []


def _cli_dap_options(project, answers, settings):
    project.settingsDict.update(copy.deepcopy(settings))
    for cond in configurator.get_conditions_from_settings(project.settingsDict, []):
        configurator.setInDict(project.conditionsDict, cond.split(":"), {})
    conds = [c.split(":") for c in configurator.get_conditions_from_dict(project.conditionsDict, [])]
    project.settingsList = [conds]
    project.workflowsDict["DAP"]
    answers["Select from these available Tools"] = "1"
    answers["differential contrast"] = "ok"
    project.mode = "config"
    configurator.set_workflows("DAP")


def test_cli_dap_options_only_on_proteomics_and_validate(cli, workdir, monkeypatch):
    project, answers, _ = cli
    monkeypatch.setattr(configurator, "set_cores", lambda: None)
    _cli_dap_options(project, answers, _mixed_settings())
    dap = project.workflowsDict["DAP"]
    assert list(dap["Zebrafish"]) == ["Proteomics"]
    opts = dap["Zebrafish"]["Proteomics"]["limma"]["OPTIONS"]
    assert opts["LEVELS"] == ["1_hpf", "3_hpf", "6_hpf", "24_hpf"]
    assert opts["CONTROL"] is None and opts["FILTER"] == {"thr": 0, "fraction": 0.66}

    cfg = json.loads(
        json.dumps(
            {
                "WORKFLOWS": "DAP",
                "VERSION": "x",
                "SETTINGS": project.settingsDict,
                "DAP": dap,
            }
        )
    )
    cfg["DAP"].setdefault("CUTOFFS", {"padj": "0.05", "lfc": "1"})
    _fill_fixture_tables(cfg["DAP"])
    jobs = dap_jobs(cfg)
    assert [j["toolenv"] for j in jobs] == ["limma"]


def test_cli_structured_option_answer_is_json(cli, monkeypatch):
    project, answers, _ = cli
    monkeypatch.setattr(configurator, "set_cores", lambda: None)
    answers["Missing value filter"] = '{"thr": 1, "fraction": 0.5}'
    _cli_dap_options(project, answers, {"Zebrafish": {"Proteomics": _proteomics_leaf()}})
    opts = project.workflowsDict["DAP"]["Zebrafish"]["Proteomics"]["limma"]["OPTIONS"]
    assert opts["FILTER"] == {"thr": 1, "fraction": 0.5}


def test_cli_finalize_prunes_steps_by_condition_type(cli):
    project, _, _ = cli
    project.settingsDict.update(copy.deepcopy(_mixed_settings()))
    for cond in (["Zebrafish", "RNAseq"], ["Zebrafish", "Proteomics"]):
        configurator.setInDict(project.conditionsDict, cond, {})
    # as add_conditions in modify mode leaves them: every condition in every step
    final = {
        "SETTINGS": project.settingsDict,
        "MAPPING": {"TOOLS": {"star": "STAR"}, "Zebrafish": {"RNAseq": {"star": {}}, "Proteomics": {}}},
        "DAP": {"TOOLS": {"limma": "limma"}, "Zebrafish": {"RNAseq": {}, "Proteomics": {"limma": {}}}},
    }
    project.workflowsDict["MAPPING"] = final["MAPPING"]
    project.workflowsDict["DAP"] = final["DAP"]
    configurator.prune_workflow_conditions(final)
    assert final["MAPPING"]["Zebrafish"] == {"RNAseq": {"star": {}}}
    assert final["DAP"]["Zebrafish"] == {"Proteomics": {"limma": {}}}


def test_cli_without_proteomics_nothing_is_pruned(cli):
    project, _, _ = cli
    project.settingsDict.update({"Exp": {"WT": {"SAMPLES": ["s1"], "SEQUENCING": "paired"}}})
    configurator.setInDict(project.conditionsDict, ["Exp", "WT"], {})
    final = {"SETTINGS": project.settingsDict, "MAPPING": {"Exp": {"WT": {"star": {}}}}}
    project.workflowsDict["MAPPING"] = final["MAPPING"]
    before = copy.deepcopy(final)
    configurator.prune_workflow_conditions(final)
    assert final == before
