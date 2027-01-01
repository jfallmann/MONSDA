"""Tests of the agent skill's scripts/validate_config.py

The script is run as a subprocess on configs derived from the shipped
ChIP-seq examples, the checks follow MONSDA's own startup checks. Where a
test names a ConfigError of MONSDA, the same config is given to MONSDA's
check as well: the script must not be stricter than MONSDA.
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
VALIDATOR = REPO / ".agents" / "skills" / "monsda" / "scripts" / "validate_config.py"
EXAMPLE = REPO / "configs" / "tutorial_chipseq.json"
SETS_EXAMPLE = REPO / "configs" / "tutorial_chipseq_sets.json"

if not VALIDATOR.is_file() or not EXAMPLE.is_file():
    pytest.skip("skill script or example config not part of this tree", allow_module_level=True)


@pytest.fixture()
def rundir(tmp_path):
    """run directory with the files the example config names"""
    for name in ("ecoli.fa.gz", "ecoli.gtf.gz", "ecoli.gff.gz", "blacklist.bed"):
        (tmp_path / "GENOMES" / "Ecoli").mkdir(parents=True, exist_ok=True)
        (tmp_path / "GENOMES" / "Ecoli" / name).write_text("")
    for name in ("bsub.fa.gz", "bsub.gtf.gz", "bsub.gff.gz"):
        (tmp_path / "GENOMES" / "Bsub").mkdir(parents=True, exist_ok=True)
        (tmp_path / "GENOMES" / "Bsub" / name).write_text("")
    return tmp_path


def _base(example=EXAMPLE):
    config = json.loads(example.read_text())
    try:
        import MONSDA

        config["VERSION"] = MONSDA.__version__
    except ImportError:
        pass
    return config


def _monsda_error(config, engine="smk"):
    """the ConfigError of MONSDA's startup checks for the config, None without one"""
    mp = pytest.importorskip("MONSDA.Params")
    mu = pytest.importorskip("MONSDA.Utils")
    mr = pytest.importorskip("MONSDA.Resolve")
    for check in (
        mp.check_mapping_options,
        mp.check_analysis_sets,
        mp.check_peak_options,
        mp.check_de_counton,
        mp.check_de_exclude,
        lambda x: mr.check_runs(x, engine),
    ):
        try:
            check(json.loads(json.dumps(config)))
        except mu.ConfigError as err:
            return str(err)
    return None


def _run(tmp_path, rundir, mutate=None, *args, example=EXAMPLE):
    config = _base(example)
    if mutate:
        mutate(config)
    path = tmp_path / "config.json"
    path.write_text(json.dumps(config))
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(path), "--base", str(rundir), *args],
        capture_output=True,
        text=True,
    )
    return result.returncode, result.stdout + result.stderr


def _opts(config, cond="WT"):
    return config["PEAKS"]["Ecoli"][cond]["macs3"]["OPTIONS"]


def test_example_config_is_accepted(tmp_path, rundir):
    code, out = _run(tmp_path, rundir)
    assert code == 0, out
    assert "warning" not in out, out


def test_comments_are_left_out(tmp_path, rundir):
    def mutate(config):
        config["comment"] = {"UNIQUEPAIRS": "what it is", "SAMPLES": "text"}
        config["PEAKS"]["comment"] = {"PEAKTOOL": "text"}
        config["SETTINGS"]["comment"] = {"SAMPLES": "text"}
        _opts(config)["comment"] = {"FINDPEAKS": "text"}

    assert _run(tmp_path, rundir, mutate) == _run(tmp_path, rundir)


def test_missing_blacklist_file_is_a_warning(tmp_path, rundir):
    (rundir / "GENOMES" / "Ecoli" / "blacklist.bed").unlink()
    code, out = _run(tmp_path, rundir)
    assert code == 0, out
    assert "BLACKLIST file not found" in out


@pytest.mark.parametrize(
    "mutate, message",
    [
        (lambda c: c["DE"].__setitem__("COUNTON", "peek"), "DE.COUNTON has to be"),
        (
            lambda c: c.__setitem__("WORKFLOWS", "MAPPING, DEDUP, DE"),
            "PEAKS is not in WORKFLOWS",
        ),
        (
            lambda c: c.__setitem__("WORKFLOWS", "MAPPING, DEDUP, DE, PEAKS"),
            "please list PEAKS before DE",
        ),
        (lambda c: c["DE"].__setitem__("PEAKTOOL", "macs2"), "not a tool of the PEAKS step"),
        (lambda c: c["DE"].__setitem__("PEAKTOOL", "piranha"), "only written by macs2, macs3"),
        (
            lambda c: c["DE"]["Ecoli"]["WT"]["deseq2"]["OPTIONS"].__setitem__("COUNTON", "peaks"),
            "would be ignored: COUNTON and PEAKTOOL",
        ),
        (
            lambda c: _opts(c).__setitem__("BLACKLIST", "x.bed"),
            "PEAKS.Ecoli.WT.macs3.OPTIONS.BLACKLIST",
        ),
        (
            lambda c: c["PEAKS"]["Ecoli"]["KO"].__setitem__("FILTER", "-q 30"),
            "PEAKS.Ecoli.KO.FILTER",
        ),
        (lambda c: c["PEAKS"].__setitem__("FILTER", "-q 30"), "PEAKS.FILTER"),
        (lambda c: c["PEAKS"].__setitem__("IDR", "maybe"), "PEAKS.IDR has to be true or false"),
        (lambda c: c["PEAKS"].__setitem__("CHIPQC", 2), "PEAKS.CHIPQC has to be true or false"),
        (lambda c: _opts(c).__setitem__("CONSENSUS", "2"), "CONSENSUS has to be"),
        (lambda c: _opts(c).__setitem__("CONSENSUS", "minreps=0"), "CONSENSUS has to be"),
        (lambda c: _opts(c).__setitem__("FILTER", ["-q", "30"]), "FILTER has to be a string"),
        (lambda c: _opts(c).__setitem__("PRESEQ", 5), "PRESEQ has to be a string"),
        (lambda c: c["PEAKS"].__setitem__("BLACKLIST", ["a.bed"]), "BLACKLIST has to be"),
    ],
)
def test_mistakes_are_errors(tmp_path, rundir, mutate, message):
    code, out = _run(tmp_path, rundir, mutate)
    assert code == 1, out
    assert message in out, out


def test_ip_without_control_is_a_warning(tmp_path, rundir):
    code, out = _run(tmp_path, rundir, lambda c: c["PEAKS"]["COMPARABLE"].pop("KO_ip2"))
    assert code == 0, out
    assert "no control in COMPARABLE" in out
    assert "Ecoli/KO/KO_ip2" in out


def test_accepted_spellings_and_levels(tmp_path, rundir):
    def mutate(config):
        config["PEAKS"]["IDR"] = "yes"
        config["PEAKS"]["CHIPQC"] = 1
        config["PEAKS"].pop("BLACKLIST")
        config["PEAKS"]["Ecoli"]["KO"]["BLACKLIST"] = "GENOMES/Ecoli/blacklist.bed"
        _opts(config)["CONSENSUS"] = " MinReps = 3 "
        config["DE"]["COUNTON"] = "Peaks"
        config["DE"]["PEAKTOOL"] = ""

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 0, out


def test_fewer_groups_than_samples_is_a_warning(tmp_path, rundir):
    """MONSDA reads GROUPS, BATCHES and TYPES by position and takes a sample behind the end
    of the list as one without label: the inputs of a PEAKS run need none."""

    def mutate(config):
        for cond in ("WT", "KO"):
            config["SETTINGS"]["Ecoli"][cond]["GROUPS"] = [cond, cond]
        config["SETTINGS"]["Ecoli"]["KO"]["BATCHES"] = ["1"]

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 0, out
    assert "SETTINGS.Ecoli.WT: GROUPS has 2 entries but SAMPLES has 4" in out
    assert "WT_input1, WT_input2 have no group" in out
    assert "SETTINGS.Ecoli.KO: BATCHES has 1 entries but SAMPLES has 4" in out
    config = _base()
    mutate(config)
    assert _monsda_error(config) is None


def test_qc_options_are_only_checked_with_chipqc(tmp_path, rundir):
    def mutate(config):
        config["PEAKS"]["CHIPQC"] = False
        _opts(config)["PRESEQ"] = 5

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 0, out


def test_nextflow_gets_the_same_checks(tmp_path, rundir):
    """DE on peaks and the ChIP keys of PEAKS are checked alike for both engines"""
    code, out = _run(tmp_path, rundir, None, "--nextflow")
    assert code == 0, out
    assert "warning" not in out, out

    def mutate(config):
        config["PEAKS"]["IDR"] = "maybe"

    code, out = _run(tmp_path, rundir, mutate, "--nextflow")
    assert code == 1, out
    assert "PEAKS.IDR has to be true or false" in out
    assert "Snakemake" not in out, out


def test_other_peak_callers_get_a_warning(tmp_path, rundir):
    def mutate(config):
        config["DE"].pop("COUNTON")
        config["DE"].pop("PEAKTOOL")
        config["PEAKS"]["TOOLS"] = {"piranha": "piranha"}
        for cond in ("WT", "KO"):
            config["PEAKS"]["Ecoli"][cond] = {"piranha": {"OPTIONS": {}}}

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 0, out
    assert "only applies to macs2, macs3" in out


def test_config_without_chipseq_keys_is_unchanged(tmp_path, rundir):
    def mutate(config):
        config["WORKFLOWS"] = "MAPPING, DEDUP"
        config.pop("PEAKS")
        config.pop("DE")

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 0, out
    assert "warning" not in out, out


# --- MAPPING.UNIQUEPAIRS ---------------------------------------------------


def _mapping(config, *path):
    node = config["MAPPING"]
    for key in path:
        node = node[key]
    return node


@pytest.mark.parametrize(
    "path, value",
    [((), "on"), ((), "off"), (("Ecoli",), "off"), (("Ecoli", "WT"), "off")],
)
def test_uniquepairs_at_step_and_condition_levels(tmp_path, rundir, path, value):
    def mutate(config):
        _mapping(config, *path)["UNIQUEPAIRS"] = value

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 0, out
    assert "warning" not in out, out


@pytest.mark.parametrize("value", [False, True, "OFF", "no", 0, None])
def test_uniquepairs_value_has_to_be_on_or_off(tmp_path, rundir, value):
    def mutate(config):
        config["MAPPING"]["UNIQUEPAIRS"] = value

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 1, out
    assert 'MAPPING.UNIQUEPAIRS has to be "on" or "off"' in out
    config = _base()
    mutate(config)
    assert _monsda_error(config) in out


@pytest.mark.parametrize("path", [("Ecoli", "WT", "bwa"), ("Ecoli", "WT", "bwa", "OPTIONS")])
def test_uniquepairs_below_a_condition_is_an_error(tmp_path, rundir, path):
    def mutate(config):
        _mapping(config, *path)["UNIQUEPAIRS"] = "off"

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 1, out
    assert ".".join(("MAPPING",) + path + ("UNIQUEPAIRS",)) in out
    assert "UNIQUEPAIRS is not read there" in out
    config = _base()
    mutate(config)
    assert _monsda_error(config) in out


# --- analysis sets (SET in SETTINGS) ---------------------------------------


def test_sets_example_config_is_accepted(tmp_path, rundir):
    code, out = _run(tmp_path, rundir, example=SETS_EXAMPLE)
    assert code == 0, out
    assert "warning" not in out, out
    assert _monsda_error(_base(SETS_EXAMPLE)) is None


def test_set_at_the_id_level_holds_for_its_conditions(tmp_path, rundir):
    code, out = _run(tmp_path, rundir, lambda c: c["SETTINGS"]["Ecoli"].__setitem__("SET", "K12"))
    assert code == 0, out
    assert "warning" not in out, out


@pytest.mark.parametrize("name", [1, "a_b", "-a", "", "a b", ["a"]])
def test_set_name_is_letters_digits_and_dash(tmp_path, rundir, name):
    def mutate(config):
        config["SETTINGS"]["Ecoli"]["SET"] = name

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 1, out
    assert f"SETTINGS.Ecoli.SET is {name!r}: the name of an analysis set" in out
    config = _base()
    mutate(config)
    assert _monsda_error(config) in out


def test_set_at_the_top_of_settings_is_an_error(tmp_path, rundir):
    def mutate(config):
        config["SETTINGS"]["SET"] = "a"

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 1, out
    assert "SETTINGS.SET is not read" in out
    config = _base()
    mutate(config)
    assert _monsda_error(config) in out


def test_set_names_that_differ_in_case_are_an_error(tmp_path, rundir):
    def mutate(config):
        config["SETTINGS"]["Ecoli"]["ArcA"]["SET"] = "ecoli-fnr"

    code, out = _run(tmp_path, rundir, mutate, example=SETS_EXAMPLE)
    assert code == 1, out
    assert "Ecoli-Fnr and ecoli-fnr differ only in case" in out
    config = _base(SETS_EXAMPLE)
    mutate(config)
    assert _monsda_error(config) in out


def test_conditions_of_a_step_need_a_set_all_or_none(tmp_path, rundir):
    def mutate(config):
        config["SETTINGS"]["Ecoli"]["Fnr"].pop("SET")

    code, out = _run(tmp_path, rundir, mutate, example=SETS_EXAMPLE)
    assert code == 1, out
    assert "PEAKS: the condition(s) Ecoli/Fnr have no SET in SETTINGS" in out
    assert "need a SET either all or none" in out
    config = _base(SETS_EXAMPLE)
    mutate(config)
    assert _monsda_error(config) in out


def test_condition_without_entry_needs_no_set(tmp_path, rundir):
    """the shared inputs have no entry in PEAKS and DE, their SET does not matter"""

    def mutate(config):
        config["SETTINGS"]["Ecoli"]["input"]["SET"] = "anything"

    code, out = _run(tmp_path, rundir, mutate, example=SETS_EXAMPLE)
    assert code == 0, out
    config = _base(SETS_EXAMPLE)
    mutate(config)
    assert _monsda_error(config) is None

    def with_entry(config):
        """and with an entry in PEAKS for their own FILTER they need no SET either"""
        config["PEAKS"]["Ecoli"]["input"] = {"macs3": {"OPTIONS": {"FILTER": "-q 20"}}}

    code, out = _run(tmp_path, rundir, with_entry, example=SETS_EXAMPLE)
    assert code == 0, out
    config = _base(SETS_EXAMPLE)
    with_entry(config)
    assert _monsda_error(config) is None

    def with_tracks(config, conds=(("Ecoli", "Fnr"), ("Ecoli", "ArcA"), ("Ecoli", "input"))):
        """and with an entry in TRACKS their tracks go into the hub of every set that uses them"""
        config["WORKFLOWS"] += ", TRACKS"
        config["TRACKS"] = {"TOOLS": {"ucsc": "ucsc"}}
        for ident, cond in conds:
            config["TRACKS"].setdefault(ident, {})[cond] = {"ucsc": {"OPTIONS": {"UCSC": ""}}}

    code, out = _run(tmp_path, rundir, with_tracks, example=SETS_EXAMPLE)
    assert code == 0, out
    config = _base(SETS_EXAMPLE)
    with_tracks(config)
    assert _monsda_error(config) is None

    def unused(config):
        """but not next to a set that does not use them"""
        with_tracks(config, (("Ecoli", "input"), ("Bsub", "aerobic")))

    code, out = _run(tmp_path, rundir, unused, example=SETS_EXAMPLE)
    assert code == 1, out
    assert "The controls of Ecoli/input are used by no analysis set that takes part in TRACKS." in out
    config = _base(SETS_EXAMPLE)
    unused(config)
    assert _monsda_error(config) in out


def test_step_that_is_not_verified_with_sets_is_a_warning(tmp_path, rundir):
    def mutate(config):
        config["DE"].pop("COUNTON")

    code, out = _run(tmp_path, rundir, mutate, example=SETS_EXAMPLE)
    assert code == 0, out
    assert "analysis sets are not yet verified for DE" in out
    assert "not yet verified for PEAKS" not in out
    config = _base(SETS_EXAMPLE)
    mutate(config)
    assert _monsda_error(config) is None


# --- what the conditions of a run have to share ------------------------------


def _pair(wt, ko, **keys):
    """DE on genes and TRACKS of two conditions with their SEQUENCING"""
    def mutate(config):
        config["WORKFLOWS"] = "MAPPING,DE,TRACKS"
        config["DE"]["COUNTON"] = "genes"
        config["TRACKS"] = {"TOOLS": {"ucsc": "ucsc"}, "Ecoli": {
            x: {"ucsc": {"OPTIONS": {"UCSC": ""}}} for x in ("WT", "KO")}}
        for condition, layout in (("WT", wt), ("KO", ko)):
            config["SETTINGS"]["Ecoli"][condition]["SEQUENCING"] = layout
        config["SETTINGS"]["Ecoli"].update(keys.get("settings", {}))
        config["DE"]["Ecoli"]["KO"]["deseq2"]["OPTIONS"].update(keys.get("options", {}))
    return mutate


@pytest.mark.parametrize("mutate, engines, message", [
    (_pair("single", "paired"), "smk nf", "DE: the conditions without SET (they are analysed together) "
     "differ in the read layout (Ecoli/KO: paired; Ecoli/WT: single)"),
    (_pair("single", "single,rf", settings={"SET": "K12"}), "smk nf", "TRACKS: the analysis set 'K12' mixes conditions"),
    (_pair("single", "single", options={"QUANT": "-Q 30"}), "nf", "takes this value once for all its conditions under Nextflow"),
    (_pair("single,reverse", "single"), "smk nf", "the strandedness 'reverse' is none of"),
    (_pair("single", "single", options={"COUNTTOOL": ""}), "smk nf", "COUNTTOOL in OPTIONS of deseq2 is empty"),
], ids=["layout", "set", "engine", "word", "counttool"])
def test_conditions_that_cannot_share_a_run_are_the_errors_of_monsda(tmp_path, rundir, mutate, engines, message):
    for engine in ("smk", "nf"):
        code, out = _run(tmp_path, rundir, mutate, *(["--nextflow"] if engine == "nf" else []))
        config = _base()
        mutate(config)
        error = _monsda_error(config, engine)
        assert (code == 1) == (error is not None) == (engine in engines.split()), out
        if error:
            assert message in error and all(x in out for x in error.splitlines())
    assert not (rundir / "LOGS").exists() and not (tmp_path / "LOGS").exists()


def test_groups_of_another_library_are_the_warning_of_monsda(tmp_path, rundir):
    code, out = _run(tmp_path, rundir, lambda c: c["SETTINGS"]["Ecoli"]["KO"].update(SEQUENCING="paired"))  # DE on peaks
    assert code == 0 and "differ in the read layout (" in out.split("warning(s):")[1], out


def test_without_monsda_the_validator_says_what_it_leaves_out(tmp_path, rundir):
    (tmp_path / "MONSDA").mkdir()
    (tmp_path / "MONSDA" / "__init__.py").write_text(f"__version__ = {_base()['VERSION']!r}\n")
    # a module of its own: of an editable install python finds the real one behind this package
    (tmp_path / "MONSDA" / "Resolve.py").write_text("raise ModuleNotFoundError(__name__)\n")
    code, out = _validate_text(tmp_path, rundir, json.dumps(_base()), PYTHONPATH=str(tmp_path))
    assert code == 0 and "Could not ask MONSDA" in out, out


# --- a config with comments --------------------------------------------------


def _validate_text(tmp_path, rundir, text, **env):
    (tmp_path / "config.json").write_text(text)
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(tmp_path / "config.json"), "--base", str(rundir)],
        capture_output=True, text=True, env={**os.environ, **env},
    )
    return result.returncode, result.stdout + result.stderr


def _commented(config):
    return json.dumps(config, indent=1).replace('"WORKFLOWS":', '# the steps\n "WORKFLOWS":', 1)


def test_a_config_with_comments_is_read_as_monsda_reads_it(tmp_path, rundir):
    pytest.importorskip("yaml")
    code, out = _validate_text(tmp_path, rundir, _commented(_base()))
    assert code == 0, out
    assert "Note: the file is not valid JSON, it was read as YAML" in out
    load = pytest.importorskip("snakemake.common.configfile").load_configfile
    assert load(str(tmp_path / "config.json")) == _base()
    # its content is checked
    code, out = _validate_text(tmp_path, rundir, _commented({**_base(), "WORKFLOWS": "MAPPNG"}))
    assert code == 1 and "WORKFLOWS lists MAPPNG" in out


def test_a_config_the_validator_cannot_read_says_why(tmp_path, rundir):
    (tmp_path / "noyaml").mkdir()
    (tmp_path / "noyaml" / "yaml.py").write_text("raise ImportError('no yaml')")
    code, out = _validate_text(
        tmp_path, rundir, _commented(_base()), PYTHONPATH=str(tmp_path / "noyaml"))
    assert code == 2 and "This Python has no PyYAML, so the config was not checked" in out
    assert "Traceback" not in out
    pytest.importorskip("yaml")
    for text, message in (('{"WORKFLOWS": "QC"', "It is no valid YAML either"), ("QC", "holds no object")):
        code, out = _validate_text(tmp_path, rundir, text)
        assert code == 2 and message in out and "Traceback" not in out


# --- keys of the ChIP part of PEAKS at a level where nothing reads them ------


@pytest.mark.parametrize(
    "path, key, hint",
    [
        ((), "CONSENSUS", "CONSENSUS is a tool option"),
        ((), "MULTI", "MULTI is a tool option"),
        (("Ecoli",), "PRESEQ", "PRESEQ is a tool option"),
        (("Ecoli", "WT"), "CONSENSUS", "CONSENSUS is a tool option"),
        (("Ecoli", "WT"), "IDR", "IDR is the switch of the step"),
        (("Ecoli", "KO"), "CHIPQC", "CHIPQC is the switch of the step"),
        (("Ecoli", "WT", "macs3"), "FILTER", "FILTER is a tool option"),
        (("Ecoli", "WT", "macs3"), "IDR", "IDR is the switch of the step"),
        (("Ecoli", "WT", "macs3"), "BLACKLIST", "BLACKLIST belongs to the level"),
        (("Ecoli", "WT", "macs3", "OPTIONS"), "CHIPQC", "CHIPQC is the switch of the step"),
    ],
)
def test_misplaced_peak_keys_are_errors(tmp_path, rundir, path, key, hint):
    def mutate(config):
        node = config["PEAKS"]
        for part in path:
            node = node[part]
        node[key] = "x"

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 1, out
    assert ".".join(("PEAKS",) + path + (key,)) + " would be ignored" in out
    assert hint in out
    config = _base()
    mutate(config)
    assert _monsda_error(config) in out


def _comparable(**entries):
    def mutate(config):
        config["PEAKS"]["COMPARABLE"].update(entries)
    return mutate


def _excluded_ip_keeps_its_key(config):
    config["PEAKS"]["EXCLUDE"] = ["KO_ip2"]
    config["DE"]["EXCLUDE"] = ["KO_ip2"]


@pytest.mark.parametrize("mutate,match", [
    (_comparable(KO_ip3="KO_input1"), "PEAKS COMPARABLE key KO_ip3 matches no sample"),
    (_comparable(KO_ip2="KO_inputX"), "sets control KO_inputX for sample Ecoli/KO/KO_ip2, but no such sample"),
    (_excluded_ip_keeps_its_key, "PEAKS COMPARABLE key KO_ip2 matches no sample"),
    (_comparable(KO_ip2="KO_ip2"), "names Ecoli/KO/KO_ip2 as its own control"),
    (_comparable(KO_ip1="KO_ip2", KO_ip2="KO_ip1"), "cycle of controls: Ecoli/KO/KO_ip1 -> Ecoli/KO/KO_ip2 -> Ecoli/KO/KO_ip1"),
])
def test_a_control_assignment_that_cannot_resolve_is_an_error(tmp_path, rundir, mutate, match):
    """MONSDA stops at startup for these, with the samples SETTINGS lists and for both
    engines; the script says the same in the same words."""
    code, out = _run(tmp_path, rundir, mutate)
    assert code == 1, out
    assert match in out
    config = _base()
    mutate(config)
    assert _monsda_error(config) in out


def _option(key, value):
    def mutate(config):
        _opts(config)[key] = value
    return mutate


@pytest.mark.parametrize("mutate,match", [
    (_option("FINDPEAKS", "-g 4.6e6 -n mypeaks"), "PEAKS FINDPEAKS of macs3 for the condition Ecoli/WT sets -n,"),
    (_option("FINDPEAKS", "-g 4.6e6 --out results"), "sets --out, which the rule of the peak calling sets itself"),
    (_option("FINDPEAKS", "-Bf BAM"), "sets -f,"),
    (_option("FILTER", "-q 30 -U rest.bam"), "PEAKS FILTER of macs3 for sample Ecoli/WT/WT_ip1 holds -U:"),
    (_option("FILTER", "-hc"), "holds -c:"),
])
def test_arguments_the_rules_set_themselves_are_errors(tmp_path, rundir, mutate, match):
    """FINDPEAKS must not set BAM, control, name, directory and format of the peak call,
    FILTER nothing that changes what samtools view writes: the words of MONSDA"""
    code, out = _run(tmp_path, rundir, mutate)
    assert code == 1, out
    assert match in out
    config = _base()
    mutate(config)
    assert _monsda_error(config) in out


def test_arguments_of_the_tools_that_only_look_like_them_pass(tmp_path, rundir):
    """a negative number is a value, and a flag that is no reserved one stays"""

    def mutate(config):
        _opts(config)["FINDPEAKS"] = "-g 4.6e6 --nomodel --shift -100 --extsize 200 --call-summits"
        _opts(config)["FILTER"] = "-q 30 -F 1804 --min-MQ 5"

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 0, out
    config = _base()
    mutate(config)
    assert _monsda_error(config) is None


def test_options_are_checked_for_the_samples_that_use_them(tmp_path, rundir):
    """MONSDA reads IDR for replicate pairs, PROFILE and ANNOTATE only with an annotation"""

    def mutate(config):
        for cond in ("WT", "KO"):
            config["SETTINGS"]["Ecoli"][cond].pop("ANNOTATION", None)
        _opts(config)["PROFILE"] = 5
        _opts(config)["ANNOTATE"] = 5

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 0, out
    assert "the run has no annotation" in out
    config = _base()
    mutate(config)
    assert _monsda_error(config) is None

    def unpaired(config):
        # one IP sample of WT is left, no replicate pair reads the option. Taking an IP
        # out: the sample and its input leave PEAKS and DE, its key leaves COMPARABLE
        _opts(config)["IDR"] = 5
        config["PEAKS"]["EXCLUDE"] = ["WT_ip2", "WT_input2"]
        config["PEAKS"]["COMPARABLE"].pop("WT_ip2")
        config["DE"]["EXCLUDE"] = ["WT_ip2", "WT_input2"]

    code, out = _run(tmp_path, rundir, unpaired)
    assert code == 0, out
    assert "OPTIONS.IDR has to be a string" in out
    assert "replicate pair" in out
    config = _base()
    unpaired(config)
    assert _monsda_error(config) is None

    def paired(config):
        _opts(config)["IDR"] = 5

    code, out = _run(tmp_path, rundir, paired)
    assert code == 1, out
    config = _base()
    paired(config)
    assert "has to be a string of idr arguments" in _monsda_error(config)


# --- EXCLUDE ---------------------------------------------------------------


@pytest.mark.parametrize("entry", ["KO_ip2", "Ecoli/KO/KO_ip2"])
def test_exclude_takes_a_name_or_a_name_with_condition_path(tmp_path, rundir, entry):
    def mutate(config):
        config["DE"]["EXCLUDE"] = [entry]
        config["PEAKS"]["EXCLUDE"] = [entry, entry.replace("ip2", "input2")]
        config["PEAKS"]["COMPARABLE"].pop("KO_ip2")

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 0, out
    # no entry is reported as unknown, and the excluded IP sample is not
    # reported as called without control
    assert "warning" not in out, out
    config = _base()
    mutate(config)
    assert _monsda_error(config) is None


def test_de_exclude_entry_without_sample_is_a_warning(tmp_path, rundir):
    code, out = _run(tmp_path, rundir, lambda c: c["DE"].__setitem__("EXCLUDE", ["KO/KO_ip2"]))
    assert code == 0, out
    assert "DE.EXCLUDE: 'KO/KO_ip2' matches no sample of SETTINGS" in out


def test_de_exclude_of_a_whole_group_is_an_error_in_gene_mode(tmp_path, rundir):
    def mutate(config):
        config["DE"].pop("COUNTON")
        config["DE"].pop("PEAKTOOL", None)
        config["DE"]["EXCLUDE"] = list(config["SETTINGS"]["Ecoli"]["WT"]["SAMPLES"])

    config = _base()
    mutate(config)
    error = _monsda_error(config)
    code, out = _run(tmp_path, rundir, mutate)
    assert (code == 1) == (error is not None), out
    if error:
        assert "DE.EXCLUDE" in out
        assert error in out
