"""Checks MONSDA makes on the whole config when it starts, before a step is generated

Each check is called on a config derived from the shipped ChIP-seq example, and once
through ``main()`` of MONSDA with the engine call replaced, so that the test also holds
for the place the check is called from and for ``--save``.
"""
import contextlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
EXAMPLE = REPO / "configs" / "tutorial_chipseq.json"
SETS_EXAMPLE = REPO / "configs" / "tutorial_chipseq_sets.json"
VALIDATOR = REPO / ".agents" / "skills" / "monsda" / "scripts" / "validate_config.py"

if not EXAMPLE.is_file():
    pytest.skip("example config not part of this tree", allow_module_level=True)

import MONSDA  # noqa: E402
import MONSDA.Params as mp  # noqa: E402
import MONSDA.Utils as mu  # noqa: E402

GENOME_FILES = ("ecoli.fa.gz", "ecoli.gtf.gz", "ecoli.gff.gz", "blacklist.bed")


def _config(mutate=None, example=EXAMPLE):
    config = json.loads(example.read_text())
    config["VERSION"] = MONSDA.__version__
    if mutate:
        mutate(config)
    return config


@pytest.fixture()
def rundir(tmp_path, monkeypatch, tree_paths):
    """working directory with the genome files the example config names

    With the templates of the tree: a start looks for the template of every tool.
    """
    genomes = tmp_path / "GENOMES" / "Ecoli"
    genomes.mkdir(parents=True)
    for name in GENOME_FILES:
        (genomes / name).write_text("")
    monkeypatch.chdir(tmp_path)
    return tmp_path


def _start(rundir, monkeypatch, config, *args):
    """main() of MONSDA on the config, the engine call replaced

    Returns the message MONSDA stopped with (None if it did not stop) and whether the
    start reached the engine call, which is where the startup checks are behind it.
    """
    import MONSDA.RunMONSDA as mr

    path = rundir / "config.json"
    path.write_text(json.dumps(config))
    reached = list()
    monkeypatch.setattr(mr, "run_snakemake", lambda *a, **k: reached.append("snakemake"))
    monkeypatch.setattr(mr, "run_nextflow", lambda *a, **k: reached.append("nextflow"))
    monkeypatch.setattr(mr.mw, "sm_check_version", lambda *a, **k: True)
    monkeypatch.setattr(mr.mw, "nf_check_version", lambda *a, **k: "99.0.0")
    monkeypatch.setenv("MONSDA_SHELL_EXECUTABLE", "/bin/bash")
    monkeypatch.setattr(
        sys, "argv", ["monsda", "-c", str(path), "-d", str(rundir), "-j", "1", *args]
    )
    level = mr.log.level
    try:
        mr.main()
    except SystemExit as stop:
        return str(stop.code), bool(reached)
    finally:
        mr.log.setLevel(level)
    return None, bool(reached)


def _records(caplog, level, text):
    return [
        r.getMessage()
        for r in caplog.records
        if r.levelname == level and text in r.getMessage()
    ]


# --- a config without SETTINGS -----------------------------------------------


@pytest.mark.parametrize("args", [(), ("--save",), ("--nextflow", "--save")])
@pytest.mark.parametrize("settings,what", [(None, "missing"), ({}, "empty or no object")])
def test_a_config_without_settings_stops_and_names_samplesheet(
    rundir, monkeypatch, caplog, args, settings, what
):
    config = _config(lambda c: c.pop("SETTINGS"))
    if settings is not None:
        config["SETTINGS"] = settings
    with caplog.at_level("ERROR"):
        message, reached = _start(rundir, monkeypatch, config, *args)
    assert not reached
    assert message.startswith(f"Config invalid: SETTINGS is {what}.") and "--samplesheet" in message
    # one record, no traceback of a check that reads SETTINGS
    [error] = [r.getMessage() for r in caplog.records if r.levelname == "ERROR"]
    assert error.endswith(message.split(": ", 1)[1])


def test_settings_of_a_samplesheet_are_settings(rundir, monkeypatch):
    sheet = rundir / "samples.csv"
    lines = ["CONDITION,SAMPLE,GROUP,SEQUENCING,REFERENCE,GTF"]
    for condition in ("WT", "KO"):
        for name in ("ip1", "ip2", "input1", "input2"):
            group = condition + ("_input" if name.startswith("input") else "")
            lines.append(
                f"Ecoli/{condition},{condition}_{name},{group},single,{REFERENCE},{ANNOTATION}"
            )
    sheet.write_text("\n".join(lines) + "\n")
    config = _config(lambda c: c.pop("SETTINGS"))
    message, reached = _start(rundir, monkeypatch, config, "--samplesheet", str(sheet), "--save")
    assert message is None and reached


# --- a name in WORKFLOWS that is no step --------------------------------------


@pytest.mark.parametrize("args", [(), ("--save",), ("--nextflow", "--save")])
def test_an_unknown_step_name_stops_a_run_and_a_save(rundir, monkeypatch, caplog, args):
    config = _config(lambda c: c.__setitem__("WORKFLOWS", "MAPING,DEDUP,PEAKS,UCSC"))
    with caplog.at_level("ERROR"):
        message, reached = _start(rundir, monkeypatch, config, *args)
    assert not reached
    assert message.startswith(
        "Config invalid: WORKFLOWS lists MAPING, UCSC, which are no steps of MONSDA. Known steps: FETCH, "
    )
    # every step the generators sort into the parts of a run is named, TABLE_STEPS included
    assert set(message.split("Known steps: ")[1].split(", ")) == set(
        ("FETCH BASECALL DEMUX QC TRIMMING MAPPING DEDUP COUNTING TRACKS PEAKS DE DEU DAS DTU CIRCS FUSIONS DAP").split()
    )
    assert len(_records(caplog, "ERROR", "MAPING")) == 1


def test_blanks_and_empty_entries_of_workflows_are_no_step_names(rundir, monkeypatch):
    import MONSDA.Workflows as mw

    config = _config(lambda c: c.__setitem__("WORKFLOWS", " MAPPING ,, DEDUP,PEAKS,\tDE , "))
    message, reached = _start(rundir, monkeypatch, config, "--save")
    assert message is None and reached
    assert mw.get_processes(config) == [None, ["MAPPING", "DEDUP"], ["PEAKS", "DE"]]
    # every known step is one the generators take, none is known to the check only
    for step in mp.KNOWN_STEPS:
        config["WORKFLOWS"] = step
        found = [x for part in mw.get_processes(config) for x in part or []]
        assert found == [step]


@pytest.mark.parametrize("args", [(), ("--nextflow",), ("--save",)])
def test_a_step_without_its_section_stops_monsda(rundir, monkeypatch, args):
    """PEAKS would be left out as a step that no condition has an entry for"""
    config = _config()
    config["PEAK"] = config.pop("PEAKS")
    message, reached = _start(rundir, monkeypatch, config, *args)
    assert not reached
    assert message.startswith("Config invalid: WORKFLOWS lists PEAKS, but the config has no section PEAKS.")


def test_every_step_needs_a_section_and_the_post_processing_an_entry():
    check = mp.check_workflow_steps
    for step in mp.SUB_STEPS + mp.POST_STEPS:
        config = {"WORKFLOWS": step, "SETTINGS": _config()["SETTINGS"], step: {"TOOLS": {"x": "x"}}}
        if step in mp.POST_STEPS:
            with pytest.raises(mu.ConfigError, match=f"the section {step} has an entry for no condition"):
                check(config)
            config[step]["Ecoli"] = {"KO": {"x": {}}}
        check(config)
        for section in (None, "x"):
            with pytest.raises(mu.ConfigError, match=f"no section {step}"):
                check({**config, step: section})
    # with the FASTQ files in place these are not run, with Snakemake no section is read
    check({"WORKFLOWS": "FETCH,BASECALL", "SETTINGS": config["SETTINGS"]})


def test_the_sections_of_the_shipped_configs_are_the_steps_they_list():
    """the comments of template.json and of the tutorials are read as MONSDA reads them"""
    import MONSDA.Workflows as mw
    from snakemake.common.configfile import load_configfile

    for path in sorted((REPO / "configs").glob("*.json")):
        config = mu.without_comments(load_configfile(str(path)))
        steps = mp.workflow_steps(config)
        assert [x for x in steps if not config.get(x)] == [], path.name
        general = {"WORKFLOWS", "BINS", "MAXTHREADS", "VERSION", "SETTINGS"}
        assert set(config) - general <= set(mp.KNOWN_STEPS), path.name
        assert mw.check_preprocessing_entries(config) == {}, path.name


@pytest.mark.skipif(not VALIDATOR.is_file(), reason="skill script not part of this tree")
def test_validator_of_the_skill_knows_the_steps_of_monsda(rundir):
    code, out = _validate(rundir, _config(lambda c: c.__setitem__("WORKFLOWS", "MAPPING,UCSC")))
    assert code == 1 and "WORKFLOWS lists UCSC, which is no step of MONSDA" in out, out
    code, out = _validate(rundir, _config(lambda c: c.__setitem__("WORKFLOWS", ",".join(mp.KNOWN_STEPS))))
    assert "is no step of MONSDA" not in out, out


# --- POSTDE at the top level of the config -----------------------------------


@pytest.mark.parametrize("args", [(), ("--save",), ("--nextflow", "--save")])
@pytest.mark.parametrize("enabled", [True, False])
def test_postde_at_the_top_level_stops_a_run_and_a_save(rundir, monkeypatch, caplog, args, enabled):
    def mutate(config):
        config["POSTDE"] = {"enabled": enabled, "config": "postde_analysis.json"}

    with caplog.at_level("ERROR"):
        message, reached = _start(rundir, monkeypatch, _config(mutate), *args)
    assert not reached
    assert message.startswith("DE.POSTDE config invalid: POSTDE at the top level of the config is not read")
    assert "Please move the block to DE.POSTDE" in message
    assert len(_records(caplog, "ERROR", "POSTDE at the top level")) == 1


@pytest.mark.skipif(not VALIDATOR.is_file(), reason="skill script not part of this tree")
def test_validator_of_the_skill_refuses_postde_at_the_top_level(rundir):
    code, out = _validate(rundir, _config(lambda c: c.__setitem__("POSTDE", {"enabled": True})))
    assert code == 1 and "Please move the block to DE.POSTDE" in out, out


# --- a binary name that is known to be wrong ---------------------------------


def _bwa2(binary):
    def mutate(config):
        mapping = config["MAPPING"]
        mapping["TOOLS"] = {"bwa2": binary}
        for condition in mapping["Ecoli"].values():
            condition["bwa2"] = condition.pop("bwa")
    return mutate


@pytest.mark.parametrize("args", [(), ("--save",), ("--nextflow", "--save")])
def test_wrong_binary_of_bwa2_stops_a_run_and_a_save(rundir, monkeypatch, caplog, args):
    with caplog.at_level("ERROR"):
        message, reached = _start(rundir, monkeypatch, _config(_bwa2("bwa2-mem")), *args)
    assert not reached
    assert message.startswith("TOOLS config invalid: MAPPING.TOOLS has")
    assert 'Please write "bwa2": "bwa-mem2"' in message
    assert len(_records(caplog, "ERROR", "bwa2-mem")) == 1


def test_only_the_known_wrong_binary_of_a_step_in_workflows_is_refused():
    mp.check_tool_binaries(_config(_bwa2("bwa-mem2")))
    # a binary this table does not know is not judged
    mp.check_tool_binaries(_config(_bwa2("my-bwa")))
    # MAPPING not in WORKFLOWS: nothing calls the binary
    config = _config(_bwa2("bwa2-mem"))
    config["WORKFLOWS"] = "PEAKS"
    mp.check_tool_binaries(config)
    # arguments behind the binary are kept in the replacement
    with pytest.raises(mu.ConfigError, match='Please write "bwa2": "bwa-mem2 -x"'):
        mp.check_tool_binaries(_config(_bwa2("bwa2-mem -x")))


def _validate(rundir, config):
    path = rundir / "config.json"
    path.write_text(json.dumps(config))
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(path), "--base", str(rundir)],
        capture_output=True,
        text=True,
    )
    return result.returncode, result.stdout + result.stderr


@pytest.mark.skipif(not VALIDATOR.is_file(), reason="skill script not part of this tree")
def test_validator_of_the_skill_refuses_the_wrong_binary_of_bwa2(rundir):
    code, out = _validate(rundir, _config(_bwa2("bwa2-mem")))
    assert code == 1, out
    assert 'Please write "bwa2": "bwa-mem2"' in out
    code, out = _validate(rundir, _config(_bwa2("bwa-mem2")))
    assert code == 0, out


# --- a tool without a template for the engine --------------------------------


def _peak_tool(tool):
    def mutate(config):
        config["WORKFLOWS"] = "MAPPING,PEAKS"
        config["PEAKS"]["TOOLS"] = {tool: tool}
        for condition in config["PEAKS"]["Ecoli"].values():
            condition[tool] = condition.pop("macs3")
    return mutate


@pytest.mark.parametrize("args,engine,ending", [
    ((), "Snakemake", "smk"), (("--save",), "Snakemake", "smk"), (("--nextflow", "--save"), "Nextflow", "nf"),
])
def test_a_tool_without_template_stops_a_run_and_a_save(rundir, monkeypatch, caplog, tree_paths, args, engine, ending):
    with caplog.at_level("ERROR"):
        message, reached = _start(rundir, monkeypatch, _config(_peak_tool("genrich")), *args)
    assert not reached
    assert message == (
        f"Config invalid: PEAKS uses genrich (no template genrich.{ending}), which MONSDA cannot "
        f"run with {engine}. Tools for PEAKS with {engine}: macs2, macs3, peaks, piranha, scyphy"
    )
    assert len(_records(caplog, "ERROR", "genrich")) == 1


@pytest.mark.parametrize("nextflow", [False, True], ids=["snakemake", "nextflow"])
def test_every_tool_with_a_template_passes_in_its_step(tree_paths, nextflow):
    """the message lists them, the tools the commented template config shows among them"""
    import MONSDA.Workflows as mw

    shown = json.loads((REPO / "configs" / "template_base_commented.json").read_text())
    for step in mp.PRE_STEPS + mp.SUB_STEPS + mp.POST_STEPS:
        config = {"WORKFLOWS": "QC,MAPPING" if step == "QC" else step, "SETTINGS": {"E": {"SAMPLES": ["a"]}}}
        tools = mw._tools_with_template(config, step, nextflow)
        assert tools and set(shown.get(step, {}).get("TOOLS", {})) <= set(tools), step
        config[step] = {"TOOLS": {x: x + ".R" for x in tools}, "E": {x: {"OPTIONS": {}} for x in tools},
                        "POOLS": {x: {"TOOL": x} for x in tools}}
        mw.check_tool_templates(config, nextflow)


def test_qc_and_the_quantifiers_have_templates_per_list_of_steps():
    import MONSDA.Workflows as mw

    def names(workflows, dedup=("picard",), nextflow=False, step="QC", tool="fastqc"):
        config = {"WORKFLOWS": workflows, "SETTINGS": {"E": {"SAMPLES": ["a"]}},
                  "DEDUP": {"TOOLS": {x: x for x in dedup}, "E": {x: {"OPTIONS": {}} for x in dedup}}}
        return sorted(mw.tool_templates(config, step, tool, tool, nextflow))

    assert names("QC") == ["fastqc_raw.smk"] and names("QC", nextflow=True) == ["fastqc_raw.nf"]
    assert names("QC,TRIMMING") == ["fastqc_trim.smk"]
    assert names("QC,TRIMMING", nextflow=True) == ["fastqc.nf"]
    assert names("QC,TRIMMING,DEDUP", ("picard", "umitools")) == ["fastqc_dedup_trim.smk", "fastqc_trim.smk"]
    assert names("QC,DEDUP", ("fgumi",)) == ["fastqc_dedup.smk"]
    assert names("QC,TRIMMING,MAPPING") == ["fastqc.smk"]
    # left out by the generators without MAPPING, with a warning
    assert names("QC,TRIMMING", tool="rustqc") == []
    assert names("COUNTING", step="COUNTING", tool="salmon") == ["salmon_trim.smk"]
    assert names("TRIMMING,COUNTING", step="COUNTING", tool="salmon") == ["salmon.smk"]
    assert names("COUNTING", step="COUNTING", tool="salmon", nextflow=True) == ["salmon.nf"]


def test_only_a_tool_that_the_generators_would_run_is_looked_at(rundir, tree_paths):
    import MONSDA.Workflows as mw

    config = _config(_peak_tool("genrich"))
    config["WORKFLOWS"] = "MAPPING"  # the step is not run
    mw.check_tool_templates(config)
    config["WORKFLOWS"] = "MAPPING,PEAKS"
    for condition in config["PEAKS"]["Ecoli"].values():  # overrules TOOLS
        condition.update(POSTENV="macs3", POSTBIN="macs3")
    mw.check_tool_templates(config)
    condition["POSTENV"] = "macs4"
    with pytest.raises(mu.ConfigError, match=r"PEAKS uses macs4 \(no template macs4.smk\)"):
        mw.check_tool_templates(config)
    # FETCH is skipped when the reads are there
    config = _config()
    config.update(WORKFLOWS="FETCH", FETCH={"TOOLS": {"ena": "ena"}, "Ecoli": {
        x: {"ena": {"OPTIONS": {}}} for x in config["SETTINGS"]["Ecoli"]}})
    with pytest.raises(mu.ConfigError, match="FETCH uses ena .* with Nextflow: kingfisher, sra"):
        mw.check_tool_templates(config, nextflow=True)
    for condition, leaf in config["SETTINGS"]["Ecoli"].items():
        (rundir / "FASTQ" / "Ecoli" / condition).mkdir(parents=True)
        for sample in leaf["SAMPLES"]:
            for read in ("", "_R1", "_R2"):
                (rundir / "FASTQ" / "Ecoli" / condition / f"{sample}{read}.fastq.gz").write_text("x")
    mw.check_tool_templates(config, nextflow=True)
    mw.check_tool_templates(config)


# --- a comparison of a group without an entry in the step --------------------


def _de_without(condition, comparable=True, more=None):
    def mutate(config):
        config.update(WORKFLOWS="MAPPING,DE")
        config["DE"].pop("COUNTON")
        del config["DE"]["Ecoli"][condition]
        if not comparable:
            del config["DE"]["COMPARABLE"]
        if more:  # a third condition with an entry
            for section in ("SETTINGS", "MAPPING", "DE"):
                config[section]["Ecoli"][more] = json.loads(json.dumps(config[section]["Ecoli"]["WT"]))
            leaf = config["SETTINGS"]["Ecoli"][more]
            leaf.update(SAMPLES=[f"{more}_{x}" for x in leaf["SAMPLES"]], GROUPS=[more] * len(leaf["SAMPLES"]))
    return mutate


@pytest.mark.parametrize("args", [(), ("--save",), ("--nextflow", "--save")])
def test_a_compared_group_without_entry_stops_a_run_and_a_save(rundir, monkeypatch, caplog, tree_paths, args):
    with caplog.at_level("ERROR"):
        message, reached = _start(rundir, monkeypatch, _config(_de_without("KO")), *args)
    assert not reached
    assert message.startswith(
        "Config invalid: DE: the comparison WT-vs-KO of DE.COMPARABLE names the group KO. The "
        "condition(s) Ecoli/KO have no entry in DE and are left out of it")
    assert len(_records(caplog, "ERROR", "names the group KO")) == 1


def test_a_condition_without_entry_that_is_not_compared_is_no_error(rundir, monkeypatch, tree_paths):
    # all against all: one group is left, or two
    config = _config(_de_without("KO", comparable=False))
    for name, leaf in config["SETTINGS"]["Ecoli"].items():
        leaf["GROUPS"] = [name] * len(leaf["SAMPLES"])
    with pytest.raises(mu.ConfigError, match="DE has no COMPARABLE and less than two groups left to compare"):
        mp.check_compared_groups(config)
    config = _config(_de_without("KO", comparable=False, more="DKO"))
    assert _start(rundir, monkeypatch, config) == (None, True)
    config["DE"]["COMPARABLE"] = {"A": [["WT"], ["DKO"]]}
    assert _start(rundir, monkeypatch, config, "--nextflow") == (None, True)
    # every group of a side counts, also of names joined with a plus
    config["DE"]["COMPARABLE"] = {"A": [["WT+KO"], ["DKO"]]}
    with pytest.raises(mu.ConfigError, match="names the group KO"):
        mp.check_compared_groups(config)
    # DE on consensus peaks has its own check, a step that is not run has none
    config["DE"]["COUNTON"] = "peaks"
    mp.check_compared_groups(config)
    config["DE"].pop("COUNTON")
    config["WORKFLOWS"] = "MAPPING"
    mp.check_compared_groups(config)


# --- a condition without an entry in a pre-processing step --------------------


def _touch(root, *paths):
    for path in paths:
        (root / path).parent.mkdir(parents=True, exist_ok=True)
        (root / path).touch()


def _ko_mapped(config, combo="bwa-picard", ending="_mapped_sorted_unique_dedup.bam"):
    return [
        f"MAPPED/{combo}/Ecoli/KO/{x}{ending}" for x in config["SETTINGS"]["Ecoli"]["KO"]["SAMPLES"]
    ]


def _ko_without(*steps):
    def mutate(config):
        for step in steps:
            del config[step]["Ecoli"]["KO"]
    return mutate


@pytest.mark.parametrize("step,other", [("MAPPING", "DEDUP"), ("DEDUP", "MAPPING")])
@pytest.mark.parametrize("args", [(), ("--nextflow",), ("--save",), ("--nextflow", "--save")])
def test_a_condition_with_an_entry_in_some_of_the_steps_stops(
    rundir, monkeypatch, tree_paths, args, step, other
):
    """nothing would be generated for it, whether its files are there or not"""
    config = _config(_ko_without(step))
    _touch(rundir, *_ko_mapped(config))
    assert _start(rundir, monkeypatch, config, *args) == (
        f"Config invalid: The condition Ecoli/KO has an entry in {other}, but none in {step}: none of "
        f"these steps would be generated for it. Please give it an entry in {step}, or take it out "
        f"of {other}.", False)
    config["WORKFLOWS"] = "MAPPING,DEDUP"  # no later step misses anything
    message, reached = _start(rundir, monkeypatch, config, *args)
    assert not reached and f"none in {step}:" in message


@pytest.mark.parametrize("step", ["QC", "TRIMMING"])
def test_an_entry_in_qc_or_trimming_only_stops_as_well(rundir, monkeypatch, tree_paths, step):
    config = _config(_ko_without("MAPPING", "DEDUP"))
    tool = {"QC": "fastqc", "TRIMMING": "trimgalore"}[step]
    entry = {tool: {"OPTIONS": {}}}
    config[step] = {"TOOLS": {tool: tool}, "Ecoli": {"WT": entry, "KO": entry}}
    config["WORKFLOWS"] = f"{step},MAPPING,DEDUP"
    message, reached = _start(rundir, monkeypatch, config)
    assert not reached and f"has an entry in {step}, but none in MAPPING, DEDUP:" in message
    # the samples the others are mapped for, KO is left out
    del config[step]["Ecoli"]["KO"]
    assert _start(rundir, monkeypatch, config) == (None, True)


@pytest.mark.parametrize("args", [(), ("--nextflow",), ("--save",), ("--nextflow", "--save")])
def test_a_condition_that_is_not_mapped_stops_a_run_and_is_a_warning_with_save(
    rundir, monkeypatch, caplog, tree_paths, args
):
    with caplog.at_level("WARNING"):
        message, reached = _start(rundir, monkeypatch, _config(_ko_without("MAPPING", "DEDUP")), *args)
    text = (
        "The condition Ecoli/KO has no entry in MAPPING, DEDUP: none of these steps is "
        "generated for it. Later steps read files of it that are not there: "
        "MAPPED/bwa-picard/Ecoli/KO/KO_ip1_mapped_*dedup.bam (read by PEAKS, DE). Please give it an "
        "entry in MAPPING, DEDUP, or put the files in place (relative to the working directory).")
    save = "--save" in args
    assert reached == save
    assert message is None if save else message.startswith("Config invalid: " + text)
    assert len(_records(caplog, "WARNING" if save else "ERROR", text)) == 1


def test_mapped_files_in_the_directory_of_the_run_are_enough(
    rundir, tmp_path_factory, monkeypatch, caplog, tree_paths
):
    config = _config(_ko_without("MAPPING", "DEDUP"))
    files = _ko_mapped(config)
    elsewhere = tmp_path_factory.mktemp("elsewhere")
    monkeypatch.chdir(elsewhere)
    _touch(elsewhere, *files)
    _touch(rundir, *files[:-1])
    message, reached = _start(rundir, monkeypatch, config)
    assert not reached and "KO_input2_mapped_*dedup.bam (read by PEAKS, DE)" in message
    _touch(rundir, files[-1])
    caplog.clear()
    with caplog.at_level("WARNING"):
        assert _start(rundir, monkeypatch, config) == (None, True)
    assert len(_records(caplog, "WARNING", "none of these steps is generated for it")) == 1


def test_only_files_that_a_later_step_reads_are_needed(rundir, tree_paths):
    import MONSDA.Workflows as mw

    def missing(config):
        return mw.check_preprocessing_entries(config, run=False)

    bam = "MAPPED/bwa-picard/Ecoli/KO/KO_ip1_mapped_*"
    # no step has an entry for the condition
    assert missing(_config(_ko_without("MAPPING", "DEDUP", "PEAKS", "DE"))) == {"Ecoli/KO": {}}
    # no peaks are called for it, but one of its samples is the control of another condition
    config = _config(_ko_without("MAPPING", "DEDUP", "PEAKS", "DE"))
    config["PEAKS"]["COMPARABLE"]["WT_ip1"] = "KO_input1"
    assert missing(config) == {"Ecoli/KO": {"PEAKS": bam.replace("ip1", "input1") + "dedup.bam"}}

    # a quantifier reads the trimmed reads if TRIMMING is part of the run
    config = _config(_ko_without("PEAKS", "DE"))
    entry = {"trimgalore": {"OPTIONS": {"TRIM": ""}}}
    config.update(
        WORKFLOWS="TRIMMING,COUNTING",
        TRIMMING={"TOOLS": {"trimgalore": "trim_galore"}, "Ecoli": {"WT": entry}})
    config["COUNTING"] = {
        "TOOLS": {"salmon": "salmon"}, "Ecoli": {x: {"salmon": {"OPTIONS": {}}} for x in ("WT", "KO")}}
    assert missing(config) == {
        "Ecoli/KO": {"COUNTING": "TRIMMED_FASTQ/trimgalore/Ecoli/KO/KO_ip1_trimmed.fastq.gz"}}
    for sample in config["SETTINGS"]["Ecoli"]["KO"]["SAMPLES"]:
        _touch(rundir, f"TRIMMED_FASTQ/trimgalore/Ecoli/KO/{sample}_R1_trimmed.fastq.gz")
    assert missing(config) == {"Ecoli/KO": {}}
    del config["MAPPING"]["Ecoli"]["KO"]
    config["WORKFLOWS"] = "MAPPING,COUNTING"
    assert missing(config) == {"Ecoli/KO": {}}
    config["COUNTING"]["TOOLS"] = {"countreads": "featureCounts"}
    assert missing(config) == {"Ecoli/KO": {"COUNTING": bam.replace("-picard", "")}}

    # the tool of QC next to other steps is part of the combination, QC alone is not
    config.update(WORKFLOWS="QC,COUNTING", QC={"TOOLS": {"fastqc": "fastqc"}, "Ecoli": {}})
    assert missing(config) == {}


@pytest.mark.parametrize("step,tool,binary,snakemake,nextflow", [
    ("COUNTING", "salmon", "salmon", False, True),
    ("COUNTING", "kallisto", "kallisto", False, True),
    ("COUNTING", "simpleaf", "simpleaf", True, True),
    ("DTU", "dexseq", "DEXSeq", False, True),
])
def test_without_trimming_the_mapping_links_the_reads_for_the_tools_that_read_them(
    rundir, tree_paths, step, tool, binary, snakemake, nextflow
):
    """only the Snakemake rules of salmon, kallisto and DTU link the raw reads themselves"""
    import MONSDA.Workflows as mw

    config = _config(_ko_without("MAPPING"))
    config["WORKFLOWS"] = f"MAPPING,{step}"
    config["MAPPING"] = {"TOOLS": {"star": "STAR"}, "Ecoli": {"WT": {"star": {"OPTIONS": {}}}}}
    config[step] = {"TOOLS": {tool: binary}, "Ecoli": {x: {tool: {"OPTIONS": {}}} for x in ("WT", "KO")}}
    for engine, needed in ((False, snakemake), (True, nextflow)):
        missing = mw.check_preprocessing_entries(config, run=False, nextflow=engine)
        assert bool(missing["Ecoli/KO"]) == needed
    for sample in config["SETTINGS"]["Ecoli"]["KO"]["SAMPLES"]:
        _touch(rundir, f"TRIMMED_FASTQ/star/Ecoli/KO/{sample}_trimmed.fastq.gz")
    assert mw.check_preprocessing_entries(config, run=False, nextflow=True) == {"Ecoli/KO": {}}


def test_the_tools_the_generators_run_for_a_condition_decide_what_it_needs(
    rundir, monkeypatch, tree_paths
):
    import MONSDA.Workflows as mw

    config = _config(_ko_without("MAPPING"))
    # countreads runs for every condition of COUNTING, also for one with an entry for salmon only
    config["WORKFLOWS"] = "MAPPING,COUNTING"
    config["COUNTING"] = {
        "TOOLS": {"countreads": "featureCounts", "salmon": "salmon"},
        "Ecoli": {"WT": {"countreads": {}, "salmon": {}}, "KO": {"salmon": {"OPTIONS": {}}}}}
    bam = "MAPPED/bwa/Ecoli/KO/KO_ip1_mapped_*"
    assert mw.check_preprocessing_entries(config, run=False) == {"Ecoli/KO": {"COUNTING": bam}}
    # ciri2 is left out of a combination without bwa
    config["WORKFLOWS"] = "MAPPING,CIRCS"
    config["CIRCS"] = {"TOOLS": {"ciri2": "CIRI2"}, "Ecoli": {x: {"ciri2": {}} for x in ("WT", "KO")}}
    assert mw.check_preprocessing_entries(config, run=False) == {"Ecoli/KO": {"CIRCS": bam}}
    config["MAPPING"] = {"TOOLS": {"star": "STAR"}, "Ecoli": {"WT": {"star": {"OPTIONS": {}}}}}
    assert mw.check_preprocessing_entries(config, run=False) == {"Ecoli/KO": {}}


@pytest.mark.parametrize("steps", ["MAPPING,FUSIONS", "TRIMMING,MAPPING,FUSIONS"])
@pytest.mark.parametrize("nextflow", [False, True], ids=["snakemake", "nextflow"])
def test_starfusion_reads_the_junctions_of_star_or_the_reads(rundir, tree_paths, steps, nextflow):
    import MONSDA.Workflows as mw

    def missing():
        return mw.check_preprocessing_entries(config, run=False, nextflow=nextflow)["Ecoli/KO"]

    config = _config(_ko_without("MAPPING"))
    config["MAPPING"] = {"TOOLS": {"star": "STAR"}, "Ecoli": {"WT": {"star": {"OPTIONS": {}}}}}
    options = {"OPTIONS": {}}
    config["FUSIONS"] = {
        "TOOLS": {"starfusion": "STAR-Fusion"}, "Ecoli": {x: {"starfusion": options} for x in ("WT", "KO")}}
    entry = {"trimgalore": {"OPTIONS": {"TRIM": ""}}}
    config["TRIMMING"] = {"TOOLS": {"trimgalore": "trim_galore"}, "Ecoli": {"WT": entry}}
    config["WORKFLOWS"] = steps
    combo = "trimgalore-star" if "TRIMMING" in steps else "star"
    reads = [f"TRIMMED_FASTQ/{combo}/Ecoli/KO/{x}_trimmed.fastq.gz"
             for x in config["SETTINGS"]["Ecoli"]["KO"]["SAMPLES"]]
    junctions = _ko_mapped(config, combo, ".Chimeric.out.junction")
    _touch(rundir, *reads, *_ko_mapped(config, combo, "_mapped_sorted.bam"))
    assert missing() == {"FUSIONS": junctions[0]}
    _touch(rundir, *junctions)
    assert missing() == {}
    options["OPTIONS"]["FASTQ"] = "True"
    assert missing() == {}
    for path in reads + _ko_mapped(config, combo, "_mapped_sorted.bam"):
        (rundir / path).unlink()
    assert missing() == {"FUSIONS": reads[0]}


def test_the_message_names_the_first_mate_of_paired_end_reads(rundir, tree_paths):
    import MONSDA.Workflows as mw

    config = _config(_ko_without("MAPPING"))
    config["SETTINGS"]["Ecoli"]["KO"]["SEQUENCING"] = "paired,rf"
    config["WORKFLOWS"] = "MAPPING,COUNTING"
    config["COUNTING"] = {
        "TOOLS": {"simpleaf": "simpleaf"}, "Ecoli": {x: {"simpleaf": {"OPTIONS": {}}} for x in ("WT", "KO")}}
    assert mw.check_preprocessing_entries(config, run=False) == {
        "Ecoli/KO": {"COUNTING": "TRIMMED_FASTQ/bwa/Ecoli/KO/KO_ip1_R1_trimmed.fastq.gz"}}


@pytest.mark.parametrize("tools,own,needed", [
    ({"countreads": "featureCounts"}, ("salmon", "salmon"), False),
    (None, ("salmon", "salmon"), False),
    ({"salmon": "salmon"}, ("countreads", "featureCounts"), True),
    ({"countreads": "featureCounts"}, ("salmon", ""), True),
], ids=["salmon", "salmon-without-tools", "countreads", "no-binary"])
def test_postenv_of_the_conditions_overrules_tools(rundir, tree_paths, tools, own, needed):
    import MONSDA.Workflows as mw

    config = _config(_ko_without("MAPPING"))
    config["WORKFLOWS"] = "MAPPING,COUNTING"
    entry = {"POSTENV": own[0], "POSTBIN": own[1], own[0]: {"OPTIONS": {}}}
    config["COUNTING"] = {"Ecoli": {"WT": entry, "KO": entry}}
    if tools:
        config["COUNTING"]["TOOLS"] = tools
    bam = {"COUNTING": "MAPPED/bwa/Ecoli/KO/KO_ip1_mapped_*"}
    assert mw.check_preprocessing_entries(config, run=False) == {"Ecoli/KO": bam if needed else {}}


def test_a_condition_without_a_macs_tool_of_the_run_is_not_called(rundir, tree_paths):
    import MONSDA.Workflows as mw

    config = _config(_ko_without("MAPPING", "DEDUP", "DE"))
    [tool] = config["PEAKS"]["TOOLS"]
    entry = config["PEAKS"]["Ecoli"]["KO"]
    entry["macs2" if tool == "macs3" else "macs3"] = entry.pop(tool)
    assert mw.check_preprocessing_entries(config, run=False) == {"Ecoli/KO": {}}


def test_the_files_of_every_combination_of_tools_are_needed(rundir, tree_paths):
    """but for the steps whose tools run for the combination with one mapper only"""
    import MONSDA.Workflows as mw

    config = _config(_ko_without("MAPPING"))
    config["MAPPING"]["TOOLS"]["star"] = "STAR"
    config["MAPPING"]["Ecoli"]["WT"]["star"] = {"OPTIONS": {}}
    config["WORKFLOWS"] = "MAPPING,PEAKS,FUSIONS"
    config["FUSIONS"] = {"TOOLS": {"starfusion": "STAR-Fusion"}, "Ecoli": {"KO": {"starfusion": {}}}}
    _touch(rundir, *_ko_mapped(config, "star", ".Chimeric.out.junction"))
    missing = mw.check_preprocessing_entries(config, run=False)
    assert missing == {"Ecoli/KO": {"PEAKS": "MAPPED/bwa/Ecoli/KO/KO_ip1_mapped_*"}}


# --- an IP sample without control --------------------------------------------


def _without_sample(config, condition, name):
    leaf = config["SETTINGS"]["Ecoli"][condition]
    idx = leaf["SAMPLES"].index(name)
    for key in ("SAMPLES", "GROUPS"):
        leaf[key].pop(idx)


def _ko_ip2_without_entry(config):
    # its input goes too: an input that is the control of no IP is called as IP itself
    config["PEAKS"]["COMPARABLE"].pop("KO_ip2")
    _without_sample(config, "KO", "KO_input2")


def test_ip_without_entry_in_comparable_is_one_warning_and_no_stop(rundir, monkeypatch, caplog):
    with caplog.at_level("WARNING"):
        message, reached = _start(
            rundir, monkeypatch, _config(_ko_ip2_without_entry), "--save"
        )
    assert message is None and reached
    warnings = _records(caplog, "WARNING", "WITHOUT control")
    assert len(warnings) == 1, warnings
    assert "1 IP sample has no entry in PEAKS.COMPARABLE" in warnings[0]
    # the IP, not the controls and not the IPs that have one
    assert warnings[0].split("macs3: ")[1].split(". ")[0] == "Ecoli/KO/KO_ip2"


def test_no_warning_for_controls_and_conditions_that_are_not_called(caplog):
    with caplog.at_level("WARNING"):
        mp.check_peak_options(_config())
    assert not _records(caplog, "WARNING", "WITHOUT control")

    def mutate(config):
        _ko_ip2_without_entry(config)
        config["PEAKS"]["Ecoli"].pop("KO")  # no peaks are called for KO

    with caplog.at_level("WARNING"):
        mp.check_peak_options(_config(mutate))
    assert not _records(caplog, "WARNING", "WITHOUT control")


def test_no_sample_with_a_control_is_one_warning_that_says_so(caplog):
    with caplog.at_level("WARNING"):
        mp.check_peak_options(_config(lambda c: c["PEAKS"].pop("COMPARABLE")))
    warnings = _records(caplog, "WARNING", "WITHOUT control")
    assert len(warnings) == 1, warnings
    assert "no sample has a control in PEAKS.COMPARABLE, all 8 samples" in warnings[0]

    def mutate(config):
        config["PEAKS"].pop("COMPARABLE")
        config["PEAKS"]["Ecoli"].pop("KO")

    # the samples of a condition without an entry are not called and not spoken of
    caplog.clear()
    with caplog.at_level("WARNING"):
        mp.check_peak_options(_config(mutate))
    [warning] = _records(caplog, "WARNING", "WITHOUT control")
    assert "all 4 samples of the conditions with an entry for macs3 are called" in warning
    assert "samples of the step" not in warning


# --- a compared group with a single sample -----------------------------------


def _de_exclude(*names):
    def mutate(config):
        config["DE"]["EXCLUDE"] = list(names)
    return mutate


# what every warning of DE says, whatever the configured scripts do
NOT_RECOMMENDED = (
    "DE without replicates is not recommended: the p-values and the FDR of a comparison "
    "that is tested with a fixed BCV (fallback of EDGER.R, EDGER_no_rep.R) are not valid "
    "statistics. "
)
SEE_DOCS = 'See the section "DE without replicates" of the documentation (workflows).'


def test_group_with_a_single_sample_is_a_warning_and_no_stop(rundir, monkeypatch, caplog):
    with caplog.at_level("WARNING"):
        message, reached = _start(rundir, monkeypatch, _config(_de_exclude("KO_ip2")), "--save")
    assert message is None and reached
    warnings = _records(caplog, "WARNING", "a single sample")
    assert len(warnings) == 1, warnings
    assert not _records(caplog, "ERROR", "")
    assert (
        "DE: the group KO (Ecoli/KO/KO_ip1) has a single sample and takes part in the "
        "comparison WT-vs-KO. DE needs replicates, at least two samples in every group that "
        "is compared. " + NOT_RECOMMENDED
    ) in warnings[0]
    assert "In WT-vs-KO only one group has a single sample" in warnings[0]
    assert (
        "The workaround for data without replicates is Analysis/DE/EDGER_no_rep.R, which "
        'tests with a fixed BCV: "TOOLS": {"edger": "Analysis/DE/EDGER_no_rep.R"}. ' + SEE_DOCS
    ) in warnings[0]
    assert warnings[0].count(NOT_RECOMMENDED) == 1 and warnings[0].endswith(SEE_DOCS)


def test_what_the_scripts_do_follows_the_samples_that_are_counted():
    one_each = _de_exclude("WT_ip2", "KO_ip2")
    # DE on peaks counts the IP samples only: no group with replicates is left
    [on_peaks] = mp.check_de_replicates(_config(one_each))
    assert "No group of the run has replicates" in on_peaks
    assert "Analysis/DE/DESEQ2.R stop in R" in on_peaks

    def genes(config):
        one_each(config)
        config["DE"].pop("COUNTON")
        config["DE"].pop("PEAKTOOL")

    # on genes the inputs are counted as well, and their groups have replicates
    [on_genes] = mp.check_de_replicates(_config(genes))
    assert "In WT-vs-KO both groups have a single sample" in on_genes
    assert "fixed BCV of 0.4" in on_genes and "DESEQ2.R stops there" in on_genes

    def several_on_a_side(config):
        genes(config)
        config["DE"]["COMPARABLE"] = {"ip-vs-input": [["WT", "KO"], ["WT_input"]]}

    # every group of a side is looked at, not the samples of the side together
    [side] = mp.check_de_replicates(_config(several_on_a_side))
    assert (
        "the groups WT (Ecoli/WT/WT_ip1), KO (Ecoli/KO/KO_ip1) have a single sample and "
        "take part in the comparison ip-vs-input"
    ) in side
    # what the scripts do with a single sample is only said for one group on each side
    assert "both groups" not in side and "only one group" not in side
    # that it is not recommended and gives no valid statistics is said in every case
    for msg in (on_peaks, on_genes, side):
        assert msg.count(NOT_RECOMMENDED) == 1 and msg.endswith(SEE_DOCS)
    # the scripts of DE stop for a side of several groups
    stops = (
        "In ip-vs-input a side has several groups: the DE scripts of MONSDA (EDGER.R, "
        "DESEQ2.R, EDGER_no_rep.R) take one group per side and stop for such a comparison. "
    )
    assert stops in side and "several groups" not in on_genes


@pytest.mark.parametrize(
    "sides,single",
    [
        ([["WT_input"], ["WT", "KO"]], "the group KO (Ecoli/KO/KO_ip1) has"),
        ([["WT", "WT_input"], ["KO_input", "KO"]], "the group KO (Ecoli/KO/KO_ip1) has"),
        # the scripts split a name at "+", as MONSDA joins the groups of a side
        ([["WT+KO"], ["WT_input"]], "the group KO (Ecoli/KO/KO_ip1) has"),
        ([["WT", "KO"], ["WT_input"]], None),
    ],
    ids=["second-side", "both-sides", "plus", "replicates"],
)
def test_every_group_of_both_sides_of_a_comparison_is_looked_at(sides, single):
    def mutate(config):
        config["DE"].pop("COUNTON")
        config["DE"].pop("PEAKTOOL")
        config["DE"]["COMPARABLE"] = {"mixed": sides}
        if single:
            config["DE"]["EXCLUDE"] = ["KO_ip2"]

    found = mp.check_de_replicates(_config(mutate))
    if single is None:
        assert found == []
        return
    [msg] = found
    assert f"DE: {single} a single sample and takes part in the comparison mixed. " in msg
    assert "In mixed a side has several groups" in msg

    # the steps without a script of DE name the group as well, their scripts go on
    def deu(config):
        mutate(config)
        config["WORKFLOWS"] += ", DEU"
        config["DEU"] = {
            "TOOLS": {"dexseq": "Analysis/DEU/DEXSEQ.R"},
            "COMPARABLE": {"mixed": sides},
            "EXCLUDE": ["KO_ip2"],
            "Ecoli": {x: {"dexseq": {"OPTIONS": {"DEU": ""}}} for x in ("WT", "KO")},
        }

    msg = mp.check_de_replicates(_config(deu))[1]
    assert msg.startswith(f"DEU: {single} a single sample") and "several groups" not in msg


def test_a_group_name_with_a_plus_is_a_side_of_several_groups_as_for_the_scripts():
    def mutate(config):
        config["DE"].pop("COUNTON")
        config["DE"].pop("PEAKTOOL")
        config["SETTINGS"]["Ecoli"]["KO"]["GROUPS"] = ["KO+x", "KO+x", "KO_input", "KO_input"]
        config["DE"].update(COMPARABLE={"plus": [["WT"], ["KO+x"]]}, EXCLUDE=["WT_ip2", "KO_ip2"])

    # the string the scripts get, they split it at every "+"
    assert mp.comparable_as_string(_config(mutate), "DE") == "plus:WT-vs-KO+x"
    [msg] = mp.check_de_replicates(_config(mutate))
    assert "In plus a side has several groups" in msg and "stop for such a comparison" in msg
    assert "both groups" not in msg and "fixed BCV of 0.4" not in msg


def test_with_postde_the_warning_says_that_edger_skips_the_comparison():
    from MONSDA.extras.PostDE import load_postde_config

    def genes(postde, *excluded):
        def mutate(config):
            _de_exclude(*excluded)(config)
            config["DE"].pop("COUNTON")
            config["DE"].pop("PEAKTOOL")
            if postde is not None:
                config["DE"]["POSTDE"] = {"enabled": postde}
        return mutate

    # one sample in both groups, the groups of the inputs have replicates
    config = _config(genes(True, "WT_ip2", "KO_ip2"))
    assert load_postde_config(config)["enabled"]
    [skipped] = mp.check_de_replicates(config)
    assert (
        "In WT-vs-KO both groups have a single sample: Analysis/DE/EDGER.R skips such a "
        "comparison and writes no result tables for it, since DE.POSTDE is enabled (it stops "
        "with controlgenes=), Analysis/DE/DESEQ2.R stops there. With Snakemake the rule that "
        "runs EDGER.R then ends with an error, it waits for the result tables of every "
        "comparison. Leave such a comparison out of DE.COMPARABLE, or disable DE.POSTDE: "
        "EDGER.R then tests it with a fixed BCV of 0.4 instead of an estimated dispersion. "
    ) in skipped
    # no test with a fixed BCV is announced for a run that makes none
    assert "EDGER.R tests such a comparison" not in skipped
    assert skipped.count(NOT_RECOMMENDED) == 1 and skipped.endswith(SEE_DOCS)
    # the script for data without replicates is no way out with POSTDE either
    no_postde = (
        '"TOOLS": {"edger": "Analysis/DE/EDGER_no_rep.R"}. EDGER_no_rep.R writes no input '
        "for PostDE: disable DE.POSTDE with it. " + SEE_DOCS
    )
    assert skipped.endswith(no_postde)

    # without POSTDE the fallback of EDGER.R tests the comparison
    for postde in (None, False):
        [tested] = mp.check_de_replicates(_config(genes(postde, "WT_ip2", "KO_ip2")))
        assert "Analysis/DE/EDGER.R tests such a comparison with a fixed BCV of 0.4" in tested
        assert "skips" not in tested and "POSTDE" not in tested and "PostDE" not in tested

    # PostDE takes a comparison of one sample against a group with replicates
    [one] = mp.check_de_replicates(_config(genes(True, "KO_ip2")))
    assert "In WT-vs-KO only one group has a single sample" in one
    assert "test such a comparison as usual" in one
    assert "skips" not in one and "Snakemake" not in one and one.endswith(no_postde)

    def deseq2_only(config):
        genes(True, "WT_ip2", "KO_ip2")(config)
        config["DE"]["TOOLS"].pop("edger")

    # what EDGER.R does with POSTDE is said only if EDGER.R is configured
    [deseq2] = mp.check_de_replicates(_config(deseq2_only))
    assert "both groups have a single sample: Analysis/DE/DESEQ2.R stops there. " in deseq2
    assert "skips" not in deseq2 and "Snakemake" not in deseq2


def test_without_comparable_the_warning_says_that_a_pair_runs_in_both_directions():
    def all_against_all(config):
        _de_exclude("KO_ip2")(config)
        config["DE"]["COMPARABLE"] = {}

    config = _config(all_against_all)
    [msg] = mp.check_de_replicates(config)
    # the record names a pair of groups once
    assert (
        "DE: the group KO (Ecoli/KO/KO_ip1) has a single sample and takes part in the "
        "comparison KO-vs-WT. DE has no COMPARABLE: all groups are compared with each other "
        "and every pair in both directions, a comparison A-vs-B named here runs as B-vs-A as "
        "well. DE needs replicates"
    ) in msg
    assert "WT-vs-KO" not in msg
    # and the run compares it in both directions
    run = [x.split(":")[0] for x in mp.comparable_as_string(config, "DE").split(",")]
    assert sorted(run) == ["KO-vs-WT", "WT-vs-KO"]

    # the comparisons of COMPARABLE run as they are named
    [named] = mp.check_de_replicates(_config(_de_exclude("KO_ip2")))
    assert "takes part in the comparison WT-vs-KO. DE needs replicates" in named
    assert "both directions" not in named


def test_the_warning_speaks_of_the_configured_scripts_only():
    def mutate(config):
        _de_exclude("WT_ip2", "KO_ip2")(config)
        config["DE"]["TOOLS"]["edger"] = "Analysis/DE/EDGER_no_rep.R"

    # the script for data without replicates next to DESEQ2.R: the warning stays
    [msg] = mp.check_de_replicates(_config(mutate))
    assert "No group of the run has replicates: Analysis/DE/DESEQ2.R stops in R" in msg
    # EDGER.R is not configured: only the general statement names its fallback
    assert "Analysis/DE/EDGER.R" not in msg and msg.count("EDGER.R") == 1
    assert msg.count(NOT_RECOMMENDED) == 1
    assert (
        "Analysis/DE/EDGER_no_rep.R of this config is a workaround that tests with a fixed "
        "BCV. There is no such script for DESeq2: leave deseq2 out of TOOLS. " + SEE_DOCS
    ) in msg


def test_no_warning_with_replicates_or_with_the_script_for_data_without(caplog):
    def no_rep(config):
        _de_exclude("WT_ip2", "KO_ip2")(config)
        config["DE"]["TOOLS"] = {"edger": "Analysis/DE/EDGER_no_rep.R"}

    with caplog.at_level("WARNING"):
        assert mp.check_de_replicates(_config()) == []
        assert mp.check_de_replicates(_config(no_rep)) == []
    assert not _records(caplog, "WARNING", "a single sample")


# --- the script of DE for data without replicates ----------------------------

NO_REP_ENTRY = '"edger": "Analysis/DE/EDGER_no_rep.R"'


def _no_rep_script(postde=None, genes=False):
    def mutate(config):
        config["DE"]["TOOLS"] = {"edger": "Analysis/DE/EDGER_no_rep.R"}
        if genes:
            config["DE"].pop("COUNTON")
            config["DE"].pop("PEAKTOOL")
        if postde is not None:
            config["DE"]["POSTDE"] = {"enabled": postde}
    return mutate


@pytest.mark.parametrize("args", [(), ("--save",), ("--nextflow", "--save")])
def test_the_script_for_data_without_replicates_is_one_warning(rundir, monkeypatch, caplog, args):
    # every group of the example has replicates: the record is the one of the script
    with caplog.at_level("WARNING"):
        message, reached = _start(rundir, monkeypatch, _config(_no_rep_script()), *args)
    assert message is None and reached
    [warning] = _records(caplog, "WARNING", "EDGER_no_rep.R is a workaround")
    assert warning.endswith(
        f"DE: DE.TOOLS has {NO_REP_ENTRY}. EDGER_no_rep.R is a workaround for data without "
        "replicates: it tests every comparison with a fixed BCV (DE option bcv=, default 0.2) "
        "and estimates no dispersion, also for groups that have replicates. " + NOT_RECOMMENDED
        + "If every compared group has replicates, use Analysis/DE/EDGER.R. " + SEE_DOCS
    )
    assert not _records(caplog, "WARNING", "a single sample")
    assert not _records(caplog, "ERROR", "")


def test_the_warning_for_the_script_needs_the_script_in_a_de_run():
    # the standard scripts, and DE that is not part of the run
    assert mp.check_de_no_rep_script(_config()) == []
    config = _config(_no_rep_script())
    config["WORKFLOWS"] = "MAPPING,PEAKS"
    assert mp.check_de_no_rep_script(config) == []
    # next to DESEQ2.R, with POSTDE disabled, on genes: the record of the script
    for mutate in (_no_rep_script(False), _no_rep_script(genes=True)):
        assert len(mp.check_de_no_rep_script(_config(mutate))) == 1

    def next_to_deseq2(config):
        config["DE"]["TOOLS"]["edger"] = "Analysis/DE/EDGER_no_rep.R"

    [both] = mp.check_de_no_rep_script(_config(next_to_deseq2))
    assert NO_REP_ENTRY in both and "deseq2" not in both


@pytest.mark.parametrize("args", [(), ("--save",), ("--nextflow",)])
def test_the_script_for_data_without_replicates_stops_with_postde(rundir, monkeypatch, caplog, args):
    """The script writes no input for PostDE, the DE step of both engines waits for it"""
    config = _config(_no_rep_script(postde=True, genes=True))
    with caplog.at_level("WARNING"):
        message, reached = _start(rundir, monkeypatch, config, *args)
    assert not reached
    assert message.startswith(
        f"DE config invalid: DE.POSTDE is enabled and DE.TOOLS has {NO_REP_ENTRY}: "
        "EDGER_no_rep.R writes no input for PostDE"
    )
    assert "Please set DE.POSTDE.enabled to false" in message
    assert len(_records(caplog, "ERROR", "writes no input for PostDE")) == 1
    # the error stands for the warning of the script
    assert not _records(caplog, "WARNING", "is a workaround")


@pytest.mark.skipif(not VALIDATOR.is_file(), reason="skill script not part of this tree")
def test_validator_of_the_skill_reports_the_script_for_data_without_replicates(rundir):
    code, out = _validate(rundir, _config(_no_rep_script(genes=True)))
    assert code == 0, out
    assert f"DE.TOOLS has {NO_REP_ENTRY}: EDGER_no_rep.R is a workaround" in out
    code, out = _validate(rundir, _config(_no_rep_script(postde=True, genes=True)))
    assert code == 1, out
    assert f"DE.POSTDE is enabled and DE.TOOLS has {NO_REP_ENTRY}" in out
    assert "is a workaround" not in out
    code, out = _validate(rundir, _config())
    assert code == 0 and "EDGER_no_rep.R" not in out, out


def test_deu_is_warned_without_the_fallback_of_de():
    def mutate(config):
        config["WORKFLOWS"] += ", DEU"
        config["DEU"] = {
            "TOOLS": {"dexseq": "Analysis/DEU/DEXSEQ.R"},
            "COMPARABLE": {"WT-vs-KO": [["WT"], ["KO"]]},
            "EXCLUDE": ["KO_ip2"],
            "Ecoli": {x: {"dexseq": {"OPTIONS": {"DEU": ""}}} for x in ("WT", "KO")},
        }

    [deu] = mp.check_de_replicates(_config(mutate))
    assert deu.startswith("DEU: the group KO (Ecoli/KO/KO_ip1) has a single sample")
    assert "no fallback for DEU" in deu and "EDGER" not in deu
    # the statement on a test with a fixed BCV is one of DE
    assert "fixed BCV" not in deu and deu.endswith(SEE_DOCS)


# --- DEMUX without a pool ----------------------------------------------------


@pytest.mark.parametrize("args", [(), ("--save",), ("--nextflow",)])
@pytest.mark.parametrize("demux", [None, {"TOOLS": {"fqtk": "fqtk"}}, {"TOOLS": {"fqtk": "fqtk"}, "POOLS": {}}])
def test_demux_without_pools_stops_a_run_and_a_save(rundir, monkeypatch, demux, args):
    def mutate(config):
        config["WORKFLOWS"] = "DEMUX, " + config["WORKFLOWS"]
        config.pop("DEMUX", None)
        if demux is not None:
            config["DEMUX"] = demux

    message, reached = _start(rundir, monkeypatch, _config(mutate), *args)
    assert not reached
    assert message.startswith("DEMUX config invalid: DEMUX is in WORKFLOWS but DEMUX.POOLS is missing or empty")


def test_pools_are_needed_only_with_demux_in_workflows(rundir, monkeypatch):
    unused = _config(lambda config: config.update(DEMUX={"TOOLS": {}, "POOLS": {}}))
    assert _start(rundir, monkeypatch, unused) == (None, True)


# --- a REFERENCE or ANNOTATION file that does not exist ----------------------

REFERENCE = "GENOMES/Ecoli/ecoli.fa.gz"


def _de_on_genes(config):
    """DE on genes and no ChIP QC: DE is the only step that reads the annotation"""
    config["DE"].pop("COUNTON")
    config["DE"].pop("PEAKTOOL")
    config["PEAKS"]["CHIPQC"] = False


@pytest.mark.parametrize("args,stops", [((), True), (("--nextflow",), True), (("--save",), False)])
def test_missing_reference_stops_a_run_and_is_a_warning_with_save(rundir, monkeypatch, caplog, args, stops):
    (rundir / REFERENCE).unlink()
    with caplog.at_level("WARNING"):
        message, reached = _start(rundir, monkeypatch, _config(), *args)
    # key, path, condition and the steps that read the file
    text = (
        f"{REFERENCE} (SETTINGS.Ecoli.WT.REFERENCE, SETTINGS.Ecoli.KO.REFERENCE; "
        "conditions Ecoli/WT, Ecoli/KO; read by MAPPING, PEAKS)"
    )
    assert len(_records(caplog, "ERROR" if stops else "WARNING", text)) == 1
    assert reached is not stops
    if stops:
        assert message.startswith("Config invalid: File named in the config") and text in message
    else:
        assert message is None


def test_annotation_is_checked_only_where_a_step_reads_it(rundir):
    genomes = rundir / "GENOMES" / "Ecoli"
    # the GFF is not read next to a GTF
    (genomes / "ecoli.gff.gz").unlink()
    assert mp.check_reference_files(_config()) == []
    (genomes / "ecoli.gtf.gz").unlink()
    # DE on consensus peaks and no ChIP QC: no step reads the annotation
    no_qc = _config(lambda c: c["PEAKS"].__setitem__("CHIPQC", False))
    assert mp.check_reference_files(no_qc) == []
    # the profile of the ChIP QC reads it, and so does DE on genes
    where = (
        r"GENOMES/Ecoli/ecoli\.gtf\.gz \(SETTINGS\.Ecoli\.WT\.ANNOTATION\.GTF, "
        r"SETTINGS\.Ecoli\.KO\.ANNOTATION\.GTF; conditions Ecoli/WT, Ecoli/KO; read by "
    )
    with pytest.raises(mu.ConfigError, match=where + r"PEAKS\)"):
        mp.check_reference_files(_config())
    with pytest.raises(mu.ConfigError, match=where + r"DE\)"):
        mp.check_reference_files(_config(_de_on_genes))


def test_a_file_is_searched_where_the_sub_workflows_resolve_it(rundir, tmp_path_factory, monkeypatch):
    elsewhere = tmp_path_factory.mktemp("elsewhere")
    # found relative to the directory given with -d
    monkeypatch.chdir(elsewhere)
    assert mp.check_reference_files(_config(), workdir=str(rundir)) == []
    with pytest.raises(mu.ConfigError):
        mp.check_reference_files(_config())
    # Snakemake runs the sub-workflows in the directory of -d: a file that is only in
    # the directory MONSDA is started in is not found there
    monkeypatch.chdir(rundir)
    assert mp.check_reference_files(_config()) == []
    with pytest.raises(mu.ConfigError, match=r"read by MAPPING, PEAKS\)"):
        mp.check_reference_files(_config(), workdir=str(elsewhere))
    # the Nextflow templates read paths relative to either directory
    assert mp.check_reference_files(_config(), workdir=str(elsewhere), nextflow=True) == []


def test_a_blacklist_is_searched_in_the_directory_of_the_run(rundir, tmp_path_factory, monkeypatch):
    """Both engines resolve PEAKS.BLACKLIST below the directory given with -d"""
    elsewhere = tmp_path_factory.mktemp("elsewhere")
    monkeypatch.chdir(elsewhere)
    assert mp.check_peak_files(_config(), workdir=str(rundir)) is None
    with pytest.raises(mu.ConfigError, match="BLACKLIST file GENOMES/Ecoli/blacklist.bed"):
        mp.check_peak_files(_config())
    # a file that is only in the directory MONSDA is started in is not the one of the run
    monkeypatch.chdir(rundir)
    assert mp.check_peak_files(_config()) is None
    with pytest.raises(mu.ConfigError, match="BLACKLIST file GENOMES/Ecoli/blacklist.bed"):
        mp.check_peak_files(_config(), workdir=str(elsewhere))


def _mistyped_reference(config):
    for condition in config["SETTINGS"]["Ecoli"].values():
        condition["REFERENCE"] = "GENOMES/Ecoli/ecoli_typo.fa.gz"


@pytest.mark.parametrize("mutate", [None, _mistyped_reference], ids=["removed", "mistyped"])
def test_what_was_built_from_a_reference_does_not_replace_it(rundir, caplog, mutate):
    """The genome directory was used before: the link to the last index of the mapper
    and the chromosome sizes are there. The mapping rule names the reference as input,
    and the index of a mistyped path is not the one that exists."""
    genomes = rundir / "GENOMES" / "Ecoli"
    (genomes / "INDICES" / "bwa.idx").mkdir(parents=True)
    (genomes / "ecoli.chrom.sizes").write_text("")
    if mutate is None:
        (rundir / REFERENCE).unlink()
    with caplog.at_level("WARNING"):
        with pytest.raises(mu.ConfigError, match=r"read by MAPPING, PEAKS\)"):
            mp.check_reference_files(_config(mutate))
        # with --save a warning, and nothing says that the run does not read the file
        [path] = mp.check_reference_files(_config(mutate), run=False)
    assert path.endswith(".fa.gz")
    assert len(_records(caplog, "WARNING", "does not exist")) == 1
    assert not _records(caplog, "WARNING", "is in place")


ANNOTATION = "GENOMES/Ecoli/ecoli.gtf.gz"


def _only(step, tools, options=None, workflows=None):
    """the step with these tools as the run, the options in the entry of every condition"""
    def mutate(config):
        config["WORKFLOWS"] = workflows or step
        config[step] = {
            "TOOLS": {x: x for x in tools},
            "Ecoli": {
                c: {x: {"OPTIONS": dict(options or {})} for x in tools} for c in ("WT", "KO")
            },
        }
    return mutate


@pytest.mark.parametrize(
    "step,tool,options,reference,annotation",
    [
        # salmon builds an index from the reference, with BAM it is given the file
        ("COUNTING", "salmon", {"BAM": ""}, False, False),
        ("COUNTING", "salmon", {"BAM": "transcriptome"}, True, False),
        ("COUNTING", "salmon", {"BAM": "Genome"}, True, True),
        ("COUNTING", "oarfish", {}, True, True),
        ("COUNTING", "kallisto", {}, False, False),
        ("COUNTING", "countreads", {}, False, True),
        # the counter of DE on genes and of DTU
        ("DE", "edger", {"COUNTTOOL": "featureCounts"}, False, True),
        ("DE", "edger", {"COUNTTOOL": "oarfish"}, True, True),
        ("DTU", "dexseq", {}, False, True),
        ("DTU", "dexseq", {"COUNTTOOL": "salmon"}, False, True),
        ("DTU", "dexseq", {"COUNTTOOL": "oarfish"}, True, True),
    ],
)
def test_a_file_a_tool_reads_in_some_modes_is_checked_in_these_modes(
    rundir, step, tool, options, reference, annotation
):
    config = _config(_only(step, [tool], options))
    assert mp.check_reference_files(config) == []
    for name, read in ((REFERENCE, reference), (ANNOTATION, annotation)):
        (rundir / name).rename(rundir / (name + ".away"))
        if read:
            with pytest.raises(mu.ConfigError, match=name + rf" \(.*; read by {step}\)"):
                mp.check_reference_files(config)
        else:
            assert mp.check_reference_files(config) == []
        (rundir / (name + ".away")).rename(rundir / name)


def test_rustqc_reads_the_annotation_the_mapping_run_resolves(rundir):
    (rundir / ANNOTATION).unlink()
    # the QC of the mapped reads is part of the MAPPING run: no MAPPING, no rustqc
    assert mp.check_reference_files(_config(_only("QC", ["rustqc", "fastqc"]))) == []
    assert mp.check_reference_files(_config(_only("QC", ["fastqc"], None, "QC,MAPPING"))) == []
    with_mapping = _only("QC", ["rustqc", "fastqc"], None, "QC,MAPPING")
    where = r"SETTINGS\.Ecoli\.WT\.ANNOTATION\.GTF, SETTINGS\.Ecoli\.KO\.ANNOTATION\.GTF; "
    with pytest.raises(mu.ConfigError, match=where + r"conditions Ecoli/WT, Ecoli/KO; read by QC\)"):
        mp.check_reference_files(_config(with_mapping))

    def own_annotation(config):
        with_mapping(config)
        for condition in config["MAPPING"]["Ecoli"].values():
            condition["bwa"]["ANNOTATION"] = "GENOMES/Ecoli/other.gtf.gz"

    # the key is named where the header of the MAPPING run reads it
    with pytest.raises(mu.ConfigError, match=r"other\.gtf\.gz \(MAPPING\.Ecoli\.WT\.bwa\.ANNOTATION"):
        mp.check_reference_files(_config(own_annotation))
    (rundir / "GENOMES" / "Ecoli" / "other.gtf.gz").write_text("")
    assert mp.check_reference_files(_config(own_annotation)) == []


# --- one config error, one ERROR record --------------------------------------


@pytest.mark.parametrize("example,ip", [(EXAMPLE, "KO_ip2"), (SETS_EXAMPLE, "fnr_aer_ip1")])
def test_a_control_that_does_not_resolve_is_logged_once(rundir, monkeypatch, caplog, example, ip):
    """Several startup checks resolve the controls. Those that go on without one do not
    log the error, the check that stops MONSDA does."""
    config = _config(lambda c: c["PEAKS"]["COMPARABLE"].__setitem__(ip, "no_such_input"), example)
    with caplog.at_level("ERROR"):
        message, reached = _start(rundir, monkeypatch, config, "--save")
    assert not reached
    assert message.startswith("PEAKS config invalid: PEAKS COMPARABLE sets control no_such_input")
    errors = [r.getMessage() for r in caplog.records if r.levelname == "ERROR"]
    assert len(errors) == 1, errors
    assert errors[0].endswith(message.split(": ", 1)[1])


def _tracks_without_peaks(config):
    config["WORKFLOWS"] = "MAPPING, DEDUP, TRACKS"
    config["TRACKS"] = {"TOOLS": {"ucsc": "ucsc"}}
    for species, conditions in config["SETTINGS"].items():
        config["TRACKS"][species] = {
            name: {"ucsc": {"OPTIONS": {"UCSC": ""}}}
            for name, condition in conditions.items()
            if isinstance(condition, dict) and "SAMPLES" in condition
        }


def test_a_control_that_does_not_resolve_is_logged_once_without_peaks(rundir, monkeypatch, caplog):
    """TRACKS with analysis sets reads the controls of PEAKS.COMPARABLE for the conditions
    without SET, also when PEAKS is not in WORKFLOWS. Nothing stops for a control that
    does not resolve there, and one ERROR record names it."""

    def mutate(config):
        _tracks_without_peaks(config)
        config["PEAKS"]["COMPARABLE"]["fnr_aer_ip1"] = "no_such_input"

    with caplog.at_level("ERROR"):
        message, reached = _start(rundir, monkeypatch, _config(mutate, SETS_EXAMPLE), "--save")
    assert message is None and reached
    errors = [r.getMessage() for r in caplog.records if r.levelname == "ERROR"]
    assert len(errors) == 1, errors
    assert "PEAKS COMPARABLE sets control no_such_input for sample Ecoli/Fnr/fnr_aer_ip1" in errors[0]
    # every control resolves: no record
    caplog.clear()
    with caplog.at_level("ERROR"):
        message, reached = _start(
            rundir, monkeypatch, _config(_tracks_without_peaks, SETS_EXAMPLE), "--save"
        )
    assert message is None and reached
    assert not [r for r in caplog.records if r.levelname == "ERROR"]


# --- validator of the skill: a name of COMPARABLE that matches no sample ------


@pytest.mark.skipif(not VALIDATOR.is_file(), reason="skill script not part of this tree")
def test_validator_reports_an_unknown_control_as_the_error_only(rundir):
    def unknown(config):
        config["PEAKS"]["COMPARABLE"]["KO_ip2"] = "KO_inputX"

    code, out = _validate(rundir, _config(unknown))
    assert code == 1, out
    assert "PEAKS COMPARABLE sets control KO_inputX for sample Ecoli/KO/KO_ip2" in out
    assert "matches no sample in SETTINGS" not in out and out.count("KO_inputX") == 1, out

    def other_caller(config):
        # no MACS tool: nothing else names the control, the warning stays
        unknown(config)
        config["WORKFLOWS"] = "MAPPING, DEDUP, PEAKS"
        config["PEAKS"]["TOOLS"] = {"piranha": "Piranha"}
        for condition in config["PEAKS"]["Ecoli"].values():
            condition["piranha"] = condition.pop("macs3")

    code, out = _validate(rundir, _config(other_caller))
    assert "PEAKS.COMPARABLE: 'KO_inputX' matches no sample in SETTINGS" in out, out


def test_a_log_file_that_cannot_be_written_is_named(tmp_path):
    (tmp_path / "LOGS" / "MONSDA.log").mkdir(parents=True)
    run = subprocess.run([sys.executable, "-c", "import MONSDA.Workflows"], cwd=tmp_path, capture_output=True, text=True)
    assert run.returncode == 1
    assert run.stderr.rstrip().splitlines()[-1].startswith("IsADirectoryError: ") and "MONSDA.log" in run.stderr


# --- a sample of SETTINGS without a FASTQ file ---------------------------------


def _reads(config, without=(), ends=("",)):
    for condition, leaf in config["SETTINGS"]["Ecoli"].items():
        _touch(Path("."), *(
            f"FASTQ/Ecoli/{condition}/{x}{end}.fastq.gz"
            for x in leaf["SAMPLES"] if x not in without for end in ends
        ))


@pytest.mark.parametrize("engine", ["run_snakemake", "run_nextflow"])
@pytest.mark.parametrize("save", [None, True], ids=["run", "save"])
def test_a_sample_without_reads_stops_a_run_and_is_a_warning_with_save(rundir, monkeypatch, caplog, engine, save):
    """through the function that runs an engine, up to the place where it merges lanes and collects the samples"""
    import MONSDA.RunMONSDA as mr

    config = _config()
    _reads(config, without=["KO_ip2"])
    Path("config.json").write_text(json.dumps(config))
    reached = []

    def merge(_config):
        reached.append(True)
        raise SystemExit("lanes are merged")

    monkeypatch.setattr(mr.mp, "prepare_lane_split_fastqs", merge)
    monkeypatch.setattr(mr, "runjob", lambda job: pytest.fail("a job was started: " + job))
    with caplog.at_level("WARNING"), pytest.raises(SystemExit) as stop:
        getattr(mr, engine)("config.json", str(rundir), False, 1, None, "INFO", save=save, optionalargs=[])
    text = "SAMPLES in SETTINGS lists samples without a file in FASTQ: Ecoli/KO/KO_ip2 (read by MAPPING, DEDUP, PEAKS, DE)"
    assert len(_records(caplog, "WARNING" if save else "ERROR", text)) == 1
    assert bool(reached) == bool(save) and (save or text in str(stop.value.code))


@pytest.mark.parametrize("options,stops", [
    ([], True), (["--rerun-incomplete"], True), (["-name", "x"], True),
    (["-n"], False), (["-np"], False), (["--dry-run"], False), (["--conda-create-envs-only"], False), (["-preview"], False),
])
def test_a_call_that_runs_no_job_is_not_stopped(rundir, options, stops):
    import MONSDA.RunMONSDA as mr

    config = _config()
    _reads(config, without=["KO_ip2"])
    with pytest.raises(SystemExit) if stops else contextlib.nullcontext():
        mr._check_samples_without_reads(config, mr._runs_no_step(None, options))


def test_the_reads_can_be_in_a_linked_directory(rundir):
    import MONSDA.RunMONSDA as mr

    config = _config()
    _reads(config, without=["KO_ip2"])
    Path("FASTQ/Ecoli").rename("reads")
    Path("FASTQ/Ecoli").symlink_to(Path("reads").resolve())
    with pytest.raises(SystemExit, match="Ecoli/KO/KO_ip2 "):
        mr._check_samples_without_reads(config)


def test_only_samples_that_a_step_would_read_need_a_file(rundir, monkeypatch):
    import MONSDA.RunMONSDA as mr

    config = _config()
    _reads(config, without=["KO_ip2", "WT_input1"])
    every = ["MAPPING", "DEDUP", "PEAKS", "DE"]
    assert mp.samples_without_reads(config) == {"Ecoli/KO/KO_ip2": every, "Ecoli/WT/WT_input1": every}
    # EXCLUDE is for the steps across conditions, and a condition without an entry is not read
    config["MAPPING"]["EXCLUDE"] = ["KO_ip2"]
    config["PEAKS"]["EXCLUDE"] = ["KO_ip2"]
    config["DE"]["EXCLUDE"] = ["Ecoli/KO/KO_ip2"]
    for step in ("MAPPING", "DEDUP", "PEAKS", "DE"):
        del config[step]["Ecoli"]["WT"]
    assert mp.samples_without_reads(config) == {"Ecoli/KO/KO_ip2": ["MAPPING", "DEDUP"]}
    config["WORKFLOWS"] = "PEAKS,DE"
    assert mp.samples_without_reads(config) == {}
    # a run that writes the files is checked after it has done so, --save cannot know them
    config["WORKFLOWS"], config["FETCH"] = "FETCH,MAPPING,MAPPING", {"TOOLS": {"sra": "fasterq-dump"}}
    assert mr._check_samples_without_reads(config, save=True) is None
    with pytest.raises(SystemExit, match="Ecoli/KO/KO_ip2 .read by MAPPING."):
        mr._check_samples_without_reads(config)


@pytest.mark.parametrize("files,missing", [
    (["a_R1", "a_R2", "a_b_R1", "a_b_R2"], []),
    (["a_b_R1", "a_b_R2"], ["a"]),  # a name that starts like another one
    (["a_L001_R1_001", "a_L001_R2_001", "a_b_R1", "a_b_R2"], []),  # files of a lane
    (["c_R1", "c_R2"], ["a", "a_b"]),  # no sample of the condition at all
    (["a_R1", "a_b_R1", "a_b_R2"], ["a_R2"]),  # one file of a pair
])
def test_the_files_of_a_sample_are_found_as_the_steps_find_them(rundir, files, missing):
    config = {
        "WORKFLOWS": "MAPPING", "MAPPING": {"TOOLS": {"star": "STAR"}, "E": {"x": {"star": {"OPTIONS": {}}}}},
        "SETTINGS": {"E": {"x": {"SAMPLES": ["a", "a_b"], "GROUPS": ["g", "g"], "SEQUENCING": "paired"}}},
    }
    _touch(rundir, *(f"FASTQ/E/x/{x}.fastq.gz" for x in files))
    assert mp.samples_without_reads(config) == {f"E/x/{x}": ["MAPPING"] for x in missing}
