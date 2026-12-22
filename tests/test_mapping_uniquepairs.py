"""UNIQUEPAIRS of MAPPING: unique reads of paired-end data are complete pairs by default.

The key is read at the step and the condition level (the condition wins), "on" is the
default, "off" keeps the behaviour up to 1.6.3 (every mate decided on its own). mapping.smk
tells scripts/Shells/UniqueSam_woPicard.sh the mapper and whether pairs are to be kept; what
the script does with it is tested in test_uniquesam_mappers.py.

The Snakemake side is the real workflows/header.smk and the head of workflows/mapping.smk,
executed against the sub-config MONSDA generates.
"""

import copy
import inspect
import json
from pathlib import Path

import pytest

import MONSDA.Params as mp
import MONSDA.Utils as mu
import MONSDA.Workflows as mw

REPO = Path(__file__).resolve().parents[1]
HEADER = REPO / "workflows" / "header.smk"
MAPPING = REPO / "workflows" / "mapping.smk"


def _cfg(sequencing="paired", tools=True):
    settings = {
        "SAMPLES": ["s1", "s2"], "SEQUENCING": sequencing, "REFERENCE": "GENOMES/ref.fa.gz",
        "ANNOTATION": {"GTF": "GENOMES/ref.gtf.gz", "GFF": ""}, "GROUPS": ["g", "g"],
        "TYPES": "", "BATCHES": "", "INDEX": "", "PREFIX": "",
    }
    entry = {"bwa": {"OPTIONS": {"INDEX": "", "MAP": ""}}}
    cfg = {
        "WORKFLOWS": "MAPPING", "BINS": "", "MAXTHREADS": "2",
        "SETTINGS": {"A": copy.deepcopy(settings), "B": {"x": copy.deepcopy(settings)}},
        "MAPPING": {"A": copy.deepcopy(entry), "B": {"x": copy.deepcopy(entry)}},
    }
    if tools:
        cfg["MAPPING"]["TOOLS"] = {"bwa": "bwa mem"}
    else:
        for node in (cfg["MAPPING"]["A"], cfg["MAPPING"]["B"]["x"]):
            node["ENV"] = "bwa"
            node["BIN"] = "bwa mem"
    return cfg


# --------------------------------------------------------------------------- #
# the value that applies to a condition
# --------------------------------------------------------------------------- #


def test_default_is_on():
    cfg = _cfg()
    assert mp.mapping_uniquepairs(cfg, ("A",)) == "on"
    assert mp.mapping_uniquepairs(cfg, ("B", "x")) == "on"
    assert mp.mapping_uniquepairs({"SETTINGS": {}}, ("A",)) == "on"
    # a condition without an entry
    assert mp.mapping_uniquepairs(cfg, ("C",)) == "on"


def test_condition_level_wins_over_step_level():
    cfg = _cfg()
    cfg["MAPPING"]["UNIQUEPAIRS"] = "off"
    assert mp.mapping_uniquepairs(cfg, ("A",)) == "off"
    assert mp.mapping_uniquepairs(cfg, ("B", "x")) == "off"
    cfg["MAPPING"]["A"]["UNIQUEPAIRS"] = "on"
    assert mp.mapping_uniquepairs(cfg, ("A",)) == "on"
    assert mp.mapping_uniquepairs(cfg, ("B", "x")) == "off"
    # nested condition tree: the deepest level wins
    cfg["MAPPING"]["UNIQUEPAIRS"] = "on"
    cfg["MAPPING"]["B"]["UNIQUEPAIRS"] = "off"
    assert mp.mapping_uniquepairs(cfg, ("B", "x")) == "off"
    cfg["MAPPING"]["B"]["x"]["UNIQUEPAIRS"] = "on"
    assert mp.mapping_uniquepairs(cfg, ("B", "x")) == "on"


@pytest.mark.parametrize("value", ["ON", "Off", "yes", "", True, False, 1, ["on"]])
def test_other_values_are_a_config_error(value):
    cfg = _cfg()
    cfg["MAPPING"]["A"]["UNIQUEPAIRS"] = value
    with pytest.raises(mu.ConfigError, match=r'MAPPING\.A\.UNIQUEPAIRS has to be "on" or "off"'):
        mp.mapping_uniquepairs(cfg, ("A",))
    with pytest.raises(mu.ConfigError, match=r'MAPPING\.A\.UNIQUEPAIRS has to be "on" or "off"'):
        mp.check_mapping_options(cfg)
    cfg = _cfg()
    cfg["MAPPING"]["UNIQUEPAIRS"] = value
    with pytest.raises(mu.ConfigError, match=r'MAPPING\.UNIQUEPAIRS has to be "on" or "off"'):
        mp.check_mapping_options(cfg)


# --------------------------------------------------------------------------- #
# startup check
# --------------------------------------------------------------------------- #


def test_check_accepts_the_levels_that_are_read():
    cfg = _cfg()
    mp.check_mapping_options(cfg)
    cfg["MAPPING"]["UNIQUEPAIRS"] = "off"
    cfg["MAPPING"]["A"]["UNIQUEPAIRS"] = "on"
    cfg["MAPPING"]["B"]["UNIQUEPAIRS"] = "off"
    cfg["MAPPING"]["B"]["x"]["UNIQUEPAIRS"] = "on"
    mp.check_mapping_options(cfg)
    # no MAPPING section, e.g. a run that starts from BAMs
    mp.check_mapping_options({"SETTINGS": cfg["SETTINGS"], "WORKFLOWS": "PEAKS"})


@pytest.mark.parametrize("where", ["tool", "options"])
def test_check_refuses_the_key_where_nothing_reads_it(where):
    cfg = _cfg()
    if where == "tool":
        cfg["MAPPING"]["A"]["bwa"]["UNIQUEPAIRS"] = "off"
        path = r"MAPPING\.A\.bwa\.UNIQUEPAIRS"
    else:
        cfg["MAPPING"]["B"]["x"]["bwa"]["OPTIONS"]["UNIQUEPAIRS"] = "off"
        path = r"MAPPING\.B\.x\.bwa\.OPTIONS\.UNIQUEPAIRS"
    with pytest.raises(mu.ConfigError, match=path + r": UNIQUEPAIRS is not read there.*MAPPING\.<condition>\.UNIQUEPAIRS"):
        mp.check_mapping_options(cfg)


def test_startup_calls_the_mapping_check():
    import MONSDA.RunMONSDA as mr

    text = inspect.getsource(mr.main)
    assert "mp.check_mapping_options(config)" in text
    assert 'sys.exit("MAPPING config invalid: " + str(err))' in text


# --------------------------------------------------------------------------- #
# the value reaches the sub-config and the rule
# --------------------------------------------------------------------------- #


def _sub(cfg, cond):
    """sub-config of the MAPPING sub-workflow of one condition"""
    tools, confs = mw.create_subworkflow(cfg, "MAPPING", [cond], ["bwa"] if cfg["MAPPING"].get("TOOLS") else None)
    assert confs and confs[0] is not None, tools
    sub = json.loads(json.dumps(confs[0]))
    sub["MAPPINGENV"] = "bwa"
    sub["MAPPINGBIN"] = "bwa mem"
    return sub


def _uniquemode(sub):
    """UNIQUEMODE as header.smk and the head of mapping.smk work it out"""
    from snakemake.io import expand

    ns = {"config": copy.deepcopy(sub), "expand": expand, "__file__": str(HEADER), "__name__": "header"}
    exec(compile(HEADER.read_text(), str(HEADER), "exec"), ns)
    head = MAPPING.read_text().split("rule sortsam:")[0]
    assert "UNIQUEMODE" in head
    exec(compile(head, str(MAPPING), "exec"), ns)
    return ns["UNIQUEMODE"]


@pytest.fixture
def staged(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "LOGS").mkdir()
    for cond in ("A", "B/x"):
        (tmp_path / "FASTQ" / cond).mkdir(parents=True)
        for name in ("s1", "s2"):
            for mate in ("_R1", "_R2", ""):
                (tmp_path / "FASTQ" / cond / f"{name}{mate}.fastq.gz").touch()


@pytest.mark.parametrize("tools", [True, False], ids=["TOOLS", "noTOOLS"])
def test_value_of_the_condition_reaches_its_subconfig(staged, tools):
    cfg = _cfg(tools=tools)
    cfg["MAPPING"]["UNIQUEPAIRS"] = "off"
    cfg["MAPPING"]["A"]["UNIQUEPAIRS"] = "on"
    sub_a, sub_b = _sub(cfg, ("A",)), _sub(cfg, ("B", "x"))
    assert mp.mapping_uniquepairs(sub_a, ("A",)) == "on"
    assert mp.mapping_uniquepairs(sub_b, ("B", "x")) == "off"
    # and the other way round
    cfg["MAPPING"]["UNIQUEPAIRS"] = "on"
    cfg["MAPPING"]["A"]["UNIQUEPAIRS"] = "off"
    sub_a, sub_b = _sub(cfg, ("A",)), _sub(cfg, ("B", "x"))
    assert mp.mapping_uniquepairs(sub_a, ("A",)) == "off"
    assert mp.mapping_uniquepairs(sub_b, ("B", "x")) == "on"
    # a config without the key gets no key
    plain = _sub(_cfg(tools=tools), ("A",))
    assert "UNIQUEPAIRS" not in json.dumps(plain)


@pytest.mark.parametrize("tools", [True, False], ids=["TOOLS", "noTOOLS"])
@pytest.mark.parametrize(
    "sequencing, step, condition, expected",
    [
        ("paired", None, None, "pairs"),
        ("paired,rf", None, None, "pairs"),
        ("paired", "on", None, "pairs"),
        ("paired", "off", None, "reads"),
        ("paired", "off", "on", "pairs"),
        ("paired", "on", "off", "reads"),
        ("paired", None, "off", "reads"),
        ("single", None, None, "reads"),
        ("single", "on", "on", "reads"),
        ("single", "off", None, "reads"),
    ],
)
def test_mode_the_rule_hands_to_the_script(staged, tools, sequencing, step, condition, expected):
    pytest.importorskip("snakemake")
    cfg = _cfg(sequencing, tools=tools)
    if step:
        cfg["MAPPING"]["UNIQUEPAIRS"] = step
    if condition:
        cfg["MAPPING"]["A"]["UNIQUEPAIRS"] = condition
    assert _uniquemode(_sub(cfg, ("A",))) == expected


def test_paired_data_mapped_as_single_reads_is_decided_read_by_read(staged):
    """SEQUENCING of MAPPING says how the reads were mapped, e.g. only read 1 of a pair."""
    pytest.importorskip("snakemake")
    cfg = _cfg("paired")
    cfg["MAPPING"]["A"]["bwa"]["SEQUENCING"] = "single"
    assert _uniquemode(_sub(cfg, ("A",))) == "reads"


def test_rule_names_mapper_and_mode():
    text = MAPPING.read_text()
    assert ("UNIQUEMODE = 'pairs' if MAPPING_PAIRED == 'paired' and mapping_uniquepairs(config, SETUP) == 'on' "
            "else 'reads'") in text
    rule = text.split("rule uniqsam:")[1].split("rule sam2bamuniq:")[0]
    assert "mapper = MAPPERENV," in rule and "uniquemode = UNIQUEMODE" in rule
    assert ("UniqueSam_woPicard.sh {input.sortedsam} {output.uniqsam} {threads} {params.mapper} "
            "{params.uniquemode} 2> {log}") in rule
    # the script takes the mapper as fourth and the mode as fifth argument
    script = (REPO / "scripts" / "Shells" / "UniqueSam_woPicard.sh").read_text()
    assert 'mapper="${4:-}"' in script and 'mode="${5:-}"' in script
