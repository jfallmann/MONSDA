"""DE on the consensus peaks of a PEAKS run (``"COUNTON": "peaks"`` at the top level of DE).

Covers the helpers in ``MONSDA.Params``, the startup validation, the sub-config of the DE
step and the shell of the rule ``featurecount_unique`` of ``deseq2_DE.smk`` and
``edger_DE.smk``. The shell is read from the template and formatted with the formatter of
Snakemake, ``featureCounts`` is replaced by a small script that records its arguments and
writes a count table. So this checks when featureCounts is called and with what, not the
real tool.
"""

import ast
import copy
import gzip
import json
import os
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

smk_utils = pytest.importorskip("snakemake.utils")

import MONSDA.Params as mp  # noqa: E402
import MONSDA.Utils as mu  # noqa: E402
import MONSDA.Workflows as mw  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
DE_TEMPLATES = ["deseq2_DE.smk", "edger_DE.smk"]
NAMES = ["ip1", "ip2", "in1"]
DEOPT = {"OPTIONS": {"QUANT": "-O", "DE": ""}}


def cfg(tools=None, peaktool=None, counton="peaks", comparable=None, peaks=True):
    """MAPPING, PEAKS and DE for the conditions A and B, in1 is the control of ip1."""
    tools = {"macs3": "macs3"} if tools is None else tools
    settings = {
        "SAMPLES": list(NAMES), "SEQUENCING": "single", "REFERENCE": "GENOMES/ref.fa.gz",
        "ANNOTATION": {"GTF": "GENOMES/ref.gtf.gz", "GFF": "GENOMES/ref.gff.gz"},
        "GROUPS": ["g", "g", "g_in"], "TYPES": "", "BATCHES": "", "INDEX": "", "PREFIX": "",
    }
    mapopt = {"star": {"OPTIONS": {"INDEX": "", "MAP": "", "EXTENSION": ""}}}
    peakopt = {t: {"OPTIONS": {"FINDPEAKS": "-g 1"}} for t in tools}
    deopt = {"deseq2": copy.deepcopy(DEOPT), "edger": copy.deepcopy(DEOPT)}
    config = {
        "WORKFLOWS": "MAPPING,PEAKS,DE", "BINS": "", "MAXTHREADS": "2",
        "SETTINGS": {"A": copy.deepcopy(settings), "B": copy.deepcopy(settings)},
        "MAPPING": {"TOOLS": {"star": "STAR"}, "A": copy.deepcopy(mapopt), "B": copy.deepcopy(mapopt)},
        "PEAKS": {
            "TOOLS": dict(tools),
            "COMPARABLE": {"ip1": "in1"} if comparable is None else comparable,
            "A": copy.deepcopy(peakopt), "B": copy.deepcopy(peakopt),
        },
        "DE": {
            "TOOLS": {"deseq2": "Analysis/DE/DESEQ2.R", "edger": "Analysis/DE/EDGER.R"},
            "COMPARABLE": {"A-vs-B": [["g"], ["h"]]},
            "CUTOFFS": {"padj": "0.05", "lfc": "1.5"},
            "A": copy.deepcopy(deopt), "B": copy.deepcopy(deopt),
        },
    }
    config["SETTINGS"]["B"]["GROUPS"] = ["h", "h", "h_in"]
    if counton is not None:
        config["DE"]["COUNTON"] = counton
    if peaktool is not None:
        config["DE"]["PEAKTOOL"] = peaktool
    if not peaks:
        del config["PEAKS"]
        config["WORKFLOWS"] = "MAPPING,DE"
    return config


INPUT_NAMES = {"A": ["ip1", "ip2"], "B": ["ip1", "ip2"], "C": ["in1", "in2"]}


def cfg_inputs():
    """A and B hold the IPs, their inputs are the samples of C: no entry in PEAKS, none in DE."""
    config = cfg(comparable={"A/ip1": "C/in1", "A/ip2": "C/in1", "B/ip1": "C/in2", "B/ip2": "C/in2"})
    for cond, group in (("A", "g"), ("B", "h")):
        config["SETTINGS"][cond]["SAMPLES"] = list(INPUT_NAMES[cond])
        config["SETTINGS"][cond]["GROUPS"] = [group, group]
    config["SETTINGS"]["C"] = copy.deepcopy(config["SETTINGS"]["A"])
    config["SETTINGS"]["C"]["SAMPLES"] = list(INPUT_NAMES["C"])
    config["SETTINGS"]["C"]["GROUPS"] = ["c_in", "c_in"]
    config["MAPPING"]["C"] = copy.deepcopy(config["MAPPING"]["A"])
    return config


def _fastq(tmp_path, monkeypatch, conds=("A", "B"), names=None):
    """Run directory with the FASTQ files of the samples, the samples are searched there.

    names: the samples of each condition if they are not NAMES for A and B.
    """
    tmp_path.mkdir(parents=True, exist_ok=True)
    monkeypatch.chdir(tmp_path)
    for cond in tuple(names) if names else conds:
        (tmp_path / "FASTQ" / cond).mkdir(parents=True, exist_ok=True)
        for name in (names or {}).get(cond, NAMES):
            (tmp_path / "FASTQ" / cond / f"{name}.fastq.gz").touch()


# --------------------------------------------------------------------------- #
# The mode and the PEAKS run it counts on
# --------------------------------------------------------------------------- #


def test_de_counton_default_is_genes():
    assert mp.de_counton(cfg(counton=None)) == "genes"
    assert mp.de_counton(cfg(counton="")) == "genes"
    assert mp.de_counton(cfg(counton="genes")) == "genes"
    assert mp.de_counton({"SETTINGS": {}}) == "genes"


@pytest.mark.parametrize("value", ["peaks", "Peaks", " PEAKS "])
def test_de_counton_peaks(value):
    assert mp.de_counton(cfg(counton=value)) == "peaks"


@pytest.mark.parametrize("value", ["peak", "consensus", True, 1, ["peaks"], {"peaks": True}])
def test_de_counton_rejects_what_it_cannot_read(value):
    """A typo must not silently run the gene mode."""
    with pytest.raises(mu.ConfigError, match="DE.COUNTON"):
        mp.de_counton(cfg(counton=value))


def test_resolve_peak_env_single_tool():
    assert mp.resolve_peak_env(cfg(tools={"macs3": "macs3"})) == "macs3"
    assert mp.resolve_peak_env(cfg(tools={"macs2": "macs2"})) == "macs2"


def test_resolve_peak_env_needs_peaktool():
    two = {"macs2": "macs2", "macs3": "macs3"}
    with pytest.raises(mu.ConfigError, match="DE.COUNTON is 'peaks' but .*DE.PEAKTOOL"):
        mp.resolve_peak_env(cfg(tools=two))
    assert mp.resolve_peak_env(cfg(tools=two, peaktool="macs2")) == "macs2"
    assert mp.resolve_peak_env(cfg(tools=two, peaktool="macs3")) == "macs3"


def test_resolve_peak_env_without_peaks():
    with pytest.raises(mu.ConfigError, match="DE.COUNTON is 'peaks' but .*PEAKS"):
        mp.resolve_peak_env(cfg(peaks=False))


def test_resolve_peak_env_ignores_other_peak_callers():
    assert mp.resolve_peak_env(cfg(tools={"piranha": "Piranha", "macs3": "macs3"})) == "macs3"
    with pytest.raises(mu.ConfigError, match="DE.COUNTON is 'peaks' but .*macs2, macs3"):
        mp.resolve_peak_env(cfg(tools={"piranha": "Piranha"}))


@pytest.mark.parametrize("peaktool", ["piranha", "macs2", "MACS3", ["macs3"]])
def test_resolve_peak_env_rejects_a_peaktool_it_cannot_use(peaktool):
    """Not a MACS tool, or not a tool of the PEAKS step of this config."""
    with pytest.raises(mu.ConfigError, match="DE.COUNTON is 'peaks' but DE.PEAKTOOL"):
        mp.resolve_peak_env(cfg(tools={"macs3": "macs3", "piranha": "Piranha"}, peaktool=peaktool))


def test_resolve_peak_env_reads_the_resolved_tool_of_a_subconfig():
    """The sub-config of the DE step has no PEAKS section, the tool is written into it."""
    sub = cfg(peaktool="macs3", peaks=False)
    assert mp.resolve_peak_env(sub) == "macs3"


def test_errors_are_config_errors_not_swallowed():
    """check_run logs a plain ValueError and goes on, a ConfigError stops MONSDA."""
    assert issubclass(mu.ConfigError, ValueError)

    @mu.check_run
    def caller():
        return mp.resolve_peak_env(cfg(peaks=False))

    with pytest.raises(mu.ConfigError):
        caller()


# --------------------------------------------------------------------------- #
# Controls of the peak calling are no DE samples
# --------------------------------------------------------------------------- #


def test_controls_excluded_from_de_samples(tmp_path, monkeypatch):
    _fastq(tmp_path, monkeypatch)
    samples = mp.get_samples_postprocess(cfg(), "DE")
    assert sorted(samples) == ["A/ip1", "A/ip2", "B/ip1", "B/ip2"]
    assert "in1" not in [os.path.basename(x) for x in samples]


def test_controls_kept_in_gene_mode(tmp_path, monkeypatch):
    _fastq(tmp_path, monkeypatch)
    for counton in (None, "genes"):
        samples = mp.get_samples_postprocess(cfg(counton=counton), "DE")
        assert sorted(samples) == sorted(f"{c}/{n}" for c in "AB" for n in NAMES)


def test_other_steps_keep_the_controls_in_peak_mode(tmp_path, monkeypatch):
    _fastq(tmp_path, monkeypatch)
    samples = mp.get_samples_postprocess(cfg(), "PEAKS")
    assert sorted(samples) == sorted(f"{c}/{n}" for c in "AB" for n in NAMES)


def test_without_comparable_every_sample_is_a_de_sample(tmp_path, monkeypatch):
    _fastq(tmp_path, monkeypatch)
    samples = mp.get_samples_postprocess(cfg(comparable={}), "DE")
    assert sorted(samples) == sorted(f"{c}/{n}" for c in "AB" for n in NAMES)


def test_de_exclude_still_applies_in_peak_mode(tmp_path, monkeypatch):
    _fastq(tmp_path, monkeypatch)
    config = cfg()
    config["DE"]["EXCLUDE"] = ["ip2"]
    assert sorted(mp.get_samples_postprocess(config, "DE")) == ["A/ip1", "B/ip1"]


def test_control_of_another_condition_is_excluded(tmp_path, monkeypatch):
    """A/in1 is the control of an IP of B and of none of A, it is still no DE sample."""
    _fastq(tmp_path, monkeypatch)
    config = cfg(comparable={"B/ip1": "A/in1", "B/ip2": "B/in1"})
    samples = mp.get_samples_postprocess(config, "DE")
    assert sorted(samples) == ["A/ip1", "A/ip2", "B/ip1", "B/ip2"]


def test_control_from_a_condition_skipped_for_peaks_is_excluded(tmp_path, monkeypatch):
    """B has no entry for the MACS tool: its sample can be a control, the others have no
    filtered BAM and have to be excluded from DE by the user."""
    _fastq(tmp_path, monkeypatch)
    config = cfg(comparable={"A/ip1": "B/in1"})
    del config["PEAKS"]["B"]
    with pytest.raises(mu.ConfigError) as err:
        mp.get_samples_postprocess(config, "DE")
    assert "DE.COUNTON is 'peaks' but" in str(err.value)
    assert "B/ip1" in str(err.value) and "B/ip2" in str(err.value) and "DE.EXCLUDE" in str(err.value)
    assert "B/in1" not in str(err.value) and "A/ip1" not in str(err.value)
    # without the DE entry of B its IPs are still no controls: the condition needs one
    del config["DE"]["B"]
    with pytest.raises(mu.ConfigError, match="condition B has no entry in DE.*B/ip1, B/ip2"):
        mp.get_samples_postprocess(config, "DE")


def test_sample_excluded_from_peaks_cannot_be_a_de_sample(tmp_path, monkeypatch):
    _fastq(tmp_path, monkeypatch)
    config = cfg()
    config["PEAKS"]["EXCLUDE"] = ["ip2"]
    with pytest.raises(mu.ConfigError, match="A/ip2.*B/ip2"):
        mp.get_samples_postprocess(config, "DE")
    config["DE"]["EXCLUDE"] = ["ip2"]
    assert sorted(mp.get_samples_postprocess(config, "DE")) == ["A/ip1", "B/ip1"]


def cfg_nested():
    """Three levels, two branches with a leaf of the same name: P/A/t1 and P/B/t1."""
    config = cfg()
    for key in ("SETTINGS", "MAPPING", "PEAKS", "DE"):
        section = config[key]
        section["P"] = {"A": {"t1": section.pop("A")}, "B": {"t1": section.pop("B")}}
    return config


NESTED_NAMES = {"P/A/t1": NAMES, "P/B/t1": NAMES}


def test_sample_of_a_nested_tree_is_counted_once(tmp_path, monkeypatch):
    """The conditions of such a tree come twice from the key sets of SETTINGS (older than
    DE on peaks and the same for the other steps). In peak mode a sample that is listed
    twice would be two columns of the count table: every replicate counted double."""
    config = cfg_nested()
    assert len(mp.sequencing_keysets(config)) > 2  # the cause, not changed here
    _fastq(tmp_path, monkeypatch, names=NESTED_NAMES)
    expected = ["P/A/t1/ip1", "P/A/t1/ip2", "P/B/t1/ip1", "P/B/t1/ip2"]
    assert mp.get_samples_postprocess(config, "DE") == expected
    assert mp.check_de_peak_samples(config) == expected
    twice = ["A/ip1", "A/ip2", "A/ip1", "B/ip2", "A/ip2"]
    assert mp.de_peak_samples(twice, cfg(), settings=True) == ["A/ip1", "A/ip2", "B/ip2"]
    for tool, (_text, sub) in _generate(config, tmp_path, monkeypatch, names=NESTED_NAMES).items():
        assert sub["SAMPLES"] == expected, tool


# --------------------------------------------------------------------------- #
# Comparisons: only groups with a counted sample
# --------------------------------------------------------------------------- #


def _nocomp(**kwargs):
    config = cfg(**kwargs)
    del config["DE"]["COMPARABLE"]
    return config


def _pairs(compstr):
    return sorted(x.split(":")[0] for x in compstr.split(","))


def test_de_peak_groups_are_the_groups_of_the_given_samples():
    config = cfg()
    assert mp.de_peak_groups(["A/ip1", "A/ip2", "B/ip1"], config) == ["g", "h"]
    assert mp.de_peak_groups(["B/in1", "A/ip2"], config) == ["g", "h_in"]
    assert mp.de_peak_groups([], config) == []


def test_default_comparison_is_built_from_the_counted_groups(tmp_path, monkeypatch):
    """No DE.COMPARABLE: all-vs-all over the groups of the samples that are counted. The
    groups of the controls (g_in, h_in) have no column in the count table."""
    for tool, (_text, sub) in _generate(_nocomp(), tmp_path, monkeypatch).items():
        assert sorted(sub["SAMPLES"]) == ["A/ip1", "A/ip2", "B/ip1", "B/ip2"], tool
        assert mp.comparable_as_string(sub, "DE") == "g-vs-h:g-vs-h,h-vs-g:h-vs-g", tool


def test_default_comparison_leaves_out_groups_of_excluded_samples(tmp_path, monkeypatch):
    config = _nocomp()
    config["SETTINGS"]["A"]["GROUPS"] = ["g", "g2", "g_in"]
    config["SETTINGS"]["B"]["GROUPS"] = ["h", "h2", "h_in"]
    config["DE"]["EXCLUDE"] = ["ip2"]
    for tool, (_text, sub) in _generate(config, tmp_path, monkeypatch).items():
        assert mp.comparable_as_string(sub, "DE") == "g-vs-h:g-vs-h,h-vs-g:h-vs-g", tool


def test_default_comparison_of_the_whole_config_in_peak_mode():
    """Without SAMPLES (not a sub-config) the samples SETTINGS lists are taken."""
    assert mp.comparable_as_string(_nocomp(), "DE") == "g-vs-h:g-vs-h,h-vs-g:h-vs-g"


def test_default_comparison_in_gene_mode_is_unchanged(tmp_path, monkeypatch):
    """Gene mode counts the controls too, all groups of SETTINGS are compared as before."""
    groups = ["g", "g_in", "h", "h_in"]
    expected = sorted(f"{a}-vs-{b}" for a in groups for b in groups if a != b)
    assert _pairs(mp.comparable_as_string(_nocomp(counton=None), "DE")) == expected
    for tool, (_text, sub) in _generate(_nocomp(counton=None), tmp_path, monkeypatch).items():
        assert _pairs(mp.comparable_as_string(sub, "DE")) == expected, tool


def test_explicit_comparison_is_kept(tmp_path, monkeypatch):
    for tool, (_text, sub) in _generate(cfg(), tmp_path, monkeypatch).items():
        assert mp.comparable_as_string(sub, "DE") == "A-vs-B:g-vs-h", tool


@pytest.mark.parametrize("sides", [[["g"], ["g_in"]], [["h_in"], ["h"]], [["g"], ["nogroup"]]])
def test_comparison_with_a_group_without_counted_sample_is_refused(tmp_path, monkeypatch, sides):
    """The R step stops on a group that is no column of the count table, after the mapping,
    the peak calling and the counting. MONSDA says so before it starts."""
    config = cfg()
    config["DE"]["COMPARABLE"] = {"A-vs-B": [["g"], ["h"]], "ip-vs-input": sides}
    bad = [x for side in sides for x in side if x not in ("g", "h")][0]
    # from the config alone, at the start of main
    with pytest.raises(mu.ConfigError) as err:
        mp.check_de_counton(config)
    assert "DE.COUNTON is 'peaks' but" in str(err.value)
    assert "comparison ip-vs-input" in str(err.value) and f"group {bad}" in str(err.value)
    assert "A-vs-B" not in str(err.value)
    # and with the samples found in FASTQ
    _fastq(tmp_path, monkeypatch)
    for check in (mp.check_de_peak_samples, lambda c: mp.get_samples_postprocess(c, "DE")):
        with pytest.raises(mu.ConfigError, match=f"comparison ip-vs-input .*group {bad}"):
            check(config)


def test_comparison_with_the_group_of_an_excluded_sample_is_refused():
    config = cfg()
    config["SETTINGS"]["B"]["GROUPS"] = ["h", "h2", "h_in"]
    config["DE"]["COMPARABLE"] = {"x": [["g"], ["h2"]]}
    assert mp.check_de_counton(config) == "peaks"
    config["DE"]["EXCLUDE"] = ["ip2"]
    with pytest.raises(mu.ConfigError, match="comparison x .*group h2"):
        mp.check_de_counton(config)


def test_comparison_with_a_control_group_is_fine_in_gene_mode(tmp_path, monkeypatch):
    config = cfg(counton=None)
    config["DE"]["COMPARABLE"] = {"ip-vs-input": [["g"], ["g_in"]]}
    assert mp.check_de_counton(config) == "genes"
    _fastq(tmp_path, monkeypatch)
    assert len(mp.get_samples_postprocess(config, "DE")) == 6


def test_one_counted_group_without_comparable_is_refused(tmp_path, monkeypatch):
    """All-vs-all over one group is no comparison, the R step would have nothing to write."""
    config = _nocomp()
    config["SETTINGS"]["B"]["GROUPS"] = ["g", "g", "g_in"]
    with pytest.raises(mu.ConfigError, match="DE.COUNTON is 'peaks' but .*nothing to compare.* g"):
        mp.check_de_counton(config)
    _fastq(tmp_path, monkeypatch)
    with pytest.raises(mu.ConfigError, match="nothing to compare"):
        mp.get_samples_postprocess(config, "DE")
    # gene mode keeps its behaviour
    config["DE"].pop("COUNTON")
    assert mp.check_de_counton(config) == "genes"


def test_unresolved_control_is_left_to_the_sample_check():
    """Controls are resolved with the samples found in FASTQ, as for PEAKS: from the config
    alone a control that does not resolve is no error of this check."""
    config = cfg(comparable={"ip1": "nosuchsample"})
    assert mp.check_de_counton(config) == "peaks"


# --------------------------------------------------------------------------- #
# Conditions without an entry in DE
# --------------------------------------------------------------------------- #


def test_control_only_condition_needs_no_de_entry(tmp_path, monkeypatch):
    """The inputs sit in a condition of their own, without PEAKS and without DE entry: DE is
    generated for the other conditions, the condition of the inputs is left out."""
    config = cfg_inputs()
    assert mp.check_de_counton(config) == "peaks"
    generated = _generate(config, tmp_path, monkeypatch, names=INPUT_NAMES)
    assert sorted(mp.check_de_peak_samples(config)) == ["A/ip1", "A/ip2", "B/ip1", "B/ip2"]
    for tool, (text, sub) in generated.items():
        assert sorted(sub["SAMPLES"]) == ["A/ip1", "A/ip2", "B/ip1", "B/ip2"], tool
        assert sorted(sub["SETTINGS"]) == ["A", "B"], tool
        assert sorted(k for k in sub["DE"] if k in "ABC") == ["A", "B"], tool
        assert "CONTROLSAMPLES" not in sub, tool
        assert "rule featurecount_unique:" in text, tool


def test_control_only_condition_first_in_settings(tmp_path, monkeypatch):
    """header.smk reads the DE entry of the first condition of the sub-config."""
    config = cfg_inputs()
    config["SETTINGS"] = {k: config["SETTINGS"][k] for k in ("C", "A", "B")}
    for tool, (_text, sub) in _generate(config, tmp_path, monkeypatch, names=INPUT_NAMES).items():
        assert list(sub["SETTINGS"]) == ["A", "B"], tool
        first = mu.keysets_from_dict(sub["SETTINGS"], "SAMPLES")[0]
        assert tool in mu.sub_dict(sub["DE"], first), tool


def test_excluded_samples_need_no_de_entry_either(tmp_path, monkeypatch):
    config = cfg_inputs()
    config["SETTINGS"]["C"]["SAMPLES"] = ["in1", "in2", "x1"]
    config["SETTINGS"]["C"]["GROUPS"] = ["c_in", "c_in", "x"]
    config["DE"]["EXCLUDE"] = ["x1"]
    names = dict(INPUT_NAMES, C=["in1", "in2", "x1"])
    assert mp.check_de_counton(config) == "peaks"
    for tool, (_text, sub) in _generate(config, tmp_path, monkeypatch, names=names).items():
        assert sorted(sub["SETTINGS"]) == ["A", "B"], tool


def test_condition_with_counted_samples_needs_a_de_entry(tmp_path, monkeypatch):
    """C/x1 is no control and not excluded: it would be counted, so C needs a DE entry."""
    config = cfg_inputs()
    config["SETTINGS"]["C"]["SAMPLES"] = ["in1", "in2", "x1"]
    config["SETTINGS"]["C"]["GROUPS"] = ["c_in", "c_in", "x"]
    names = dict(INPUT_NAMES, C=["in1", "in2", "x1"])
    with pytest.raises(mu.ConfigError) as err:
        mp.check_de_counton(config)
    assert "DE.COUNTON is 'peaks' but the condition C has no entry in DE" in str(err.value)
    assert "C/x1" in str(err.value) and "C/in1" not in str(err.value)
    assert "DE.EXCLUDE" in str(err.value)
    _fastq(tmp_path, monkeypatch, names=names)
    for check in (mp.check_de_peak_samples, lambda c: mp.get_samples_postprocess(c, "DE")):
        with pytest.raises(mu.ConfigError, match="condition C has no entry in DE.*C/x1"):
            check(config)
    # the conditions DE is generated for are checked the same way
    with pytest.raises(mu.ConfigError, match="condition C has no entry in DE"):
        mp.de_peak_conditions(config, [["A"], ["B"], ["C"]])


def test_de_peak_conditions_keeps_the_conditions_with_an_entry(tmp_path, monkeypatch, caplog):
    config = cfg_inputs()
    _fastq(tmp_path, monkeypatch, names=INPUT_NAMES)
    with caplog.at_level("INFO"):
        assert mp.de_peak_conditions(config, [("C",), ("A",), ("B",)]) == [("A",), ("B",)]
    assert [r for r in caplog.records if "condition C has no entry in DE" in r.getMessage()]
    assert mp.de_peak_conditions(cfg(), [["A"], ["B"]]) == [["A"], ["B"]]


def test_gene_mode_does_not_ask_for_the_peak_conditions(tmp_path, monkeypatch):
    """Only peak mode leaves a condition without DE entry out, gene mode is as on main."""

    def never(*_args, **_kwargs):
        raise AssertionError("de_peak_conditions called in gene mode")

    monkeypatch.setattr(mp, "de_peak_conditions", never)
    assert sorted(_generate(cfg(counton=None), tmp_path, monkeypatch)) == ["deseq2", "edger"]


# --------------------------------------------------------------------------- #
# Keys of the top level of DE
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize(
    "path,where",
    [
        (["A", "deseq2", "OPTIONS", "COUNTON"], "DE.A.deseq2.OPTIONS.COUNTON"),
        (["B", "edger", "COUNTON"], "DE.B.edger.COUNTON"),
        (["A", "COUNTON"], "DE.A.COUNTON"),
        (["A", "PEAKTOOL"], "DE.A.PEAKTOOL"),
    ],
)
@pytest.mark.parametrize("counton", [None, "peaks"])
def test_counton_below_the_top_level_is_refused(path, where, counton):
    """Read by nothing there: DE would count on genes, inputs included, without a message."""
    config = cfg(counton=counton)
    node = config["DE"]
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = "peaks" if path[-1] == "COUNTON" else "macs3"
    with pytest.raises(mu.ConfigError) as err:
        mp.check_de_counton(config)
    assert where in str(err.value) and "would be ignored" in str(err.value)
    assert "DE.COUNTON" in str(err.value) and "DE.PEAKTOOL" in str(err.value)


def test_key_level_check_reads_only_config_keys():
    """A comparison or a cutoff may be named like the keys."""
    config = cfg()
    config["DE"]["COMPARABLE"] = {"COUNTON": [["g"], ["h"]]}
    config["DE"]["CUTOFFS"]["PEAKTOOL"] = "1"
    assert mp.check_de_counton(config) == "peaks"
    # not a step of the run: nothing is checked
    config = cfg(counton=None)
    config["DE"]["A"]["COUNTON"] = "peaks"
    config["WORKFLOWS"] = "MAPPING,PEAKS"
    assert mp.check_de_counton(config) == "genes"


# --------------------------------------------------------------------------- #
# An IP that is the control of another IP
# --------------------------------------------------------------------------- #


def test_ip_used_as_control_is_dropped_with_a_warning(tmp_path, monkeypatch, caplog):
    """ip1 has a control and is the control of ip2: PEAKS does not call it, DE does not count
    it. One comparison loses a replicate, that is worth more than an INFO line."""
    _fastq(tmp_path, monkeypatch)
    config = cfg(comparable={"ip1": "in1", "ip2": "ip1"})
    mp._DE_PEAK_WARNED.clear()
    with caplog.at_level("WARNING"):
        assert sorted(mp.get_samples_postprocess(config, "DE")) == ["A/ip2", "B/ip2"]
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING" and "is the control of" in r.getMessage()]
    assert len(warnings) == 2, warnings
    assert any("A/ip1" in x and "A/ip2" in x and "A/in1" in x for x in warnings)
    assert any("B/ip1" in x and "B/ip2" in x for x in warnings)
    # named once, the samples are asked for several times while DE is generated
    caplog.clear()
    with caplog.at_level("WARNING"):
        mp.get_samples_postprocess(config, "DE")
    assert not [r for r in caplog.records if "is the control of" in r.getMessage()]
    # a plain control gives no warning
    mp._DE_PEAK_WARNED.clear()
    caplog.clear()
    with caplog.at_level("WARNING"):
        mp.get_samples_postprocess(cfg(), "DE")
    assert not [r for r in caplog.records if "is the control of" in r.getMessage()]


# --------------------------------------------------------------------------- #
# Startup validation
# --------------------------------------------------------------------------- #


def test_check_passes_for_a_valid_peak_mode_config():
    assert mp.check_de_counton(cfg()) == "peaks"
    assert mp.check_de_counton(cfg(counton=None)) == "genes"


def test_check_is_skipped_without_de_in_workflows():
    config = cfg(peaks=False)
    config["WORKFLOWS"] = "MAPPING"
    assert mp.check_de_counton(config) == "genes"


def test_postde_rejected_in_peak_mode():
    config = cfg()
    config["DE"]["POSTDE"] = {"enabled": True}
    with pytest.raises(mu.ConfigError) as err:
        mp.check_de_counton(config)
    assert "DE.POSTDE" in str(err.value) and "DE.COUNTON" in str(err.value)
    config["DE"]["POSTDE"] = {"enabled": False}
    assert mp.check_de_counton(config) == "peaks"
    # gene mode with POSTDE is not touched
    config = cfg(counton=None)
    config["DE"]["POSTDE"] = {"enabled": True}
    assert mp.check_de_counton(config) == "genes"


def test_peak_mode_needs_peaks_in_workflows():
    config = cfg()
    config["WORKFLOWS"] = "MAPPING,DE"
    with pytest.raises(mu.ConfigError, match="DE.COUNTON is 'peaks' but PEAKS is not in WORKFLOWS"):
        mp.check_de_counton(config)
    with pytest.raises(mu.ConfigError, match="DE.COUNTON is 'peaks' but"):
        mp.check_de_counton(cfg(peaks=False))


def test_peak_mode_needs_peaks_before_de():
    """The steps run in the order of WORKFLOWS, DE reads the files of the PEAKS run."""
    config = cfg()
    config["WORKFLOWS"] = "MAPPING,DE,PEAKS"
    with pytest.raises(mu.ConfigError, match="before DE in WORKFLOWS"):
        mp.check_de_counton(config)


def test_peak_mode_needs_a_macs_tool():
    with pytest.raises(mu.ConfigError, match="DE.COUNTON is 'peaks' but"):
        mp.check_de_counton(cfg(tools={"piranha": "Piranha"}))
    with pytest.raises(mu.ConfigError, match="DE.PEAKTOOL"):
        mp.check_de_counton(cfg(tools={"macs2": "macs2", "macs3": "macs3"}))


def test_peak_mode_needs_featurecounts():
    config = cfg()
    config["DE"]["B"]["edger"]["OPTIONS"]["COUNTTOOL"] = "oarfish"
    with pytest.raises(mu.ConfigError, match="DE.COUNTON is 'peaks' but .*COUNTTOOL.*oarfish"):
        mp.check_de_counton(config)
    config["DE"]["B"]["edger"]["OPTIONS"]["COUNTTOOL"] = "featureCounts"
    assert mp.check_de_counton(config) == "peaks"


def test_malformed_counton_is_rejected_at_startup():
    with pytest.raises(mu.ConfigError, match="DE.COUNTON"):
        mp.check_de_counton(cfg(counton="peak"))


def test_startup_check_is_the_same_for_nextflow():
    """Peak mode runs with both engines, the check does not know which one runs."""
    import inspect

    import MONSDA.RunMONSDA as mr

    assert list(inspect.signature(mp.check_de_counton).parameters) == ["config"]
    main = inspect.getsource(mr.main)
    call = main.index("mp.check_de_counton(config)")
    assert main.count("check_de_counton") == 1
    assert call < main.index("run_snakemake(") and call < main.index("run_nextflow(")


def test_samples_are_checked_before_any_step_runs(tmp_path, monkeypatch):
    """DE is generated last: a DE sample without called peaks is found once the FASTQ files
    are in place, not after the mapping and the peak calling."""
    _fastq(tmp_path, monkeypatch)
    assert sorted(mp.check_de_peak_samples(cfg())) == ["A/ip1", "A/ip2", "B/ip1", "B/ip2"]
    config = cfg()
    config["PEAKS"]["EXCLUDE"] = ["ip2"]
    with pytest.raises(mu.ConfigError, match="DE.COUNTON is 'peaks' but no peaks are called.*A/ip2.*B/ip2"):
        mp.check_de_peak_samples(config)
    config["DE"]["EXCLUDE"] = ["ip2"]
    assert sorted(mp.check_de_peak_samples(config)) == ["A/ip1", "B/ip1"]
    # same samples as the DE step gets when it is generated
    assert sorted(mp.check_de_peak_samples(config)) == sorted(mp.get_samples_postprocess(config, "DE"))
    # a condition without an entry in DE is no DE condition
    config = cfg()
    config["PEAKS"]["EXCLUDE"] = ["ip2"]
    del config["DE"]["B"]
    with pytest.raises(mu.ConfigError) as err:
        mp.check_de_peak_samples(config)
    assert "A/ip2" in str(err.value) and "B/ip2" not in str(err.value)
    # gene mode has nothing to check
    config = cfg(counton=None)
    config["PEAKS"]["EXCLUDE"] = ["ip2"]
    assert mp.check_de_peak_samples(config) == []


def test_sample_check_waits_for_the_fastq_files(tmp_path, monkeypatch):
    """FETCH, BASECALL and DEMUX write the FASTQ files: without them there is no sample yet."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    monkeypatch.chdir(tmp_path)
    config = cfg()
    config["PEAKS"]["EXCLUDE"] = ["ip2"]
    assert mp.check_de_peak_samples(config) == []
    # FASTQ files that match no sample are reported by the sample check of the run
    (tmp_path / "FASTQ" / "A").mkdir(parents=True)
    (tmp_path / "FASTQ" / "A" / "other.fastq.gz").touch()
    assert mp.check_de_peak_samples(config) == []


def test_run_stops_at_startup_for_a_de_sample_without_peaks(tmp_path, monkeypatch):
    import inspect

    import MONSDA.RunMONSDA as mr

    _fastq(tmp_path, monkeypatch)
    assert mr._check_de_peak_samples(cfg(), ["PEAKS", "DE"]) is None
    config = cfg()
    config["PEAKS"]["EXCLUDE"] = ["ip2"]
    with pytest.raises(SystemExit) as err:
        mr._check_de_peak_samples(config, ["PEAKS", "DE"])
    assert str(err.value).startswith("DE config invalid: DE.COUNTON is 'peaks' but no peaks are called")
    # not a step of this run, and nothing to check without FASTQ files
    assert mr._check_de_peak_samples(config, ["PEAKS"]) is None
    assert mr._check_de_peak_samples(config, None) is None
    empty = tmp_path / "empty"
    empty.mkdir()
    monkeypatch.chdir(empty)
    assert mr._check_de_peak_samples(config, ["PEAKS", "DE"]) is None
    # called once the samples are known (the downloads run before that) and before the
    # preprocessing, the mapping and the postprocessing steps are generated and run
    # with both engines
    for run, prefix in ((mr.run_snakemake, "mw."), (mr.run_nextflow, "mw.nf_")):
        source = inspect.getsource(run)
        assert source.count("_check_de_peak_samples(config, postprocess)") == 1, prefix
        call = source.index("_check_de_peak_samples(config, postprocess)")
        assert source.index("SAMPLES = mp.get_samples(config)") < call, prefix
        for later in ("STARTING PREPROCESSING", prefix + "make_sub(", prefix + "make_post("):
            assert call < source.index(later), later
    # and the checks that need no sample at the start of main
    main = inspect.getsource(mr.main)
    assert "mp.check_de_counton(config)" in main


# --------------------------------------------------------------------------- #
# Sub-config and generated workflow of the DE step
# --------------------------------------------------------------------------- #


def _generate(config, tmp_path, monkeypatch, names=None):
    """Generate the Snakemake sub-workflows of DE, returns {tool: (text, sub-config)}."""
    _fastq(tmp_path, monkeypatch, names=names)
    # the templates of the checkout or of the installed package, whichever the tests run against
    monkeypatch.setattr(mw, "workflowpath", str(REPO / "workflows"))
    monkeypatch.setattr(mw, "envpath", str(REPO / "envs") + os.sep)
    conditions = mp.get_conditions(config)
    _pre, sub, _post = mw.get_processes(config)
    combos = mw.get_combo(sub, config, conditions)
    samples = mp.get_samples_postprocess(config, "DE")
    mp.create_skeleton("SubSnakes", None)
    jobs = mw.make_post("DE", config, samples, conditions, "SubSnakes", "INFO", combinations=combos)
    assert jobs and len(jobs) == 2, jobs
    ret = {}
    for smko, confo in jobs:
        tool = "deseq2" if "_DE_deseq2_" in os.path.basename(smko) else "edger"
        ret[tool] = (Path(smko).read_text(), json.loads(Path(confo).read_text()))
    assert sorted(ret) == ["deseq2", "edger"]
    return ret


def test_de_subconfig_carries_the_mode_and_the_peak_tool(tmp_path, monkeypatch):
    for tool, (text, sub) in _generate(cfg(), tmp_path, monkeypatch).items():
        assert sub["DE"]["COUNTON"] == "peaks", tool
        assert sub["DE"]["PEAKTOOL"] == "macs3", tool
        assert sorted(sub["SAMPLES"]) == ["A/ip1", "A/ip2", "B/ip1", "B/ip2"], tool
        # what the template reads works on the sub-config alone
        assert mp.de_counton(sub) == "peaks"
        assert mp.resolve_peak_env(sub) == "macs3"
        assert mp.samplecond(sub["SAMPLES"], sub) == sub["SAMPLES"]
        # header.smk takes a PEAKS section for a peak calling workflow
        assert "PEAKS" not in sub and "PEAKSENV" not in sub
        assert "DEONPEAKS = de_counton(config) == 'peaks'" in text
        assert "scombo = 'star'" in text


def test_de_subconfig_carries_the_chosen_peak_tool(tmp_path, monkeypatch):
    config = cfg(tools={"macs2": "macs2", "macs3": "macs3"}, peaktool="macs2")
    for tool, (_text, sub) in _generate(config, tmp_path, monkeypatch).items():
        assert sub["DE"]["PEAKTOOL"] == "macs2", tool


def test_de_subconfig_in_gene_mode_is_unchanged(tmp_path, monkeypatch):
    config = cfg(counton=None)
    config["PEAKS"]["SEQUENCING"] = "paired"
    for tool, (_text, sub) in _generate(config, tmp_path, monkeypatch).items():
        assert "COUNTON" not in sub["DE"] and "PEAKTOOL" not in sub["DE"], tool
        assert "PEAKS_SEQUENCING" not in sub, tool
        assert "EXCLUDE" not in sub["DE"], tool
        assert sorted(sub["SAMPLES"]) == sorted(f"{c}/{n}" for c in "AB" for n in NAMES), tool
        assert mp.de_counton(sub) == "genes"


# The filtered BAMs are files of the PEAKS run: single-end or paired-end is what PEAKS
# resolved for the sample (tool, condition, step level of PEAKS, then MAPPING, then SETTINGS).


def _layouts(sub):
    return {x: mp.peak_sequencing(x, sub, sub["DE"]["PEAKTOOL"]) for x in sorted(sub["SAMPLES"])}


def test_de_subconfig_without_peaks_sequencing_takes_settings(tmp_path, monkeypatch):
    for tool, (_text, sub) in _generate(cfg(), tmp_path, monkeypatch).items():
        assert "PEAKS_SEQUENCING" not in sub, tool
        assert set(_layouts(sub).values()) == {"single"}, tool


@pytest.mark.parametrize("level", ["step", "condition", "tool"])
def test_de_subconfig_carries_the_layout_of_the_peaks_run(tmp_path, monkeypatch, level):
    """SEQUENCING paired only below PEAKS, SETTINGS says single: the BAMs DE counts in are
    paired-end. Nothing is set under DE."""
    config = cfg()
    if level == "step":
        config["PEAKS"]["SEQUENCING"] = "paired"
    for cond in "AB":
        if level == "condition":
            config["PEAKS"][cond]["SEQUENCING"] = "paired"
        elif level == "tool":
            config["PEAKS"][cond]["macs3"]["SEQUENCING"] = "paired,fr"
    for tool, (_text, sub) in _generate(config, tmp_path, monkeypatch).items():
        value = "paired,fr" if level == "tool" else "paired"
        assert sub["PEAKS_SEQUENCING"] == {"A": value, "B": value}, tool
        assert set(_layouts(sub).values()) == {"paired"}, tool
        # as PEAKS reads it from the whole config
        assert _layouts(sub) == {x: mp.peak_sequencing(x, config, "macs3", mapper="star") for x in sub["SAMPLES"]}
        assert "PEAKS" not in sub, tool


def test_de_subconfig_carries_the_layout_per_condition(tmp_path, monkeypatch):
    """One PEAKS run can hold single-end and paired-end conditions."""
    config = cfg()
    config["PEAKS"]["SEQUENCING"] = "single"
    config["PEAKS"]["B"]["macs3"]["SEQUENCING"] = "paired"
    for tool, (_text, sub) in _generate(config, tmp_path, monkeypatch).items():
        assert sub["PEAKS_SEQUENCING"] == {"A": "single", "B": "paired"}, tool
        assert _layouts(sub) == {"A/ip1": "single", "A/ip2": "single", "B/ip1": "paired", "B/ip2": "paired"}, tool


def test_layout_of_the_chosen_peak_tool_is_carried(tmp_path, monkeypatch):
    config = cfg(tools={"macs2": "macs2", "macs3": "macs3"}, peaktool="macs2")
    for cond in "AB":
        config["PEAKS"][cond]["macs2"]["SEQUENCING"] = "paired"
    for tool, (_text, sub) in _generate(config, tmp_path, monkeypatch).items():
        assert set(_layouts(sub).values()) == {"paired"}, tool
    config["DE"]["PEAKTOOL"] = "macs3"
    for tool, (_text, sub) in _generate(config, tmp_path / "macs3", monkeypatch).items():
        assert "PEAKS_SEQUENCING" not in sub, tool
        assert set(_layouts(sub).values()) == {"single"}, tool


def test_de_sequencing_does_not_decide_the_layout_of_the_peak_bams(tmp_path, monkeypatch):
    """SEQUENCING of DE is the layout of the DE step in gene mode. In peak mode the BAMs
    come from PEAKS, a value under DE must not make featureCounts read them differently."""
    config = cfg()
    config["DE"]["SEQUENCING"] = "paired"
    for tool, (_text, sub) in _generate(config, tmp_path, monkeypatch).items():
        assert set(_layouts(sub).values()) == {"single"}, tool


def test_layout_of_the_mapping_step_is_the_fallback(tmp_path, monkeypatch):
    config = cfg()
    for cond in "AB":
        config["MAPPING"][cond]["star"]["SEQUENCING"] = "paired"
    for tool, (_text, sub) in _generate(config, tmp_path, monkeypatch).items():
        assert "PEAKS_SEQUENCING" not in sub, tool
        assert set(_layouts(sub).values()) == {"paired"}, tool


# --------------------------------------------------------------------------- #
# The templates
# --------------------------------------------------------------------------- #


def _template(name):
    return (REPO / "workflows" / name).read_text()


def _rule(text, name):
    """Text of a rule up to the next rule of the template."""
    body = text.split(f"rule {name}:")[1]
    return body.split("\nrule ")[0].split("\nif ")[0].split("\nelse:")[0]


@pytest.mark.parametrize("name", DE_TEMPLATES)
def test_templates_read_the_files_of_the_peaks_run(name):
    text = _template(name)
    assert "from MONSDA.Params import de_counton, resolve_peak_env, peak_sequencing, de_peak_guard, without_excluded\n" in text
    head = text.split("rule themall:")[0]
    assert "resolve_peak_env(config)" in head
    assert '"/CONSENSUS/consensus_"+DEPEAKTYPE+".saf"' in head
    assert '"/CONSENSUS/consensus_"+DEPEAKTYPE+".gtf.gz"' in head
    assert '"/FILTERED/{file}_mapped_"+DEPEAKTYPE+".bam"' in head
    assert "DEPEAKTYPE = 'sorted_unique_dedup' if usededup else 'sorted_unique'" in head
    # the controls are left out through SAMPLES of the sub-config, the samples of DE.EXCLUDE
    # are taken out in both modes
    assert (
        "DESAMPLES = without_excluded(samplecond(config['SAMPLES'] if DEONPEAKS else SAMPLES, config), config, 'DE')\n"
    ) in head
    # without COMPARABLE the groups of the counted samples are compared
    assert "comparison = comparable_as_string(config, 'DE', DESAMPLES)\n" in head
    assert "file=DESAMPLES)" in _rule(text, "prepare_count_table")
    # the generator drops everything after two slashes outside of a string
    assert not [x for x in text.splitlines() if x.lstrip().startswith("#") and "//" in x]


@pytest.mark.parametrize("name", DE_TEMPLATES)
def test_templates_count_on_the_saf_in_one_rule(name):
    """One featureCounts rule for both modes, tests/test_Workflows.py pins the number of
    its paired-end switches."""
    text = _template(name)
    tool = name.split("_")[0]
    assert text.count("-F SAF") == 1
    fc = _rule(text, "featurecount_unique")
    assert "reads = DEPEAKBAM if DEONPEAKS else " in fc
    assert "anno  = DEPEAKSAF if DEONPEAKS else rules.decompress_annotation.output.anno" in fc
    # SAF and no strand come as one argument after the QUANT options, the last -s counts
    assert "stranded = lambda x: '-s 0 -F SAF' if DEONPEAKS else '-s 1' if DE_STRANDED == 'fr' else '-s 2' if DE_STRANDED == 'rf' else ''" in fc
    # single-end or paired-end: what PEAKS resolved for the sample, the step value in gene mode
    assert (
        "paired   = lambda wildcards: '-p --countReadPairs' if (peak_sequencing(wildcards.file, config, DEPEAKTOOL)"
        " if DEONPEAKS else DE_PAIRED) == 'paired' else ''"
    ) in fc
    assert "DEPEAKTOOL = resolve_peak_env(config)" in text.split("rule themall:")[0]
    # the checks of peak mode run before the call and are no part of the gene mode command
    assert (
        "peakcheck = lambda wildcards, input, threads: de_peak_guard(input.anno, input.reads, "
        "DECOUNTLOG.format(combo=wildcards.combo, file=wildcards.file), threads, wildcards.file) if DEONPEAKS else ''"
    ) in fc
    assert f'DECOUNTLOG = "LOGS/{{combo}}/{{file}}/DE/{tool}/featurecounts_{tool}_unique.log"\n' in text
    assert "log:    DECOUNTLOG\n" in fc
    shell = _shell(name)
    assert shell.startswith(
        "mkdir -p $(dirname {params.prefix}); {params.peakcheck}{params.countb} -T {threads} {params.cpara} "
        "{params.paired} {params.stranded} -a {input.anno} -o {output.tmp} {input.reads} 2> {log} && "
    )
    assert "if [[" not in shell and "consensus peak set" not in text
    # the annotation is not decompressed in peak mode
    assert "if not DEONPEAKS:\n    rule decompress_annotation:" in text


@pytest.mark.parametrize("name", DE_TEMPLATES)
def test_templates_read_the_tool_options_of_a_de_sample(name):
    """SAMPLES of the header can start with a sample that is not counted (a control in a
    condition with a DE entry). COUNTTOOL, the spike-in switch and the options of the R
    call are read for the first DE sample, which is the same sample in gene mode."""
    text = _template(name)
    assert "samplecond(SAMPLES, config)[0]" not in text
    assert text.count('tool_params(DESAMPLES[0], None, config, "DE", DEENV.split(\'_\')[0])') == 3
    head = text.split("rule themall:")[0]
    assert head.index("DESAMPLES = without_excluded(samplecond(") < head.index("COUNTTOOL = tool_params(DESAMPLES[0]")


@pytest.mark.parametrize("name,rule", [("deseq2_DE.smk", "run_deseq2"), ("edger_DE.smk", "run_edger")])
def test_templates_pass_the_consensus_gtf_to_r(name, rule):
    body = _rule(_template(name), rule)
    assert "pgtf = DEPEAKGTF if DEONPEAKS else []" in body
    assert "ref = os.path.abspath(DEPEAKGTF) if DEONPEAKS else ANNOTATION," in body
    assert "{params.ref}" in body.split("shell:")[1]


# --------------------------------------------------------------------------- #
# The shell of featurecount_unique
# --------------------------------------------------------------------------- #

# as featureCounts: the table goes to -o, its summary next to it, stderr is the log
FAKE_FC = r"""#!/usr/bin/env bash
echo "featureCounts $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do
    case "$1" in
        -a) anno=$2; shift 2 ;;
        -o) out=$2; shift 2 ;;
        *) shift ;;
    esac
done
echo "fake featureCounts" >&2
{
    printf '# Program:featureCounts\n'
    printf 'Geneid\tChr\tStart\tEnd\tStrand\tLength\treads.bam\n'
    tail -n +2 "$anno" | awk 'BEGIN{OFS="\t"} NF {print $1, $2, $3, $4, $5, $4-$3+1, NR}'
} > "$out"
printf 'Status\treads.bam\nAssigned\t3\n' > "$out.summary"
"""

# as samtools view -c: the number of reads, here taken from the environment
FAKE_SAMTOOLS = r"""#!/usr/bin/env bash
echo "samtools $*" >> "$FAKE_CALLS"
if [[ -n "${FAKE_SAMTOOLS_FAIL:-}" ]]; then
    echo "[E::hts_open_format] fake samtools cannot read the file" >&2
    exit 1
fi
echo "${FAKE_READS:-7}"
"""

SAF = "PEAKS/map/macs3/CONSENSUS/consensus_sorted_unique.saf"
BAM = "PEAKS/map/macs3/FILTERED/A/ip1_mapped_sorted_unique.bam"
PREFIX = "DE/map/deseq2/Featurecounts/A/ip1"
CTS = PREFIX + "_mapped_sorted_unique.counts.gz"
LOG = "LOGS/map/deseq2/A/ip1/DE/deseq2/featurecounts_unique.log"
SAF_HEADER = "GeneID\tChr\tStart\tEnd\tStrand\n"
EMPTY = "ERROR: consensus peak set is empty, nothing to count"
NOREADS = f"ERROR: no reads in {BAM}, list the sample A/ip1 in DE.EXCLUDE"


def _shell(name):
    """The shell of the featureCounts rule: the string literal that follows its 'shell:'."""
    line = _rule(_template(name), "featurecount_unique").split("shell:")[1].splitlines()[0]
    return ast.literal_eval(line.strip())


def _count(tmp_path, name, saf, peakmode=True, cpara="-O", paired="", reads="7", samtools_fails=False):
    """Run the shell in tmp_path, returns (process, list of the featureCounts calls).

    The checks of peak mode are the text of de_peak_guard, as the rule gets it in its param.
    """
    bindir = tmp_path / "bin"
    bindir.mkdir(exist_ok=True)
    for tool, script in (("featureCounts", FAKE_FC), ("samtools", FAKE_SAMTOOLS)):
        (bindir / tool).write_text(script)
        (bindir / tool).chmod(0o755)
    for path in (SAF, BAM, CTS, LOG):
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
    (tmp_path / "TMP").mkdir(exist_ok=True)
    (tmp_path / SAF).write_text(saf)
    (tmp_path / BAM).touch()
    cmd = smk_utils.format(
        _shell(name),
        input=SimpleNamespace(reads=BAM, anno=SAF),
        output=SimpleNamespace(
            tmp=PREFIX + "_tmp.counts", tmph=PREFIX + "_tmp.head.gz", tmpc=PREFIX + "_tmp.count.gz", cts=CTS),
        params=SimpleNamespace(
            countb="featureCounts", cpara=cpara, paired=paired, stranded="-s 0 -F SAF" if peakmode else "",
            peakcheck=mp.de_peak_guard(SAF, BAM, LOG, 2, "A/ip1") if peakmode else "", sortmem=1, prefix=PREFIX),
        log=LOG,
        threads=1,
    )
    calls = tmp_path / "calls.txt"
    runenv = dict(os.environ, FAKE_CALLS=str(calls), FAKE_READS=reads)
    if samtools_fails:
        runenv["FAKE_SAMTOOLS_FAIL"] = "1"
    runenv["PATH"] = str(bindir) + os.pathsep + runenv["PATH"]
    # Snakemake runs the shell of a rule in bash strict mode
    proc = subprocess.run(
        ["bash", "-c", "set -euo pipefail; " + cmd], cwd=tmp_path, env=runenv, capture_output=True, text=True,
        timeout=60)
    proc.cmd = cmd
    proc.tools = calls.read_text().splitlines() if calls.exists() else []
    return proc, [x for x in proc.tools if x.startswith("featureCounts ")]


@pytest.mark.parametrize("name", DE_TEMPLATES)
def test_shell_counts_on_the_saf(tmp_path, name):
    saf = SAF_HEADER + "peak_000001\tchr1\t11\t60\t+\npeak_000002\tchr1\t101\t250\t+\n"
    proc, calls = _count(tmp_path, name, saf, cpara="-O -s 1", paired="-p --countReadPairs")
    assert proc.returncode == 0, proc.stderr
    assert len(calls) == 1
    args = calls[0].split()
    assert args[args.index("-F") + 1] == "SAF"
    assert args[args.index("-a") + 1] == SAF
    assert args[-1] == BAM
    assert "-p" in args and "--countReadPairs" in args
    # -s 0 comes after the options of the user, the last one counts
    assert [args[i + 1] for i, x in enumerate(args) if x == "-s"] == ["1", "0"]
    with gzip.open(tmp_path / CTS, "rt") as fh:
        rows = fh.read().splitlines()
    assert rows[1].split("\t")[0] == "Geneid"
    assert [x.split("\t")[0] for x in rows[2:]] == ["peak_000001", "peak_000002"]
    assert (tmp_path / (CTS + ".summary")).is_file()
    assert EMPTY not in (tmp_path / LOG).read_text()
    # the reads of the BAM were counted before, with the threads of the rule
    assert proc.tools[0] == f"samtools view -c -@ 2 {BAM}"


@pytest.mark.parametrize("name", DE_TEMPLATES)
@pytest.mark.parametrize("saf", [SAF_HEADER, "", SAF_HEADER + "\n"], ids=["header", "nothing", "blank"])
def test_shell_stops_on_an_empty_consensus_set(tmp_path, name, saf):
    """featureCounts exits 255 on a SAF without a peak, the rule says why before it runs."""
    proc, calls = _count(tmp_path, name, saf)
    assert proc.returncode == 1
    assert calls == []
    assert EMPTY in proc.stderr
    assert (tmp_path / LOG).read_text().strip() == EMPTY
    assert not (tmp_path / CTS).exists()


@pytest.mark.parametrize("name", DE_TEMPLATES)
def test_shell_stops_on_a_bam_without_reads(tmp_path, name):
    """A filtered BAM without reads: featureCounts stops for paired-end reads with a message
    about the library type, for single-end reads the R step fails on a column of zeros."""
    saf = SAF_HEADER + "peak_000001\tchr1\t11\t60\t+\n"
    for paired in ("", "-p --countReadPairs"):
        proc, calls = _count(tmp_path, name, saf, paired=paired, reads="0")
        assert proc.returncode == 1
        assert calls == []
        assert NOREADS in proc.stderr
        assert (tmp_path / LOG).read_text().strip() == NOREADS
        assert not (tmp_path / CTS).exists()


@pytest.mark.parametrize("name", DE_TEMPLATES)
def test_shell_fails_if_the_reads_cannot_be_counted(tmp_path, name):
    """A BAM samtools cannot read is not reported as a BAM without reads."""
    saf = SAF_HEADER + "peak_000001\tchr1\t11\t60\t+\n"
    proc, calls = _count(tmp_path, name, saf, samtools_fails=True)
    assert proc.returncode != 0
    assert calls == []
    assert NOREADS not in proc.stderr
    assert "fake samtools cannot read the file" in (tmp_path / LOG).read_text()


def test_guard_names_its_files():
    guard = mp.de_peak_guard("P/c.saf", "P/F/a_mapped_sorted_unique.bam", "LOGS/x.log", 4)
    assert guard.endswith("; ") and "{" not in guard
    assert "P/c.saf" in guard and "samtools view -c -@ 4 P/F/a_mapped_sorted_unique.bam" in guard
    assert guard.index(EMPTY) < guard.index("samtools view")
    assert guard.count("LOGS/x.log") == 3
    # the sample is named as DE.EXCLUDE takes it, with its condition path
    assert "list the sample in DE.EXCLUDE" in guard
    named = mp.de_peak_guard("P/c.saf", "P/F/X/a_mapped_sorted_unique.bam", "LOGS/x.log", 4, "X/a")
    assert "no reads in P/F/X/a_mapped_sorted_unique.bam, list the sample X/a in DE.EXCLUDE" in named
    assert named.replace(" X/a in DE.EXCLUDE", " in DE.EXCLUDE").replace("P/F/X/a_", "P/F/a_") == guard


@pytest.mark.parametrize("name", DE_TEMPLATES)
def test_shell_in_gene_mode_has_no_peak_arguments(tmp_path, name):
    """The guard reads the annotation only in peak mode, a GTF is no SAF."""
    gtf = 'chr1\tx\texon\t11\t60\t.\t+\t.\tgene_id "g1";\n'
    proc, calls = _count(tmp_path, name, gtf, peakmode=False, cpara="-t exon -g gene_id")
    assert proc.returncode == 0, proc.stderr
    assert len(calls) == 1
    args = calls[0].split()
    assert "-F" not in args and "SAF" not in args and "-s" not in args
    assert EMPTY not in proc.stderr
    # the command is the one of gene mode alone: no check of peak mode, no samtools call
    assert proc.cmd.startswith(f"mkdir -p $(dirname {PREFIX}); featureCounts -T 1 -t exon -g gene_id   -a {SAF} -o ")
    assert "if [[" not in proc.cmd and proc.tools == calls


# --------------------------------------------------------------------------- #
# DE.EXCLUDE: the name of a sample or the name with its condition path, in both modes
# --------------------------------------------------------------------------- #

ALL = sorted(f"{c}/{n}" for c in "AB" for n in NAMES)


def _header_samples(sub):
    """DESAMPLES as the DE templates build it in gene mode: the samples the header finds
    for the SETTINGS of the sub-config, without those of DE.EXCLUDE."""
    return mp.without_excluded(mp.samplecond(mp.sampleslong(sub), sub), sub, "DE")


@pytest.mark.parametrize("counton", [None, "peaks"])
def test_de_exclude_takes_the_condition_path(tmp_path, monkeypatch, counton):
    """A and B both hold a sample ip2. An entry with the condition path takes out one of
    them, the bare name both, as before."""
    _fastq(tmp_path, monkeypatch)
    counted = [x for x in ALL if counton is None or not x.endswith("in1")]
    config = cfg(counton=counton)
    assert sorted(mp.get_samples_postprocess(config, "DE")) == counted
    config["DE"]["EXCLUDE"] = ["B/ip2"]
    assert sorted(mp.get_samples_postprocess(config, "DE")) == [x for x in counted if x != "B/ip2"]
    assert sorted(mp.get_condition_samples(config, [("A",), ("B",)], "DE")) == [x for x in ALL if x != "B/ip2"]
    assert sorted(mp._de_settings_samples(config)) == [x for x in ALL if x != "B/ip2"]
    config["DE"]["EXCLUDE"] = ["ip2"]
    assert sorted(mp.get_samples_postprocess(config, "DE")) == [x for x in counted if not x.endswith("ip2")]
    # both forms in one list; in1 is the control of ip1 in PEAKS whatever DE excludes
    config["DE"]["EXCLUDE"] = ["A/ip2", "in1"]
    assert sorted(mp.get_samples_postprocess(config, "DE")) == ["A/ip1", "B/ip1", "B/ip2"]


def test_without_excluded_is_the_one_rule_of_every_step():
    config = cfg()
    samples = ["A/ip1", "A/ip2", "B/ip1", "B/ip2"]
    assert mp.without_excluded(samples, config, "DE") == samples
    for empty in ([], None, ""):
        config["DE"]["EXCLUDE"] = empty
        assert mp.without_excluded(samples, config, "DE") == samples
    config["DE"]["EXCLUDE"] = ["B/ip2"]
    assert mp.without_excluded(samples, config, "DE") == ["A/ip1", "A/ip2", "B/ip1"]
    assert mp.without_excluded(samples, config, "PEAKS") == samples
    config["DE"]["EXCLUDE"] = ["ip2", "A/ip1"]
    assert mp.without_excluded(samples, config, "DE") == ["B/ip1"]
    # neither a part of a name nor a part of a path is an entry
    config["DE"]["EXCLUDE"] = ["ip", "p2", "/ip2", "ip2/", "B", "A/", "B/ip", "A/ip2/"]
    assert mp.without_excluded(samples, config, "DE") == samples
    # PEAKS reads its own list by the same rule
    config["PEAKS"]["EXCLUDE"] = ["A/ip2", "ip1"]
    assert mp.without_excluded(samples, config, "PEAKS") == ["B/ip2"]
    assert mp.without_excluded(samples, config, "MAPPING") == samples
    assert mp.without_excluded(samples, config, "NOSTEP") == samples


def test_de_exclude_follows_a_peaks_exclude_with_the_condition_path(tmp_path, monkeypatch):
    """PEAKS.EXCLUDE takes B/ip2 out of the peak calling. The message of DE names the sample
    with its path, and that entry in DE.EXCLUDE takes exactly this sample out of DE: A/ip2 is
    called and stays a DE sample."""
    _fastq(tmp_path, monkeypatch)
    config = cfg()
    config["PEAKS"]["EXCLUDE"] = ["B/ip2"]
    with pytest.raises(mu.ConfigError) as err:
        mp.get_samples_postprocess(config, "DE")
    assert "DE sample(s) B/ip2 (" in str(err.value) and "Please list them in DE.EXCLUDE" in str(err.value)
    config["DE"]["EXCLUDE"] = ["B/ip2"]
    assert mp.check_de_counton(config) == "peaks"
    assert sorted(mp.check_de_peak_samples(config)) == ["A/ip1", "A/ip2", "B/ip1"]
    assert sorted(mp.get_samples_postprocess(config, "DE")) == ["A/ip1", "A/ip2", "B/ip1"]
    for tool, (_text, sub) in _generate(config, tmp_path, monkeypatch).items():
        assert sorted(sub["SAMPLES"]) == ["A/ip1", "A/ip2", "B/ip1"], tool
        assert sub["DE"]["EXCLUDE"] == ["B/ip2"], tool


def test_condition_without_de_entry_takes_the_named_form(tmp_path, monkeypatch):
    """The message for a condition without DE entry names its samples with their path, the
    same entry in DE.EXCLUDE is accepted."""
    config = cfg_inputs()
    config["SETTINGS"]["C"]["SAMPLES"] = ["in1", "in2", "x1"]
    config["SETTINGS"]["C"]["GROUPS"] = ["c_in", "c_in", "x"]
    with pytest.raises(mu.ConfigError, match="C/x1 .*list the samples in DE.EXCLUDE"):
        mp.check_de_counton(config)
    config["DE"]["EXCLUDE"] = ["C/x1"]
    assert mp.check_de_counton(config) == "peaks"


@pytest.mark.parametrize("exclude,gone", [(["B/ip2"], ["B/ip2"]), (["ip2"], ["A/ip2", "B/ip2"]), (["A/in1", "ip2"], ["A/in1", "A/ip2", "B/ip2"])])
def test_gene_mode_counts_without_the_excluded_samples(tmp_path, monkeypatch, exclude, gone):
    """Gene mode took SAMPLES of the header, which reads SETTINGS: DE.EXCLUDE changed nothing.
    The list reaches the sub-config and the templates take its samples out."""
    config = cfg(counton=None)
    config["DE"]["EXCLUDE"] = exclude
    left = [x for x in ALL if x not in gone]
    for tool, (text, sub) in _generate(config, tmp_path, monkeypatch).items():
        assert sub["DE"]["EXCLUDE"] == exclude, tool
        assert sorted(sub["SAMPLES"]) == left, tool
        # the header still finds every sample of SETTINGS, the template takes the list out
        assert sorted(mp.samplecond(mp.sampleslong(sub), sub)) == ALL, tool
        assert sorted(_header_samples(sub)) == left, tool
        assert "DESAMPLES = without_excluded(samplecond(config['SAMPLES'] if DEONPEAKS else SAMPLES, config), config, 'DE')" in text


def test_gene_mode_without_exclude_counts_the_samples_of_the_header(tmp_path, monkeypatch):
    """No DE.EXCLUDE, or an empty one: same samples in the same order as before."""
    for exclude in (None, []):
        config = cfg(counton=None)
        if exclude is not None:
            config["DE"]["EXCLUDE"] = exclude
        for tool, (_text, sub) in _generate(config, tmp_path / str(exclude), monkeypatch).items():
            assert "EXCLUDE" not in sub["DE"], tool
            assert _header_samples(sub) == mp.samplecond(mp.sampleslong(sub), sub), tool


def test_gene_mode_default_comparison_leaves_out_groups_without_sample(tmp_path, monkeypatch):
    """No DE.COMPARABLE: all against all. A group whose samples are all excluded has no
    column in the count table, R stops on it."""
    config = _nocomp(counton=None)
    config["SETTINGS"]["A"]["GROUPS"] = ["g", "g2", "g_in"]
    config["DE"]["EXCLUDE"] = ["A/ip2", "in1"]
    for tool, (_text, sub) in _generate(config, tmp_path, monkeypatch).items():
        samples = _header_samples(sub)
        assert sorted(samples) == ["A/ip1", "B/ip1", "B/ip2"], tool
        assert mp.comparable_as_string(sub, "DE", samples) == "g-vs-h:g-vs-h,h-vs-g:h-vs-g", tool


def test_default_comparison_with_samples_but_without_exclude_is_unchanged(tmp_path, monkeypatch):
    """The templates always pass their samples. Without DE.EXCLUDE the comparisons are the
    ones of all groups of SETTINGS, as before, also for a group without sample."""
    groups = ["g", "g_in", "h", "h_in", "nosample"]
    expected = sorted(f"{a}-vs-{b}" for a in groups for b in groups if a != b)
    config = _nocomp(counton=None)
    config["SETTINGS"]["B"]["GROUPS"] = ["h", "h", "h_in", "nosample"]
    for tool, (_text, sub) in _generate(config, tmp_path, monkeypatch).items():
        samples = _header_samples(sub)
        assert _pairs(mp.comparable_as_string(sub, "DE", samples)) == expected, tool
        assert _pairs(mp.comparable_as_string(sub, "DE")) == expected, tool
    # an explicit comparison is not touched by the samples
    config = cfg(counton=None)
    config["DE"]["EXCLUDE"] = ["ip2"]
    assert mp.comparable_as_string(config, "DE", ["A/ip1"]) == "A-vs-B:g-vs-h"


def _warned(caplog):
    return [r.getMessage() for r in caplog.records if r.levelname == "WARNING" and "DE.EXCLUDE" in r.getMessage()]


@pytest.mark.parametrize("counton", [None, "peaks"])
def test_exclude_entry_that_matches_no_sample_is_a_warning(caplog, counton):
    config = cfg(counton=counton)
    config["DE"]["EXCLUDE"] = ["B/ip2", "ip9", "C/ip1", "A/ip", "in1"]
    with caplog.at_level("WARNING"):
        assert mp.check_de_exclude(config) == ["ip9", "C/ip1", "A/ip"]
    warned = _warned(caplog)
    assert len(warned) == 3, warned
    for entry, message in zip(["ip9", "C/ip1", "A/ip"], warned):
        assert f"'{entry}' matches no sample" in message, message
        # the forms an entry can have, with a sample of the config as example
        assert "A/ip1" in message and "condition path" in message, message
    assert mp.exclude_unmatched(config, "DE") == ["ip9", "C/ip1", "A/ip"]
    assert mp.exclude_unmatched(config, "PEAKS") == []
    # nothing to say for a list that names samples, for an empty one and without the key
    for exclude in (["ip2"], ["A/ip1", "B/in1"], [], None):
        caplog.clear()
        config = cfg(counton=counton)
        if exclude is not None:
            config["DE"]["EXCLUDE"] = exclude
        with caplog.at_level("WARNING"):
            assert mp.check_de_exclude(config) == []
        assert _warned(caplog) == []


def test_exclude_check_is_for_a_snakemake_run_with_de(caplog):
    """Nextflow does not read DE.EXCLUDE so far, and without DE in WORKFLOWS nothing does."""
    config = cfg(counton=None)
    config["DE"]["EXCLUDE"] = ["ip9"]
    config["DE"]["COMPARABLE"] = {"x": [["g"], ["h"]]}
    with caplog.at_level("WARNING"):
        assert mp.check_de_exclude(config, nextflow=True) == []
        config["WORKFLOWS"] = "MAPPING,PEAKS"
        assert mp.check_de_exclude(config) == []
    assert _warned(caplog) == []
    import inspect

    import MONSDA.RunMONSDA as mr

    main = inspect.getsource(mr.main)
    assert main.index("mp.check_de_counton(config)") < main.index(
        "mp.check_de_exclude(config, nextflow=knownargs.nextflow)")


def test_gene_mode_comparison_with_a_group_that_is_excluded_is_refused():
    """Every sample of h2 is in DE.EXCLUDE: the count table has no column of that group and
    the R step would stop on the comparison, after the mapping and the counting."""
    config = cfg(counton=None)
    config["SETTINGS"]["B"]["GROUPS"] = ["h", "h2", "h_in"]
    config["DE"]["COMPARABLE"] = {"x": [["g"], ["h2"]], "y": [["g"], ["h"]]}
    assert mp.check_de_exclude(config) == []
    config["DE"]["EXCLUDE"] = ["A/ip2"]
    assert mp.check_de_exclude(config) == []
    for exclude in (["ip2"], ["B/ip2"]):
        config["DE"]["EXCLUDE"] = exclude
        with pytest.raises(mu.ConfigError) as err:
            mp.check_de_exclude(config)
        assert "comparison x of DE.COMPARABLE names the group h2" in str(err.value)
        assert "DE.EXCLUDE" in str(err.value) and "comparison y" not in str(err.value)
    # a group that no sample has at all is not the business of this check, as before
    config = cfg(counton=None)
    config["DE"]["COMPARABLE"] = {"x": [["g"], ["nogroup"]]}
    config["DE"]["EXCLUDE"] = ["B/ip2"]
    assert mp.check_de_exclude(config) == []
    # Nextflow counts the excluded samples, nothing to refuse there
    config = cfg(counton=None)
    config["SETTINGS"]["B"]["GROUPS"] = ["h", "h2", "h_in"]
    config["DE"]["COMPARABLE"] = {"x": [["g"], ["h2"]]}
    config["DE"]["EXCLUDE"] = ["B/ip2"]
    assert mp.check_de_exclude(config, nextflow=True) == []


def test_gene_mode_without_comparable_needs_two_groups_after_exclude():
    config = _nocomp(counton=None)
    config["DE"]["EXCLUDE"] = ["in1"]
    assert mp.check_de_exclude(config) == []
    config["DE"]["EXCLUDE"] = ["in1", "B/ip1", "B/ip2"]
    with pytest.raises(mu.ConfigError, match="nothing .*to compare.*group g.*DE.EXCLUDE"):
        mp.check_de_exclude(config)
    # without DE.EXCLUDE this check has nothing to say, whatever the groups are
    config = _nocomp(counton=None)
    for cond in "AB":
        config["SETTINGS"][cond]["GROUPS"] = ["g", "g", "g"]
    assert mp.check_de_exclude(config) == []
