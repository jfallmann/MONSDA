"""Analysis sets: ``SET`` in SETTINGS groups the conditions that are analysed together.

One key for all post-processing steps, at the level of an ID or of a condition (inherited,
the innermost one wins). Every set gets its own sub-workflow per step and tool and its own
directory ``<STEP>/<combination>/<tool>-<set>``. Covers the lookup and the names, the
grouping per step, the startup checks (references, read layout, comparisons, controls), the
FILTER of a control taken from another condition, the sub-configs and file names of the
Snakemake generation, and that a config without SET is generated as before. The Nextflow
generation of the same configs is in ``test_analysis_sets_nf.py``.
"""

import copy
import inspect
import json
import logging
import os
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("snakemake.utils")

import MONSDA.Params as mp  # noqa: E402
import MONSDA.RunMONSDA as mr  # noqa: E402
import MONSDA.Utils as mu  # noqa: E402
import MONSDA.Workflows as mw  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
ID = "E"
NAMES = {"wt": ["ip1", "ip2", "in1"], "ko": ["ip1", "ip2", "in1"], "fnr": ["ip1", "ip2"], "inp": ["in1", "in2"]}
GROUPS = {"wt": ["wt", "wt", "wt_in"], "ko": ["ko", "ko", "ko_in"], "fnr": ["fnr", "fnr"], "inp": ["inp", "inp"]}
FILTER = "-q 30 -F 1804"


def cfg(conds=("wt", "ko"), sets=None, workflows="MAPPING,PEAKS", idset=None):
    """MAPPING and PEAKS (macs3) for the conditions of one ID, in1 is the control of the IPs.

    sets: {condition: SET}, idset: SET at the level of the ID.
    """
    config = {
        "WORKFLOWS": workflows, "BINS": "", "MAXTHREADS": "2",
        "SETTINGS": {ID: {}},
        "MAPPING": {"TOOLS": {"star": "STAR"}, ID: {}},
        "PEAKS": {"TOOLS": {"macs3": "macs3"}, "COMPARABLE": {"ip1": "in1", "ip2": "in1"}, ID: {}},
    }
    if idset is not None:
        config["SETTINGS"][ID]["SET"] = idset
    for cond in conds:
        config["SETTINGS"][ID][cond] = {
            "SAMPLES": list(NAMES[cond]), "GROUPS": list(GROUPS[cond]), "SEQUENCING": "single",
            "REFERENCE": "GENOMES/ref.fa.gz", "ANNOTATION": {"GTF": "GENOMES/ref.gtf.gz", "GFF": ""},
            "TYPES": "", "BATCHES": "", "INDEX": "", "PREFIX": "",
        }
        if sets and cond in sets:
            config["SETTINGS"][ID][cond]["SET"] = sets[cond]
        config["MAPPING"][ID][cond] = {"star": {"OPTIONS": {"INDEX": "", "MAP": "", "EXTENSION": ""}}}
        config["PEAKS"][ID][cond] = {"macs3": {"OPTIONS": {"FINDPEAKS": "-g 1", "FILTER": FILTER}}}
    return config


def with_inputs(config, peaks_entry=False):
    """The condition inp holds the inputs of all IPs: no SET, no PEAKS entry (by default)."""
    config["PEAKS"]["COMPARABLE"] = {"ip1": f"{ID}/inp/in1", "ip2": f"{ID}/inp/in2"}
    if not peaks_entry:
        del config["PEAKS"][ID]["inp"]
    return config


def with_step(config, step, conds=None, tool="ucsc", options=None):
    """Add a post-processing step with one tool for the given (default: all) conditions."""
    config["WORKFLOWS"] += "," + step
    config[step] = {"TOOLS": {tool: tool}, ID: {}}
    for cond in conds or [x for x in config["SETTINGS"][ID] if x != "SET"]:
        config[step][ID][cond] = {tool: {"OPTIONS": dict(options or {})}}
    return config


def with_de(config, conds=None, comparable=None, counton="peaks"):
    conds = conds or [x for x in config["SETTINGS"][ID] if x != "SET"]
    config["WORKFLOWS"] += ",DE"
    config["DE"] = {
        "TOOLS": {"deseq2": "Analysis/DE/DESEQ2.R", "edger": "Analysis/DE/EDGER.R"},
        "COMPARABLE": {"wt-vs-ko": [["wt"], ["ko"]]} if comparable is None else comparable,
        "CUTOFFS": {"padj": "0.05", "lfc": "1.5"}, ID: {},
    }
    if counton:
        config["DE"]["COUNTON"] = counton
    for cond in conds:
        config["DE"][ID][cond] = {t: {"OPTIONS": {"QUANT": "-O", "DE": ""}} for t in ("deseq2", "edger")}
    return config


def conditions(config):
    return [list(x) for x in mp.sequencing_keysets(config)]


def _fastq(tmp_path, monkeypatch, config):
    tmp_path.mkdir(parents=True, exist_ok=True)
    monkeypatch.chdir(tmp_path)
    for cond in conditions(config):
        d = tmp_path.joinpath("FASTQ", *cond)
        d.mkdir(parents=True, exist_ok=True)
        for name in mu.sub_dict(config["SETTINGS"], cond)["SAMPLES"]:
            (d / f"{name}.fastq.gz").touch()


def _generate(config, step, tmp_path, monkeypatch):
    """Generate the Snakemake sub-workflows of a step: {file name: (text, sub-config)}."""
    _fastq(tmp_path, monkeypatch, config)
    monkeypatch.setattr(mw, "workflowpath", str(REPO / "workflows"))
    monkeypatch.setattr(mw, "envpath", str(REPO / "envs") + os.sep)
    conds = mp.get_conditions(config)
    _pre, sub, _post = mw.get_processes(config)
    combos = mw.get_combo(sub, config, conds)
    samples = mp.get_samples_postprocess(config, step)
    mp.create_skeleton("SubSnakes", None)
    jobs = mw.make_post(step, config, samples, conds, "SubSnakes", "INFO", combinations=combos)
    assert jobs is not None
    return {
        os.path.basename(smko): (Path(smko).read_text(), json.loads(Path(confo).read_text()))
        for smko, confo in jobs
    }


# --------------------------------------------------------------------------- #
# Lookup, inheritance and names
# --------------------------------------------------------------------------- #


def test_a_config_without_set_has_none():
    config = cfg()
    assert mp.condition_set(config, [ID, "wt"]) is None
    assert not mp.has_sets(config)
    assert mp.check_set_names(config) == {(ID, "wt"): None, (ID, "ko"): None}


def test_set_of_a_condition():
    config = cfg(sets={"wt": "sigma", "ko": "sigma-2"})
    assert mp.condition_set(config, [ID, "wt"]) == "sigma"
    assert mp.condition_set(config, (ID, "ko")) == "sigma-2"
    assert mp.has_sets(config)


def test_set_is_inherited_and_the_innermost_wins():
    config = cfg(conds=("wt", "ko", "fnr"), sets={"fnr": "fnr"}, idset="sigma")
    assert mp.check_set_names(config) == {(ID, "wt"): "sigma", (ID, "ko"): "sigma", (ID, "fnr"): "fnr"}
    # the conditions are still the leaves that hold SAMPLES
    assert conditions(config) == [[ID, "wt"], [ID, "ko"], [ID, "fnr"]]


@pytest.mark.parametrize("name", ["a_b", "a/b", "", " x", "-a", "a b", "ä", "a.b", "a\n"])
def test_set_name_takes_letters_digits_and_minus(name):
    with pytest.raises(mu.ConfigError, match=r"SETTINGS\.E\.wt\.SET"):
        mp.condition_set(cfg(sets={"wt": name}), [ID, "wt"])


@pytest.mark.parametrize("name", [1, None])
def test_set_name_has_to_be_a_string(name):
    """No conversion: SET: 1 is not the set '1'."""
    with pytest.raises(mu.ConfigError, match="string"):
        mp.check_set_names(cfg(sets={"wt": name}))


def test_set_names_are_unique_without_regard_to_case():
    with pytest.raises(mu.ConfigError, match="differ only in case") as err:
        mp.check_set_names(cfg(sets={"wt": "Sigma", "ko": "sigma"}))
    # MONSDA stops with "SETTINGS invalid: <message>", the message does not name SETTINGS once more
    assert str(err.value).startswith("the analysis sets Sigma and sigma differ only in case")
    assert mp.check_set_names(cfg(sets={"wt": "a", "ko": "a"}))[(ID, "ko")] == "a"


def test_set_belongs_below_settings_not_into_it():
    config = cfg()
    config["SETTINGS"]["SET"] = "x"
    with pytest.raises(mu.ConfigError, match="SETTINGS.SET"):
        mp.check_set_names(config)


def test_directory_and_file_prefix_of_a_set():
    assert mp.set_tool_dir("macs3", None) == "macs3"
    assert mp.set_tool_dir("macs3", "sigma") == "macs3-sigma"
    assert mp.set_tool_dir("deseq2_DE", "h3k27ac-1") == "deseq2_DE-h3k27ac-1"
    assert mp.set_file_prefix(None) == "allconditions"
    assert mp.set_file_prefix("sigma") == "set-sigma"


# --------------------------------------------------------------------------- #
# Grouping per step and mixed configs
# --------------------------------------------------------------------------- #


def test_step_sets_groups_the_conditions_in_their_order():
    config = cfg(conds=("wt", "ko", "fnr"), sets={"wt": "sigma", "ko": "sigma", "fnr": "fnr"})
    assert mp.step_sets(config, "PEAKS") == {"sigma": [[ID, "wt"], [ID, "ko"]], "fnr": [[ID, "fnr"]]}
    assert mp.analysis_sets(config, "PEAKS", conditions(config)) == [
        ("sigma", [[ID, "wt"], [ID, "ko"]]), ("fnr", [[ID, "fnr"]]),
    ]


def test_without_set_the_step_is_not_restricted():
    config = cfg()
    assert mp.step_sets(config, "PEAKS") == {None: [[ID, "wt"], [ID, "ko"]]}
    assert mp.analysis_sets(config, "PEAKS", conditions(config)) == [(None, None)]


def test_condition_without_an_entry_takes_no_part():
    """The inputs in a condition of their own: no SET, no PEAKS entry, in no set."""
    config = with_inputs(cfg(conds=("wt", "ko", "inp"), sets={"wt": "a", "ko": "b"}))
    assert mp.step_sets(config, "PEAKS") == {"a": [[ID, "wt"]], "b": [[ID, "ko"]]}
    # and with a SET of its own it still is no sub-workflow of PEAKS
    config["SETTINGS"][ID]["inp"]["SET"] = "inputs"
    assert mp.step_sets(config, "PEAKS") == {"a": [[ID, "wt"]], "b": [[ID, "ko"]]}


def test_mixed_config_is_refused_per_step():
    config = cfg(sets={"wt": "a"})
    with pytest.raises(mu.ConfigError, match=r"PEAKS.*E/ko.*no SET") as err:
        mp.step_sets(config, "PEAKS")
    assert "E/wt" in str(err.value)
    # the remedy, and why the condition is none that needs no SET
    assert str(err.value).endswith(
        "Please give them a SET, or take their entry out of PEAKS if they are not to be analysed. Only a condition "
        "whose samples are all controls of IP samples of other conditions (PEAKS.COMPARABLE) needs no SET; samples "
        f"that are no such control: {ID}/ko: {ID}/ko/ip1, {ID}/ko/ip2")
    with pytest.raises(mu.ConfigError, match="PEAKS"):
        mp.check_analysis_sets(config)


def test_control_only_condition_with_an_entry_needs_no_set(tmp_path, monkeypatch, caplog):
    """The inputs of all sets in a condition of their own, with a PEAKS entry for their own
    FILTER and without SET: in no set, every set filters its copy of them with that FILTER,
    and the sub-configs are those of the form without the entry apart from that FILTER."""
    plain = with_inputs(cfg(conds=("wt", "ko", "inp"), sets={"wt": "a", "ko": "b"}))
    config = with_inputs(cfg(conds=("wt", "ko", "inp"), sets={"wt": "a", "ko": "b"}), peaks_entry=True)
    config["PEAKS"][ID]["inp"]["macs3"]["OPTIONS"]["FILTER"] = "-q 20"
    assert mp.control_only_conditions(config) == [[ID, "inp"]] == mp.control_only_conditions(plain)
    assert mp.step_sets(config, "PEAKS") == {"a": [[ID, "wt"]], "b": [[ID, "ko"]]}
    # what the entry is used for is said once: its other options are read by nothing
    for case, said in ((plain, 0), (config, 1)):
        caplog.clear()
        with caplog.at_level(logging.INFO):
            mp.check_analysis_sets(case)
        notes = [x.getMessage() for x in caplog.records if "only FILTER is used" in x.getMessage()]
        assert len(notes) == said and all(f"PEAKS: the condition(s) {ID}/inp have no SET and only hold controls" in x for x in notes)
    mp.check_peak_options(config)
    before = _generate(plain, "PEAKS", tmp_path / "plain", monkeypatch)
    after = _generate(config, "PEAKS", tmp_path / "entry", monkeypatch)
    assert sorted(after) == sorted(before) == ["set-a_star_PEAKS_macs3_subsnake.smk", "set-b_star_PEAKS_macs3_subsnake.smk"]
    for name in after:
        (text, sub), (oldtext, oldsub) = after[name], before[name]
        assert text == oldtext
        assert sub.pop("CONTROLFILTER") == {"macs3": {f"{ID}/inp/in1": "-q 20", f"{ID}/inp/in2": "-q 20"}}
        assert oldsub.pop("CONTROLFILTER") == {"macs3": {f"{ID}/inp/in1": FILTER, f"{ID}/inp/in2": FILTER}}
        assert sub == oldsub
    # a key at the level of the condition is named, it was hidden behind the rule of all or none
    config["PEAKS"][ID]["inp"] = {"FILTER": "-q 20"}
    mp.check_analysis_sets(config)
    with pytest.raises(mu.ConfigError, match=rf"^PEAKS\.{ID}\.inp\.FILTER would be ignored"):
        mp.check_peak_options(config)


def test_set_that_only_holds_the_controls_of_other_sets_stops():
    """A SET of their own for the inputs: the run of that set would call peaks on them."""
    config = with_inputs(cfg(conds=("wt", "ko", "inp"), sets={"wt": "a", "ko": "b", "inp": "inputs"}), peaks_entry=True)
    with pytest.raises(mu.ConfigError) as err:
        mp.check_analysis_sets(config)
    assert str(err.value).startswith(
        f"PEAKS: the analysis set 'inputs' holds no IP sample: its samples ({ID}/inp/in1, {ID}/inp/in2) are the "
        "controls of IP samples of the analysis set(s) 'a', 'b'")
    assert f"please take SET out of SETTINGS of {ID}/inp. Its entry in PEAKS can stay" in str(err.value)
    # in the set of one of its targets the inputs are controls of that run
    config["SETTINGS"][ID]["inp"]["SET"] = "a"
    mp.check_analysis_sets(config)
    # and without an entry in PEAKS a SET of the inputs has no effect
    config["SETTINGS"][ID]["inp"]["SET"] = "inputs"
    del config["PEAKS"][ID]["inp"]
    mp.check_analysis_sets(config)


def test_control_that_does_not_resolve_is_the_message_of_de_on_peaks():
    """Inputs of the same names below two IDs, named without their path: the controls of a
    set do not resolve. That is the reason given, not a missing DE entry of the inputs, and
    the example is the input of the ID of the IP."""
    config = with_de(with_inputs(cfg(conds=("wt", "ko", "inp"), sets={"wt": "a", "ko": "b"})), conds=["wt", "ko"], comparable={})
    config["PEAKS"]["COMPARABLE"] = {"ip1": "in1", "ip2": "in2"}
    for cond in ("wt", "ko"):
        config["SETTINGS"][ID][cond].update(SAMPLES=["ip1", "ip2"], GROUPS=[cond, cond])
    for section in ("SETTINGS", "MAPPING", "PEAKS", "DE"):
        config[section]["F"] = copy.deepcopy(config[section][ID])
    for cond in ("wt", "ko"):
        config["SETTINGS"]["F"][cond]["SET"] = "f" + cond
    with pytest.raises(mu.ConfigError) as err:
        mp.check_de_counton(config)
    assert str(err.value).startswith(
        "DE.COUNTON is 'peaks' but the controls of the peak calling of the analysis set 'a' cannot be resolved")
    assert f"Control in1 of IP sample {ID}/wt/ip1 exists in several other conditions ({ID}/inp, F/inp)" in str(err.value)
    assert "has no entry in DE" not in str(err.value)
    pool = mp._settings_samples(config, conditions(config), "PEAKS")
    with pytest.raises(mu.ConfigError, match=r"e\.g\. F/inp/in1$"):
        mp.resolve_peak_control("F/wt/ip1", config, pool)


def test_condition_of_a_set_without_an_entry_is_named(caplog):
    """With sets a condition without an entry is dropped before the generator names it."""
    config = with_step(cfg(conds=("wt", "ko", "fnr"), sets={"wt": "a", "ko": "a", "fnr": "b"}), "TRACKS", conds=["wt", "fnr"])
    with caplog.at_level(logging.WARNING):
        mp.check_analysis_sets(config)
    hits = [x.getMessage().split(": ", 1)[1] for x in caplog.records if "left out" in x.getMessage()]
    assert hits == [f"TRACKS: the condition(s) {ID}/ko (a) have a SET and no entry in TRACKS, they are left out of "
                    "the TRACKS run of their analysis set"]


def test_mixed_is_decided_per_step():
    """fnr has no SET and no PEAKS entry: fine for PEAKS, not for TRACKS where it takes part."""
    config = cfg(conds=("wt", "ko", "fnr"), sets={"wt": "a", "ko": "b"})
    del config["PEAKS"][ID]["fnr"]
    mp.check_analysis_sets(config)
    with_step(config, "TRACKS")
    with pytest.raises(mu.ConfigError, match=r"TRACKS.*E/fnr") as err:
        mp.check_analysis_sets(config)
    assert str(err.value).endswith(f"Samples that are no such control: {ID}/fnr: {ID}/fnr/ip1, {ID}/fnr/ip2")
    del config["TRACKS"][ID]["fnr"]
    mp.check_analysis_sets(config)


def test_tracks_of_the_inputs_go_into_the_hub_of_every_set_that_uses_them(tmp_path, monkeypatch, caplog):
    """The inputs of the sets in a condition of their own, without SET and with an entry in
    TRACKS: no run of their own, they are part of the TRACKS run of every set with an IP that
    takes one of them as its control (the lookup of PEAKS). The track is one file for all
    sets, each run marks it as listed in its hub with a file of its own."""
    config = with_step(with_inputs(cfg(conds=("wt", "ko", "inp"), sets={"wt": "a", "ko": "b"})), "TRACKS")
    assert mp.control_condition_sets(config) == {(ID, "inp"): ["a", "b"]}
    assert mp.step_sets(config, "TRACKS") == {"a": [[ID, "wt"], [ID, "inp"]], "b": [[ID, "ko"], [ID, "inp"]]}
    assert mp.step_sets(config, "PEAKS") == {"a": [[ID, "wt"]], "b": [[ID, "ko"]]}
    with caplog.at_level(logging.INFO):
        mp.check_analysis_sets(config)
    notes = [x.getMessage() for x in caplog.records if "listed in the hub" in x.getMessage()]
    assert len(notes) == 1 and f"TRACKS: the condition(s) {ID}/inp (a, b) have no SET" in notes[0]
    files = _generate(config, "TRACKS", tmp_path, monkeypatch)
    assert sorted(files) == ["set-a_star_TRACKS_ucsc_subsnake.smk", "set-b_star_TRACKS_ucsc_subsnake.smk"]
    for name, own in (("a", "wt"), ("b", "ko")):
        text, sub = files[f"set-{name}_star_TRACKS_ucsc_subsnake.smk"]
        assert sub["ANALYSISSET"] == name and sub["SHAREDCONDITIONS"] == [f"{ID}/inp"]
        assert sorted(sub["SETTINGS"][ID]) == sorted([own, "inp"]) == sorted(x for x in sub["TRACKS"][ID])
        assert mp.track_hub_uid(sub, f"{ID}/{own}") == f"TRACKS/set-{name}_"
        assert mp.track_done_flag(sub, f"{ID}/inp/in1") == f"set-{name}.trackdone"
        assert mp.track_done_flag(sub, f"{ID}/{own}/ip1") == "trackdone"
        assert mp.track_shared_flag(sub) == f"set-{name}.trackdone"
        assert "{track_done_flag(config, file)}" in text and "\nif track_shared_flag(config):\n" in text
    plain = {"SETTINGS": {}}
    assert mp.track_done_flag(plain, f"{ID}/inp/in1") == "trackdone" and mp.track_shared_flag(plain) is None
    # only the sets that use them: the IPs of ko take the input of their own condition
    config["PEAKS"]["COMPARABLE"] = {
        f"{ID}/wt/ip1": f"{ID}/inp/in1", f"{ID}/wt/ip2": f"{ID}/inp/in2", "ip1": "in1", "ip2": "in1"}
    assert mp.step_sets(config, "TRACKS") == {"a": [[ID, "wt"], [ID, "inp"]], "b": [[ID, "ko"]]}
    # used by no set that takes part in TRACKS: one more run of TRACKS next to the sets, as before
    del config["TRACKS"][ID]["wt"]
    with pytest.raises(mu.ConfigError, match=r"TRACKS: the condition\(s\) E/inp have no SET") as err:
        mp.check_analysis_sets(config)
    assert str(err.value).endswith(f"The controls of {ID}/inp are used by no analysis set that takes part in TRACKS.")


def test_step_where_no_condition_with_a_set_takes_part_is_unnamed():
    config = with_inputs(cfg(conds=("wt", "ko", "inp"), sets={"wt": "a", "ko": "b"}))
    with_step(config, "TRACKS", conds=["inp"])
    assert mp.step_sets(config, "TRACKS") == {None: [[ID, "inp"]]}
    assert mp.analysis_sets(config, "TRACKS", conditions(config)) == [(None, None)]


# --------------------------------------------------------------------------- #
# References, annotations, read layout
# --------------------------------------------------------------------------- #


def test_step_reference_follows_the_header():
    """PEAKS reads the condition level before the tool level, TRACKS the tool level first.
    ANNOTATION of the step level is read, REFERENCE of the step level is not: the sub-config
    of a run does not hold it (test_a_named_set_that_mixes_genomes_stops)."""
    config = with_step(cfg(), "TRACKS")
    cond = [ID, "wt"]
    assert mp.step_reference(config, "PEAKS", cond, "macs3") == ("GENOMES/ref.fa.gz", "GENOMES/ref.gtf.gz")
    config["PEAKS"]["REFERENCE"] = "GENOMES/step.fa.gz"
    config["PEAKS"]["ANNOTATION"] = "GENOMES/step.gtf.gz"
    assert mp.step_reference(config, "PEAKS", cond, "macs3") == ("GENOMES/ref.fa.gz", "GENOMES/step.gtf.gz")
    config["PEAKS"][ID]["wt"]["macs3"]["REFERENCE"] = "GENOMES/tool.fa.gz"
    assert mp.step_reference(config, "PEAKS", cond, "macs3")[0] == "GENOMES/tool.fa.gz"
    config["PEAKS"][ID]["wt"]["REFERENCE"] = "GENOMES/cond.fa.gz"
    assert mp.step_reference(config, "PEAKS", cond, "macs3")[0] == "GENOMES/cond.fa.gz"
    assert mp.step_reference(config, "PEAKS", [ID, "ko"], "macs3")[0] == "GENOMES/ref.fa.gz"
    config["TRACKS"]["REFERENCE"] = "GENOMES/step.fa.gz"
    assert mp.step_reference(config, "TRACKS", cond, "ucsc")[0] == "GENOMES/ref.fa.gz"
    config["TRACKS"][ID]["wt"]["REFERENCE"] = "GENOMES/cond.fa.gz"
    config["TRACKS"][ID]["wt"]["ucsc"]["REFERENCE"] = "GENOMES/tool.fa.gz"
    assert mp.step_reference(config, "TRACKS", cond, "ucsc")[0] == "GENOMES/tool.fa.gz"
    # GFF is the fallback of an empty GTF
    config["SETTINGS"][ID]["ko"]["ANNOTATION"] = {"GTF": "", "GFF": "GENOMES/ref.gff.gz"}
    assert mp.step_reference(config, "TRACKS", [ID, "ko"], "ucsc")[1] == "GENOMES/ref.gff.gz"


def test_the_header_still_reads_the_levels_in_that_order():
    """step_reference repeats the lookups of header.smk, which is not generated from it."""
    header = (REPO / "workflows" / "header.smk").read_text()
    assert "REF = PEAKCONF.get('REFERENCE', PEAKCONF[PEAKENV].get('REFERENCE', config['PEAKS'].get('REFERENCE')))" in header
    assert "ANNOPEAK = PEAKCONF.get('ANNOTATION', PEAKCONF[PEAKENV].get('ANNOTATION', config['PEAKS'].get('ANNOTATION')))" in header
    assert header.count("REF = XCONF[XENV].get('REFERENCE', XCONF.get('REFERENCE', config[x].get('REFERENCE')))") == 1
    assert header.count('REF = XCONF[XENV].get("REFERENCE", XCONF.get("REFERENCE", config[x].get("REFERENCE")))') == 1
    assert "ANNOTATION = ANNO.get('GTF') if 'GTF' in ANNO and ANNO.get('GTF') != '' else ANNO.get('GFF')" in header


def test_two_genomes_without_set_stop():
    config = cfg()
    config["SETTINGS"][ID]["ko"]["REFERENCE"] = "GENOMES/other.fa.gz"
    with pytest.raises(mu.ConfigError, match=r"PEAKS.*REFERENCE.*SET") as err:
        mp.check_analysis_sets(config)
    assert "GENOMES/other.fa.gz" in str(err.value) and "E/ko" in str(err.value)


def test_two_genomes_in_two_sets_are_fine():
    config = cfg(sets={"wt": "a", "ko": "b"})
    config["SETTINGS"][ID]["ko"]["REFERENCE"] = "GENOMES/other.fa.gz"
    config["SETTINGS"][ID]["ko"]["ANNOTATION"]["GTF"] = "GENOMES/other.gtf.gz"
    mp.check_analysis_sets(config)


def test_a_named_set_that_mixes_genomes_stops(tmp_path, monkeypatch):
    """Also with a REFERENCE at the level of the step: the sub-config of a run does not hold
    that key, the run reads the genomes of SETTINGS, and the check judges by what the run
    reads (the lookups of header.smk on the generated sub-config)."""
    config = cfg(sets={"wt": "a", "ko": "a"})
    config["SETTINGS"][ID]["ko"]["REFERENCE"] = "GENOMES/other.fa.gz"
    with pytest.raises(mu.ConfigError, match=r"PEAKS.*analysis set 'a'.*REFERENCE"):
        mp.check_analysis_sets(config)
    config["PEAKS"]["REFERENCE"] = "GENOMES/step.fa.gz"
    ((_text, sub),) = _generate(config, "PEAKS", tmp_path, monkeypatch).values()
    for cond in ("wt", "ko"):
        pconf = sub["PEAKS"][ID][cond]
        ref = pconf.get("REFERENCE", pconf["macs3"].get("REFERENCE", sub["PEAKS"].get("REFERENCE")))
        assert ref is None
        assert mp.step_reference(config, "PEAKS", [ID, cond], "macs3")[0] == sub["SETTINGS"][ID][cond]["REFERENCE"]
    with pytest.raises(mu.ConfigError, match=r"PEAKS.*analysis set 'a'.*REFERENCE.*E/wt: REFERENCE GENOMES/ref.fa.gz"):
        mp.check_analysis_sets(config)


def test_two_ids_with_the_same_condition_names_come_once():
    """The key sets of SETTINGS are a product of the keys per level: with the same condition
    names below two IDs every condition came twice, and twice in the messages."""
    config = cfg(sets={"wt": "a", "ko": "a"})
    for section in ("SETTINGS", "MAPPING", "PEAKS"):
        config[section]["F"] = copy.deepcopy(config[section][ID])
    assert conditions(config) == [[ID, "wt"], [ID, "ko"], ["F", "wt"], ["F", "ko"]]
    config["SETTINGS"]["F"]["ko"]["REFERENCE"] = "GENOMES/other.fa.gz"
    with pytest.raises(mu.ConfigError) as err:
        mp.check_analysis_sets(config)
    assert "(E/wt, E/ko, F/wt: REFERENCE GENOMES/ref.fa.gz, ANNOTATION GENOMES/ref.gtf.gz; F/ko: REFERENCE" in str(err.value)


def test_tool_level_reference_is_part_of_the_check():
    config = cfg(sets={"wt": "a", "ko": "a"})
    config["PEAKS"][ID]["ko"]["macs3"]["REFERENCE"] = "GENOMES/other.fa.gz"
    with pytest.raises(mu.ConfigError, match="REFERENCE"):
        mp.check_analysis_sets(config)
    # and it can make two conditions agree
    config["SETTINGS"][ID]["ko"]["REFERENCE"] = "GENOMES/other.fa.gz"
    config["PEAKS"][ID]["ko"]["macs3"]["REFERENCE"] = "GENOMES/ref.fa.gz"
    mp.check_analysis_sets(config)


def test_mapping_only_config_with_two_genomes_keeps_working():
    config = cfg(workflows="MAPPING")
    config["SETTINGS"][ID]["ko"]["REFERENCE"] = "GENOMES/other.fa.gz"
    mp.check_analysis_sets(config)


def test_annotation_is_compared_only_where_the_step_reads_it():
    config = with_step(cfg(workflows="MAPPING"), "TRACKS")
    del config["PEAKS"]
    config["SETTINGS"][ID]["ko"]["ANNOTATION"]["GTF"] = "GENOMES/other.gtf.gz"
    mp.check_analysis_sets(config)  # ucsc reads no annotation
    with_step(config, "COUNTING", tool="countreads")
    with pytest.raises(mu.ConfigError, match=r"COUNTING.*ANNOTATION"):
        mp.check_analysis_sets(config)


def test_control_from_another_genome_stops():
    config = cfg(conds=("wt", "ko"), sets={"wt": "a", "ko": "b"})
    config["SETTINGS"][ID]["ko"]["REFERENCE"] = "GENOMES/other.fa.gz"
    config["SETTINGS"][ID]["ko"]["SAMPLES"] = ["ip1", "ip2"]
    config["SETTINGS"][ID]["ko"]["GROUPS"] = ["ko", "ko"]
    config["PEAKS"][ID]["ko"]["COMPARABLE"] = {"ip1": f"{ID}/wt/in1"}
    with pytest.raises(mu.ConfigError, match=r"control E/wt/in1.*E/ko/ip1.*REFERENCE"):
        mp.check_analysis_sets(config)


@pytest.mark.parametrize("key", ["ANNOTATION", "BLACKLIST"])
def test_step_level_key_shared_by_sets_of_two_genomes_stops(key):
    config = cfg(sets={"wt": "a", "ko": "b"})
    config["SETTINGS"][ID]["ko"]["REFERENCE"] = "GENOMES/other.fa.gz"
    config["PEAKS"][key] = "GENOMES/shared.x"
    with pytest.raises(mu.ConfigError, match=rf"PEAKS\.{key}.*'a'.*'b'"):
        mp.check_analysis_sets(config)
    # a condition with its own value does not use the one of the step
    config["PEAKS"][ID]["ko"][key] = "GENOMES/other.x"
    mp.check_analysis_sets(config)
    # sets of one genome share it
    config = cfg(sets={"wt": "a", "ko": "b"})
    config["PEAKS"][key] = "GENOMES/shared.x"
    mp.check_analysis_sets(config)


def test_postde_with_sets_of_two_genomes_stops():
    config = with_de(cfg(conds=("wt", "ko", "fnr", "inp"), sets={"wt": "a", "ko": "a", "fnr": "b", "inp": "b"}),
                     counton=None, comparable={})
    for cond in ("fnr", "inp"):
        config["SETTINGS"][ID][cond]["REFERENCE"] = "GENOMES/other.fa.gz"
        config["SETTINGS"][ID][cond]["ANNOTATION"]["GTF"] = "GENOMES/other.gtf.gz"
    config["PEAKS"]["COMPARABLE"] = {}
    mp.check_analysis_sets(config)
    config["DE"]["POSTDE"] = {"enabled": True}
    with pytest.raises(mu.ConfigError, match=r"DE\.POSTDE.*'a'.*'b'"):
        mp.check_analysis_sets(config)


def test_read_layout_has_to_agree_inside_a_set():
    config = with_step(cfg(sets={"wt": "a", "ko": "a"}), "TRACKS")
    config["SETTINGS"][ID]["ko"]["SEQUENCING"] = "paired"
    with pytest.raises(mu.ConfigError, match=r"TRACKS.*analysis set 'a'.*paired.*single|TRACKS.*analysis set 'a'.*single.*paired"):
        mp.check_analysis_sets(config)
    # the MACS tools read the layout per sample
    del config["TRACKS"]
    config["WORKFLOWS"] = "MAPPING,PEAKS"
    mp.check_analysis_sets(config)
    # two sets may differ
    config = with_step(cfg(sets={"wt": "a", "ko": "b"}), "TRACKS")
    config["SETTINGS"][ID]["ko"]["SEQUENCING"] = "paired"
    mp.check_analysis_sets(config)


def test_read_layout_of_the_step_counts_not_the_one_of_settings():
    config = with_step(cfg(sets={"wt": "a", "ko": "a"}), "TRACKS")
    config["SETTINGS"][ID]["ko"]["SEQUENCING"] = "paired"
    config["TRACKS"][ID]["ko"]["SEQUENCING"] = "single"
    mp.check_analysis_sets(config)


def _layout_config(step, tool, layouts, sets=None, options=None):
    """wt and ko with one tool of a step and SEQUENCING of SETTINGS as given (default single)."""
    config = cfg(sets=sets)
    if step != "PEAKS":
        with_step(config, step, tool=tool, options=options)
    elif tool != "macs3":
        config["PEAKS"] = {"TOOLS": {tool: tool}, ID: {cond: {tool: {"OPTIONS": {}}} for cond in ("wt", "ko")}}
    for cond, layout in layouts.items():
        config["SETTINGS"][ID][cond]["SEQUENCING"] = layout
    return config


def _layout_result(config, caplog):
    """(the ConfigError or None, the warnings of the layout check)"""
    caplog.clear()
    error = None
    with caplog.at_level(logging.WARNING):
        try:
            mp.check_analysis_sets(config)
        except mu.ConfigError as err:
            error = str(err)
    warnings = [x.getMessage().split(": ", 1)[1] for x in caplog.records
                if x.levelno == logging.WARNING and " differ in " in x.getMessage()]
    return error, warnings


PAIRED = f"differ in the read layout ({ID}/wt: single; {ID}/ko: paired)"
STRANDED = f"differ in strandedness ({ID}/wt: unstranded; {ID}/ko: rf)"


@pytest.mark.parametrize("step, tool, layouts, options, error, warning, inset", [
    # featureCounts ends on the samples of the other read layout: stopped at startup
    ("COUNTING", "countreads", {"ko": "paired"}, None, PAIRED, None, True),
    ("DE", "deseq2", {"ko": "paired"}, None, PAIRED, None, True),
    ("DTU", "dexseq", {"ko": "paired"}, None, PAIRED, None, True),
    # one strandedness for all conditions of a run: it runs, a warning says so
    ("COUNTING", "countreads", {"ko": "single,rf"}, None, None, STRANDED, True),
    ("TRACKS", "ucsc", {"ko": "single,rf"}, None, None, STRANDED, True),
    # ucsc reads the pairedness only in the rule of an rf library
    ("TRACKS", "ucsc", {"ko": "paired"}, None, None, None, True),
    ("TRACKS", "ucsc", {"wt": "single,rf", "ko": "paired,rf"}, None, PAIRED, None, True),
    # 'unstranded' is no strandedness of its own
    ("COUNTING", "countreads", {"ko": "single,unstranded"}, None, None, None, False),
    # piranha reads the strandedness of SETTINGS and no pairedness
    ("PEAKS", "piranha", {"ko": "paired,rf"}, None, None, STRANDED, True),
    # tools that read no layout, or only in one mode
    ("COUNTING", "oarfish", {"ko": "paired,rf"}, None, None, None, True),
    ("DE", "deseq2", {"ko": "paired,rf"}, {"COUNTTOOL": "oarfish"}, None, None, True),
    ("FUSIONS", "starfusion", {"ko": "paired"}, None, None, None, True),
    ("FUSIONS", "starfusion", {"ko": "paired"}, {"FASTQ": "true"}, PAIRED, None, True),
    # the MACS tools resolve the layout per sample
    ("PEAKS", "macs3", {"ko": "paired,rf"}, None, None, None, False),
])
def test_read_layout_of_a_run(caplog, step, tool, layouts, options, error, warning, inset):
    """Without SET: single-end next to paired-end stops where the tool cannot run it, another
    strandedness is a warning, and what a tool does not read is not compared. The messages
    name the conditions with their values and no 'first condition'. Inside a named set every
    difference of SEQUENCING stops, also for a tool that does not read it."""
    got, warnings = _layout_result(_layout_config(step, tool, layouts, options=options), caplog)
    if error:
        assert got.startswith(f"{step}: the conditions without SET (they are analysed together) {error}. {tool} takes")
        assert got.endswith("need their own SET in SETTINGS.")
    else:
        assert got is None
    if warning:
        assert len(warnings) == 1, warnings
        assert warnings[0].startswith(
            f"{step}: the conditions without SET (they are analysed together) {warning}. {tool} takes the "
            "strandedness once for all conditions of a run")
    else:
        assert warnings == []
    assert "first condition" not in f"{got}{warnings}"
    got, warnings = _layout_result(_layout_config(step, tool, layouts, {"wt": "a", "ko": "a"}, options), caplog)
    assert warnings == []
    if inset:
        assert got.startswith(f"{step}: the analysis set 'a' mixes conditions that differ in SEQUENCING ({ID}/wt: ")
    else:
        assert got is None


def test_read_layout_is_checked_for_every_mapper(caplog):
    """A post-processing step runs once per mapper, and SEQUENCING of MAPPING can be set in the
    entry of a mapper: the layout of each run is checked, and the mapper is named."""
    for sets in ({"wt": "a", "ko": "a"}, None):
        config = with_step(cfg(sets=sets), "TRACKS")
        config["MAPPING"]["TOOLS"]["bowtie2"] = "bowtie2"
        for cond in ("wt", "ko"):
            config["MAPPING"][ID][cond]["bowtie2"] = {"OPTIONS": {}}
        config["MAPPING"][ID]["ko"]["bowtie2"]["SEQUENCING"] = "single,rf"
        got, warnings = _layout_result(config, caplog)
        text = got if sets else warnings[0]
        assert (got is None) == (sets is None) and len(warnings) == (0 if sets else 1)
        assert f"({ID}/wt: unstranded; {ID}/ko: rf) with the mapper bowtie2. " in text.replace("single,", "")
        assert not [x for x in caplog.records if "mapper of the post-processing run is unknown" in x.getMessage()]


@pytest.mark.parametrize("name", ["_check_set_references", "_check_set_layout", "_check_set_comparisons"])
def test_check_that_breaks_is_named_and_stops_no_run(monkeypatch, caplog, name):
    """A check that ends with another exception than ConfigError (a config it cannot read,
    a bug) leaves the step to its sub-workflow as before, but no longer silently: a warning
    names the check, the step, the exception and what was not verified."""
    def broken(config, step, groups):
        raise KeyError("boom")

    broken.__name__ = name
    assert [f.__name__ for f, _ in mp._SET_CHECKS] == [
        "_check_set_references", "_check_set_layout", "_check_set_comparisons", "_check_set_controls"]
    monkeypatch.setattr(mp, "_SET_CHECKS", tuple((broken if f.__name__ == name else f, what)
                                                 for f, what in mp._SET_CHECKS))
    config = with_step(cfg(sets={"wt": "a", "ko": "a"}), "TRACKS")
    with caplog.at_level(logging.DEBUG):
        assert mp.check_analysis_sets(config) == {(ID, "wt"): "a", (ID, "ko"): "a"}
    hits = [x for x in caplog.records if name in x.getMessage()]
    # once per step that is checked: PEAKS and TRACKS
    assert [x.levelno for x in hits] == [logging.WARNING, logging.WARNING], [x.getMessage() for x in caplog.records]
    what = dict((f.__name__, text) for f, text in mp._SET_CHECKS)[name]
    for step, hit in zip(("PEAKS", "TRACKS"), hits):
        assert hit.getMessage().endswith(
            f"{name} could not be run for {step} and was skipped (KeyError: 'boom'). MONSDA goes on; "
            f"not verified for {step}: {what}.")
    assert not [x for x in caplog.records if x.levelno >= logging.ERROR]


def test_check_that_breaks_does_not_hide_the_other_checks(monkeypatch):
    """The checks after a broken one still run, and a ConfigError stays one."""
    def broken(config, step, groups):
        raise RuntimeError("no such key")

    broken.__name__ = "_check_set_references"
    monkeypatch.setattr(mp, "_SET_CHECKS", ((broken, "x"),) + tuple(mp._SET_CHECKS[1:]))
    config = with_step(cfg(sets={"wt": "a", "ko": "a"}), "TRACKS")
    config["SETTINGS"][ID]["ko"]["SEQUENCING"] = "paired"
    with pytest.raises(mu.ConfigError, match=r"TRACKS: the analysis set 'a' mixes conditions that differ in SEQUENCING"):
        mp.check_analysis_sets(config)


# --------------------------------------------------------------------------- #
# Startup: steps outside the ChIP path, comparisons
# --------------------------------------------------------------------------- #


def test_startup_calls_the_check_before_the_checks_that_group_by_set():
    """One call for both engines, see test_analysis_sets_nf.py for the Nextflow side."""
    source = inspect.getsource(mr.main)
    call = "mp.check_analysis_sets(config)"
    assert call in source
    assert source.index(call) < source.index("mp.check_de_counton(config)")
    assert source.index(call) < source.index("mp.check_peak_options(config)")
    assert 'sys.exit("SETTINGS invalid: " + str(err))' in source


def test_steps_outside_the_chip_path_get_a_warning(caplog):
    config = with_step(with_step(cfg(sets={"wt": "a", "ko": "b"}), "TRACKS"), "COUNTING", tool="countreads")
    with caplog.at_level(logging.WARNING):
        mp.check_analysis_sets(config)
    hits = [x.getMessage() for x in caplog.records if "not yet verified" in x.getMessage()]
    assert len(hits) == 1 and "COUNTING" in hits[0], hits
    caplog.clear()
    # gene mode DE is outside, DE on consensus peaks is not
    config = with_de(cfg(sets={"wt": "a", "ko": "a"}), counton=None)
    with caplog.at_level(logging.WARNING):
        mp.check_analysis_sets(config)
    assert ["DE" in x.getMessage() for x in caplog.records if "not yet verified" in x.getMessage()] == [True]
    caplog.clear()
    config = with_de(cfg(sets={"wt": "a", "ko": "a"}))
    with caplog.at_level(logging.WARNING):
        mp.check_analysis_sets(config)
        # no warning without sets
        mp.check_analysis_sets(with_step(cfg(), "COUNTING", tool="countreads"))
    assert not [x for x in caplog.records if "not yet verified" in x.getMessage()]


def test_comparison_is_checked_per_set_in_peak_mode():
    """COMPARABLE stays global: every set that runs DE needs the groups of every comparison."""
    def three():
        config = cfg(conds=("wt", "ko", "fnr"), sets={"wt": "sigma", "ko": "sigma", "fnr": "fnr"})
        config["PEAKS"][ID]["fnr"]["COMPARABLE"] = {}  # no input in this condition
        return config

    # a set that does not run DE needs no group of the comparisons
    assert mp.check_de_counton(with_de(three(), conds=["wt", "ko"])) == "peaks"
    with_de_fnr = with_de(three())
    with pytest.raises(mu.ConfigError) as err:
        mp.check_de_counton(with_de_fnr)
    # the comparison once with both groups, and what COMPARABLE means with sets
    assert str(err.value) == (
        "DE.COUNTON is 'peaks' but in the analysis set 'fnr' the comparison wt-vs-ko of DE.COMPARABLE names the "
        "groups wt and ko, which have no counted sample: the controls of the peak calling and the samples in "
        "DE.EXCLUDE are not counted. Groups with counted samples: fnr. DE.COMPARABLE holds for every analysis set: "
        "the groups of its comparisons have to exist in each set that runs DE. A set that is not to be compared "
        "needs no entry in DE")
    # the groups in two sets do not make a comparison
    split = with_de(cfg(sets={"wt": "a", "ko": "b"}))
    with pytest.raises(mu.ConfigError, match=r"analysis set 'a'.*wt-vs-ko.*group ko"):
        mp.check_de_counton(split)


def test_comparison_is_checked_per_set_in_gene_mode():
    config = with_de(cfg(sets={"wt": "a", "ko": "b"}), counton=None)
    with pytest.raises(mu.ConfigError, match=r"DE: the analysis set 'a'.*group ko.*wt-vs-ko"):
        mp.check_analysis_sets(config)
    mp.check_analysis_sets(with_de(cfg(sets={"wt": "a", "ko": "a"}), counton=None))
    # without sets nothing changes here
    mp.check_analysis_sets(with_de(cfg(), counton=None, comparable={"x": [["wt"], ["nogroup"]]}))


# --------------------------------------------------------------------------- #
# PEAKS: options per set, controls and their FILTER
# --------------------------------------------------------------------------- #


def test_run_options_are_compared_inside_a_set_only():
    config = cfg(sets={"wt": "a", "ko": "b"})
    config["PEAKS"]["CHIPQC"] = True
    config["PEAKS"][ID]["wt"]["macs3"]["OPTIONS"]["MULTI"] = "--title A"
    config["PEAKS"][ID]["ko"]["macs3"]["OPTIONS"]["MULTI"] = "--title B"
    mp.check_peak_options(config)
    for cond in ("wt", "ko"):
        config["SETTINGS"][ID][cond]["SET"] = "a"
    with pytest.raises(mu.ConfigError, match=r"MULTI of macs3 differs between conditions.*analysis set 'a'"):
        mp.check_peak_options(config)
    del config["SETTINGS"][ID]["wt"]["SET"], config["SETTINGS"][ID]["ko"]["SET"]
    with pytest.raises(mu.ConfigError, match="MULTI of macs3 differs between conditions") as err:
        mp.check_peak_options(config)
    assert "analysis set" not in str(err.value)


def test_control_takes_the_filter_of_its_own_entry():
    config = cfg(sets={"wt": "a", "ko": "b"})
    config["PEAKS"][ID]["ko"]["COMPARABLE"] = {"ip1": f"{ID}/wt/in1", "ip2": f"{ID}/wt/in1"}
    config["PEAKS"][ID]["wt"]["macs3"]["OPTIONS"]["FILTER"] = "-q 10"
    called = [f"{ID}/ko/{x}" for x in NAMES["ko"]]
    pool = called + [f"{ID}/wt/{x}" for x in NAMES["wt"]]
    assert mp.peak_control_filters(config, "macs3", called, pool) == {f"{ID}/wt/in1": "-q 10"}


def test_control_without_an_entry_takes_the_filter_of_its_ip():
    config = with_inputs(cfg(conds=("wt", "ko", "inp"), sets={"wt": "a", "ko": "b"}))
    config["PEAKS"][ID]["ko"]["macs3"]["OPTIONS"]["FILTER"] = "-q 10"
    pool = [f"{ID}/{c}/{x}" for c in ("wt", "ko", "inp") for x in NAMES[c]]
    wt = [f"{ID}/wt/{x}" for x in NAMES["wt"]]
    ko = [f"{ID}/ko/{x}" for x in NAMES["ko"]]
    assert mp.peak_control_filters(config, "macs3", wt, pool) == {f"{ID}/inp/in1": FILTER, f"{ID}/inp/in2": FILTER}
    assert mp.peak_control_filters(config, "macs3", ko, pool) == {f"{ID}/inp/in1": "-q 10", f"{ID}/inp/in2": "-q 10"}
    # controls of the called conditions themselves are not listed, they have their SETTINGS
    assert mp.peak_control_filters(cfg(), "macs3", wt, wt + ko) == {}


def test_one_control_with_two_filters_inside_a_set_stops():
    config = with_inputs(cfg(conds=("wt", "ko", "inp"), sets={"wt": "a", "ko": "a"}))
    config["PEAKS"][ID]["ko"]["macs3"]["OPTIONS"]["FILTER"] = "-q 10"
    with pytest.raises(mu.ConfigError, match=r"control E/inp/in1.*analysis set 'a'.*-q 10") as err:
        mp.check_peak_options(config)
    assert FILTER in str(err.value)
    # the remedy names the key, and that it takes no SET
    assert f"(PEAKS.{ID}.inp.macs3.OPTIONS.FILTER; a condition that only holds controls needs no SET for it)" in str(err.value)
    # in two sets each one filters its own copy
    config["SETTINGS"][ID]["ko"]["SET"] = "b"
    mp.check_peak_options(config)
    # and without any SET the conditions are one run
    for cond in ("wt", "ko"):
        del config["SETTINGS"][ID][cond]["SET"]
    with pytest.raises(mu.ConfigError, match=r"control E/inp/in1.*-q 10"):
        mp.check_peak_options(config)


def test_peak_filter_reads_the_carried_filter():
    """In the sub-config a control of another condition has no SETTINGS, its FILTER is carried."""
    sub = cfg(conds=("wt",))
    sample = f"{ID}/inp/in1"
    assert mp.peak_filter(sample, sub, "macs3") == ""
    sub["CONTROLFILTER"] = {"macs3": {sample: FILTER}}
    assert mp.peak_filter(sample, sub, "macs3") == FILTER
    assert mp.peak_filter(sample, sub, "macs3_PEAKS") == FILTER
    assert mp.peak_filter(f"{ID}/inp/in2", sub, "macs3") == ""
    assert mp.peak_filter(f"{ID}/wt/ip1", sub, "macs3") == FILTER


def test_hub_and_report_name_the_set():
    sub = cfg(conds=("wt", "ko"))
    samples = [f"{ID}/{c}/{x}" for c in ("wt", "ko") for x in NAMES[c]]
    assert mp.peak_hub_id(samples, sub) == "E_ko-E_wt"
    sub["PEAKS"]["CHIPQC"] = True
    sub["PEAKS"][ID]["wt"]["macs3"]["OPTIONS"]["MULTI"] = "--title 'ChIP QC' -c x.yaml"
    assert mp.peak_qc_run_option(samples, sub, "macs3", "MULTI") == "--title 'ChIP QC' -c x.yaml"
    sub["ANALYSISSET"] = "sigma"
    assert mp.peak_hub_id(samples, sub) == "sigma"
    assert mp.peak_qc_run_option(samples, sub, "macs3", "MULTI") == "--title 'ChIP QC sigma' -c x.yaml"
    sub["PEAKS"][ID]["wt"]["macs3"]["OPTIONS"]["MULTI"] = "-i QC"
    assert mp.peak_qc_run_option(samples, sub, "macs3", "MULTI") == "-i 'QC sigma'"
    sub["PEAKS"][ID]["wt"]["macs3"]["OPTIONS"]["MULTI"] = "--title=QC"
    assert mp.peak_qc_run_option(samples, sub, "macs3", "MULTI") == "'--title=QC sigma'"
    del sub["PEAKS"][ID]["wt"]["macs3"]["OPTIONS"]["MULTI"]
    assert mp.peak_qc_run_option(samples, sub, "macs3", "MULTI") == "--title sigma"
    # only the title of the report, no other option
    assert mp.peak_qc_run_option(samples, sub, "macs3", "FINGERPRINT") == ""
    # IDR without a replicate pair: the warning of both engines names the set of the run
    assert mp.peak_idr_no_pairs(sub) == (
        "PEAKIDR: IDR is switched on, but in the analysis set 'sigma' no group of SETTINGS GROUPS has two IP "
        "samples, the tables stay empty")
    assert mp.peak_idr_no_pairs(cfg()) == (
        "PEAKIDR: IDR is switched on, but no group of SETTINGS GROUPS has two IP samples, the tables stay empty")
    assert "log.warning(peak_idr_no_pairs(config))" in (REPO / "workflows" / "peakidr.smk").read_text()
    assert "log.warning(mp.peak_idr_no_pairs(config))" in inspect.getsource(mw.nf_peak_idr)


def test_track_hub_of_a_set():
    sub = {"SETTINGS": {}}
    assert mp.track_hub_uid(sub, "E/wt") == "TRACKS/E_wt"
    assert mp.track_hub_options(sub, "-n x") == "-n x"
    sub["ANALYSISSET"] = "sigma"
    assert mp.track_hub_uid(sub, "E/wt") == "TRACKS/set-sigma_"
    assert mp.track_hub_options(sub, "-n x") == "-b 'sigma' --hubshortlabel 'sigma' --hublonglabel 'TRACKS sigma' -n x"
    text = (REPO / "workflows" / "ucsc.smk").read_text()
    assert "uid = lambda wildcards: track_hub_uid(config, SETS)" in text
    assert "options = lambda wildcards: track_hub_options(config, track_options(wildcards))," in text


# --------------------------------------------------------------------------- #
# DE on consensus peaks
# --------------------------------------------------------------------------- #


def test_de_reads_the_peaks_run_of_its_set():
    sub = with_de(cfg())
    assert mp.de_peak_dir(sub, "star") == "PEAKS/star/macs3"
    assert mp.de_peak_dir(sub, "") == "PEAKS/macs3"
    assert mp.resolve_peak_env(sub) == mp.resolve_peak_env(sub, rundir=True) == "macs3"
    sub["ANALYSISSET"] = "sigma"
    assert mp.resolve_peak_env(sub) == "macs3"
    assert mp.resolve_peak_env(sub, rundir=True) == "macs3-sigma"
    assert mp.de_peak_dir(sub, "star") == "PEAKS/star/macs3-sigma"
    for name in ("deseq2_DE.smk", "edger_DE.smk"):
        text = (REPO / "workflows" / name).read_text()
        assert "DEPEAKDIR = os.sep.join([x for x in ['PEAKS', scombo, resolve_peak_env(config, rundir=True)] if x])\n" in text, name


def test_ip_of_one_set_that_is_control_in_another_stays_a_de_sample(tmp_path, monkeypatch):
    """Controls are resolved per set: in its own set the sample is called and counted."""
    config = cfg(conds=("wt", "ko", "fnr"), sets={"wt": "sigma", "ko": "sigma", "fnr": "fnr"})
    for cond in ("wt", "ko"):
        config["SETTINGS"][ID][cond]["SAMPLES"] = ["ip1", "ip2"]
        config["SETTINGS"][ID][cond]["GROUPS"] = [cond, cond]
    config["PEAKS"]["COMPARABLE"] = {}
    config["PEAKS"][ID]["fnr"]["COMPARABLE"] = {"ip1": f"{ID}/wt/ip2", "ip2": f"{ID}/wt/ip2"}
    with_de(config, conds=["wt", "ko"])
    _fastq(tmp_path, monkeypatch, config)
    samples = mp.get_samples_postprocess(config, "DE")
    assert f"{ID}/wt/ip2" in samples and len(samples) == 4
    # without sets it is the control of the run and not counted
    for cond in ("wt", "ko", "fnr"):
        del config["SETTINGS"][ID][cond]["SET"]
    config["DE"][ID]["fnr"] = copy.deepcopy(config["DE"][ID]["wt"])
    with_de_all = mp.get_samples_postprocess(config, "DE")
    assert f"{ID}/wt/ip2" not in with_de_all


# --------------------------------------------------------------------------- #
# Generation
# --------------------------------------------------------------------------- #


def test_peaks_is_generated_once_per_set(tmp_path, monkeypatch):
    config = with_inputs(cfg(conds=("wt", "ko", "fnr", "inp"), sets={"wt": "sigma", "ko": "sigma", "fnr": "fnr"}))
    files = _generate(config, "PEAKS", tmp_path, monkeypatch)
    assert sorted(files) == ["set-fnr_star_PEAKS_macs3_subsnake.smk", "set-sigma_star_PEAKS_macs3_subsnake.smk"]
    text, sub = files["set-sigma_star_PEAKS_macs3_subsnake.smk"]
    assert "\ncombo = 'star/macs3-sigma'\n" in text and "\nscombo = 'star'\n" in text
    assert sub["ANALYSISSET"] == "sigma"
    assert sorted(sub["SETTINGS"][ID]) == ["ko", "wt"]
    assert sorted(sub["PEAKS"][ID]) == ["ko", "wt"]
    assert sub["SAMPLES"] == [f"{ID}/{c}/{x}" for c in ("wt", "ko") for x in sorted(NAMES[c])]
    assert sorted(sub["CONTROLSAMPLES"]) == sorted(f"{ID}/{c}/{x}" for c in ("fnr", "inp") for x in NAMES[c])
    assert sub["CONTROLFILTER"] == {"macs3": {f"{ID}/inp/in1": FILTER, f"{ID}/inp/in2": FILTER}}
    assert sub["PEAKSENV"] == "macs3"
    text, sub = files["set-fnr_star_PEAKS_macs3_subsnake.smk"]
    assert "\ncombo = 'star/macs3-fnr'\n" in text
    assert sub["ANALYSISSET"] == "fnr" and sorted(sub["SETTINGS"][ID]) == ["fnr"]
    assert sub["SAMPLES"] == [f"{ID}/fnr/ip1", f"{ID}/fnr/ip2"]
    assert Path("SubSnakes/set-fnr_star_PEAKS_macs3_subconfig.json").is_file()


def test_set_at_the_id_level_generates_one_set(tmp_path, monkeypatch):
    config = cfg(idset="all")
    files = _generate(config, "PEAKS", tmp_path, monkeypatch)
    assert list(files) == ["set-all_star_PEAKS_macs3_subsnake.smk"]
    sub = files["set-all_star_PEAKS_macs3_subsnake.smk"][1]
    assert sub["ANALYSISSET"] == "all" and "CONTROLFILTER" not in sub
    assert sub.get("CONTROLSAMPLES", []) == []


def test_ip_in_one_set_and_control_in_another(tmp_path, monkeypatch):
    """The control is filtered in the set that uses it, with the FILTER of its own entry."""
    config = cfg(conds=("wt", "fnr"), sets={"wt": "sigma", "fnr": "fnr"})
    config["PEAKS"][ID]["wt"]["macs3"]["OPTIONS"]["FILTER"] = "-q 10"
    config["PEAKS"][ID]["fnr"]["COMPARABLE"] = {"ip1": f"{ID}/wt/in1", "ip2": f"{ID}/wt/in1"}
    files = _generate(config, "PEAKS", tmp_path, monkeypatch)
    sub = files["set-fnr_star_PEAKS_macs3_subsnake.smk"][1]
    assert sub["CONTROLFILTER"] == {"macs3": {f"{ID}/wt/in1": "-q 10"}}
    assert "CONTROLFILTER" not in files["set-sigma_star_PEAKS_macs3_subsnake.smk"][1]


def test_without_set_peaks_is_generated_as_before(tmp_path, monkeypatch):
    files = _generate(cfg(), "PEAKS", tmp_path, monkeypatch)
    assert list(files) == ["allconditions_star_PEAKS_macs3_subsnake.smk"]
    text, sub = files["allconditions_star_PEAKS_macs3_subsnake.smk"]
    assert "\ncombo = 'star/macs3'\n" in text
    assert "ANALYSISSET" not in sub and "CONTROLFILTER" not in sub and "CONTROLSAMPLES" not in sub
    assert sorted(sub["SETTINGS"][ID]) == ["ko", "wt"]
    assert Path("SubSnakes/allconditions_star_PEAKS_macs3_subconfig.json").is_file()


def test_without_set_nextflow_generates_as_before(tmp_path, monkeypatch):
    """A config without SET keeps its one Nextflow run over all conditions, with the file
    names and the sub-config it had before Nextflow knew analysis sets."""
    config = cfg()
    _fastq(tmp_path, monkeypatch, config)
    monkeypatch.setattr(mw, "workflowpath", str(REPO / "workflows"))
    monkeypatch.setattr(mw, "envpath", str(REPO / "envs") + os.sep)
    conds = mp.get_conditions(config)
    _pre, sub, _post = mw.get_processes(config)
    combos = mw.get_combo(sub, config, conds)
    mp.create_skeleton("SubFlows", None)
    jobs = mw.nf_make_post(
        "PEAKS", config, mp.get_samples_postprocess(config, "PEAKS"), conds, "SubFlows", "INFO", combinations=combos
    )
    assert jobs and len(jobs) == 1, jobs
    assert os.path.basename(jobs[0][1]) == "allconditions_star_PEAKS_macs3_subconfig.json"
    subconf = json.loads(Path(jobs[0][1]).read_text())
    assert "ANALYSISSET" not in subconf and "CONTROLFILTER" not in subconf
    assert sorted(subconf["SETTINGS"][ID]) == ["ko", "wt"]


def test_without_set_a_control_only_condition_gets_the_filter_of_its_ip(tmp_path, monkeypatch):
    """The one change for configs without SET: such a control was filtered without FILTER."""
    config = with_inputs(cfg(conds=("wt", "ko", "inp")))
    files = _generate(config, "PEAKS", tmp_path, monkeypatch)
    sub = files["allconditions_star_PEAKS_macs3_subsnake.smk"][1]
    assert "ANALYSISSET" not in sub
    assert sub["CONTROLFILTER"] == {"macs3": {f"{ID}/inp/in1": FILTER, f"{ID}/inp/in2": FILTER}}


def test_de_on_peaks_is_generated_per_set(tmp_path, monkeypatch):
    config = cfg(conds=("wt", "ko", "fnr", "inp"), sets={"wt": "sigma", "ko": "sigma", "fnr": "b", "inp": "b"})
    config["SETTINGS"][ID]["inp"]["SAMPLES"] = ["ip1", "ip2"]
    config["SETTINGS"][ID]["inp"]["GROUPS"] = ["ko", "ko"]
    config["SETTINGS"][ID]["fnr"]["GROUPS"] = ["wt", "wt"]
    for cond in ("wt", "ko"):
        config["SETTINGS"][ID][cond]["SAMPLES"] = ["ip1", "ip2"]
        config["SETTINGS"][ID][cond]["GROUPS"] = [cond, cond]
    config["PEAKS"]["COMPARABLE"] = {}
    with_de(config)
    files = _generate(config, "DE", tmp_path, monkeypatch)
    assert sorted(files) == [
        "set-b_star_DE_deseq2_subsnake.smk", "set-b_star_DE_edger_subsnake.smk",
        "set-sigma_star_DE_deseq2_subsnake.smk", "set-sigma_star_DE_edger_subsnake.smk",
    ]
    text, sub = files["set-b_star_DE_edger_subsnake.smk"]
    assert "\ncombo = 'star/edger_DE-b'\n" in text
    assert sub["ANALYSISSET"] == "b" and sub["DE"]["PEAKTOOL"] == "macs3"
    assert sub["SAMPLES"] == [f"{ID}/{c}/{x}" for c in ("fnr", "inp") for x in ("ip1", "ip2")]
    assert sub["DE"]["COMPARABLE"] == {"wt-vs-ko": [["wt"], ["ko"]]}
    assert mp.de_peak_dir(sub, "star") == "PEAKS/star/macs3-b"
    sub = files["set-sigma_star_DE_deseq2_subsnake.smk"][1]
    assert sub["SAMPLES"] == [f"{ID}/{c}/{x}" for c in ("wt", "ko") for x in ("ip1", "ip2")]
    assert sorted(sub["SETTINGS"][ID]) == ["ko", "wt"]


def test_without_set_de_is_generated_as_before(tmp_path, monkeypatch):
    files = _generate(with_de(cfg()), "DE", tmp_path, monkeypatch)
    assert sorted(files) == ["allconditions_star_DE_deseq2_subsnake.smk", "allconditions_star_DE_edger_subsnake.smk"]
    text, sub = files["allconditions_star_DE_deseq2_subsnake.smk"]
    assert "\ncombo = 'star/deseq2_DE'\n" in text and "ANALYSISSET" not in sub
    assert mp.de_peak_dir(sub, "star") == "PEAKS/star/macs3"


def test_tracks_is_generated_per_set(tmp_path, monkeypatch):
    config = with_step(cfg(sets={"wt": "a", "ko": "b"}), "TRACKS")
    files = _generate(config, "TRACKS", tmp_path, monkeypatch)
    assert sorted(files) == ["set-a_star_TRACKS_ucsc_subsnake.smk", "set-b_star_TRACKS_ucsc_subsnake.smk"]
    sub = files["set-b_star_TRACKS_ucsc_subsnake.smk"][1]
    assert sub["ANALYSISSET"] == "b" and sorted(sub["SETTINGS"][ID]) == ["ko"] and "SHAREDCONDITIONS" not in sub
    assert mp.track_hub_uid(sub, "E/ko") == "TRACKS/set-b_"
    config = with_step(cfg(), "TRACKS")
    files = _generate(config, "TRACKS", tmp_path / "noset", monkeypatch)
    assert list(files) == ["allconditions_star_TRACKS_ucsc_subsnake.smk"]
    assert "ANALYSISSET" not in files["allconditions_star_TRACKS_ucsc_subsnake.smk"][1]


def test_sets_do_not_leak_between_the_sub_configs_of_a_step(tmp_path, monkeypatch):
    """A set without a control from outside must not inherit CONTROLFILTER of the one before."""
    config = with_inputs(cfg(conds=("wt", "ko", "inp"), sets={"wt": "a", "ko": "b"}))
    config["PEAKS"][ID]["ko"]["COMPARABLE"] = {"ip1": "in1", "ip2": "in1"}
    files = _generate(config, "PEAKS", tmp_path, monkeypatch)
    assert "CONTROLFILTER" in files["set-a_star_PEAKS_macs3_subsnake.smk"][1]
    assert "CONTROLFILTER" not in files["set-b_star_PEAKS_macs3_subsnake.smk"][1]


def test_tools_of_a_step_keep_the_order_of_the_config(tmp_path, monkeypatch):
    """The tools went through a set of tuples: the order of the sub-workflows of a step, and
    with it of the calls, followed the hash seed of the interpreter (six tools: one order of
    720 is the one of the config)."""
    config = cfg()
    _fastq(tmp_path, monkeypatch, config)
    config["PEAKS"]["TOOLS"] = {name: name for name in ("t6", "t2", "t5", "t1", "t4", "t3")}
    tools, _configs = mw.create_subworkflow(config, "PEAKS", [(ID, "wt"), (ID, "ko")], stage="POST")
    assert tools == [[name, name] for name in ("t6", "t2", "t5", "t1", "t4", "t3")]
    assert "set(tuple(x)" not in inspect.getsource(mw._make_post_set)


def test_skipped_condition_is_named_once(tmp_path, monkeypatch, caplog):
    config = with_inputs(cfg(conds=("wt", "ko", "inp"), sets={"wt": "a", "ko": "b"}))
    with caplog.at_level(logging.WARNING):
        _generate(config, "PEAKS", tmp_path, monkeypatch)
    hits = [x.getMessage() for x in caplog.records if "has no entry for PEAKS" in x.getMessage() and "E/inp" in x.getMessage()]
    assert len(hits) == 1, hits


# --------------------------------------------------------------------------- #
# Summary
# --------------------------------------------------------------------------- #


def test_summary_collects_the_snippets_in_a_fixed_order(tmp_path, monkeypatch):
    """The snippets were taken in the order the file system lists them and each one was put
    in front of the others of its step: the tabs of tools and sets came mixed, in an order
    that could differ between two runs of the same config."""
    monkeypatch.chdir(tmp_path)
    names = {"star": ["edger_DE-tau", "deseq2_DE-sigma", "dexseq_DEU", "edger_DE-sigma", "deseq2_DE-tau"],
             "hisat2": ["deseq2_DE-sigma"]}
    for combo, snippets in names.items():
        for name in snippets:
            step = "Differential Exon Usage" if name.endswith("DEU") else "Differential Gene Expression"
            snippet = tmp_path / "REPORTS/SUMMARY/RmdSnippets" / combo / f"{name}.Rmd"
            snippet.parent.mkdir(parents=True, exist_ok=True)
            snippet.write_text(f"# {step} {{.tabset}} \n\n## {name} {combo}\n\ntext of {name}\n")
    # the Nextflow templates name their files without the directory, the rules with it
    with open(tmp_path / "REPORTS/SUMMARY/RmdSnippets/star/dexseq_DEU.Rmd", "a") as snippet:
        snippet.write("DEU_X_star_a-vs-b_table_results.tsv.gz\nfig.1 <- 'DEU_X_star_a-vs-b_figure_MA.png'\n"
                      "fig.1 <- '/run/DEU/star/dexseq_DEU/Figures/DEU_X_star_a-vs-b_figure_MA.png'\n")
    lines = "".join(mw._summary_snippets(["header\n"], ["star", "hisat2", "star"]))
    assert lines.startswith("header\n")
    headings = [x[2:].strip() for x in lines.splitlines() if x.startswith("# ") or x.startswith("## ")]
    assert headings == [
        "Differential Gene Expression {.tabset}", "deseq2_DE-sigma hisat2", "deseq2_DE-sigma star",
        "deseq2_DE-tau star", "edger_DE-sigma star", "edger_DE-tau star",
        "Differential Exon Usage {.tabset}", "dexseq_DEU star",
    ]
    assert lines.count("text of ") == 6
    results = tmp_path / "DEU/star/dexseq_DEU"
    assert lines.splitlines()[-3:] == [
        f"{results}/Tables/DEU_X_star_a-vs-b_table_results.tsv.gz",
        f"fig.1 <- '{results}/Figures/DEU_X_star_a-vs-b_figure_MA.png'",
        "fig.1 <- '/run/DEU/star/dexseq_DEU/Figures/DEU_X_star_a-vs-b_figure_MA.png'",
    ]


def test_summary_snippet_of_every_template_lies_below_the_directory_of_the_set():
    """{combo} ends with <tool>-<set>, {scombo} is the same for all sets: a snippet path built
    from {scombo} is one file for all sets of a step (dexseq_DEU.smk did that)."""
    names = [f"{tool}_{step}" for step, tools in (("DE", ("deseq2", "edger")), ("DEU", ("dexseq", "edger")),
                                                  ("DAS", ("diego", "edger")), ("DTU", ("dexseq", "drimseq", "spit"))) for tool in tools]
    for name in names:
        lines = [x for x in (REPO / "workflows" / f"{name}.smk").read_text().splitlines() if "RmdSnippets" in x]
        assert len(lines) == 1 and 'expand("REPORTS/SUMMARY/RmdSnippets/{combo}.Rmd", combo=combo)' in lines[0], (name, lines)
        if name.endswith("_DTU"):
            continue  # the DTU templates of Nextflow write no snippet
        lines = [x for x in (REPO / "workflows" / f"{name}.nf").read_text().splitlines() if "RmdSnippets" in x]
        assert len(lines) == 1 and '"REPORTS/SUMMARY/RmdSnippets/${SCOMBO}.Rmd"' in lines[0], (name, lines)


@pytest.mark.parametrize("name,heading", [("deseq2_DE-sigma", "## DESEQ2 sigma  {.tabset}"), ("deseq2_DE", "## DESEQ2  {.tabset}")])
def test_summary_snippet_names_the_set(tmp_path, name, heading):
    """The set is a heading of its own next to the tool: one report, a tab per set."""
    files = [
        f"/x/DE/star/{name}/Tables/DE_DESEQ2_star_wt-vs-ko_table_results.tsv.gz",
        f"/x/DE/star/{name}/Figures/DE_DESEQ2_star_wt-vs-ko_figure_MA.png",
    ]
    out = tmp_path / "RmdSnippets" / "star" / f"{name}.Rmd"
    script = REPO / "scripts" / "Analysis" / "RmdCreator.py"
    done = subprocess.run(
        [sys.executable, str(script), "--files", *files, "--output", str(out), "--env", "deseq2_DE"],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert done.returncode == 0 and out.is_file(), done.stderr
    lines = out.read_text().splitlines()
    assert heading in [x.rstrip() for x in lines], lines[:6]
    assert lines[0].startswith("# Differential Gene Expression")


def test_summary_snippet_shows_the_full_result_table(tmp_path):
    """The Sig, SigDOWN and SigUP tables of a comparison have the name of the full table
    ("results"): the last file of --files won, the edgeR rule lists SigUP last."""
    tables = "/x/DE/star/edger_DE/Tables"
    name = "DE_EDGER_star_wt-vs-ko_table_results.tsv.gz"
    files = [f"{tables}/{prefix}{name}" for prefix in ("", "Sig_", "SigDOWN_", "SigUP_")]
    out = tmp_path / "RmdSnippets" / "star" / "edger_DE.Rmd"
    script = REPO / "scripts" / "Analysis" / "RmdCreator.py"
    for order in (files, files[::-1]):
        done = subprocess.run(
            [sys.executable, str(script), "--files", *order, "--output", str(out), "--env", "edger_DE"],
            cwd=tmp_path, capture_output=True, text=True,
        )
        assert done.returncode == 0 and out.is_file(), done.stderr
        listed = [x for x in out.read_text().splitlines() if x.endswith(".tsv.gz")]
        assert listed == [f"{tables}/{name}"], listed
    # without the full table the table of all significant features stands for it
    figure = "/x/DE/star/edger_DE/Figures/DE_EDGER_star_wt-vs-ko_figure_MD.png"
    done = subprocess.run(
        [sys.executable, str(script), "--files", figure, *files[1:][::-1], "--output", str(out), "--env", "edger_DE"],
        cwd=tmp_path, capture_output=True, text=True,
    )
    assert done.returncode == 0, done.stderr
    assert [x for x in out.read_text().splitlines() if x.endswith(".tsv.gz")] == [f"{tables}/Sig_{name}"]
