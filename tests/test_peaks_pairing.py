import copy
import json
import os
import re
import shlex
import shutil
from pathlib import Path

import pytest

pytest.importorskip("snakemake")

import MONSDA.Params as mp  # noqa: E402
import MONSDA.Utils as mu  # noqa: E402
import MONSDA.Workflows as mw  # noqa: E402

REPO = Path(__file__).resolve().parents[1]

# macs2.smk and macs2.nf are the templates of macs3 up to the name of the tool and
# MACS3_NUM_THREADS, compared as whole files in test_peaks_nf_parity.py
# (test_macs2_template_is_the_macs3_template). The tests that read a template or generate a
# workflow from it run for macs3; both tools stay where MONSDA decides by the name of the tool.
ONE_TOOL = ["macs3"]

COND = "Test"
NAMES = ["ip1", "ip2", "ip3", "in1"]
SAMPLES = [os.path.join(COND, x) for x in NAMES]

CONFIG = {
    "SETTINGS": {
        COND: {
            "SAMPLES": list(NAMES),
            "SEQUENCING": "single",
            "REFERENCE": "GENOMES/ref.fa",
            "ANNOTATION": {"GTF": "GENOMES/ref.gtf"},
            "IP": "wiggle",
        }
    },
    "PEAKS": {
        "COMPARABLE": {"ip1": "in1"},
        COND: {"macs2": {"OPTIONS": {"FINDPEAKS": {"-g": "hs"}}}},
    },
}

CONFIG_NO_COMPARABLE = copy.deepcopy(CONFIG)
del CONFIG_NO_COMPARABLE["PEAKS"]["COMPARABLE"]


def S(name):
    return os.path.join(COND, name)


def names(samples):
    return [os.path.basename(x) for x in samples]


def test_set_pairing_keeps_ips_without_control():
    assert names(mp.set_pairing(SAMPLES, CONFIG)) == ["ip1", "ip2", "ip3"]


def test_get_pairing_with_control_returns_c_flag():
    ret = mp.get_pairing(S("ip1"), "sorted", CONFIG, SAMPLES, "combo")
    assert ret.startswith("-c MAPPED/combo/")
    assert ret.endswith("in1_mapped_sorted.bam")


def test_get_pairing_without_control_is_empty():
    assert mp.get_pairing(S("ip2"), "sorted", CONFIG, SAMPLES, "combo") == ""


def test_get_pairing_without_control_warns_not_errors(caplog):
    with caplog.at_level("DEBUG"):
        mp.get_pairing(S("ip2"), "sorted", CONFIG, SAMPLES, "combo")
    msgs = [r for r in caplog.records if "ip2" in r.getMessage()]
    assert any(r.levelname == "WARNING" for r in msgs)
    assert not any(r.levelname == "ERROR" for r in caplog.records)


def test_no_comparable_keeps_all_samples():
    ret = mp.set_pairing(SAMPLES, CONFIG_NO_COMPARABLE)
    assert sorted(names(ret)) == ["in1", "ip1", "ip2", "ip3"]


def test_get_peak_controls():
    assert mp.get_peak_controls(CONFIG, SAMPLES) == {S("in1")}


def test_get_peak_controls_condition_level():
    # a condition level COMPARABLE replaces the step level one for its condition
    cfg = copy.deepcopy(CONFIG)
    cfg["PEAKS"][COND]["COMPARABLE"] = {"ip2": "in2"}
    samples = SAMPLES + [S("in2")]
    cfg["SETTINGS"][COND]["SAMPLES"].append("in2")
    assert mp.get_peak_controls(cfg, samples) == {S("in2")}


def test_nf_peaksamples_mark_controls(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for n in NAMES:
        (tmp_path / "FASTQ" / COND).mkdir(parents=True, exist_ok=True)
        (tmp_path / "FASTQ" / COND / f"{n}.fastq.gz").touch()
    cfg = copy.deepcopy(CONFIG)
    cfg.update(
        {
            "BINS": "",
            "MAXTHREADS": "2",
            "PEAKSENV": "macs2",
            "PEAKSBIN": "macs2",
        }
    )
    cfgfile = tmp_path / "config.json"
    cfgfile.write_text(json.dumps(cfg))
    ret = mw.nf_fetch_params(str(cfgfile), condition=(COND,), combi=("combo", ""))
    p = COND + os.sep
    assert ret["PEAKSAMPLES"] == f"{p}ip1:{p}in1,{p}ip2,{p}ip3"
    assert "PEAKSAMPLEBACKGROUND" not in ret


# --------------------------------------------------------------------------- #
# Controls are resolved per condition
# --------------------------------------------------------------------------- #


def SC(cond, name):
    return os.path.join(cond, name)


def make_cfg(conds, comparable=None, cond_comparable=None):
    cfg = {
        "SETTINGS": {
            c: {
                "SAMPLES": list(n),
                "SEQUENCING": "single",
                "REFERENCE": "GENOMES/ref.fa",
                "ANNOTATION": {"GTF": "GENOMES/ref.gtf"},
                "IP": "wiggle",
            }
            for c, n in conds.items()
        },
        "PEAKS": {c: {"macs2": {"OPTIONS": {"FINDPEAKS": {"-g": "hs"}}}} for c in conds},
    }
    if comparable is not None:
        cfg["PEAKS"]["COMPARABLE"] = comparable
    for c, comp in (cond_comparable or {}).items():
        cfg["PEAKS"][c]["COMPARABLE"] = comp
    allsamples = [SC(c, x) for c, n in conds.items() for x in n]
    return cfg, allsamples


def test_bare_control_prefers_own_condition():
    cfg, allsamples = make_cfg(
        {"A": ["ip1", "in1"], "B": ["ip2", "in1"]}, {"ip1": "in1", "ip2": "in1"}
    )
    assert mp.resolve_peak_control(SC("A", "ip1"), cfg, allsamples) == SC("A", "in1")
    assert mp.resolve_peak_control(SC("B", "ip2"), cfg, allsamples) == SC("B", "in1")


def test_same_name_in_other_condition_stays_ip():
    cfg, allsamples = make_cfg({"A": ["ip1", "in1"], "B": ["in1"]}, {"ip1": "in1"})
    ret = mp.set_pairing(allsamples, cfg)
    assert SC("B", "in1") in ret
    assert SC("A", "in1") not in ret


def test_bare_control_falls_back_to_single_other_condition():
    cfg, allsamples = make_cfg({"A": ["ip1"], "B": ["in1"]}, {"ip1": "in1"})
    assert mp.resolve_peak_control(SC("A", "ip1"), cfg, allsamples) == SC("B", "in1")


def test_ambiguous_bare_control_raises():
    cfg, allsamples = make_cfg(
        {"A": ["ip1"], "B": ["in1"], "C": ["in1"]}, {"ip1": "in1"}
    )
    with pytest.raises(ValueError, match="in1"):
        mp.resolve_peak_control(SC("A", "ip1"), cfg, allsamples)


def test_ambiguous_bare_control_is_not_swallowed_by_callers():
    cfg, allsamples = make_cfg(
        {"A": ["ip1"], "B": ["in1"], "C": ["in1"]}, {"ip1": "in1"}
    )
    with pytest.raises(ValueError, match="in1"):
        mp.set_pairing(allsamples, cfg)
    with pytest.raises(ValueError, match="in1"):
        mp.get_pairing(SC("A", "ip1"), "sorted", cfg, allsamples, "combo")


def test_qualified_control_is_taken_as_given():
    cfg, allsamples = make_cfg(
        {"A": ["ip1"], "B": ["in1"], "C": ["in1"]}, {"ip1": SC("C", "in1")}
    )
    assert mp.resolve_peak_control(SC("A", "ip1"), cfg, allsamples) == SC("C", "in1")
    assert SC("B", "in1") in mp.set_pairing(allsamples, cfg)
    assert SC("C", "in1") not in mp.set_pairing(allsamples, cfg)


def test_condition_level_comparable_is_scoped():
    cfg, allsamples = make_cfg(
        {"A": ["ip1", "in1"], "B": ["ip1", "in1"]},
        cond_comparable={"A": {"ip1": "in1"}},
    )
    assert mp.resolve_peak_control(SC("A", "ip1"), cfg, allsamples) == SC("A", "in1")
    assert mp.resolve_peak_control(SC("B", "ip1"), cfg, allsamples) is None
    ret = mp.set_pairing(allsamples, cfg)
    assert SC("B", "in1") in ret
    assert SC("A", "in1") not in ret


def test_list_valued_comparable_is_rejected():
    cfg, allsamples = make_cfg({"A": ["ip1", "in1", "in2"]}, {"ip1": ["in1", "in2"]})
    with pytest.raises(ValueError, match="list"):
        mp.resolve_peak_control(SC("A", "ip1"), cfg, allsamples)


def test_get_pairing_uses_own_condition_control():
    cfg, allsamples = make_cfg(
        {"A": ["ip1", "in1"], "B": ["ip2", "in1"]}, {"ip1": "in1", "ip2": "in1"}
    )
    ret = mp.get_pairing(SC("B", "ip2"), "sorted", cfg, allsamples, "combo")
    assert ret == "-c MAPPED/combo/B/in1_mapped_sorted.bam"


def test_nextflow_peaksamples_uses_resolved_controls(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    cfg, _ = make_cfg(
        {"A": ["ip1", "in1"], "B": ["ip2", "in1"]}, {"ip1": "in1", "ip2": "in1"}
    )
    cfg.update(
        {"BINS": "", "MAXTHREADS": "2", "PEAKSENV": "macs2", "PEAKSBIN": "macs2"}
    )
    for c, n in (("A", ["ip1", "in1"]), ("B", ["ip2", "in1"])):
        (tmp_path / "FASTQ" / c).mkdir(parents=True)
        for x in n:
            (tmp_path / "FASTQ" / c / f"{x}.fastq.gz").touch()
    cfgfile = tmp_path / "config.json"
    cfgfile.write_text(json.dumps(cfg))
    ret = mw.nf_fetch_params(str(cfgfile), condition=("A",), combi=("combo", ""))
    assert ret["PEAKSAMPLES"] == "A/ip1:A/in1,B/ip2:B/in1"


def test_qualified_key_is_taken_as_given():
    cfg, allsamples = make_cfg(
        {"A": ["ip1", "inA", "inB"], "B": ["ip1", "inB"]},
        {SC("A", "ip1"): "inA", SC("B", "ip1"): "inB"},
    )
    assert mp.resolve_peak_control(SC("A", "ip1"), cfg, allsamples) == SC("A", "inA")
    assert mp.resolve_peak_control(SC("B", "ip1"), cfg, allsamples) == SC("B", "inB")
    ret = mp.set_pairing(allsamples, cfg)
    assert SC("A", "ip1") in ret and SC("B", "ip1") in ret
    assert SC("A", "inA") not in ret and SC("B", "inB") not in ret
    # the A/inB sample has no entry and is an IP
    assert SC("A", "inB") in ret


def test_qualified_key_wins_over_bare_key():
    cfg, allsamples = make_cfg(
        {"A": ["ip1", "inA", "inX"]}, {"ip1": "inX", SC("A", "ip1"): "inA"}
    )
    assert mp.resolve_peak_control(SC("A", "ip1"), cfg, allsamples) == SC("A", "inA")


def test_set_and_get_pairing_agree_on_cross_condition_control():
    # control only in another condition, both callers get the same pool
    cfg, pool = make_cfg({"A": ["ip1"], "B": ["in1"]}, {"ip1": "in1"})
    ips = mp.set_pairing(pool, cfg)
    assert ips == [SC("A", "ip1")]
    assert mp.get_pairing(SC("A", "ip1"), "sorted", cfg, pool, "combo") == (
        "-c MAPPED/combo/B/in1_mapped_sorted.bam"
    )


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_snakemake_templates_use_one_pool(tool):
    text = (REPO / "workflows" / f"{tool}.smk").read_text()
    assert "PEAKPOOL = config.get('SAMPLES', get_samples_postprocess(config, 'PEAKS'))" in text
    # controls are also searched in the samples of conditions skipped for the step
    assert "PEAKCONTROLPOOL = PEAKPOOL + config.get('CONTROLSAMPLES', [])" in text
    assert "set_pairing(PEAKPOOL, config, PEAKCONTROLPOOL)" in text
    # the control is read from the filtered BAMs, as input and as -c argument, same pool
    assert "get_pairing(wildcards.file, wildcards.type, config, PEAKCONTROLPOOL, bamdir=PEAKFILTERDIR)" in text
    assert "peak_control_bam(wildcards.file, wildcards.type, config, PEAKCONTROLPOOL, bamdir=PEAKFILTERDIR)" in text
    assert "set_pairing(SAMPLES" not in text


# --------------------------------------------------------------------------- #
# Configured controls have to exist, COMPARABLE has to be sane
# --------------------------------------------------------------------------- #


def _nf_params(tmp_path, monkeypatch, conds, comparable, exclude=None, tweak=None):
    monkeypatch.chdir(tmp_path)
    cfg, _ = make_cfg(conds, comparable)
    if exclude is not None:
        cfg["PEAKS"]["EXCLUDE"] = exclude
    if tweak is not None:
        tweak(cfg)
    cfg.update({"BINS": "", "MAXTHREADS": "2", "PEAKSENV": "macs2", "PEAKSBIN": "macs2"})
    for c, n in conds.items():
        (tmp_path / "FASTQ" / c).mkdir(parents=True, exist_ok=True)
        for x in n:
            (tmp_path / "FASTQ" / c / f"{x}.fastq.gz").touch()
    cfgfile = tmp_path / "config.json"
    cfgfile.write_text(json.dumps(cfg))
    first = next(iter(conds))
    return mw.nf_fetch_params(str(cfgfile), condition=(first,), combi=("combo", ""))


def test_missing_bare_control_raises():
    cfg, pool = make_cfg({"A": ["ip1", "in1"]}, {"ip1": "in1_typo"})
    with pytest.raises(mu.ConfigError, match="in1_typo") as e:
        mp.resolve_peak_control(SC("A", "ip1"), cfg, pool)
    assert "A/ip1" in str(e.value) and "A/in1" in str(e.value)
    with pytest.raises(mu.ConfigError, match="in1_typo"):
        mp.set_pairing(pool, cfg)
    with pytest.raises(mu.ConfigError, match="in1_typo"):
        mp.get_pairing(SC("A", "ip1"), "sorted", cfg, pool, "combo")


def test_missing_qualified_control_raises():
    cfg, pool = make_cfg({"A": ["ip1"], "B": ["in1"]}, {"ip1": "C/in1"})
    with pytest.raises(mu.ConfigError, match="C/in1"):
        mp.resolve_peak_control(SC("A", "ip1"), cfg, pool)


def test_comparable_key_matching_no_sample_raises():
    cfg, pool = make_cfg({"A": ["ip1", "in1"]}, {"ip1_typo": "in1"})
    with pytest.raises(mu.ConfigError, match="ip1_typo"):
        mp.set_pairing(pool, cfg)
    cfg, pool = make_cfg({"A": ["ip1", "in1"]}, {"B/ip1": "in1"})
    with pytest.raises(mu.ConfigError, match="B/ip1"):
        mp.set_pairing(pool, cfg)


def test_condition_level_key_is_checked_in_its_condition():
    cfg, pool = make_cfg(
        {"A": ["ip1", "in1"], "B": ["ip2", "in2"]},
        cond_comparable={"A": {"ip2": "in1"}, "B": {"ip2": "in2"}},
    )
    with pytest.raises(mu.ConfigError, match="ip2"):
        mp.set_pairing(pool, cfg)


def test_empty_comparable_means_all_samples_are_ips():
    cfg, pool = make_cfg({"A": ["ip1", "in1"]}, {})
    assert mp.set_pairing(pool, cfg) == pool
    assert mp.resolve_peak_control(SC("A", "ip1"), cfg, pool) is None
    assert mp.get_pairing(SC("A", "ip1"), "sorted", cfg, pool, "combo") == ""


def test_non_dict_comparable_raises_config_error():
    cfg, pool = make_cfg({"A": ["ip1", "in1"]}, "ip1:in1")
    with pytest.raises(mu.ConfigError, match="COMPARABLE"):
        mp.set_pairing(pool, cfg)
    with pytest.raises(mu.ConfigError, match="COMPARABLE"):
        mp.get_pairing(SC("A", "ip1"), "sorted", cfg, pool, "combo")


def test_nextflow_excluded_samples_leave_the_pool(tmp_path, monkeypatch):
    # ip2 is excluded: not called, and the pool for control lookup is the same one
    ret = _nf_params(
        tmp_path, monkeypatch, {"A": ["ip1", "ip2", "in1"]}, {"ip1": "in1"}, exclude=["ip2"]
    )
    assert ret["PEAKSAMPLES"] == "A/ip1:A/in1"


def test_nextflow_control_removed_by_exclude_is_an_error(tmp_path, monkeypatch):
    with pytest.raises(mu.ConfigError, match="in1"):
        _nf_params(
            tmp_path, monkeypatch, {"A": ["ip1", "in1"]}, {"ip1": "in1"}, exclude=["in1"]
        )


def test_nextflow_cross_condition_control_is_found(tmp_path, monkeypatch):
    ret = _nf_params(tmp_path, monkeypatch, {"A": ["ip1"], "B": ["in1"]}, {"ip1": "in1"})
    assert ret["PEAKSAMPLES"] == "A/ip1:B/in1"


def test_nextflow_same_ip_name_in_two_conditions(tmp_path, monkeypatch):
    # the templates publish by sample key, the same name in two conditions is fine
    ret = _nf_params(
        tmp_path,
        monkeypatch,
        {"A": ["ip1", "in1"], "B": ["ip1", "in1"]},
        {SC("A", "ip1"): "in1", SC("B", "ip1"): "in1"},
    )
    assert ret["PEAKSAMPLES"] == "A/ip1:A/in1,B/ip1:B/in1"
    assert sorted(ret["LONGSAMPLES"].split(",")) == ["A/in1", "A/ip1", "B/in1", "B/ip1"]


def _set_annotation(level, key="ANNOTATION", value="GENOMES/own.gtf"):
    def tweak(cfg):
        target = {"step": cfg["PEAKS"], "condition": cfg["PEAKS"]["A"],
                  "tool": cfg["PEAKS"]["A"]["macs2"]}[level]
        target[key] = value
    return tweak


@pytest.mark.parametrize("level", ["step", "condition", "tool"])
def test_nextflow_reads_the_reference_of_peaks_where_snakemake_does(tmp_path, monkeypatch, level):
    """REF of header.smk: the entry of the condition, then that of the tool, then the level
    of the step of the config the sub-workflow gets. Nextflow read the first one only."""
    ret = _nf_params(tmp_path, monkeypatch, {"A": ["ip1", "in1"]}, {"ip1": "in1"},
                     tweak=_set_annotation(level, "REFERENCE", "GENOMES/alt/own.fa"))
    for key, end in (("PEAKREF", "GENOMES/alt/own.fa"), ("REFERENCE", "GENOMES/alt/own.fa"),
                     ("PEAKREFDIR", "GENOMES/alt"), ("REFDIR", "GENOMES/alt")):
        assert str(ret[key]).endswith(end), (key, ret[key])


@pytest.mark.parametrize("level", ["step", "condition", "tool"])
def test_nextflow_annotates_peaks_with_an_own_annotation(tmp_path, monkeypatch, level):
    # same lookup as ANNOPEAK in header.smk, a post sub-config carries it on step level
    ret = _nf_params(tmp_path, monkeypatch, {"A": ["ip1", "in1"]}, {"ip1": "in1"},
                     tweak=_set_annotation(level))
    assert ret["PEAKANNOTATE"] == "enabled"
    assert os.path.isabs(ret["PEAKANNO"]) and ret["PEAKANNO"].endswith("/GENOMES/own.gtf")


def test_nextflow_does_not_annotate_peaks_without_an_own_annotation(tmp_path, monkeypatch):
    ret = _nf_params(tmp_path, monkeypatch, {"A": ["ip1", "in1"]}, {"ip1": "in1"})
    assert "PEAKANNOTATE" not in ret
    assert os.path.isabs(ret["PEAKANNO"]) and ret["PEAKANNO"].endswith("/GENOMES/ref.gtf")


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_nextflow_options_are_passed_per_condition(tool):
    # --broad in one condition only: every condition keeps its own FINDPEAKS, as
    # tool_params(wildcards.file, ...) gives them to the Snakemake rule
    cfg, pool = make_cfg({"A": ["ip1", "in1"], "B": ["ip1"], "C": ["ip1"]})
    for cond, options in (
        ("A", {"PREPROCESS": "", "FINDPEAKS": "-g hs --broad"}),
        ("B", {"FINDPEAKS": "-g hs -q 0.1"}),
        ("C", {}),
    ):
        cfg["PEAKS"][cond] = {tool: {"OPTIONS": options}}
    name, value = shlex.split(mw.nf_cond_tool_params(pool, cfg, "PEAKS", tool))
    assert name == f"--{tool}_condparams"
    bycond = json.loads(value)
    assert bycond == {
        "A": {"FINDPEAKS": "-g hs --broad"},
        "B": {"FINDPEAKS": "-g hs -q 0.1"},
        "C": {},
    }
    for sample in pool:
        smk = mp.tool_params(sample, None, cfg, "PEAKS", tool)["OPTIONS"].get("FINDPEAKS", "")
        assert bycond[os.path.dirname(sample)].get("FINDPEAKS", "") == smk, sample


def test_nextflow_options_per_condition_only_for_templates_that_read_them():
    cfg, pool = make_cfg({"A": ["ip1"]})
    assert mw.nf_cond_tool_params(pool, cfg, "PEAKS", "peaks") == ""


# --------------------------------------------------------------------------- #
# PEAKS follows the local-overrides-global SEQUENCING strategy
# --------------------------------------------------------------------------- #


# --------------------------------------------------------------------------- #
# One track hub for all conditions
# --------------------------------------------------------------------------- #


def test_hub_id_collapses_the_conditions_in_sorted_order():
    cfg, pool = make_cfg({"B": ["ip1", "in1"], "A": ["ip1"]})
    assert mp.peak_hub_id(pool, cfg) == "A-B"
    assert mp.peak_hub_id(list(reversed(pool)), cfg) == "A-B"
    assert mp.peak_hub_id([SC("A", "ip1")], cfg) == "A"
    # nested conditions
    cfg, _ = make_cfg({"B": ["ip1"], "x": ["ip1"], "b": ["ip2"]})
    cfg["SETTINGS"] = {"B": cfg["SETTINGS"]["B"], "A": {"x": cfg["SETTINGS"]["x"], "b": cfg["SETTINGS"]["b"]}}
    assert mp.peak_hub_id(["B/ip1", "A/x/ip1", "A/b/ip2"], cfg) == "A_b-A_x-B"


def test_nextflow_gets_the_hub_id_of_snakemake(tmp_path, monkeypatch):
    conds = {"B": ["ip1", "in1"], "A": ["ip1", "in1"]}
    ret = _nf_params(tmp_path, monkeypatch, conds, {SC("A", "ip1"): "in1", SC("B", "ip1"): "in1"})
    cfg, pool = make_cfg(conds)
    assert ret["PEAKHUB"] == mp.peak_hub_id(pool, cfg) == "A-B"


def test_track_calls_do_not_depend_on_the_sample_order():
    args = (["sorted", "sorted_unique"], "map/macs3", "macs3", "/bins", "GENOMES/g", "A-B")
    calls = mp.peak_track_calls(["B/s1", "A/x/s1"], *args)
    assert calls == mp.peak_track_calls(["A/x/s1", "B/s1", "B/s1"], *args)
    single = calls.split(" && mkdir -p ")
    assert len(single) == 4
    assert [x.split("_peak_")[0].split("/")[-2:] for x in single] == [["x", "s1"]] * 2 + [["B", "s1"]] * 2
    assert "-i TRACKS/PEAKS/map/macs3/ -e 1 -f STDIN -u '' -g GENOMES/g" in single[0]
    assert "-b 'A-B' --hubshortlabel 'A-B' --hublonglabel 'PEAKS map/macs3 A-B'" in single[0]
    assert single[0].endswith(
        "touch TRACKS/PEAKS/map/macs3/A/x/s1_peak_sorted.fw.bw.trackdone && "
        "touch TRACKS/PEAKS/map/macs3/A/x/s1_peak_sorted.re.bw.trackdone "
        "2> LOGS/map/macs3/A/x/s1/PEAKS/macs3/peaktrack_sorted.log"
    )
    assert mp.peak_track_calls([], *args) == ""


def test_track_calls_name_the_tracks_with_the_condition():
    """The track name was the file name of the bigWig, the same for same-named samples
    of two conditions. GenerateTrackDb.py takes 'bigwig<TAB>name' lines."""
    calls = mp.peak_track_calls(["B/s1", "A/x/s1"], ["sorted"], "map/macs3", "macs3", "/bins", "GENOMES/g", "A_x-B")
    hub = "TRACKS/PEAKS/map/macs3"
    assert (f'echo -e "{hub}/A/x/s1_peak_sorted.fw.bw\\tA_x_s1_peak_sorted\\n'
            f'{hub}/A/x/s1_peak_sorted.re.bw\\tA_x_s1_peak_sorted"|python3') in calls
    assert (f'echo -e "{hub}/B/s1_peak_sorted.fw.bw\\tB_s1_peak_sorted\\n'
            f'{hub}/B/s1_peak_sorted.re.bw\\tB_s1_peak_sorted"|python3') in calls
    # only letters, digits and underscores are valid in a UCSC track name
    odd = mp.peak_track_calls(["A-1/x.2/s.1"], ["sorted"], "map/macs3", "macs3", "/bins", "GENOMES/g", "A")
    assert f'{hub}/A-1/x.2/s.1_peak_sorted.fw.bw\\tA_1_x_2_s_1_peak_sorted\\n' in odd


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_smk_mapmode_uses_the_peaks_resolved_pairedness(tool):
    """The format is resolved for PEAKS (tool, condition, step, then MAPPING and SETTINGS),
    for the condition of the sample: peak_bam_format reads
    peak_sequencing. The value of the run (PEAKS_PAIRED of the header) was that of one of
    the conditions."""
    text = (REPO / "workflows" / f"{tool}.smk").read_text()
    assert ("mapmode = lambda wildcards: peak_bam_format(wildcards.file, wildcards.type, config, PEAKENV, "
            "PEAKCONTROLPOOL)") in text
    assert "paired == 'paired'" not in text


# --------------------------------------------------------------------------- #
# A condition without an entry for the tool is skipped
# --------------------------------------------------------------------------- #


def _skip_cfg(tmp_path, monkeypatch, comparable=None, tool="macs3", drop="B"):
    """MAPPING and PEAKS for the conditions A and B, B has no PEAKS entry."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    monkeypatch.chdir(tmp_path)
    # the templates of the checkout or of the installed package, whichever the tests run against
    monkeypatch.setattr(mw, "workflowpath", str(REPO / "workflows"))
    monkeypatch.setattr(mw, "envpath", str(REPO / "envs") + os.sep)
    names = ["ip1", "ip2", "in1"]
    settings = {
        "SAMPLES": names, "SEQUENCING": "single", "REFERENCE": "GENOMES/ref.fa.gz",
        "ANNOTATION": {"GTF": "GENOMES/ref.gtf.gz", "GFF": "GENOMES/ref.gff.gz"},
        "GROUPS": ["g"] * 3, "TYPES": "", "BATCHES": "", "INDEX": "", "PREFIX": "",
    }
    mapopt = {"star": {"OPTIONS": {"INDEX": "", "MAP": "", "EXTENSION": ""}}}
    peakopt = {tool: {"OPTIONS": {"FINDPEAKS": "-g 1"}}}
    cfg = {
        "WORKFLOWS": "MAPPING,PEAKS", "BINS": "", "MAXTHREADS": "2",
        "SETTINGS": {"A": copy.deepcopy(settings), "B": copy.deepcopy(settings)},
        "MAPPING": {"TOOLS": {"star": "STAR"}, "A": copy.deepcopy(mapopt), "B": copy.deepcopy(mapopt)},
        "PEAKS": {"TOOLS": {tool: tool}, "A": copy.deepcopy(peakopt), "B": copy.deepcopy(peakopt)},
    }
    if drop:
        del cfg["PEAKS"][drop]
    if comparable is not None:
        cfg["PEAKS"]["COMPARABLE"] = comparable
    for cond in ("A", "B"):
        (tmp_path / "FASTQ" / cond).mkdir(parents=True)
        for name in names:
            (tmp_path / "FASTQ" / cond / f"{name}.fastq.gz").touch()
    return cfg


def _skip_generate(engine, cfg, tmp_path):
    conditions = mp.get_conditions(cfg)
    _pre, sub, _post = mw.get_processes(cfg)
    combos = mw.get_combo(sub, cfg, conditions)
    samples = mp.get_samples_postprocess(cfg, "PEAKS")
    subdir = "SubSnakes" if engine == "smk" else "SubFlows"
    mp.create_skeleton(subdir, None)
    make = mw.make_post if engine == "smk" else mw.nf_make_post
    return make("PEAKS", cfg, samples, conditions, subdir, "INFO", combinations=combos)


def test_step_conditions_skips_only_conditions_without_the_tool(tmp_path, monkeypatch, caplog):
    cfg = _skip_cfg(tmp_path, monkeypatch)
    conds = [("B",), ("A",)]
    with caplog.at_level("WARNING"):
        assert mw.step_conditions(cfg, "PEAKS", conds) == ([("A",)], [("B",)])
    messages = [r.getMessage() for r in caplog.records if "skipping PEAKS" in r.getMessage()]
    assert len(messages) == 1
    assert "Condition B has no entry for PEAKS with macs3, skipping PEAKS for its samples" in messages[0]
    # an entry for another tool only is no entry for this one
    cfg["PEAKS"]["B"] = {"macs2": {"OPTIONS": {}}}
    assert mw.step_conditions(cfg, "PEAKS", conds) == ([("A",)], [("B",)])
    full = _skip_cfg(tmp_path / "full", monkeypatch, drop=None)
    assert mw.step_conditions(full, "PEAKS", conds) == (conds, [])
    # the steps before the post-processing are not filtered
    assert mw.step_conditions(cfg, "MAPPING", conds) == (conds, [])
    # another peak caller needs any entry of the condition, see test_post_conditions.py
    other = _skip_cfg(tmp_path / "other", monkeypatch, tool="piranha")
    assert mw.step_conditions(other, "PEAKS", conds) == ([("A",)], [("B",)])
    other["PEAKS"]["B"] = {"macs3": {"OPTIONS": {}}}
    assert mw.step_conditions(other, "PEAKS", conds) == (conds, [])


@pytest.mark.parametrize("engine", ["smk", "nf"])
@pytest.mark.parametrize("tool", ["macs2", "macs3"])
def test_condition_without_the_tool_is_left_out(tmp_path, monkeypatch, engine, tool):
    """Generation failed with 'None.smk'/'None.nf' not found."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, tool=tool)
    jobs = _skip_generate(engine, cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    assert Path(jobs[0][0]).is_file()
    sub = json.loads(Path(jobs[0][1]).read_text())
    assert sorted(sub["SAMPLES"]) == ["A/in1", "A/ip1", "A/ip2"]
    assert sorted(sub["CONTROLSAMPLES"]) == ["B/in1", "B/ip1", "B/ip2"]
    assert list(sub["SETTINGS"]) == ["A"] and "B" not in sub["PEAKS"]
    pool = sub["SAMPLES"] + sub["CONTROLSAMPLES"]
    assert sorted(mp.set_pairing(sub["SAMPLES"], sub, pool)) == ["A/ip1", "A/ip2"]
    assert mp.peak_hub_id(sub["SAMPLES"], sub) == "A"
    if engine == "nf":
        params = jobs[0][3]
        assert sorted(params["PEAKSAMPLES"].split(",")) == ["A/ip1:A/in1", "A/ip2"]
        assert params["PEAKHUB"] == "A"
        assert sorted(params["LONGSAMPLES"].split(",")) == ["A/in1", "A/ip1", "A/ip2"]
        assert json.loads(shlex.split(jobs[0][2])[-1]) == {"A": {"FINDPEAKS": "-g 1"}}


@pytest.mark.parametrize("engine", ["smk", "nf"])
def test_sample_of_a_skipped_condition_can_be_a_control(tmp_path, monkeypatch, engine):
    cfg = _skip_cfg(tmp_path, monkeypatch, {"A/ip1": "B/in1", "ip2": "in1"})
    jobs = _skip_generate(engine, cfg, tmp_path)
    sub = json.loads(Path(jobs[0][1]).read_text())
    pool = sub["SAMPLES"] + sub["CONTROLSAMPLES"]
    assert sorted(mp.set_pairing(sub["SAMPLES"], sub, pool)) == ["A/ip1", "A/ip2"]
    assert mp.get_pairing("A/ip1", "sorted", sub, pool, "star") == "-c MAPPED/star/B/in1_mapped_sorted.bam"
    assert mp.get_pairing("A/ip2", "sorted", sub, pool, "star") == "-c MAPPED/star/A/in1_mapped_sorted.bam"
    if engine == "nf":
        assert sorted(jobs[0][3]["PEAKSAMPLES"].split(",")) == ["A/ip1:B/in1", "A/ip2:A/in1"]
        assert jobs[0][3]["PEAKHUB"] == "A"


@pytest.mark.parametrize("engine", ["smk", "nf"])
def test_all_conditions_configured_is_unchanged(tmp_path, monkeypatch, engine):
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, drop=None)
    jobs = _skip_generate(engine, cfg, tmp_path)
    sub = json.loads(Path(jobs[0][1]).read_text())
    assert sorted(sub["SAMPLES"]) == sorted(f"{c}/{n}" for c in "AB" for n in ("ip1", "ip2", "in1"))
    assert "CONTROLSAMPLES" not in sub
    assert mp.peak_hub_id(sub["SAMPLES"], sub) == "A-B"


# --------------------------------------------------------------------------- #
# The skip is decided per tool
# --------------------------------------------------------------------------- #

OPT = {"OPTIONS": {"FINDPEAKS": "-g 1"}}


def _tools_cfg(tmp_path, monkeypatch, tools, entries, comparable=None):
    """PEAKS with the given TOOLS and per condition the given tool entries."""
    cfg = _skip_cfg(tmp_path, monkeypatch, comparable, drop=None)
    cfg["PEAKS"] = {"TOOLS": dict(tools), **copy.deepcopy(entries)}
    if comparable is not None:
        cfg["PEAKS"]["COMPARABLE"] = comparable
    return cfg


def _by_tool(jobs):
    return {json.loads(Path(job[1]).read_text())["PEAKSENV"]: job for job in jobs}


@pytest.mark.parametrize("engine", ["smk", "nf"])
def test_condition_lacking_one_of_two_macs_tools_is_skipped_for_that_tool(tmp_path, monkeypatch, engine, caplog):
    """B has macs2 only: it stayed in the macs3 sub-workflow with an empty entry, Snakemake
    failed at run time (KeyError 'OPTIONS') and Nextflow called peaks without options."""
    cfg = _tools_cfg(
        tmp_path, monkeypatch, {"macs2": "macs2", "macs3": "macs3"},
        {"A": {"macs2": OPT, "macs3": OPT}, "B": {"macs2": OPT}}, {"ip1": "in1"},
    )
    with caplog.at_level("WARNING"):
        jobs = _by_tool(_skip_generate(engine, cfg, tmp_path))
    assert set(jobs) == {"macs2", "macs3"}
    messages = {r.getMessage().split(": ", 1)[-1] for r in caplog.records if "skipping PEAKS" in r.getMessage()}
    assert messages == {"Condition B has no entry for PEAKS with macs3, skipping PEAKS for its samples"}

    both = json.loads(Path(jobs["macs2"][1]).read_text())
    assert sorted(both["SAMPLES"]) == ["A/in1", "A/ip1", "A/ip2", "B/in1", "B/ip1", "B/ip2"]
    assert "CONTROLSAMPLES" not in both
    assert sorted(both["SETTINGS"]) == ["A", "B"]
    assert mp.peak_hub_id(both["SAMPLES"], both) == "A-B"

    only = json.loads(Path(jobs["macs3"][1]).read_text())
    assert sorted(only["SAMPLES"]) == ["A/in1", "A/ip1", "A/ip2"]
    assert sorted(only["CONTROLSAMPLES"]) == ["B/in1", "B/ip1", "B/ip2"]
    assert list(only["SETTINGS"]) == ["A"] and "B" not in only["PEAKS"]
    assert mp.peak_hub_id(only["SAMPLES"], only) == "A"
    pool = only["SAMPLES"] + only["CONTROLSAMPLES"]
    assert sorted(mp.set_pairing(only["SAMPLES"], only, pool)) == ["A/ip1", "A/ip2"]
    if engine == "nf":
        assert jobs["macs2"][3]["PEAKHUB"] == "A-B"
        assert sorted(jobs["macs2"][3]["PEAKSAMPLES"].split(",")) == ["A/ip1:A/in1", "A/ip2", "B/ip1:B/in1", "B/ip2"]
        assert json.loads(shlex.split(jobs["macs2"][2])[-1]) == {"A": {"FINDPEAKS": "-g 1"}, "B": {"FINDPEAKS": "-g 1"}}
        assert jobs["macs3"][3]["PEAKHUB"] == "A"
        assert sorted(jobs["macs3"][3]["PEAKSAMPLES"].split(",")) == ["A/ip1:A/in1", "A/ip2"]
        assert sorted(jobs["macs3"][3]["LONGSAMPLES"].split(",")) == ["A/in1", "A/ip1", "A/ip2"]
        assert json.loads(shlex.split(jobs["macs3"][2])[-1]) == {"A": {"FINDPEAKS": "-g 1"}}


@pytest.mark.parametrize("engine", ["smk", "nf"])
@pytest.mark.parametrize("entry", [{}, {"OPTIONS": {}}, {"ANNOTATION": "GENOMES/x.gtf.gz"}])
@pytest.mark.parametrize("empty", ["A", "B"])
def test_empty_entry_is_not_a_skip(tmp_path, monkeypatch, engine, entry, empty):
    """An entry without options is a decision to run with the defaults of the tool."""
    entries = {"A": {"macs3": OPT}, "B": {"macs3": OPT}}
    entries[empty] = {"macs3": entry}
    cfg = _tools_cfg(tmp_path, monkeypatch, {"macs3": "macs3"}, entries)
    jobs = _skip_generate(engine, cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    sub = json.loads(Path(jobs[0][1]).read_text())
    assert sorted(sub["SAMPLES"]) == ["A/in1", "A/ip1", "A/ip2", "B/in1", "B/ip1", "B/ip2"]
    assert "CONTROLSAMPLES" not in sub
    assert mp.peak_hub_id(sub["SAMPLES"], sub) == "A-B"
    other = "B" if empty == "A" else "A"
    # the lookup of the Snakemake rules
    text = (REPO / "workflows" / "macs3.smk").read_text()
    lookup = "tool_params(wildcards.file, None, config, \"PEAKS\", PEAKENV).get('OPTIONS', {}).get('FINDPEAKS', \"\")"
    assert text.count(lookup) == 2 and "PEAKENV)['OPTIONS']" not in text
    assert mp.tool_params(f"{empty}/ip1", None, sub, "PEAKS", "macs3").get("OPTIONS", {}).get("FINDPEAKS", "") == ""
    assert mp.tool_params(f"{other}/ip1", None, sub, "PEAKS", "macs3").get("OPTIONS", {}).get("FINDPEAKS", "") == "-g 1"
    if engine == "nf":
        assert json.loads(shlex.split(jobs[0][2])[-1]) == {empty: {}, other: {"FINDPEAKS": "-g 1"}}


@pytest.mark.parametrize("engine", ["smk", "nf"])
def test_macs_next_to_another_peak_caller(tmp_path, monkeypatch, engine):
    """B is configured for piranha only: left out of macs3, piranha as before."""
    cfg = _tools_cfg(
        tmp_path, monkeypatch, {"macs3": "macs3", "piranha": "Piranha"},
        {"A": {"macs3": OPT, "piranha": OPT}, "B": {"piranha": OPT}},
    )
    jobs = _by_tool(_skip_generate(engine, cfg, tmp_path))
    assert set(jobs) == {"macs3", "piranha"}
    macs = json.loads(Path(jobs["macs3"][1]).read_text())
    assert sorted(macs["SAMPLES"]) == ["A/in1", "A/ip1", "A/ip2"]
    assert list(macs["SETTINGS"]) == ["A"] and "B" not in macs["PEAKS"]
    other = json.loads(Path(jobs["piranha"][1]).read_text())
    assert sorted(other["SAMPLES"]) == ["A/in1", "A/ip1", "A/ip2", "B/in1", "B/ip1", "B/ip2"]
    assert "CONTROLSAMPLES" not in other and sorted(other["SETTINGS"]) == ["A", "B"]
    # tools other than macs2/macs3 are never filtered
    assert mw.tool_conditions(cfg, "PEAKS", "piranha", [("A",), ("B",)]) == ([("A",), ("B",)], [])
    assert mw.tool_conditions(cfg, "PEAKS", "macs3", [("B",), ("A",)]) == ([("A",)], [("B",)])


def test_entry_without_options_is_tolerated_for_macs_only(tmp_path, monkeypatch):
    """The Snakemake templates of the other tools read ['OPTIONS'] and fail on an entry
    without it, so Nextflow must not run those tools with empty options either."""
    cfg = _tools_cfg(
        tmp_path, monkeypatch, {"macs3": "macs3", "piranha": "Piranha"},
        {"A": {"macs3": {}, "piranha": {}}, "B": {"macs3": OPT, "piranha": OPT}},
    )
    macs = mw.nf_tool_params("A/ip1", None, cfg, "PEAKS", "macs3", "macs3", None, None)
    assert isinstance(macs, str)
    try:
        other = mw.nf_tool_params("A/ip1", None, cfg, "PEAKS", "piranha", "Piranha", None, None)
    except KeyError:
        other = None
    assert other is None
    assert isinstance(mw.nf_tool_params("B/ip1", None, cfg, "PEAKS", "piranha", "Piranha", None, None), str)


@pytest.mark.parametrize("value", [
    "-q 30 -F 1804",
    "-e 'mapq >= 30 && !flag.dup'",
    '-e "mapq >= 30"',
    "--name 'a b' --other $HOME `id`; echo x",
    "it's",
])
def test_nextflow_tool_options_are_one_word_for_the_shell(tmp_path, monkeypatch, value):
    """The options of a tool are written into the command line of the sub-workflow, which
    MONSDA hands to a shell. Between plain single quotes an option that holds a single
    quote itself was cut there: FILTER -e 'mapq >= 30 && !flag.dup' reached Nextflow as
    several words. Values without a single quote are written as before."""
    cfg = _tools_cfg(tmp_path, monkeypatch, {"macs3": "macs3"},
                     {"A": {"macs3": {"OPTIONS": {"FINDPEAKS": "-g 1", "FILTER": value}}}, "B": {"macs3": OPT}})
    text = mw.nf_tool_params("A/ip1", None, cfg, "PEAKS", "macs3", "macs3", None, None)
    words = shlex.split(text)
    assert words == ["--PEAKSENV", "macs3", "--PEAKSBIN", "macs3",
                     "--macs3_params_FINDPEAKS", "-g 1 ", "--macs3_params_FILTER", value + " "]
    assert "--macs3_params_FINDPEAKS '-g 1 '" in text
    if "'" not in value:
        assert f"--macs3_params_FILTER '{value} '" in text
    # the shell gives Nextflow the same words
    import subprocess

    out = subprocess.run("printf '%s\\n' " + text, shell=True, capture_output=True, text=True, env={"HOME": "/x"})
    assert out.stdout.splitlines() == words and out.stderr == ""


# --------------------------------------------------------------------------- #
# Filtered BAMs: directory of the control, FILTER and BLACKLIST per sample
# --------------------------------------------------------------------------- #

FILTERED = "PEAKS/combo/FILTERED"


def test_get_pairing_bamdir():
    ret = mp.get_pairing(S("ip1"), "sorted", CONFIG, SAMPLES, bamdir=FILTERED)
    assert ret == f"-c {FILTERED}/Test/in1_mapped_sorted.bam"
    assert mp.get_pairing(S("ip2"), "sorted", CONFIG, SAMPLES, bamdir=FILTERED) == ""
    # the default is the mapped BAM below the mapping combo, as before
    assert mp.get_pairing(S("ip1"), "sorted", CONFIG, SAMPLES, "combo") == "-c MAPPED/combo/Test/in1_mapped_sorted.bam"


def test_peak_control_bam_is_the_file_of_get_pairing():
    """FindPeaks needs the control as input, otherwise its filtered BAM is never built."""
    bam = mp.peak_control_bam(S("ip1"), "sorted_unique", CONFIG, SAMPLES, bamdir=FILTERED)
    assert bam == f"{FILTERED}/Test/in1_mapped_sorted_unique.bam"
    assert mp.get_pairing(S("ip1"), "sorted_unique", CONFIG, SAMPLES, bamdir=FILTERED) == f"-c {bam}"
    assert mp.peak_control_bam(S("ip2"), "sorted", CONFIG, SAMPLES, bamdir=FILTERED) is None
    assert mp.peak_control_bam(S("ip1"), "sorted", CONFIG, SAMPLES, "combo") == "MAPPED/combo/Test/in1_mapped_sorted.bam"


def _filter_sub(tmp_path, monkeypatch, tweak, comparable=None, drop="B"):
    """Sub-config of the Snakemake PEAKS sub-workflow of _skip_cfg after tweak(cfg)."""
    cfg = _skip_cfg(tmp_path, monkeypatch, comparable, drop=drop)
    tweak(cfg)
    jobs = _skip_generate("smk", cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    return json.loads(Path(jobs[0][1]).read_text())


def test_peak_filter_is_read_per_sample(tmp_path, monkeypatch, caplog):
    def tweak(cfg):
        cfg["PEAKS"]["A"]["macs3"]["OPTIONS"]["FILTER"] = "-q 30 -F 1804"

    sub = _filter_sub(tmp_path, monkeypatch, tweak, drop=None)
    with caplog.at_level("WARNING"):
        assert mp.peak_filter("A/ip1", sub, "macs3") == "-q 30 -F 1804"
        assert mp.peak_filter("A/in1", sub, "macs3") == "-q 30 -F 1804"
        # no FILTER in the entry of B
        assert mp.peak_filter("B/ip1", sub, "macs3") == ""
    assert not [r for r in caplog.records if "FILTER" in r.getMessage()]


def test_peak_filter_of_a_control_from_a_skipped_condition(tmp_path, monkeypatch, caplog):
    """B has no entry for the tool: its sample that is a control takes the FILTER of its IP.

    The generator carries it in CONTROLFILTER of the sub-config (mp.peak_control_filters).
    Without that key, a sub-config of an older version, the control has no FILTER and a
    warning names it once.
    """
    def tweak(cfg):
        cfg["PEAKS"]["A"]["macs3"]["OPTIONS"]["FILTER"] = "-q 30"
        cfg["PEAKS"]["BLACKLIST"] = "GENOMES/bl.bed.gz"

    sub = _filter_sub(tmp_path, monkeypatch, tweak, {"A/ip1": "B/in1", "ip2": "in1"})
    assert sorted(sub["CONTROLSAMPLES"]) == ["B/in1", "B/ip1", "B/ip2"]
    assert sub["CONTROLFILTER"] == {"macs3": {"B/in1": "-q 30"}}
    pool = sub["SAMPLES"] + sub["CONTROLSAMPLES"]
    assert mp.peak_control_bam("A/ip1", "sorted", sub, pool, bamdir=FILTERED) == f"{FILTERED}/B/in1_mapped_sorted.bam"
    # the warning is given once per process, other tests ask for the sample as well
    monkeypatch.setattr(mp, "_PEAK_FILTER_WARNED", set())
    with caplog.at_level("WARNING"):
        assert mp.peak_filter("B/in1", sub, "macs3") == "-q 30"
    assert not [r for r in caplog.records if r.levelname == "WARNING" and "B/in1" in r.getMessage()]
    old = {k: v for k, v in sub.items() if k != "CONTROLFILTER"}
    with caplog.at_level("WARNING"):
        assert mp.peak_filter("B/in1", old, "macs3") == ""
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING" and "B/in1" in r.getMessage()]
    assert len(warnings) == 1 and "FILTER" in warnings[0], warnings
    assert mp.peak_filter("A/ip1", sub, "macs3") == "-q 30"
    assert mp.peak_blacklist("B/in1", sub) == "GENOMES/bl.bed.gz"
    assert mp.peak_blacklist("A/ip1", sub) == "GENOMES/bl.bed.gz"


def test_peak_filter_has_to_be_a_string(tmp_path, monkeypatch):
    def tweak(cfg):
        cfg["PEAKS"]["A"]["macs3"]["OPTIONS"]["FILTER"] = {"-q": "30"}

    sub = _filter_sub(tmp_path, monkeypatch, tweak, drop=None)
    with pytest.raises(mu.ConfigError, match="FILTER"):
        mp.peak_filter("A/ip1", sub, "macs3")


def test_peak_blacklist_without_the_key_is_none(tmp_path, monkeypatch):
    sub = _filter_sub(tmp_path, monkeypatch, lambda cfg: None, drop=None)
    assert mp.peak_blacklist("A/ip1", sub) is None
    assert mp.peak_blacklist("B/in1", sub) is None
    assert mp.peak_filter("A/ip1", sub, "macs3") == ""


def test_peak_blacklist_condition_level_wins_over_step_level(tmp_path, monkeypatch):
    def tweak(cfg):
        cfg["PEAKS"]["BLACKLIST"] = "GENOMES/step.bed.gz"
        cfg["PEAKS"]["B"]["BLACKLIST"] = "GENOMES/b.bed"
        # an empty value is no value
        cfg["PEAKS"]["A"]["BLACKLIST"] = ""

    sub = _filter_sub(tmp_path, monkeypatch, tweak, drop=None)
    assert mp.peak_blacklist("A/ip1", sub) == "GENOMES/step.bed.gz"
    assert mp.peak_blacklist("B/ip1", sub) == "GENOMES/b.bed"
    assert mp.peak_blacklist("B/in1", sub) == "GENOMES/b.bed"


def test_peak_blacklist_condition_level_only(tmp_path, monkeypatch):
    def tweak(cfg):
        cfg["PEAKS"]["B"]["BLACKLIST"] = "GENOMES/b.bed"

    sub = _filter_sub(tmp_path, monkeypatch, tweak, drop=None)
    assert mp.peak_blacklist("A/ip1", sub) is None
    assert mp.peak_blacklist("B/ip1", sub) == "GENOMES/b.bed"


def test_peak_blacklist_of_a_skipped_condition_is_kept(tmp_path, monkeypatch):
    """B has a BLACKLIST but no entry for the tool: still skipped, its samples can be
    controls and are filtered with the BLACKLIST of their own condition."""
    def tweak(cfg):
        cfg["PEAKS"]["BLACKLIST"] = "GENOMES/step.bed.gz"
        cfg["PEAKS"]["B"] = {"BLACKLIST": "GENOMES/b.bed"}

    sub = _filter_sub(tmp_path, monkeypatch, tweak, {"A/ip1": "B/in1", "ip2": "in1"}, drop=None)
    assert sorted(sub["SAMPLES"]) == ["A/in1", "A/ip1", "A/ip2"]
    assert sorted(sub["CONTROLSAMPLES"]) == ["B/in1", "B/ip1", "B/ip2"]
    assert list(sub["SETTINGS"]) == ["A"]
    assert sub["PEAKS"]["B"] == {"BLACKLIST": "GENOMES/b.bed"}
    assert mp.peak_blacklist("B/in1", sub) == "GENOMES/b.bed"
    assert mp.peak_blacklist("A/ip1", sub) == "GENOMES/step.bed.gz"
    pool = sub["SAMPLES"] + sub["CONTROLSAMPLES"]
    assert sorted(mp.set_pairing(sub["SAMPLES"], sub, pool)) == ["A/ip1", "A/ip2"]


def test_peak_blacklist_of_a_condition_skipped_for_one_tool_is_kept(tmp_path, monkeypatch):
    cfg = _tools_cfg(
        tmp_path, monkeypatch, {"macs2": "macs2", "macs3": "macs3"},
        {"A": {"macs2": OPT, "macs3": OPT}, "B": {"macs2": OPT, "BLACKLIST": "GENOMES/b.bed"}},
        {"A/ip1": "B/in1"},
    )
    jobs = _by_tool(_skip_generate("smk", cfg, tmp_path))
    only = json.loads(Path(jobs["macs3"][1]).read_text())
    assert sorted(only["CONTROLSAMPLES"]) == ["B/in1", "B/ip1", "B/ip2"]
    assert list(only["SETTINGS"]) == ["A"]
    assert only["PEAKS"]["B"] == {"BLACKLIST": "GENOMES/b.bed"}
    assert mp.peak_blacklist("B/in1", only) == "GENOMES/b.bed"
    assert mp.peak_blacklist("A/ip1", only) is None
    both = json.loads(Path(jobs["macs2"][1]).read_text())
    assert mp.peak_blacklist("B/in1", both) == "GENOMES/b.bed"


def test_peak_blacklist_has_to_be_a_path(tmp_path, monkeypatch):
    def tweak(cfg):
        cfg["PEAKS"]["BLACKLIST"] = ["GENOMES/a.bed", "GENOMES/b.bed"]

    sub = _filter_sub(tmp_path, monkeypatch, tweak, drop=None)
    with pytest.raises(mu.ConfigError, match="BLACKLIST"):
        mp.peak_blacklist("A/ip1", sub)


# --------------------------------------------------------------------------- #
# Consensus peak set: sample labels, groups and the number of replicates
# --------------------------------------------------------------------------- #

GROUP_IPS = ["A/ip1", "A/ip2", "B/x/ip1", "B/x/ip2"]


def _group_cfg():
    """Condition A and the nested condition B/x, same sample names in both."""
    cfg, _ = make_cfg({"A": ["ip1", "ip2", "in1"], "x": ["ip1", "ip2"]}, {"A/ip1": "in1"})
    cfg["SETTINGS"] = {"A": cfg["SETTINGS"]["A"], "B": {"x": cfg["SETTINGS"]["x"]}}
    cfg["PEAKS"] = {"COMPARABLE": cfg["PEAKS"]["COMPARABLE"], "A": cfg["PEAKS"]["A"], "B": {"x": cfg["PEAKS"]["x"]}}
    cfg["SETTINGS"]["A"]["GROUPS"] = ["wt", "wt", "input"]
    cfg["SETTINGS"]["B"]["x"]["GROUPS"] = ["ko", "wt"]
    return cfg


def test_peak_labels_are_the_sample_keys_without_separators():
    assert mp.peak_label("A/x/ip1") == "A_x_ip1"
    assert mp.peak_label("A-1/x.2/s 1,b") == "A_1_x_2_s_1_b"
    assert mp.peak_labels(GROUP_IPS) == ["A_ip1", "A_ip2", "B_x_ip1", "B_x_ip2"]
    assert mp.peak_labels([]) == []
    # one sanitising for the labels and the track names of the hub
    calls = mp.peak_track_calls(["A-1/x.2/s.1"], ["sorted"], "map/macs3", "macs3", "/bins", "GENOMES/g", "A")
    assert "\\t" + mp.peak_label("A-1/x.2/s.1") + "_peak_sorted\\n" in calls


def test_peak_labels_have_to_be_unique():
    """Two samples with one label would be one column of the boolean table."""
    with pytest.raises(mu.ConfigError) as err:
        mp.peak_labels(["A/b_c", "B/s", "A_b/c"])
    assert "A/b_c" in str(err.value) and "A_b/c" in str(err.value) and "A_b_c" in str(err.value)
    assert "B/s" not in str(err.value)
    with pytest.raises(mu.ConfigError):
        mp.peak_labels(["A/s-1", "A/s.1"])


def test_peak_groups_follow_settings_groups():
    cfg = _group_cfg()
    assert mp.peak_groups(GROUP_IPS, cfg) == ["wt", "wt", "ko", "wt"]
    assert mp.peak_groups(list(reversed(GROUP_IPS)), cfg) == ["wt", "ko", "wt", "wt"]
    assert mp.peak_groups(["A/in1"], cfg) == ["input"]
    assert mp.peak_groups([], cfg) == []


def test_peak_groups_are_the_groups_of_the_de_step():
    """The lookup of get_reps: the label of SETTINGS.GROUPS at the position of the sample,
    not qualified by the condition, so one label in two conditions is one group."""
    cfg = _group_cfg()
    cfg["DE"] = {}
    counts = [f"DE/map/deseq2/Featurecounts/{x}_mapped_sorted_unique.counts.gz" for x in GROUP_IPS]
    reps = mp.get_reps(counts, cfg, "DE").split()
    assert reps[reps.index("-c") + 1].split(",") == mp.peak_groups(GROUP_IPS, cfg)


def test_peak_groups_without_a_group_are_empty():
    cfg = _group_cfg()
    del cfg["SETTINGS"]["A"]["GROUPS"]
    # shorter than SAMPLES
    cfg["SETTINGS"]["B"]["x"]["GROUPS"] = ["ko"]
    assert mp.peak_groups(GROUP_IPS, cfg) == ["", "", "ko", ""]
    # no list, as the configurator writes it for TYPES and BATCHES
    cfg["SETTINGS"]["A"]["GROUPS"] = ""
    cfg["SETTINGS"]["B"]["x"]["GROUPS"] = [None, " "]
    assert mp.peak_groups(GROUP_IPS, cfg) == ["", "", "", ""]
    cfg["SETTINGS"]["A"]["GROUPS"] = [1, " wt ", "input"]
    assert mp.peak_groups(GROUP_IPS, cfg) == ["1", "wt", "", ""]


def test_peak_minreps_default_is_two():
    cfg = _group_cfg()
    assert mp.peak_minreps(GROUP_IPS, cfg, "macs2") == 2
    cfg["PEAKS"]["A"]["macs2"]["OPTIONS"]["CONSENSUS"] = ""
    cfg["PEAKS"]["B"]["x"]["macs2"]["OPTIONS"]["CONSENSUS"] = "  "
    assert mp.peak_minreps(GROUP_IPS, cfg, "macs2") == 2
    # an entry without OPTIONS is tolerated for the MACS tools
    cfg["PEAKS"]["A"]["macs2"] = {}
    assert mp.peak_minreps(GROUP_IPS, cfg, "macs2") == 2


@pytest.mark.parametrize("value,expected", [("minreps=3", 3), ("minreps=1", 1), (" MINREPS = 10 ", 10)])
def test_peak_minreps_is_read_from_the_tool_option(value, expected):
    cfg = _group_cfg()
    # one set for all conditions: a condition without the option follows the one that has it
    cfg["PEAKS"]["B"]["x"]["macs2"]["OPTIONS"]["CONSENSUS"] = value
    assert mp.peak_minreps(GROUP_IPS, cfg, "macs2") == expected
    cfg["PEAKS"]["A"]["macs2"]["OPTIONS"]["CONSENSUS"] = value.strip().lower().replace(" ", "")
    assert mp.peak_minreps(GROUP_IPS, cfg, "macs2") == expected
    # only the conditions of the samples are read
    cfg["PEAKS"]["A"]["macs2"]["OPTIONS"]["CONSENSUS"] = "minreps=7"
    assert mp.peak_minreps(GROUP_IPS[2:], cfg, "macs2") == expected


def test_peak_minreps_of_two_conditions_has_to_agree():
    """There is one consensus set for all conditions of the sub-workflow."""
    cfg = _group_cfg()
    cfg["PEAKS"]["A"]["macs2"]["OPTIONS"]["CONSENSUS"] = "minreps=2"
    cfg["PEAKS"]["B"]["x"]["macs2"]["OPTIONS"]["CONSENSUS"] = "minreps=3"
    with pytest.raises(mu.ConfigError) as err:
        mp.peak_minreps(GROUP_IPS, cfg, "macs2")
    message = str(err.value)
    assert "CONSENSUS" in message and "A: 2" in message and "B/x: 3" in message


@pytest.mark.parametrize("value", [
    "3", "minreps=0", "minreps=-1", "minreps=x", "minreps=1.5", "minreps=", "minreps=2 foo=1", "reps=2",
    "minreps=2,minreps=3", 3, True, {"minreps": 3}, ["minreps=3"],
])
def test_peak_minreps_rejects_what_it_cannot_read(value):
    cfg = _group_cfg()
    cfg["PEAKS"]["A"]["macs2"]["OPTIONS"]["CONSENSUS"] = value
    with pytest.raises(mu.ConfigError, match="CONSENSUS") as err:
        mp.peak_minreps(GROUP_IPS, cfg, "macs2")
    assert "minreps=" in str(err.value) and "macs2" in str(err.value)


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_generated_peaks_workflow_builds_the_consensus(tmp_path, monkeypatch, tool):
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, tool=tool, drop=None)
    cfg["SETTINGS"]["B"]["GROUPS"] = ["h", "h", "h"]
    cfg["PEAKS"]["B"][tool]["OPTIONS"]["CONSENSUS"] = "minreps=1"
    jobs = _skip_generate("smk", cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    text = Path(jobs[0][0]).read_text()
    # the include is resolved at generation
    assert 'include: "peakconsensus.smk"' not in text
    assert text.count("rule PeakConsensus:") == 1
    assert text.index("PEAKSAMPLES = set_pairing(") < text.index("PEAKIPS = ") < text.index("rule PeakConsensus:")
    assert text.count('expand("PEAKS/{combo}/CONSENSUS/consensus_{type}.{ext}", combo=combo') == 4
    # the sub-config carries what the helpers read
    sub = json.loads(Path(jobs[0][1]).read_text())
    ips = sorted(set(mp.samplecond(mp.set_pairing(sub["SAMPLES"], sub, sub["SAMPLES"]), sub)))
    assert ips == ["A/ip1", "A/ip2", "B/ip1", "B/ip2"]
    assert mp.peak_labels(ips) == ["A_ip1", "A_ip2", "B_ip1", "B_ip2"]
    assert mp.peak_groups(ips, sub) == ["g", "g", "h", "h"]
    assert mp.peak_minreps(ips, sub, tool) == 1


def test_consensus_leaves_out_the_samples_of_a_skipped_condition(tmp_path, monkeypatch):
    """B has no entry for the tool: its sample is a control, never part of the consensus,
    and nothing is read from the PEAKS entry B does not have."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"A/ip1": "B/in1", "ip2": "in1"})
    cfg["PEAKS"]["A"]["macs3"]["OPTIONS"]["CONSENSUS"] = "minreps=3"
    jobs = _skip_generate("smk", cfg, tmp_path)
    sub = json.loads(Path(jobs[0][1]).read_text())
    pool = sub["SAMPLES"] + sub["CONTROLSAMPLES"]
    ips = sorted(set(mp.samplecond(mp.set_pairing(sub["SAMPLES"], sub, pool), sub)))
    assert ips == ["A/ip1", "A/ip2"]
    assert mp.peak_groups(ips, sub) == ["g", "g"]
    assert mp.peak_minreps(ips, sub, "macs3") == 3


# --------------------------------------------------------------------------- #
# IDR between the replicates of a group (opt-in)
# --------------------------------------------------------------------------- #


def _idr_cfg():
    """g1: ip1, ip2, ip3; g2: ip4; control in1 (it carries the label g1 as well)."""
    cfg, samples = make_cfg({COND: ["ip1", "ip2", "ip3", "ip4", "in1"]}, {"ip1": "in1"})
    cfg["SETTINGS"][COND]["GROUPS"] = ["g1", "g1", "g1", "g2", "g1"]
    return cfg, samples


def test_idr_pairs_all_pairs_within_group():
    cfg, samples = _idr_cfg()
    # samples in samplecond form; a group of one has no pair, a control is in no pair
    assert mp.get_idr_pairs(samples, cfg) == {
        "g1": [(S("ip1"), S("ip2")), (S("ip1"), S("ip3")), (S("ip2"), S("ip3"))],
        "g2": [],
    }
    # sorted, whatever the order of the samples
    turned = mp.get_idr_pairs(list(reversed(samples)), cfg)
    assert turned == mp.get_idr_pairs(samples, cfg) and list(turned) == ["g1", "g2"]
    assert mp.get_idr_pairs([], cfg) == {}


def test_idr_pairs_without_comparable_pair_every_sample():
    cfg, samples = _idr_cfg()
    del cfg["PEAKS"]["COMPARABLE"]
    cfg["SETTINGS"][COND]["GROUPS"] = ["g1", "g1", "g2", "g2", "g2"]
    assert mp.get_idr_pairs(samples, cfg) == {
        "g1": [(S("ip1"), S("ip2"))],
        "g2": [(S("in1"), S("ip3")), (S("in1"), S("ip4")), (S("ip3"), S("ip4"))],
    }


def test_idr_pairs_follow_the_groups_across_conditions():
    """The groups of the consensus set: a label is not qualified by the condition."""
    cfg = _group_cfg()
    pool = ["A/ip1", "A/ip2", "A/in1", "B/x/ip1", "B/x/ip2"]
    assert mp.get_idr_pairs(pool, cfg) == {
        "ko": [],
        "wt": [("A/ip1", "A/ip2"), ("A/ip1", "B/x/ip2"), ("A/ip2", "B/x/ip2")],
    }


def test_idr_pairs_need_a_group(caplog):
    """Samples without a group are one group for the consensus set, but nothing says that
    they are replicates of each other."""
    cfg, samples = _idr_cfg()
    cfg["SETTINGS"][COND]["GROUPS"] = ["g1", "g1", "", None, "g1"]
    with caplog.at_level("WARNING"):
        assert mp.get_idr_pairs(samples, cfg) == {"g1": [(S("ip1"), S("ip2"))]}
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING" and "GROUPS" in r.getMessage()]
    assert len(warnings) == 1 and S("ip3") in warnings[0] and S("ip4") in warnings[0], warnings
    assert S("ip1") not in warnings[0]
    del cfg["SETTINGS"][COND]["GROUPS"]
    assert mp.get_idr_pairs(samples, cfg) == {}


def test_idr_names_are_the_files_of_the_pairs():
    pairs = {"wt": [("A/ip1", "A/ip2"), ("A/ip1", "B/x/ip2")], "ko": [], "+dox/1 h": [("C-1/s.1", "C-1/s.2")]}
    assert mp.peak_idr_names(pairs) == {
        "wt/A_ip1_vs_A_ip2": ("A/ip1", "A/ip2"),
        "wt/A_ip1_vs_B_x_ip2": ("A/ip1", "B/x/ip2"),
        # a group label is a free text of the config, it becomes one directory
        "_dox_1_h/C_1_s_1_vs_C_1_s_2": ("C-1/s.1", "C-1/s.2"),
    }
    assert mp.peak_idr_names({}) == {} and mp.peak_idr_names({"g": []}) == {}
    with pytest.raises(mu.ConfigError) as err:
        mp.peak_idr_names({"g-1": [("A/s1", "A/s2")], "g.1": [("A/s1", "A/s2")]})
    assert "g_1/A_s1_vs_A_s2" in str(err.value)


@pytest.mark.parametrize("value,expected", [
    (True, True), (False, False), (None, False), ("", False), ("true", True), (" True ", True), ("yes", True),
    ("on", True), ("1", True), (1, True), ("false", False), ("no", False), ("OFF", False), ("0", False), (0, False),
])
def test_peak_idr_is_opt_in(value, expected):
    cfg, _ = _idr_cfg()
    assert mp.peak_idr(cfg) is False
    cfg["PEAKS"]["IDR"] = value
    assert mp.peak_idr(cfg) is expected


# a string that is no word of the switch, a number that is none, a type that is not read
@pytest.mark.parametrize("value", ["--plot", 2, ["true"]])
def test_peak_idr_rejects_what_it_cannot_read(value):
    cfg, _ = _idr_cfg()
    cfg["PEAKS"]["IDR"] = value
    with pytest.raises(mu.ConfigError, match="IDR") as err:
        mp.peak_idr(cfg)
    assert "true" in str(err.value)


def test_peak_idr_filetype_follows_findpeaks():
    """The file type FindPeaks publishes: broadPeak with the option --broad in FINDPEAKS."""
    cfg = _group_cfg()
    pair = ("A/ip1", "B/x/ip2")
    assert mp.peak_idr_filetype(pair, cfg, "macs2") == "narrowPeak"
    cfg["PEAKS"]["A"]["macs2"]["OPTIONS"]["FINDPEAKS"] = "-g 4.6e6 --broad"
    assert mp.peak_idr_filetype(("A/ip1", "A/ip2"), cfg, "macs2") == "broadPeak"
    # one narrow and one broad: nothing to compare
    assert mp.peak_idr_filetype(pair, cfg, "macs2") == ""
    cfg["PEAKS"]["B"]["x"]["macs2"]["OPTIONS"]["FINDPEAKS"] = "--broad --broad-cutoff 0.1"
    assert mp.peak_idr_filetype(pair, cfg, "macs2") == "broadPeak"
    # --broad-cutoff alone does not switch MACS to broad peaks
    cfg["PEAKS"]["A"]["macs2"]["OPTIONS"]["FINDPEAKS"] = "--broad-cutoff 0.1"
    assert mp.peak_idr_filetype(("A/ip1", "A/ip2"), cfg, "macs2") == "narrowPeak"
    # an entry without OPTIONS is tolerated for the MACS tools
    cfg["PEAKS"]["A"]["macs2"] = {}
    assert mp.peak_idr_filetype(("A/ip1", "A/ip2"), cfg, "macs2") == "narrowPeak"
    for name in ("macs2.smk", "macs3.smk"):
        assert "'broadPeak' if '--broad' in str(" in (REPO / "workflows" / name).read_text()


def test_peak_idr_options_are_the_tool_option_idr():
    cfg = _group_cfg()
    pair = ("A/ip1", "B/x/ip2")
    assert mp.peak_idr_options(pair, cfg, "macs2") == ""
    cfg["PEAKS"]["A"]["macs2"]["OPTIONS"]["IDR"] = " --idr-threshold 0.1 "
    assert mp.peak_idr_options(("A/ip1", "A/ip2"), cfg, "macs2") == "--idr-threshold 0.1"
    # a pair of two conditions is one idr call: the option has to be the same in both
    with pytest.raises(mu.ConfigError, match="IDR") as err:
        mp.peak_idr_options(pair, cfg, "macs2")
    assert "A/ip1" in str(err.value) and "B/x/ip2" in str(err.value)
    cfg["PEAKS"]["B"]["x"]["macs2"]["OPTIONS"]["IDR"] = "--idr-threshold 0.1"
    assert mp.peak_idr_options(pair, cfg, "macs2") == "--idr-threshold 0.1"
    cfg["PEAKS"]["A"]["macs2"] = {}
    assert mp.peak_idr_options(("A/ip1", "A/ip2"), cfg, "macs2") == ""


@pytest.mark.parametrize("value", [True, 0.05, ["--plot"], {"--idr-threshold": 0.1}])
def test_peak_idr_options_have_to_be_a_string(value):
    cfg = _group_cfg()
    cfg["PEAKS"]["A"]["macs2"]["OPTIONS"]["IDR"] = value
    with pytest.raises(mu.ConfigError, match="IDR") as err:
        mp.peak_idr_options(("A/ip1", "A/ip2"), cfg, "macs2")
    assert "macs2" in str(err.value) and "A/ip1" in str(err.value)


@pytest.mark.parametrize("tool", ONE_TOOL)
@pytest.mark.parametrize("value,expected", [(True, True), (False, False), (None, False)])
def test_generated_peaks_workflow_idr_is_opt_in(tmp_path, monkeypatch, tool, value, expected):
    """The switch is the step level key IDR of PEAKS, it has to reach the sub-config. The
    rules of peakidr.smk are part of the generated file, but below 'if PEAKIDR:'."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, tool=tool, drop=None)
    cfg["SETTINGS"]["B"]["GROUPS"] = ["h", "h", "h"]
    cfg["PEAKS"]["A"][tool]["OPTIONS"]["IDR"] = "--plot"
    if value is not None:
        cfg["PEAKS"]["IDR"] = value
    jobs = _skip_generate("smk", cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    sub = json.loads(Path(jobs[0][1]).read_text())
    assert sub["PEAKS"].get("IDR") is value
    assert mp.peak_idr(sub) is expected
    text = Path(jobs[0][0]).read_text()
    # the include is resolved at generation
    assert 'include: "peakidr.smk"' not in text
    assert text.count("PEAKIDR = peak_idr(config)") == 1 and text.count("\nif PEAKIDR:\n") == 1
    assert (text.index("PEAKSAMPLES = set_pairing(") < text.index("PEAKIDR = peak_idr(config)")
            < text.index("rule themall:") < text.index("rule PeakConsensus:") < text.index("\nif PEAKIDR:\n")
            < text.index("    rule PeakIDR:") < text.index("    rule PeakIDRSummary:"))
    assert text.count('expand("PEAKS/{combo}/IDR/idr_{type}_mqc.tsv", combo=combo, type=[') == 4
    # the env of the rule is found
    assert f'conda:  "{REPO / "envs"}{os.sep}idr.yaml"' in text
    # the sub-config carries what the helpers read
    pairs = mp.get_idr_pairs(sub["SAMPLES"], sub, sub["SAMPLES"])
    assert pairs == {"g": [("A/ip1", "A/ip2")], "h": [("B/ip1", "B/ip2")]}
    assert sorted(mp.peak_idr_names(pairs)) == ["g/A_ip1_vs_A_ip2", "h/B_ip1_vs_B_ip2"]
    assert mp.peak_idr_options(pairs["g"][0], sub, tool) == "--plot"
    assert mp.peak_idr_options(pairs["h"][0], sub, tool) == ""
    assert mp.peak_idr_filetype(pairs["g"][0], sub, tool) == "narrowPeak"


def test_idr_pairs_find_the_control_of_a_skipped_condition(tmp_path, monkeypatch):
    """B has no entry for the tool: its samples are in no pair, one of them is the control
    of an IP of A and has to be found in the pool."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"A/ip1": "B/in1", "ip2": "in1"})
    cfg["PEAKS"]["IDR"] = True
    jobs = _skip_generate("smk", cfg, tmp_path)
    sub = json.loads(Path(jobs[0][1]).read_text())
    assert mp.peak_idr(sub) is True
    pool = sub["SAMPLES"] + sub["CONTROLSAMPLES"]
    assert mp.get_idr_pairs(sub["SAMPLES"], sub, pool) == {"g": [("A/ip1", "A/ip2")]}


def _nf_json(job, key):
    """A JSON parameter of a generated Nextflow PEAKS job as the template gets it: the
    values of the parameters are joined into one command line for the shell."""
    words = shlex.split(str(job[3][key]))
    assert len(words) == 1, words
    return json.loads(words[0])


def _assert_consensus_is_what_snakemake_resolves(job, tool="macs3"):
    """peakconsensus.smk resolves the samples of the set, their labels and groups and
    minreps on the sub-config when the sub-workflow starts (PEAKIPS, PEAKLABELS,
    PEAKGROUPS, PEAKMINREPS). PEAKCONSENSUS has to hold these answers."""
    sub = json.loads(Path(job[1]).read_text())
    pool = sub["SAMPLES"] + sub.get("CONTROLSAMPLES", [])
    ips = sorted(set(mp.samplecond(mp.set_pairing(sub["SAMPLES"], sub, pool), sub)))
    meta = _nf_json(job, "PEAKCONSENSUS")
    assert meta == {
        "samples": ips, "labels": mp.peak_labels(ips),
        "groups": [x.replace(",", "_") for x in mp.peak_groups(ips, sub)],
        "minreps": mp.peak_minreps(ips, sub, tool),
    }
    # the samples peaks are called for, FindPeaks has one peak file for each
    assert ips == sorted(x.split(":")[0] for x in job[3]["PEAKSAMPLES"].split(","))
    return meta


def _assert_idr_is_what_snakemake_resolves(job, tool="macs3"):
    """peakidr.smk asks MONSDA.Params for the pairs when the sub-workflow starts and for
    the file type and the idr arguments of a pair in the rule. PEAKIDRPAIRS has to hold
    these answers in the order of the names; without IDR neither parameter is set."""
    sub = json.loads(Path(job[1]).read_text())
    pool = sub["SAMPLES"] + sub.get("CONTROLSAMPLES", [])
    if not mp.peak_idr(sub):
        assert "PEAKIDR" not in job[3] and "PEAKIDRPAIRS" not in job[3]
        return None
    assert job[3]["PEAKIDR"] == "enabled"
    names = mp.peak_idr_names(mp.get_idr_pairs(sub["SAMPLES"], sub, pool))
    packed = _nf_json(job, "PEAKIDRPAIRS")
    assert list(packed) == ["pairs"]
    assert [x["name"] for x in packed["pairs"]] == sorted(names)
    for entry in packed["pairs"]:
        assert sorted(entry) == ["a", "b", "name", "opts", "ptype"], entry
        pair = names[entry["name"]]
        assert (entry["a"], entry["b"]) == pair
        assert entry["ptype"] == mp.peak_idr_filetype(pair, sub, tool), entry
        assert entry["opts"] == mp.peak_idr_options(pair, sub, tool), entry
    return packed["pairs"]


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_nextflow_generation_hands_the_consensus_over(tmp_path, monkeypatch, caplog, tool):
    """PeakConsensus of Nextflow gets the samples, labels, groups and minreps with the
    parameter PEAKCONSENSUS: what peakconsensus.smk resolves with MONSDA.Params. A label
    with a comma or a quote arrives as one word, the comma as '_' as in Snakemake."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, tool=tool, drop=None)
    cfg["SETTINGS"]["B"]["GROUPS"] = ["h,i's", "h,i's", "h,i's"]
    cfg["PEAKS"]["B"][tool]["OPTIONS"]["CONSENSUS"] = "minreps=1"
    caplog.clear()
    with caplog.at_level("INFO", logger=mw.log.name):
        jobs = _skip_generate("nf", cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    assert _assert_consensus_is_what_snakemake_resolves(jobs[0], tool) == {
        "samples": ["A/ip1", "A/ip2", "B/ip1", "B/ip2"], "labels": ["A_ip1", "A_ip2", "B_ip1", "B_ip2"],
        "groups": ["g", "g", "h_i's", "h_i's"], "minreps": 1,
    }
    # the line peakconsensus.smk writes when the Snakemake sub-workflow starts
    messages = [r.getMessage() for r in caplog.records if r.getMessage().startswith("PEAKCONSENSUS: ")]
    assert messages == ["PEAKCONSENSUS: minreps 1, samples and groups: "
                        "[('A_ip1', 'g'), ('A_ip2', 'g'), ('B_ip1', \"h_i's\"), ('B_ip2', \"h_i's\")]"], messages
    # IDR is not switched on
    assert _assert_idr_is_what_snakemake_resolves(jobs[0], tool) is None
    text = Path(jobs[0][0]).read_text()
    # the includes are resolved at generation, the processes are part of the workflow once
    assert "peakconsensus.nf" not in text and "peakidr.nf" not in text
    for process in ("PeakConsensus", "PeakIDR", "PeakIDRSummary"):
        assert text.count(f"process {process}{{") == 1, process
    assert text.count("PeakConsensus(peak_consensus_inputs(") == 1
    # the envs of the processes are found
    assert text.count(f'conda "{REPO / "envs"}{os.sep}idr.yaml"') == 1
    assert f'conda "{REPO / "envs"}{os.sep}base.yaml"' in text.split("process PeakConsensus{")[1].split("input:")[0]


@pytest.mark.parametrize("tool", ONE_TOOL)
# the words of the switch ("yes" ...) are read by mp.peak_idr, see test_peak_idr_is_opt_in
@pytest.mark.parametrize("value,expected", [(True, True), (False, False), (None, False)])
def test_nextflow_generation_idr_is_opt_in(tmp_path, monkeypatch, caplog, tool, value, expected):
    """The switch is the step level key IDR of PEAKS, as for Snakemake. With it the
    template gets PEAKIDR and the pairs with their file type and idr arguments, without
    it neither parameter: the processes are part of the workflow and are not called."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, tool=tool, drop=None)
    cfg["SETTINGS"]["B"]["GROUPS"] = ["h", "h", "h"]
    cfg["PEAKS"]["A"][tool]["OPTIONS"]["IDR"] = "--plot --idr-threshold 0.1"
    cfg["PEAKS"]["B"][tool]["OPTIONS"]["FINDPEAKS"] = "-g 1 --broad"
    if value is not None:
        cfg["PEAKS"]["IDR"] = value
    caplog.clear()
    with caplog.at_level("INFO", logger=mw.log.name):
        jobs = _skip_generate("nf", cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    pairs = _assert_idr_is_what_snakemake_resolves(jobs[0], tool)
    messages = [r.getMessage() for r in caplog.records if r.getMessage().startswith("PEAKIDR: ")]
    if expected:
        assert pairs == [
            {"name": "g/A_ip1_vs_A_ip2", "a": "A/ip1", "b": "A/ip2", "ptype": "narrowPeak",
             "opts": "--plot --idr-threshold 0.1"},
            {"name": "h/B_ip1_vs_B_ip2", "a": "B/ip1", "b": "B/ip2", "ptype": "broadPeak", "opts": ""},
        ]
        # the line peakidr.smk writes when the Snakemake sub-workflow starts
        assert messages == ["PEAKIDR: pairs: ['g/A_ip1_vs_A_ip2', 'h/B_ip1_vs_B_ip2']"], messages
    else:
        assert pairs is None and messages == []
    # the consensus set does not depend on the switch
    assert _assert_consensus_is_what_snakemake_resolves(jobs[0], tool)["minreps"] == 2
    text = Path(jobs[0][0]).read_text()
    assert re.search(r"if \(params\.gPEAKIDR\)\{\s+PeakIDR\(peak_idr_inputs\(", text), text[-1500:]
    assert "params.gPEAKIDR = get_always('PEAKIDR') ?: null" in text
    # the names of the parameters are not rewritten with the globals of the template
    assert "peak_run_meta('PEAKIDRPAIRS')" in text and "peak_run_meta('PEAKCONSENSUS')" in text


def test_nextflow_generation_idr_pairs_follow_the_groups(tmp_path, monkeypatch):
    """One group over two conditions: every pair of its samples, also the ones of a
    narrow and a broad sample, which get no file type and are skipped by the process."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, drop=None)
    cfg["PEAKS"]["IDR"] = True
    cfg["PEAKS"]["B"]["macs3"]["OPTIONS"]["FINDPEAKS"] = "-g 1 --broad"
    jobs = _skip_generate("nf", cfg, tmp_path)
    pairs = _assert_idr_is_what_snakemake_resolves(jobs[0])
    assert [(x["name"], x["ptype"]) for x in pairs] == [
        ("g/A_ip1_vs_A_ip2", "narrowPeak"), ("g/A_ip1_vs_B_ip1", ""), ("g/A_ip1_vs_B_ip2", ""),
        ("g/A_ip2_vs_B_ip1", ""), ("g/A_ip2_vs_B_ip2", ""), ("g/B_ip1_vs_B_ip2", "broadPeak")]
    assert _assert_consensus_is_what_snakemake_resolves(jobs[0])["groups"] == ["g"] * 4


def test_nextflow_generation_leaves_out_the_samples_of_a_skipped_condition(tmp_path, monkeypatch):
    """B has no entry for the tool: its sample is the control of an IP of A, found in the
    pool, and in no pair and not part of the consensus set."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"A/ip1": "B/in1", "ip2": "in1"})
    cfg["PEAKS"]["IDR"] = True
    cfg["PEAKS"]["A"]["macs3"]["OPTIONS"]["CONSENSUS"] = "minreps=3"
    jobs = _skip_generate("nf", cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    assert jobs[0][3]["PEAKSAMPLES"] == "A/ip1:B/in1,A/ip2:A/in1"
    assert _assert_consensus_is_what_snakemake_resolves(jobs[0]) == {
        "samples": ["A/ip1", "A/ip2"], "labels": ["A_ip1", "A_ip2"], "groups": ["g", "g"], "minreps": 3}
    assert _assert_idr_is_what_snakemake_resolves(jobs[0]) == [
        {"name": "g/A_ip1_vs_A_ip2", "a": "A/ip1", "b": "A/ip2", "ptype": "narrowPeak", "opts": ""}]


def test_nextflow_generation_gives_a_control_of_a_skipped_condition_the_filter_of_its_ip(tmp_path, monkeypatch):
    """As Snakemake: B has no entry for the tool, its sample is filtered like the IP it is
    the control of. Both generators carry that FILTER in the sub-config."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"A/ip1": "B/in1", "ip2": "in1"})
    cfg["PEAKS"]["A"]["macs3"]["OPTIONS"]["FILTER"] = "-q 30"
    jobs = _skip_generate("nf", cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    assert json.loads(Path(jobs[0][1]).read_text())["CONTROLFILTER"] == {"macs3": {"B/in1": "-q 30"}}
    bams = _nf_json(jobs[0], "PEAKBAMS")
    assert bams["B/in1"]["filter"] == "-q 30" and bams["A/ip1"]["filter"] == "-q 30"


def test_nextflow_generation_idr_without_pairs(tmp_path, monkeypatch, caplog):
    """No group has two samples: IDR stays switched on with no pair, the tables are
    written with their header only, and the warning of peakidr.smk is logged."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, drop=None)
    cfg["PEAKS"]["IDR"] = True
    cfg["SETTINGS"]["A"]["GROUPS"] = ["a", "b", "c"]
    cfg["SETTINGS"]["B"]["GROUPS"] = ["d", "", "f"]
    caplog.clear()
    with caplog.at_level("WARNING"):
        jobs = _skip_generate("nf", cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    assert jobs[0][3]["PEAKIDR"] == "enabled"
    assert _assert_idr_is_what_snakemake_resolves(jobs[0]) == []
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING" and "PEAKIDR" in r.getMessage()]
    assert warnings == ["PEAKIDR: IDR is switched on, but no group of SETTINGS GROUPS has two IP samples, "
                        "the tables stay empty"], warnings
    assert _assert_consensus_is_what_snakemake_resolves(jobs[0])["groups"] == ["a", "b", "d", ""]


@pytest.mark.parametrize("tweak,message", [
    # one consensus set for all conditions
    (lambda cfg: cfg["PEAKS"]["A"]["macs3"]["OPTIONS"].update(CONSENSUS="minreps=3"), "CONSENSUS of macs3 differs"),
    (lambda cfg: cfg["PEAKS"]["A"]["macs3"]["OPTIONS"].update(CONSENSUS="3"), "minreps=<number"),
    # the samples of a pair are compared in one idr call
    (lambda cfg: cfg["PEAKS"]["A"]["macs3"]["OPTIONS"].update(IDR="--plot"), "IDR of macs3 differs"),
    (lambda cfg: cfg["PEAKS"].update(IDR="maybe"), "IDR has to be true or false"),
])
def test_nextflow_generation_stops_where_the_snakemake_workflow_stops(tmp_path, monkeypatch, tweak, message):
    """What stops the Snakemake sub-workflow when it starts stops the generation for
    Nextflow: no workflow with half the settings is written."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, drop=None)
    cfg["PEAKS"]["IDR"] = True
    cfg["PEAKS"]["B"]["macs3"]["OPTIONS"]["CONSENSUS"] = "minreps=1"
    tweak(cfg)
    with pytest.raises(mu.ConfigError, match=message):
        _skip_generate("nf", cfg, tmp_path)


# --------------------------------------------------------------------------- #
# ChIP QC (opt-in)
# --------------------------------------------------------------------------- #


# peak_chipqc and peak_idr read their key with the same function (_peak_switch), every word
# and type is in test_peak_idr_is_opt_in and test_peak_idr_rejects_what_it_cannot_read
@pytest.mark.parametrize("value,expected", [(True, True), ("yes", True), (False, False), (None, False)])
def test_peak_chipqc_is_opt_in(value, expected):
    cfg, _ = _idr_cfg()
    assert mp.peak_chipqc(cfg) is False
    cfg["PEAKS"]["CHIPQC"] = value
    assert mp.peak_chipqc(cfg) is expected
    # the two switches do not read each other
    assert mp.peak_idr(cfg) is False


@pytest.mark.parametrize("value", ["--skipZeros"])
def test_peak_chipqc_rejects_what_it_cannot_read(value):
    cfg, _ = _idr_cfg()
    cfg["PEAKS"]["CHIPQC"] = value
    with pytest.raises(mu.ConfigError, match="CHIPQC") as err:
        mp.peak_chipqc(cfg)
    assert "true" in str(err.value) and "FINGERPRINT" in str(err.value)


def test_peak_qc_option_follows_the_condition_of_the_sample():
    cfg = _group_cfg()
    assert mp.peak_qc_option("A/ip1", cfg, "macs2", "CROSSCORR") == ""
    cfg["PEAKS"]["A"]["macs2"]["OPTIONS"]["CROSSCORR"] = " -s=-100:5:600 "
    assert mp.peak_qc_option("A/ip1", cfg, "macs2", "CROSSCORR") == "-s=-100:5:600"
    assert mp.peak_qc_option("B/x/ip1", cfg, "macs2", "CROSSCORR") == ""
    assert mp.peak_qc_option("A/ip1", cfg, "macs2", "ANNOTATE") == ""
    # the env name of a tool can carry a suffix
    assert mp.peak_qc_option("A/ip1", cfg, "macs2_x", "CROSSCORR") == "-s=-100:5:600"
    # the control of a condition that is skipped for the tool has no options
    assert mp.peak_qc_option("C/in1", cfg, "macs2", "CROSSCORR") == ""


@pytest.mark.parametrize("value", [True, 5, ["-gid"], {"-size": 200}])
def test_peak_qc_option_has_to_be_a_string(value):
    cfg = _group_cfg()
    cfg["PEAKS"]["A"]["macs2"]["OPTIONS"]["ANNOTATE"] = value
    with pytest.raises(mu.ConfigError, match="ANNOTATE") as err:
        mp.peak_qc_option("A/ip1", cfg, "macs2", "ANNOTATE")
    assert "macs2" in str(err.value) and "A/ip1" in str(err.value)
    with pytest.raises(mu.ConfigError, match="ANNOTATE"):
        mp.peak_qc_run_option(GROUP_IPS, cfg, "macs2", "ANNOTATE")


def test_peak_qc_run_option_is_one_value_for_all_conditions():
    """plotFingerprint and computeMatrix are called once for the samples of all conditions."""
    cfg = _group_cfg()
    samples = GROUP_IPS + ["A/in1", "C/in1"]
    assert mp.peak_qc_run_option(samples, cfg, "macs2", "FINGERPRINT") == ""
    assert mp.peak_qc_run_option([], cfg, "macs2", "FINGERPRINT") == ""
    # a condition without the option follows the other one
    cfg["PEAKS"]["B"]["x"]["macs2"]["OPTIONS"]["FINGERPRINT"] = "--skipZeros"
    assert mp.peak_qc_run_option(samples, cfg, "macs2", "FINGERPRINT") == "--skipZeros"
    assert mp.peak_qc_run_option(samples, cfg, "macs2", "PROFILE") == ""
    cfg["PEAKS"]["A"]["macs2"]["OPTIONS"]["FINGERPRINT"] = " --skipZeros "
    assert mp.peak_qc_run_option(samples, cfg, "macs2", "FINGERPRINT") == "--skipZeros"
    cfg["PEAKS"]["A"]["macs2"]["OPTIONS"]["FINGERPRINT"] = "--binSize 100"
    with pytest.raises(mu.ConfigError, match="FINGERPRINT") as err:
        mp.peak_qc_run_option(samples, cfg, "macs2", "FINGERPRINT")
    assert "A: --binSize 100" in str(err.value) and "B/x: --skipZeros" in str(err.value)


@pytest.mark.parametrize("tool", ONE_TOOL)
@pytest.mark.parametrize("value,expected", [(True, True), (False, False), (None, False)])
def test_generated_peaks_workflow_chipqc_is_opt_in(tmp_path, monkeypatch, tool, value, expected):
    """The switch is the step level key CHIPQC of PEAKS, it has to reach the sub-config. The
    rules of peakqc.smk are part of the generated file, but below 'if PEAKCHIPQC:'."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, tool=tool, drop=None)
    cfg["PEAKS"]["A"][tool]["OPTIONS"]["CROSSCORR"] = "-s=-100:5:600"
    cfg["PEAKS"]["A"][tool]["OPTIONS"]["FINGERPRINT"] = "--skipZeros"
    if value is not None:
        cfg["PEAKS"]["CHIPQC"] = value
    jobs = _skip_generate("smk", cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    sub = json.loads(Path(jobs[0][1]).read_text())
    assert sub["PEAKS"].get("CHIPQC") is value
    assert mp.peak_chipqc(sub) is expected
    text = Path(jobs[0][0]).read_text()
    # the include is resolved at generation
    assert 'include: "peakqc.smk"' not in text
    assert text.count("PEAKCHIPQC = peak_chipqc(config)") == 1 and text.count("\nif PEAKCHIPQC:\n") == 1
    assert (text.index("PEAKCHIPQC = peak_chipqc(config)") < text.index("rule themall:")
            < text.index("rule PeakConsensus:") < text.index("\nif PEAKCHIPQC:\n")
            < text.index("    rule PeakQC_samtools:") < text.index("    rule PeakQC_tables:")
            < text.index("    rule PeakQC_multiqc:"))
    assert text.count("lambda wildcards: PEAKQCTARGETS if PEAKCHIPQC else []") == 4
    # one report for the run
    assert text.count('report("QC/Multi/PEAKS/{combo}/multiqc_report.html", category="QC")') == 1
    assert "QC/Multi/{combo}/{condition}" not in text
    # the envs of the rules are found
    for env in ("deeptools", "phantompeakqualtools", "preseq", "homer", "qc"):
        assert f'conda:  "{REPO / "envs"}{os.sep}{env}.yaml"' in text, env
    # the sub-config carries what the helpers read
    pool = sub["SAMPLES"]
    ips = sorted(mp.samplecond(mp.set_pairing(pool, sub, pool), sub))
    assert ips == ["A/ip1", "A/ip2", "B/ip1", "B/ip2"]
    assert mp.get_peak_controls(sub, pool, pool) == {"A/in1", "B/in1"}
    assert mp.peak_qc_option("A/ip1", sub, tool, "CROSSCORR") == "-s=-100:5:600"
    assert mp.peak_qc_option("B/in1", sub, tool, "CROSSCORR") == ""
    assert mp.peak_qc_run_option(ips + ["A/in1", "B/in1"], sub, tool, "FINGERPRINT") == "--skipZeros"


def test_chipqc_samples_include_the_control_of_a_skipped_condition(tmp_path, monkeypatch):
    """B has no entry for the tool: its input is the control of an IP of A, it gets the QC of
    a control and no tool option."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"A/ip1": "B/in1", "ip2": "in1"})
    cfg["PEAKS"]["CHIPQC"] = True
    cfg["PEAKS"]["A"]["macs3"]["OPTIONS"]["CROSSCORR"] = "-s=-100:5:600"
    jobs = _skip_generate("smk", cfg, tmp_path)
    sub = json.loads(Path(jobs[0][1]).read_text())
    assert mp.peak_chipqc(sub) is True
    pool = sub["SAMPLES"] + sub["CONTROLSAMPLES"]
    assert mp.get_peak_controls(sub, sub["SAMPLES"], pool) == {"A/in1", "B/in1"}
    assert mp.peak_qc_option("B/in1", sub, "macs3", "CROSSCORR") == ""
    assert mp.peak_qc_run_option(["A/ip1", "A/ip2", "A/in1", "B/in1"], sub, "macs3", "CROSSCORR") == "-s=-100:5:600"


QC_PROCESSES = [
    "PeakQC_samtools", "PeakQC_preseq", "PeakQC_crosscorr", "PeakQC_bigwig", "PeakQC_fingerprint",
    "PeakQC_correlation", "PeakQC_profile", "PeakQC_annotate", "PeakQC_annotate_consensus",
    "PeakQC_tables", "PeakQC_multiqc",
]


def _assert_qc_is_what_snakemake_resolves(job, tool="macs3"):
    """peakqc.smk resolves the BAM type of the QC, its samples and labels, the read layouts
    and the tool options on the sub-config, when the sub-workflow starts and in its rules.
    PEAKQCMETA has to hold these answers; without CHIPQC neither parameter is set."""
    sub = json.loads(Path(job[1]).read_text())
    pool = sub["SAMPLES"] + sub.get("CONTROLSAMPLES", [])
    if not mp.peak_chipqc(sub):
        assert "PEAKCHIPQC" not in job[3] and "PEAKQCMETA" not in job[3]
        return None
    assert job[3]["PEAKCHIPQC"] == "enabled"
    meta = _nf_json(job, "PEAKQCMETA")
    ips = sorted(set(mp.samplecond(mp.set_pairing(sub["SAMPLES"], sub, pool), sub)))
    samples = sorted(set(ips) | set(mp.get_peak_controls(sub, sub["SAMPLES"], pool)))
    anno = meta.get("anno")
    assert sorted(meta) == sorted(["type", "samples", "labels", "extend", "run", "sample", "filteronly"]
                                  + (["anno", "annofmt"] if anno else []))
    assert meta["type"] == ("sorted_unique_dedup" if sub.get("RUNDEDUP") == "enabled" else "sorted_unique")
    assert meta["samples"] == samples and meta["labels"] == mp.peak_labels(samples)
    assert meta["extend"] == ("--extendReads" if mp.peak_all_paired(samples, sub, tool, pool) else "")
    # the options of the calls for all samples; PROFILE and ANNOTATE only with an annotation,
    # ANNOTATE of the consensus set is the one of the IP samples
    run = {k: mp.peak_qc_run_option(samples, sub, tool, k)
           for k in ["FINGERPRINT", "CORRELATION", "CORRPLOT", "MULTI"] + (["PROFILE"] if anno else [])}
    if anno:
        run["ANNOTATE"] = mp.peak_qc_run_option(ips, sub, tool, "ANNOTATE")
    assert meta["run"] == {k: v for k, v in run.items() if v}
    persample = {}
    for sample in samples:
        entry = {"paired": True} if mp.peak_sequencing(sample, sub, tool, pool) == "paired" else {}
        for key in ["PRESEQ", "CROSSCORR"] + (["ANNOTATE"] if anno and sample in ips else []):
            if mp.peak_qc_option(sample, sub, tool, key):
                entry[key] = mp.peak_qc_option(sample, sub, tool, key)
        if entry:
            persample[sample] = entry
    assert meta["sample"] == persample
    # a sample of the QC that FindPeaks does not read; every sample of the QC has the
    # settings of its BAMs, FilterPeakBam needs them
    called = set(ips) | {mp.resolve_peak_control(x, sub, pool) for x in ips}
    assert meta["filteronly"] == [x for x in samples if x not in called]
    assert set(samples) <= set(_nf_json(job, "PEAKBAMS"))
    # the IP samples of the tables are the ones of the consensus peak set
    assert _nf_json(job, "PEAKCONSENSUS")["samples"] == ips
    return meta


@pytest.mark.parametrize("tool", ONE_TOOL)
# the words of the switch ("yes" ...) are read by mp.peak_chipqc, see test_peak_chipqc_is_opt_in
@pytest.mark.parametrize("value,expected", [(True, True), (False, False), (None, False)])
def test_nextflow_generation_chipqc_is_opt_in(tmp_path, monkeypatch, caplog, tool, value, expected):
    """The switch is the step level key CHIPQC of PEAKS, as for Snakemake. With it the
    template gets PEAKCHIPQC and what peakqc.smk resolves with MONSDA.Params (PEAKQCMETA),
    without it neither parameter: the processes are part of the workflow and are not
    called."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, tool=tool, drop=None)
    cfg["PEAKS"]["A"][tool]["OPTIONS"].update({
        "CROSSCORR": "-s=-100:5:600", "PRESEQ": "-seg_len 100", "ANNOTATE": "-gid", "FINGERPRINT": "--skipZeros",
        "MULTI": "--title 'ChIP QC'"})
    cfg["PEAKS"]["B"][tool]["OPTIONS"].update({"FINGERPRINT": "--skipZeros", "PROFILE": "-b 500"})
    if value is not None:
        cfg["PEAKS"]["CHIPQC"] = value
    caplog.clear()
    with caplog.at_level("INFO", logger=mw.log.name):
        jobs = _skip_generate("nf", cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    meta = _assert_qc_is_what_snakemake_resolves(jobs[0], tool)
    messages = [r.getMessage() for r in caplog.records if r.getMessage().startswith("PEAKQC: ")]
    annotation = str(tmp_path / "GENOMES" / "ref.gtf.gz")
    if expected:
        persample = {"PRESEQ": "-seg_len 100", "CROSSCORR": "-s=-100:5:600"}
        assert meta == {
            "type": "sorted_unique", "samples": ["A/in1", "A/ip1", "A/ip2", "B/in1", "B/ip1", "B/ip2"],
            "labels": ["A_in1", "A_ip1", "A_ip2", "B_in1", "B_ip1", "B_ip2"], "extend": "",
            "anno": annotation, "annofmt": "-gtf",
            # a condition without the option follows the other one
            "run": {"FINGERPRINT": "--skipZeros", "MULTI": "--title 'ChIP QC'", "PROFILE": "-b 500", "ANNOTATE": "-gid"},
            # the options of the condition of the sample, ANNOTATE for an IP sample
            "sample": {"A/in1": persample, "A/ip1": dict(persample, ANNOTATE="-gid"), "A/ip2": dict(persample, ANNOTATE="-gid")},
            "filteronly": [],
        }
        # the line peakqc.smk writes when the Snakemake sub-workflow starts
        assert messages == [
            "PEAKQC: BAM type sorted_unique, samples: ['A_in1', 'A_ip1', 'A_ip2', 'B_in1', 'B_ip1', 'B_ip2'], "
            f"annotation: {annotation}"], messages
    else:
        assert meta is None and messages == []
    text = Path(jobs[0][0]).read_text()
    # the include is resolved at generation, the processes are part of the workflow once
    assert "peakqc.nf" not in text
    for process in QC_PROCESSES:
        assert text.count(f"process {process}{{") == 1, process
    assert text.count("workflow PEAKQC{") == 1
    assert re.search(r"if \(params\.gPEAKCHIPQC\)\{\s+PEAKQC\(FilterPeakBam\.out\.bam, ", text), text[-1500:]
    assert "params.gPEAKCHIPQC = get_always('PEAKCHIPQC') ?: null" in text
    # the names of the parameters are not rewritten with the globals of the template
    assert "peak_run_meta('PEAKQCMETA')" in text and "PEAKQCMETA" not in re.findall(r"params\.g(\w+)", text)
    # the envs of the processes are found
    for env in ("samtools", "preseq", "phantompeakqualtools", "deeptools", "homer", "base", "qc"):
        assert f'conda "{REPO / "envs"}{os.sep}{env}.yaml"' in text.split("process PeakQC_samtools{")[1], env


def _qc_meta_of(tmp_path, monkeypatch, tweak=None, comparable=None):
    """PEAKQCMETA of the Nextflow PEAKS job of _skip_cfg with CHIPQC after tweak(cfg)."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"} if comparable is None else comparable, drop=None)
    cfg["PEAKS"]["CHIPQC"] = True
    if tweak:
        tweak(cfg)
    jobs = _skip_generate("nf", cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    return _assert_qc_is_what_snakemake_resolves(jobs[0]), jobs[0]


def test_nextflow_generation_qc_follows_the_read_layout(tmp_path, monkeypatch):
    """preseq -P and bamCoverage --extendReads for a paired-end sample; plotFingerprint
    reads all BAMs in one call and gets --extendReads only if every sample is paired-end."""
    meta, _ = _qc_meta_of(tmp_path / "mixed", monkeypatch,
                          lambda cfg: cfg["SETTINGS"]["B"].update({"SEQUENCING": "paired"}))
    assert meta["extend"] == ""
    assert meta["sample"] == {x: {"paired": True} for x in ("B/in1", "B/ip1", "B/ip2")}

    def paired(cfg):
        for cond in ("A", "B"):
            cfg["SETTINGS"][cond]["SEQUENCING"] = "paired"

    meta, _ = _qc_meta_of(tmp_path / "paired", monkeypatch, paired)
    assert meta["extend"] == "--extendReads"
    assert meta["sample"] == {x: {"paired": True} for x in meta["samples"]} and len(meta["samples"]) == 6


def test_nextflow_generation_qc_without_annotation(tmp_path, monkeypatch, caplog):
    """Without annotation the profile and the annotation of the peaks are left out, as in
    peakqc.smk: no annotation in PEAKQCMETA and neither PROFILE nor ANNOTATE, also if they
    are set."""
    def tweak(cfg):
        for cond in ("A", "B"):
            cfg["SETTINGS"][cond]["ANNOTATION"] = {"GTF": "", "GFF": ""}
            cfg["PEAKS"][cond]["macs3"]["OPTIONS"].update({"PROFILE": "-b 500", "ANNOTATE": "-gid", "MULTI": "--title x"})

    caplog.clear()
    with caplog.at_level("INFO", logger=mw.log.name):
        meta, _ = _qc_meta_of(tmp_path, monkeypatch, tweak)
    assert "anno" not in meta and "annofmt" not in meta
    assert meta["run"] == {"MULTI": "--title x"} and meta["sample"] == {}
    messages = [r.getMessage() for r in caplog.records if r.getMessage().startswith("PEAKQC: ")]
    assert messages[0].endswith(", annotation: None")
    # the warning of peakqc.smk
    assert messages[1:] == ["PEAKQC: no annotation, the profile over genes and the annotation of the peaks are left out"]


@pytest.mark.parametrize("gtf,gff,peaks,expected,fmt", [
    ("GENOMES/ref.gtf.gz", "GENOMES/ref.gff.gz", None, "GENOMES/ref.gtf.gz", "-gtf"),
    # GFF if there is no GTF, as the Snakemake header
    ("", "GENOMES/ref.gff.gz", None, "GENOMES/ref.gff.gz", "-gff3"),
    ("", "GENOMES/ref.GFF3", None, "GENOMES/ref.GFF3", "-gff3"),
    # the annotation of the PEAKS step wins
    ("GENOMES/ref.gtf.gz", "GENOMES/ref.gff.gz", "GENOMES/other.gff3.gz", "GENOMES/other.gff3.gz", "-gff3"),
    ("", "GENOMES/ref.gff.gz", "GENOMES/other.gtf", "GENOMES/other.gtf", "-gtf"),
])
def test_nextflow_generation_qc_annotation_is_the_one_of_snakemake(tmp_path, monkeypatch, gtf, gff, peaks, expected, fmt):
    """ANNOTATION of the Snakemake header: PEAKS.ANNOTATION, else GTF of the sample
    settings, GFF if GTF is empty. HOMER gets -gff3 for a GFF file and -gtf otherwise. The
    path is absolute, the task of Nextflow runs in a directory of its own."""
    def tweak(cfg):
        for cond in ("A", "B"):
            cfg["SETTINGS"][cond]["ANNOTATION"] = {"GTF": gtf, "GFF": gff}
        if peaks:
            cfg["PEAKS"]["ANNOTATION"] = peaks

    meta, job = _qc_meta_of(tmp_path, monkeypatch, tweak)
    assert meta["anno"] == str(tmp_path / expected) and meta["annofmt"] == fmt
    # PEAKQCANNO and PEAKQCANNOFMT of peakqc.smk, from ANNOTATION of header.smk
    header = (REPO / "workflows" / "header.smk").read_text()
    assert ("    if ANNOPEAK and ANNOPEAK != '':\n        ANNOTATION = ANNOPEAK\n    else:\n"
            "        ANNOTATION = ANNO.get('GTF') if 'GTF' in ANNO and ANNO.get('GTF') != '' else ANNO.get('GFF')") in header
    qc = (REPO / "workflows" / "peakqc.smk").read_text()
    assert "PEAKQCANNO = ANNOTATION if ANNOTATION and isinstance(ANNOTATION, str) else None" in qc
    assert re.search(r"\.gff3?(\.gz)?$", expected, flags=re.IGNORECASE) if fmt == "-gff3" else True
    # the path the other processes of the step get
    assert job[3]["PEAKANNO"] == meta["anno"]


def test_nextflow_generation_qc_filters_the_bams_of_a_control_no_ip_uses(tmp_path, monkeypatch):
    """B/in1 is the control of A/in1, which is itself only a control: no peaks are called
    with it. get_peak_controls reads the whole pool, so Snakemake runs the QC for it and
    filters its BAMs for that. Nextflow names it in filteronly and resolves the settings of
    its BAMs, as for every other BAM that is filtered."""
    def tweak(cfg):
        cfg["PEAKS"]["B"]["macs3"]["OPTIONS"]["FILTER"] = "-q 30"

    comparable = {"A/ip1": "A/in1", "A/ip2": "A/in1", "A/in1": "B/in1"}
    meta, job = _qc_meta_of(tmp_path, monkeypatch, tweak, comparable)
    assert job[3]["PEAKSAMPLES"] == "A/ip1:A/in1,A/ip2:A/in1,B/ip1,B/ip2"
    assert meta["samples"] == ["A/in1", "A/ip1", "A/ip2", "B/in1", "B/ip1", "B/ip2"]
    assert meta["filteronly"] == ["B/in1"]
    bams = _nf_json(job, "PEAKBAMS")
    assert bams["B/in1"] == {"filter": "-q 30", "layout": "single"}
    assert "format" not in bams["B/in1"] and "format" in bams["B/ip1"]
    # without the QC the sample is not filtered
    cfg = _skip_cfg(tmp_path / "off", monkeypatch, comparable, drop=None)
    jobs = _skip_generate("nf", cfg, tmp_path / "off")
    assert _assert_qc_is_what_snakemake_resolves(jobs[0]) is None
    assert sorted(_nf_json(jobs[0], "PEAKBAMS")) == ["A/in1", "A/ip1", "A/ip2", "B/ip1", "B/ip2"]


def test_nf_peak_qc_reads_the_deduplicated_bams_of_a_run_with_dedup(tmp_path, monkeypatch):
    """PEAKQCTYPE of peakqc.smk: sorted_unique_dedup with DEDUP, sorted_unique without."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, drop=None)
    cfg["PEAKS"]["CHIPQC"] = True
    jobs = _skip_generate("nf", cfg, tmp_path)
    sub = json.loads(Path(jobs[0][1]).read_text())
    pool = sub["SAMPLES"]
    ips = mp.samplecond(mp.set_pairing(pool, sub, pool), sub)
    assert mw.nf_peak_qc(pool, ips, sub, "macs3", pool, None, None)["type"] == "sorted_unique"
    assert mw.nf_peak_qc(pool, ips, sub, "macs3", pool, "enabled", None)["type"] == "sorted_unique_dedup"
    sub["PEAKS"]["CHIPQC"] = False
    assert mw.nf_peak_qc(pool, ips, sub, "macs3", pool, "enabled", None) is None
    sub["PEAKS"]["CHIPQC"] = "maybe"
    with pytest.raises(mu.ConfigError, match="CHIPQC"):
        mw.nf_peak_qc(pool, ips, sub, "macs3", pool, "enabled", None)


# --------------------------------------------------------------------------- #
# Read layout per sample, one PEAKS run covers conditions with different layouts
# --------------------------------------------------------------------------- #


def _layout_sub(tmp_path, monkeypatch, tweak, comparable=None, drop=None):
    """Sub-config and sample pool of the Snakemake PEAKS sub-workflow of _skip_cfg after tweak(cfg)."""
    cfg = _skip_cfg(tmp_path, monkeypatch, comparable, drop=drop)
    tweak(cfg)
    jobs = _skip_generate("smk", cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    sub = json.loads(Path(jobs[0][1]).read_text())
    return sub, sub["SAMPLES"] + sub.get("CONTROLSAMPLES", [])


def test_peak_sequencing_follows_the_settings_of_the_condition(tmp_path, monkeypatch):
    def tweak(cfg):
        cfg["SETTINGS"]["A"]["SEQUENCING"] = "paired,rf"

    sub, pool = _layout_sub(tmp_path, monkeypatch, tweak)
    assert mp.peak_sequencing("A/ip1", sub, "macs3", pool) == "paired"
    assert mp.peak_sequencing("A/in1", sub, "macs3", pool) == "paired"
    assert mp.peak_sequencing("B/ip1", sub, "macs3", pool) == "single"
    # the whole config gives the same answer, it is what the DE step resolves from
    cfg = _skip_cfg(tmp_path / "whole", monkeypatch, drop=None)
    tweak(cfg)
    assert mp.peak_sequencing("A/ip1", cfg, "macs3", mapper="star") == "paired"
    assert mp.peak_sequencing("B/ip1", cfg, "macs3", mapper="star") == "single"


@pytest.mark.parametrize("level", ["tool", "condition", "step"])
def test_peak_sequencing_of_peaks_wins_per_condition(tmp_path, monkeypatch, level):
    """SEQUENCING below PEAKS for one condition must not reach the samples of the other one,
    whichever of the two comes first in the sub-config."""
    def tweak(cfg):
        if level == "tool":
            cfg["PEAKS"]["B"]["macs3"]["SEQUENCING"] = "paired"
        elif level == "condition":
            cfg["PEAKS"]["B"]["SEQUENCING"] = "paired"
        else:
            cfg["PEAKS"]["SEQUENCING"] = "paired"

    sub, pool = _layout_sub(tmp_path, monkeypatch, tweak)
    expected = "paired" if level == "step" else "single"
    assert mp.peak_sequencing("A/ip1", sub, "macs3", pool) == expected
    assert mp.peak_sequencing("B/ip1", sub, "macs3", pool) == "paired"
    assert mp.peak_sequencing("B/in1", sub, "macs3", pool) == "paired"


def test_peak_sequencing_falls_back_to_the_mapping_of_the_condition(tmp_path, monkeypatch):
    def tweak(cfg):
        cfg["SETTINGS"]["A"]["SEQUENCING"] = "paired"
        cfg["SETTINGS"]["B"]["SEQUENCING"] = "paired"
        # e.g. only read 1 is mapped
        cfg["MAPPING"]["B"]["star"]["SEQUENCING"] = "single"

    sub, pool = _layout_sub(tmp_path, monkeypatch, tweak)
    assert "MAPPING" not in sub
    assert mp.peak_sequencing("A/ip1", sub, "macs3", pool) == "paired"
    assert mp.peak_sequencing("B/ip1", sub, "macs3", pool) == "single"


def test_peak_sequencing_of_a_control_from_a_skipped_condition(tmp_path, monkeypatch):
    """B has no entry for the tool and no SETTINGS in the sub-config: its sample is read
    like the IP it is the control of."""
    def tweak(cfg):
        cfg["SETTINGS"]["A"]["SEQUENCING"] = "paired"
        cfg["SETTINGS"]["B"]["SEQUENCING"] = "paired"

    sub, pool = _layout_sub(tmp_path, monkeypatch, tweak, {"A/ip1": "B/in1", "ip2": "in1"}, drop="B")
    assert list(sub["SETTINGS"]) == ["A"]
    assert mp.peak_sequencing("B/in1", sub, "macs3", pool) == "paired"
    # no sample has B/ip1 as control, nothing is known about it
    assert mp.peak_sequencing("B/ip1", sub, "macs3", pool) == ""


def test_peak_sequencing_control_of_ips_with_different_layouts_is_an_error(tmp_path, monkeypatch):
    def tweak(cfg):
        cfg["SETTINGS"]["C"] = copy.deepcopy(cfg["SETTINGS"]["A"])
        cfg["SETTINGS"]["C"]["SEQUENCING"] = "paired"
        cfg["MAPPING"]["C"] = copy.deepcopy(cfg["MAPPING"]["A"])
        cfg["PEAKS"]["C"] = copy.deepcopy(cfg["PEAKS"]["A"])
        (tmp_path / "FASTQ" / "C").mkdir(parents=True)
        for name in ("ip1", "ip2", "in1"):
            (tmp_path / "FASTQ" / "C" / f"{name}.fastq.gz").touch()

    sub, pool = _layout_sub(tmp_path, monkeypatch, tweak, {"A/ip1": "B/in1", "C/ip1": "B/in1"}, drop="B")
    with pytest.raises(mu.ConfigError, match="B/in1.*A/ip1.*C/ip1"):
        mp.peak_sequencing("B/in1", sub, "macs3", pool)


def test_peak_bam_format_is_that_of_the_sample(tmp_path, monkeypatch):
    """BAMPE for the paired-end condition only, there for every BAM type: QC and DE on
    peaks read the types of uniquely mapped reads, which were called as single reads."""
    def tweak(cfg):
        cfg["SETTINGS"]["A"]["SEQUENCING"] = "paired"

    sub, pool = _layout_sub(tmp_path, monkeypatch, tweak, {"ip1": "in1", "ip2": "in1"})
    for tool in ("macs3", "macs2"):
        for bamtype in ("sorted", "sorted_dedup", "sorted_unique", "sorted_unique_dedup"):
            assert mp.peak_bam_format("A/ip1", bamtype, sub, tool, pool) == "BAMPE", (tool, bamtype)
            assert mp.peak_bam_format("B/ip1", bamtype, sub, tool, pool) == "BAM", (tool, bamtype)


def test_peak_bam_format_without_control(tmp_path, monkeypatch):
    def tweak(cfg):
        cfg["SETTINGS"]["A"]["SEQUENCING"] = "paired"

    sub, pool = _layout_sub(tmp_path, monkeypatch, tweak)
    assert mp.peak_bam_format("A/ip1", "sorted", sub, "macs3", pool) == "BAMPE"
    assert mp.peak_bam_format("B/ip1", "sorted", sub, "macs3", pool) == "BAM"


def test_peak_bam_format_of_a_paired_ip_with_a_single_end_control(tmp_path, monkeypatch, caplog):
    """MACS reads IP and control in one format. BAMPE on a single-end control ends in an
    error of MACS, so both are read as single reads."""
    def tweak(cfg):
        cfg["SETTINGS"]["A"]["SEQUENCING"] = "paired"

    sub, pool = _layout_sub(tmp_path, monkeypatch, tweak, {"A/ip1": "B/in1", "ip2": "in1"})
    with caplog.at_level("WARNING"):
        assert mp.peak_bam_format("A/ip1", "sorted", sub, "macs3", pool) == "BAM"
        assert mp.peak_bam_format("A/ip1", "sorted_unique", sub, "macs3", pool) == "BAM"
    assert "A/ip1 is paired-end, its control B/in1 is not" in caplog.text
    assert mp.peak_bam_format("A/ip2", "sorted", sub, "macs3", pool) == "BAMPE"
    assert mp.peak_bam_format("A/ip2", "sorted_unique_dedup", sub, "macs3", pool) == "BAMPE"
    # a single-end IP with a paired-end control: single reads as well
    assert mp.peak_bam_format("B/ip2", "sorted", sub, "macs3", pool) == "BAM"


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_smk_templates_resolve_the_layout_per_sample(tool):
    """FindPeaks, the filter, preseq and bamCoverage ask for the layout of their sample, one
    value for the run (PEAKS_PAIRED of header.smk, the first condition) is not used."""
    macs = (REPO / "workflows" / f"{tool}.smk").read_text()
    assert "peak_bam_format(wildcards.file, wildcards.type, config, PEAKENV, PEAKCONTROLPOOL)" in macs
    for name in (f"{tool}.smk", "peakfilter.smk", "peakqc.smk", "peakconsensus.smk", "peakidr.smk"):
        assert "PEAKS_PAIRED" not in (REPO / "workflows" / name).read_text(), name
    for name in ("peakfilter.smk", "peakqc.smk"):
        assert "peak_sequencing(wildcards.file, config, PEAKENV, PEAKCONTROLPOOL)" in (REPO / "workflows" / name).read_text()


def test_generation_keeps_the_order_of_the_conditions(tmp_path, monkeypatch):
    """The merged sub-config must not depend on the hash seed of the interpreter: the
    conditions are worked on in the order they are given."""
    cfg = _skip_cfg(tmp_path, monkeypatch, drop=None)
    for cond in ("Z", "M", "C", "Q", "D"):
        cfg["SETTINGS"][cond] = copy.deepcopy(cfg["SETTINGS"]["A"])
        cfg["MAPPING"][cond] = copy.deepcopy(cfg["MAPPING"]["A"])
        cfg["PEAKS"][cond] = copy.deepcopy(cfg["PEAKS"]["A"])
    conditions = [("Z",), ("A",), ("M",), ("C",), ("Q",), ("B",), ("D",)]
    _, configs = mw.create_subworkflow(cfg, "PEAKS", conditions, stage="POST", envs=["macs3"])
    assert [list(x["SETTINGS"]) for x in configs] == [[c[0]] for c in conditions]
    assert list(mw.get_combo(["MAPPING"], cfg, conditions)) == conditions


# --------------------------------------------------------------------------- #
# BLACKLIST of a nested condition, EXCLUDE with the condition path
# --------------------------------------------------------------------------- #


def _nested_cfg(tmp_path, monkeypatch):
    """Conditions A/x, A/y and B, with the samples ip1, ip2, in1 each."""
    cfg = _skip_cfg(tmp_path, monkeypatch, drop=None)
    for section in ("SETTINGS", "MAPPING", "PEAKS"):
        tools = cfg[section].pop("TOOLS", None)
        leaf = cfg[section].pop("A")
        cfg[section]["A"] = {"x": copy.deepcopy(leaf), "y": copy.deepcopy(leaf)}
        if tools:
            cfg[section] = dict({"TOOLS": tools}, **cfg[section])
    for sub in ("x", "y"):
        (tmp_path / "FASTQ" / "A" / sub).mkdir(parents=True)
        for name in ("ip1", "ip2", "in1"):
            (tmp_path / "FASTQ" / "A" / sub / f"{name}.fastq.gz").touch()
    for name in ("ip1", "ip2", "in1"):
        (tmp_path / "FASTQ" / "A" / f"{name}.fastq.gz").unlink()
    return cfg


def test_peak_blacklist_of_an_upper_level_of_nested_conditions_is_kept(tmp_path, monkeypatch):
    """PEAKS.A.BLACKLIST with the conditions A/x and A/y: the key sits at no leaf condition
    and not at the step level, it has to reach the sub-config all the same."""
    cfg = _nested_cfg(tmp_path, monkeypatch)
    cfg["PEAKS"]["BLACKLIST"] = "GENOMES/step.bed"
    cfg["PEAKS"]["A"]["BLACKLIST"] = "GENOMES/a.bed"
    cfg["PEAKS"]["A"]["y"]["BLACKLIST"] = "GENOMES/y.bed"
    jobs = _skip_generate("smk", cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    sub = json.loads(Path(jobs[0][1]).read_text())
    assert mp.peak_blacklist("A/x/ip1", sub) == "GENOMES/a.bed"
    assert mp.peak_blacklist("A/y/ip1", sub) == "GENOMES/y.bed"
    assert mp.peak_blacklist("B/ip1", sub) == "GENOMES/step.bed"


def test_peaks_exclude_takes_the_condition_path(tmp_path, monkeypatch):
    """Two conditions hold a sample ip2: an entry with the condition path removes one of
    them, a bare name both, as before."""
    cfg = _skip_cfg(tmp_path, monkeypatch, drop=None)
    cfg["PEAKS"]["EXCLUDE"] = ["B/ip2"]
    assert sorted(mp.get_samples_postprocess(cfg, "PEAKS")) == ["A/in1", "A/ip1", "A/ip2", "B/in1", "B/ip1"]
    assert sorted(mp.get_condition_samples(cfg, [("A",), ("B",)], "PEAKS")) == [
        "A/in1", "A/ip1", "A/ip2", "B/in1", "B/ip1"]
    cfg["PEAKS"]["EXCLUDE"] = ["ip2"]
    assert sorted(mp.get_samples_postprocess(cfg, "PEAKS")) == ["A/in1", "A/ip1", "B/in1", "B/ip1"]
    assert sorted(mp.get_condition_samples(cfg, [("A",), ("B",)], "PEAKS")) == ["A/in1", "A/ip1", "B/in1", "B/ip1"]


def _peakbams(job):
    """The parameter PEAKBAMS of a generated Nextflow PEAKS job as the process gets it:
    the values of the parameters are joined into one command line for the shell."""
    words = shlex.split(str(job[3]["PEAKBAMS"]))
    assert len(words) == 1, words
    return json.loads(words[0])


def _assert_peakbams_are_what_snakemake_asks(job, tool="macs3"):
    """FilterPeakBam and FindPeaks of Snakemake ask MONSDA.Params for wildcards.file on
    the sub-config. PEAKBAMS has to hold these answers, for every IP and every control."""
    sub = json.loads(Path(job[1]).read_text())
    pool = sub["SAMPLES"] + sub.get("CONTROLSAMPLES", [])
    bams = _peakbams(job)
    entries = [x.split(":") for x in job[3]["PEAKSAMPLES"].split(",")]
    ips = [x[0] for x in entries]
    controls = {x[1] for x in entries if len(x) > 1}
    assert sorted(bams) == sorted(set(ips) | controls)
    for sample, entry in bams.items():
        assert set(entry) <= {"filter", "blacklist", "layout", "format"}, entry
        assert entry.get("filter", "") == mp.peak_filter(sample, sub, tool), sample
        assert entry.get("blacklist") == (mp.peak_blacklist(sample, sub) or None), sample
        assert entry.get("layout", "") == mp.peak_sequencing(sample, sub, tool, pool), sample
        # the format is asked for the IP only, with the BAM types of the run
        assert ("format" in entry) == (sample in ips), sample
        for bamtype, bamformat in entry.get("format", {}).items():
            assert bamformat == mp.peak_bam_format(sample, bamtype, sub, tool, pool), (sample, bamtype)
    for entry in entries:
        assert mp.resolve_peak_control(entry[0], sub, pool) == (entry[1] if len(entry) > 1 else None), entry
    return bams


def test_nextflow_generation_hands_filter_and_blacklist_over_per_sample(tmp_path, monkeypatch, caplog):
    """FilterPeakBam of Nextflow gets FILTER, BLACKLIST and the read layout of a sample
    with the parameter PEAKBAMS: what the Snakemake rule gets from MONSDA.Params for
    wildcards.file, for every IP and every control. The control of a skipped condition
    has the BLACKLIST of its condition and the FILTER of its IP, it has no options of the
    tool (CONTROLFILTER of the sub-config, written by both generators).
    The keys do not change the samples and controls of the run, and an option with
    quotes arrives as it was written."""
    quoted = "-e 'mapq >= 30 && !flag.dup'"
    comparable = {"A/ip1": "B/in1", "ip2": "in1"}
    plain = _skip_generate("nf", _skip_cfg(tmp_path / "plain", monkeypatch, comparable), tmp_path / "plain")
    cfg = _skip_cfg(tmp_path / "keys", monkeypatch, comparable)
    cfg["PEAKS"]["BLACKLIST"] = "GENOMES/step.bed.gz"
    cfg["PEAKS"]["B"] = {"BLACKLIST": "GENOMES/b.bed"}
    cfg["PEAKS"]["A"]["macs3"]["OPTIONS"]["FILTER"] = quoted
    # the control gets the FILTER of its IP, no warning about a control without FILTER
    monkeypatch.setattr(mp, "_PEAK_FILTER_WARNED", set())
    caplog.clear()
    with caplog.at_level("WARNING"):
        jobs = _skip_generate("nf", cfg, tmp_path / "keys")
    assert not [r for r in caplog.records if r.levelname == "WARNING" and "B/in1" in r.getMessage()]
    assert plain and len(plain) == 1 and jobs and len(jobs) == 1, (plain, jobs)

    def args(job):
        return shlex.split(job[2])

    def condparams(job):
        return json.loads(args(job)[args(job).index("--macs3_condparams") + 1])

    assert jobs[0][3]["PEAKSAMPLES"] == plain[0][3]["PEAKSAMPLES"] == "A/ip1:B/in1,A/ip2:A/in1"
    with_keys, without = condparams(jobs[0]), condparams(plain[0])
    assert with_keys["A"].pop("FILTER") == quoted
    assert with_keys == without
    # the option of the first condition as one word, it was cut at its quotes before
    assert args(jobs[0])[args(jobs[0]).index("--macs3_params_FILTER") + 1] == quoted + " "
    assert args(jobs[0])[args(jobs[0]).index("--macs3_params_FINDPEAKS") + 1] == "-g 1 "
    assert "--macs3_params_FINDPEAKS '-g 1 '" in jobs[0][2]

    formats = {"sorted": "BAM", "sorted_unique": "BAM"}
    ip = {"filter": quoted, "blacklist": "GENOMES/step.bed.gz", "layout": "single", "format": formats}
    assert _assert_peakbams_are_what_snakemake_asks(jobs[0]) == {
        "A/ip1": ip,
        "B/in1": {"filter": quoted, "blacklist": "GENOMES/b.bed", "layout": "single"},
        "A/ip2": ip,
        "A/in1": {"filter": quoted, "blacklist": "GENOMES/step.bed.gz", "layout": "single"},
    }
    assert _assert_peakbams_are_what_snakemake_asks(plain[0]) == {
        "A/ip1": {"layout": "single", "format": formats},
        "B/in1": {"layout": "single"},
        "A/ip2": {"layout": "single", "format": formats},
        "A/in1": {"layout": "single"},
    }


def test_nextflow_generation_hands_the_layout_over_per_sample(tmp_path, monkeypatch):
    """One PEAKS run covers conditions with different read layouts. BAMPE is for the
    paired-end samples, for every BAM type (the unique BAMs hold complete pairs), and a
    control is read like its IP; with DEDUP the deduplicated BAM types are called as well."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"A/ip1": "A/in1", "B/ip1": "B/in1"}, drop=None)
    cfg["SETTINGS"]["B"]["SEQUENCING"] = "paired"
    cfg["WORKFLOWS"] = "MAPPING,DEDUP,PEAKS"
    cfg["DEDUP"] = {"TOOLS": {"picard": "picard"}, "A": {"picard": {"OPTIONS": {}}}, "B": {"picard": {"OPTIONS": {}}}}
    for name in ("ip1", "ip2", "in1"):
        (tmp_path / "FASTQ" / "B" / f"{name}.fastq.gz").unlink()
        for mate in ("R1", "R2"):
            (tmp_path / "FASTQ" / "B" / f"{name}_{mate}.fastq.gz").touch()
    jobs = _skip_generate("nf", cfg, tmp_path)
    assert jobs and len(jobs) == 1, jobs
    bams = _assert_peakbams_are_what_snakemake_asks(jobs[0])
    types = ["sorted", "sorted_unique", "sorted_dedup", "sorted_unique_dedup"]
    assert bams["A/ip1"] == {"layout": "single", "format": dict.fromkeys(types, "BAM")}
    assert bams["A/in1"] == {"layout": "single"}
    assert bams["B/in1"] == {"layout": "paired"}
    assert bams["B/ip1"] == {"layout": "paired", "format": dict.fromkeys(types, "BAMPE")}
    assert list(bams["B/ip1"]["format"]) == types


# --------------------------------------------------------------------------- #
# Keys of the filter, consensus, IDR and QC part are checked at startup
# --------------------------------------------------------------------------- #


def _startup_cfg(tmp_path, monkeypatch, tweak=None, comparable=None):
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"} if comparable is None else comparable, drop=None)
    cfg["SETTINGS"]["B"]["GROUPS"] = ["h"] * 3
    if tweak:
        tweak(cfg)
    return cfg


def test_check_peak_options_accepts_a_full_config(tmp_path, monkeypatch, caplog):
    def tweak(cfg):
        cfg["PEAKS"].update({"IDR": True, "CHIPQC": "yes", "BLACKLIST": "GENOMES/bl.bed"})
        cfg["PEAKS"]["B"]["BLACKLIST"] = "GENOMES/b.bed"
        for cond in ("A", "B"):
            cfg["PEAKS"][cond]["macs3"]["OPTIONS"].update({
                "FILTER": "-q 30", "CONSENSUS": "minreps=2", "MULTI": "--title x", "FINGERPRINT": "--skipZeros"})
        cfg["PEAKS"]["A"]["macs3"]["OPTIONS"].update({"IDR": "--plot", "CROSSCORR": "-s=-100:5:600", "PRESEQ": "-l 100"})

    cfg = _startup_cfg(tmp_path, monkeypatch, tweak)
    with caplog.at_level("WARNING"):
        assert mp.check_peak_options(cfg) is None
    assert not [r for r in caplog.records if r.levelname in ("WARNING", "ERROR") and "WITHOUT control" not in r.getMessage()]


@pytest.mark.parametrize("key,value,match", [
    ("IDR", "maybe", "PEAKS IDR has to be true or false"),
    ("CHIPQC", "--skipZeros", "PEAKS CHIPQC has to be true or false"),
    ("BLACKLIST", ["a.bed"], "PEAKS BLACKLIST has to be the path"),
])
def test_check_peak_options_rejects_step_level_values(tmp_path, monkeypatch, key, value, match):
    cfg = _startup_cfg(tmp_path, monkeypatch, lambda cfg: cfg["PEAKS"].update({key: value}))
    with pytest.raises(mu.ConfigError, match=match):
        mp.check_peak_options(cfg)


@pytest.mark.parametrize("options,switch,match", [
    ({"A": {"CONSENSUS": "minreps=0"}}, None, "PEAKS CONSENSUS of macs3 for condition A"),
    ({"A": {"CONSENSUS": "minreps=2"}, "B": {"CONSENSUS": "minreps=3"}}, None, "CONSENSUS of macs3 differs"),
    ({"A": {"FILTER": {"-q": 30}}}, None, "PEAKS FILTER of macs3"),
    # arguments that make samtools view write something else than the selected reads: -U
    # leaves a valid BAM and a second file, the rule would go on
    ({"A": {"FILTER": "-q 30 -U rest.bam"}}, None, "PEAKS FILTER of macs3 for sample A/ip1 holds -U"),
    ({"A": {"FILTER": "-cq 30"}}, None, "PEAKS FILTER of macs3 for sample A/ip1 holds -c"),
    ({"A": {"FILTER": "--output=x.bam -F 4"}}, None, "PEAKS FILTER of macs3 for sample A/ip1 holds --output"),
    ({"A": {"MULTI": "--title A"}, "B": {"MULTI": "--title B"}}, "CHIPQC", "PEAKS MULTI of macs3 differs"),
    ({"A": {"CORRPLOT": "--corMethod pearson"}, "B": {"CORRPLOT": "x"}}, "CHIPQC", "PEAKS CORRPLOT of macs3 differs"),
    ({"A": {"ANNOTATE": "-gid"}, "B": {"ANNOTATE": "-size 200"}}, "CHIPQC", "PEAKS ANNOTATE of macs3 differs"),
    ({"A": {"PRESEQ": ["-l", 100]}}, "CHIPQC", "PEAKS PRESEQ of macs3"),
    ({"A": {"IDR": 0.05}}, "IDR", "PEAKS IDR of macs3 for sample"),
])
def test_check_peak_options_rejects_tool_options(tmp_path, monkeypatch, options, switch, match):
    def tweak(cfg):
        for cond, values in options.items():
            cfg["PEAKS"][cond]["macs3"]["OPTIONS"].update(values)
        if switch:
            cfg["PEAKS"][switch] = True

    cfg = _startup_cfg(tmp_path, monkeypatch, tweak)
    with pytest.raises(mu.ConfigError, match=match):
        mp.check_peak_options(cfg)


def test_check_peak_options_reads_options_only_if_their_step_is_on(tmp_path, monkeypatch):
    """Options of the QC and of IDR that differ stop no run that does not use them, as in
    the sub-workflow."""
    def tweak(cfg):
        cfg["PEAKS"]["A"]["macs3"]["OPTIONS"].update({"MULTI": "--title A", "IDR": "--plot"})
        cfg["PEAKS"]["B"]["macs3"]["OPTIONS"].update({"MULTI": "--title B"})
        cfg["SETTINGS"]["B"]["GROUPS"] = ["g"] * 3

    cfg = _startup_cfg(tmp_path, monkeypatch, tweak)
    assert mp.check_peak_options(cfg) is None
    cfg["PEAKS"]["IDR"] = True
    with pytest.raises(mu.ConfigError, match="PEAKS IDR of macs3 differs between the samples"):
        mp.check_peak_options(cfg)


_ANNO_OPTIONS = [
    ({"A": {"ANNOTATE": "-gid"}, "B": {"ANNOTATE": "-size 200"}}, "PEAKS ANNOTATE of macs3 differs"),
    ({"A": {"PROFILE": "-b 500 -a 500"}, "B": {"PROFILE": "-b 1000 -a 1000"}}, "PEAKS PROFILE of macs3 differs"),
    ({"A": {"PROFILE": ["-b", 500]}}, "PEAKS PROFILE of macs3"),
]


def _anno_cfg(tmp_path, monkeypatch, options, annotation):
    def tweak(cfg):
        cfg["PEAKS"]["CHIPQC"] = True
        for cond, values in options.items():
            cfg["PEAKS"][cond]["macs3"]["OPTIONS"].update(values)
        for cond in ("A", "B"):
            if annotation is None:
                del cfg["SETTINGS"][cond]["ANNOTATION"]
            else:
                cfg["SETTINGS"][cond]["ANNOTATION"] = dict(annotation)

    return _startup_cfg(tmp_path, monkeypatch, tweak)


# without an annotation PROFILE and ANNOTATE are not read, whatever they hold: every form of
# "no annotation" with one set of options, the other sets with one form
@pytest.mark.parametrize(
    "options,match,annotation",
    [_ANNO_OPTIONS[0] + (x,) for x in ({"GTF": "", "GFF": ""}, {}, None)] + [x + (None,) for x in _ANNO_OPTIONS[1:]])
def test_check_peak_options_leaves_profile_and_annotate_alone_without_annotation(
    tmp_path, monkeypatch, options, match, annotation
):
    """Without an annotation the sub-workflow has no profile and no annotate rule, PROFILE
    and ANNOTATE are read by nothing: what they hold stops no run."""
    cfg = _anno_cfg(tmp_path, monkeypatch, options, annotation)
    assert mp.check_peak_options(cfg) is None
    # the options of the rules that exist without an annotation are still compared
    cfg["PEAKS"]["A"]["macs3"]["OPTIONS"]["FINGERPRINT"] = "--skipZeros"
    cfg["PEAKS"]["B"]["macs3"]["OPTIONS"]["FINGERPRINT"] = "--numberOfSamples 9000"
    with pytest.raises(mu.ConfigError, match="PEAKS FINGERPRINT of macs3 differs"):
        mp.check_peak_options(cfg)


@pytest.mark.parametrize("options,match", _ANNO_OPTIONS)
@pytest.mark.parametrize("where", [
    ("SETTINGS", "A", "ANNOTATION", "GTF"),
    ("SETTINGS", "B", "ANNOTATION", "GFF"),
    ("PEAKS", "ANNOTATION"),
    ("PEAKS", "B", "ANNOTATION"),
    ("PEAKS", "A", "macs3", "ANNOTATION"),
])
def test_check_peak_options_reads_profile_and_annotate_with_an_annotation(
    tmp_path, monkeypatch, options, match, where
):
    """An annotation at one of the places the header of the sub-workflow reads it from
    brings the profile and annotate rules, their options then have to agree."""
    cfg = _anno_cfg(tmp_path, monkeypatch, options, {"GTF": "", "GFF": ""})
    node = cfg
    for key in where[:-1]:
        node = node[key]
    node[where[-1]] = "GENOMES/ref.gtf.gz"
    with pytest.raises(mu.ConfigError, match=match):
        mp.check_peak_options(cfg)


def test_check_peak_options_controls_do_not_count_for_the_consensus(tmp_path, monkeypatch):
    """B holds only controls of A: its CONSENSUS is read by nothing and must not stop the run."""
    def tweak(cfg):
        cfg["PEAKS"]["A"]["macs3"]["OPTIONS"]["CONSENSUS"] = "minreps=2"
        cfg["PEAKS"]["B"]["macs3"]["OPTIONS"]["CONSENSUS"] = "minreps=3"

    comparable = {"A/ip1": "B/ip1", "A/ip2": "B/ip2", "A/in1": "B/in1"}
    cfg = _startup_cfg(tmp_path, monkeypatch, tweak, comparable)
    assert mp.check_peak_options(cfg) is None


@pytest.mark.parametrize("where,match", [
    (("PEAKS", "FILTER"), r"PEAKS\.FILTER would be ignored"),
    (("PEAKS", "A", "FILTER"), r"PEAKS\.A\.FILTER would be ignored"),
    (("PEAKS", "A", "macs3", "BLACKLIST"), r"PEAKS\.A\.macs3\.BLACKLIST would be ignored"),
    (("PEAKS", "A", "macs3", "OPTIONS", "BLACKLIST"), r"PEAKS\.A\.macs3\.OPTIONS\.BLACKLIST would be ignored"),
])
def test_check_peak_options_rejects_filter_and_blacklist_at_the_wrong_level(tmp_path, monkeypatch, where, match):
    def tweak(cfg):
        node = cfg
        for key in where[:-1]:
            node = node[key]
        node[where[-1]] = "-q 30" if where[-1] == "FILTER" else "GENOMES/bl.bed"

    cfg = _startup_cfg(tmp_path, monkeypatch, tweak)
    with pytest.raises(mu.ConfigError, match=match):
        mp.check_peak_options(cfg)


# tool options of the ChIP part, read in PEAKS.<condition>.<tool>.OPTIONS and nowhere else
_CHIP_OPTIONS = ["FILTER", "CONSENSUS", "FINGERPRINT", "PROFILE", "CROSSCORR", "ANNOTATE", "CORRELATION",
                 "CORRPLOT", "PRESEQ", "MULTI"]
_OPTION_HOME = r"PEAKS\.<condition>\.<tool>\.OPTIONS\.{key}"


def _put(cfg, where, value):
    node = cfg
    for key in where[:-1]:
        node = node[key]
    node[where[-1]] = value


# The check of the levels (_check_peak_key_levels) runs one loop over the same tuple of tool
# options at each of its three places, the step, a condition and the entry of the tool, and
# does not read CHIPQC: every key at the step level, one key at each other level, one case
# with the switch off.
@pytest.mark.parametrize(
    "key,level,chipqc",
    [(key, ("PEAKS",), True) for key in _CHIP_OPTIONS] + [
        ("FILTER", ("PEAKS", "A"), True), ("CONSENSUS", ("PEAKS", "B"), True),
        ("MULTI", ("PEAKS", "A", "macs3"), True), ("FILTER", ("PEAKS",), False)])
def test_check_peak_options_rejects_tool_options_outside_options(tmp_path, monkeypatch, key, level, chipqc):
    """A tool option at the step level, at the level of a condition or directly in the entry
    of the tool is read by nothing. The message names the key and where it belongs. That does
    not depend on the switch of the part that would read the option."""
    def tweak(cfg):
        cfg["PEAKS"]["CHIPQC"] = chipqc
        _put(cfg, level + (key,), "minreps=2" if key == "CONSENSUS" else "-x")

    cfg = _startup_cfg(tmp_path, monkeypatch, tweak)
    where = r"\.".join(level + (key,))
    with pytest.raises(mu.ConfigError, match=where + r"\b.* would be ignored.*" + _OPTION_HOME.format(key=key)):
        mp.check_peak_options(cfg)


@pytest.mark.parametrize("where,value,home", [
    # the switch below the step level
    (("PEAKS", "A", "IDR"), True, r"PEAKS\.IDR"),
    (("PEAKS", "A", "CHIPQC"), True, r"PEAKS\.CHIPQC"),
    (("PEAKS", "A", "CHIPQC"), False, r"PEAKS\.CHIPQC"),
    (("PEAKS", "A", "macs3", "CHIPQC"), "yes", r"PEAKS\.CHIPQC"),
    (("PEAKS", "A", "macs3", "OPTIONS", "CHIPQC"), True, r"PEAKS\.CHIPQC"),
    # the arguments of idr outside the options of the tool
    (("PEAKS", "A", "IDR"), "--plot", _OPTION_HOME.format(key="IDR")),
    (("PEAKS", "A", "macs3", "IDR"), "--plot", _OPTION_HOME.format(key="IDR")),
    (("PEAKS", "A", "macs3", "IDR"), True, r"PEAKS\.IDR"),
])
def test_check_peak_options_rejects_switches_and_idr_at_the_wrong_level(tmp_path, monkeypatch, where, value, home):
    """IDR is two keys: the switch at the step level and the arguments of idr in the options
    of the tool. At any other place neither is read; the message names both places."""
    cfg = _startup_cfg(tmp_path, monkeypatch, lambda cfg: _put(cfg, where, value))
    with pytest.raises(mu.ConfigError, match=r"\.".join(where) + r"\b.* would be ignored.*" + home):
        mp.check_peak_options(cfg)


def test_check_peak_options_names_every_key_at_a_wrong_level(tmp_path, monkeypatch):
    def tweak(cfg):
        cfg["PEAKS"]["MULTI"] = "--title x"
        cfg["PEAKS"]["B"]["CONSENSUS"] = "minreps=2"
        cfg["PEAKS"]["A"]["macs3"]["FILTER"] = "-q 30"
        cfg["PEAKS"]["A"]["macs3"]["BLACKLIST"] = "GENOMES/bl.bed"
        cfg["PEAKS"]["B"]["CHIPQC"] = True

    cfg = _startup_cfg(tmp_path, monkeypatch, tweak)
    with pytest.raises(mu.ConfigError) as err:
        mp.check_peak_options(cfg)
    msg = str(err.value)
    for where in ("PEAKS.MULTI", "PEAKS.B.CONSENSUS", "PEAKS.A.macs3.FILTER", "PEAKS.A.macs3.BLACKLIST",
                  "PEAKS.B.CHIPQC"):
        assert where in msg, msg
    for home in ("PEAKS.<condition>.<tool>.OPTIONS.MULTI", "PEAKS.<condition>.<tool>.OPTIONS.CONSENSUS",
                 "PEAKS.<condition>.<tool>.OPTIONS.FILTER", "PEAKS.<condition>.BLACKLIST", "PEAKS.BLACKLIST",
                 "PEAKS.CHIPQC"):
        assert home in msg, msg
    # nothing about keys that are where they belong
    assert "IDR" not in msg and "FINGERPRINT" not in msg


def test_check_peak_options_rejects_tool_options_above_nested_conditions(tmp_path, monkeypatch):
    """PEAKS.A.CONSENSUS with the conditions A/x and A/y: no level above the tool entry is read."""
    cfg = _nested_cfg(tmp_path, monkeypatch)
    cfg["PEAKS"]["A"]["CONSENSUS"] = "minreps=3"
    # the message starts with the key: MONSDA stops with "PEAKS config invalid: <message>"
    with pytest.raises(mu.ConfigError, match=r"^PEAKS\.A\.CONSENSUS would be ignored"):
        mp.check_peak_options(cfg)
    del cfg["PEAKS"]["A"]["CONSENSUS"]
    cfg["PEAKS"]["A"]["y"]["PRESEQ"] = "-l 100"
    with pytest.raises(mu.ConfigError, match=r"PEAKS\.A\.y\.PRESEQ would be ignored"):
        mp.check_peak_options(cfg)


def test_check_peak_options_refuses_only_what_peaks_ignores(tmp_path, monkeypatch):
    """The keys at the places where they are read, the same names in other steps and in the
    entry of a peak caller without the ChIP part, and ANNOTATION (not ANNOTATE) at the three
    levels the header reads it from stop nothing."""
    def tweak(cfg):
        cfg["PEAKS"].update({"IDR": True, "CHIPQC": True, "ANNOTATION": "GENOMES/ref.gtf.gz"})
        cfg["PEAKS"]["A"]["ANNOTATION"] = "GENOMES/ref.gtf.gz"
        cfg["PEAKS"]["A"]["macs3"]["ANNOTATION"] = "GENOMES/ref.gtf.gz"
        for cond in ("A", "B"):
            cfg["PEAKS"][cond]["macs3"]["OPTIONS"].update(
                {key: "minreps=2" if key == "CONSENSUS" else "-x" for key in _CHIP_OPTIONS + ["IDR"]})
            cfg["PEAKS"][cond]["piranha"] = {"MULTI": "-x", "OPTIONS": {"FINDPEAKS": ""}}
        cfg["PEAKS"]["TOOLS"]["piranha"] = "Piranha"
        cfg["WORKFLOWS"] = "MAPPING,QC,PEAKS"
        cfg["QC"] = {"TOOLS": {"fastqc": "fastqc"}, "MULTI": "--title x",
                     "A": {"MULTI": "-x", "fastqc": {"MULTI": "-x", "OPTIONS": {"QC": "", "MULTI": "--title x"}}}}

    cfg = _startup_cfg(tmp_path, monkeypatch, tweak)
    assert mp.check_peak_options(cfg) is None


def test_check_peak_options_warns_for_tools_without_the_chip_part(tmp_path, monkeypatch, caplog):
    """CHIPQC, IDR and BLACKLIST are read by the templates of the MACS tools only."""
    cfg = _startup_cfg(tmp_path, monkeypatch)
    cfg["PEAKS"]["TOOLS"]["piranha"] = "Piranha"
    for cond in ("A", "B"):
        cfg["PEAKS"][cond]["piranha"] = {"OPTIONS": {"FINDPEAKS": ""}}
    with caplog.at_level("WARNING"):
        mp.check_peak_options(cfg)
    assert not [r for r in caplog.records if r.levelname == "WARNING" and "WITHOUT control" not in r.getMessage()]
    cfg["PEAKS"]["CHIPQC"] = True
    with caplog.at_level("WARNING"):
        mp.check_peak_options(cfg)
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING" and "WITHOUT control" not in r.getMessage()]
    assert len(warnings) == 1 and "CHIPQC only applies to macs2, macs3" in warnings[0] and "piranha" in warnings[0]


def test_check_peak_options_leaves_other_runs_alone(tmp_path, monkeypatch):
    cfg = _startup_cfg(tmp_path, monkeypatch, lambda cfg: cfg["PEAKS"].update({"IDR": "maybe", "FILTER": "-q 30"}))
    with pytest.raises(mu.ConfigError):
        mp.check_peak_options(cfg)
    cfg["WORKFLOWS"] = "MAPPING"
    assert mp.check_peak_options(cfg) is None


def test_check_peak_options_is_the_same_for_both_engines():
    """Nextflow reads FILTER and BLACKLIST as well now, a wrong key has to stop its run
    at startup like a Snakemake run: the check does not ask for the engine."""
    import inspect

    assert list(inspect.signature(mp.check_peak_options).parameters) == ["config"]
    assert "nextflow" not in inspect.getsource(mp.check_peak_options).split('"""')[2]


@pytest.mark.parametrize("comparable,match", [
    ({"ip1": "nosuch"}, "sets control nosuch for sample A/ip1, but no such sample was found"),
    ({"ipX": "in1"}, "PEAKS COMPARABLE key ipX matches no sample"),
    ({"ip1": ["in1"]}, "PEAKS COMPARABLE for A/ip1 is a list"),
    ([["ip1", "in1"]], "PEAKS COMPARABLE has to be a mapping"),
    ({"ip1": "ip2", "ip2": "ip1"}, "cycle of controls: A/ip1 -> A/ip2 -> A/ip1"),
    ({"ip1": "ip1"}, "names A/ip1 as its own control"),
    # an IP that is the control of another IP and has a control of its own is no cycle
    ({"ip1": "ip2", "ip2": "in1"}, None),
])
def test_check_peak_options_stops_for_a_control_assignment_that_cannot_resolve(
        tmp_path, monkeypatch, comparable, match):
    """The check resolves the controls with the samples SETTINGS lists. The sub-workflow
    resolves them with the samples found in FASTQ, and those are among the samples of
    SETTINGS: a name that matches none of them here matches none there. No FASTQ file has
    to be in place for it (FETCH, BASECALL and DEMUX write them after the startup)."""
    cfg = _startup_cfg(tmp_path, monkeypatch, comparable=comparable)
    shutil.rmtree(tmp_path / "FASTQ")
    if match is None:
        assert mp.check_peak_options(cfg) is None
        return
    with pytest.raises(mu.ConfigError, match=match):
        mp.check_peak_options(cfg)


def test_check_peak_samples_resolves_the_controls_with_the_samples_found_in_fastq(tmp_path, monkeypatch):
    """A control that SETTINGS lists and that has no FASTQ file is not part of the run. The
    check at startup cannot see that, the one on the files in place does, before the mapping
    and for both engines."""
    cfg = _startup_cfg(tmp_path, monkeypatch, comparable={"ip1": "A/in1"})
    assert mp.check_peak_options(cfg) is None and mp.check_peak_samples(cfg) is None
    (tmp_path / "FASTQ" / "A" / "in1.fastq.gz").unlink()
    assert mp.check_peak_options(cfg) is None
    with pytest.raises(mu.ConfigError, match="sets control A/in1 for sample A/ip1.*no FASTQ file"):
        mp.check_peak_samples(cfg)
    # nothing to check on without PEAKS in the run
    cfg["WORKFLOWS"] = "MAPPING"
    assert mp.check_peak_samples(cfg) is None


@pytest.mark.parametrize("tool,value,match", [
    ("macs3", "-g 1 -n mine", "sets -n, .*fixed by MONSDA"),
    ("macs3", "--name=mine -g 1", "sets --name, .*fixed by MONSDA"),
    ("macs3", "-g 1 --outdir out", "sets --outdir, .*fixed by MONSDA"),
    ("macs3", "-t x.bam -g 1", "sets -t, .*SETTINGS"),
    ("macs3", "-g 1 -Bc ctl.bam", r"sets -c, .*PEAKS\.COMPARABLE"),
    ("macs3", "--format BAMPE", "sets --format, .*SEQUENCING"),
    ("macs2", "-g 1 -f BAMPE", "FINDPEAKS of macs2 for the condition A sets -f, .*SEQUENCING"),
    # arguments of callpeak that only look like the ones the rule sets itself
    ("macs3", "-g 4.6e6 --nomodel --extsize 200 --shift -100 -p 1e-3 --call-summits --cutoff-analysis "
              "--tsize 50 --fix-bimodal --nolambda -B --keep-dup auto", None),
    ("macs2", "-g 1 --broad --broad-cutoff 0.1", None),
])
def test_check_peak_options_refuses_findpeaks_arguments_of_the_rule(tmp_path, monkeypatch, tool, value, match):
    """-t, -c, -n, --outdir and -f of callpeak are set by the rule FindPeaks, and MACS takes
    the value that comes last, the one of FINDPEAKS: other file names than the next rules
    read, or a paired sample read as single reads. Computed in Python, so for both engines."""
    cfg = _skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, tool=tool, drop=None)
    cfg["PEAKS"]["A"][tool]["OPTIONS"]["FINDPEAKS"] = value
    # another peak caller has arguments of its own with these names
    cfg["PEAKS"]["TOOLS"]["scyphy"] = "Piranha"
    cfg["PEAKS"]["A"]["scyphy"] = {"OPTIONS": {"FINDPEAKS": "-l 0.6 -t 1 -w 5 -r 0.8 -c 3 -a 3"}}
    if match is None:
        assert mp.check_peak_options(cfg) is None
        return
    with pytest.raises(mu.ConfigError, match=match):
        mp.check_peak_options(cfg)


def test_check_peak_files_names_a_blacklist_that_does_not_exist(tmp_path, monkeypatch, caplog):
    """Nothing writes the blacklist, a run that MONSDA starts would stop at the filter of
    PEAKS, after the mapping. With --save nothing runs and the file can still be put in
    place: a warning."""
    def tweak(cfg):
        cfg["PEAKS"]["BLACKLIST"] = "GENOMES/bl.bed"
        cfg["PEAKS"]["B"]["BLACKLIST"] = "GENOMES/b.bed"

    cfg = _startup_cfg(tmp_path, monkeypatch, tweak)
    (tmp_path / "GENOMES").mkdir(exist_ok=True)
    (tmp_path / "GENOMES" / "bl.bed").write_text("chr1\t0\t10\n")
    assert mp.check_peak_options(cfg) is None
    with pytest.raises(mu.ConfigError, match=r"BLACKLIST file GENOMES/b\.bed \(condition B\) does not exist"):
        mp.check_peak_files(cfg)
    with caplog.at_level("WARNING"):
        assert mp.check_peak_files(cfg, run=False) is None
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING" and "WITHOUT control" not in r.getMessage()]
    assert len(warnings) == 1 and "GENOMES/b.bed" in warnings[0] and "GENOMES/bl.bed" not in warnings[0]
    (tmp_path / "GENOMES" / "b.bed").write_text("chr1\t0\t10\n")
    assert mp.check_peak_files(cfg) is None


def test_check_peak_options_warns_for_annotation_at_a_level_peaks_does_not_read(tmp_path, monkeypatch, caplog):
    """PEAKS reads ANNOTATION and REFERENCE in the entry of the condition and of the tool
    (ANNOTATION also at the level of the step). A level in between, e.g. the ID above two
    conditions, is read for BLACKLIST only."""
    cfg = _nested_cfg(tmp_path, monkeypatch)
    cfg["PEAKS"]["ANNOTATION"] = "GENOMES/step.gtf.gz"
    cfg["PEAKS"]["A"]["x"]["ANNOTATION"] = "GENOMES/x.gtf.gz"
    cfg["PEAKS"]["A"]["y"]["macs3"]["REFERENCE"] = "GENOMES/y.fa.gz"
    with caplog.at_level("WARNING"):
        assert mp.check_peak_options(cfg) is None
    assert not [r for r in caplog.records if r.levelname == "WARNING" and "WITHOUT control" not in r.getMessage()]
    cfg["PEAKS"]["A"]["ANNOTATION"] = "GENOMES/a.gff.gz"
    cfg["PEAKS"]["A"]["REFERENCE"] = "GENOMES/a.fa.gz"
    with caplog.at_level("WARNING"):
        assert mp.check_peak_options(cfg) is None
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING" and "WITHOUT control" not in r.getMessage()]
    assert len(warnings) == 1, warnings
    assert "PEAKS.A.ANNOTATION, PEAKS.A.REFERENCE" in warnings[0] and "not read" in warnings[0]
    assert "PEAKS.A.x.ANNOTATION" in warnings[0]
    # REFERENCE at the level of the step does not reach the sub-workflow either
    del cfg["PEAKS"]["A"]["ANNOTATION"], cfg["PEAKS"]["A"]["REFERENCE"]
    cfg["PEAKS"]["REFERENCE"] = "GENOMES/step.fa.gz"
    caplog.clear()
    with caplog.at_level("WARNING"):
        assert mp.check_peak_options(cfg) is None
    warnings = [r.getMessage() for r in caplog.records if r.levelname == "WARNING" and "WITHOUT control" not in r.getMessage()]
    assert len(warnings) == 1 and warnings[0].split(": ", 1)[1].startswith("PEAKS.REFERENCE is not read"), warnings


def test_startup_calls_the_peak_check():
    import inspect

    import MONSDA.RunMONSDA as mr

    text = inspect.getsource(mr.main)
    # for Snakemake and Nextflow runs
    assert "mp.check_peak_options(config)\n" in text
    assert 'sys.exit("PEAKS config invalid: " + str(err))' in text
    # a blacklist that does not exist stops a run, with --save it is a warning
    assert "mp.check_peak_files(config, run=not knownargs.save, workdir=knownargs.directory)" in text
    # a wrong PEAKS.COMPARABLE is reported as what it is: PEAKS is checked before DE on peaks
    assert text.index("mp.check_peak_options(config)") < text.index("mp.check_de_counton(config)")
    # and once more with the samples found in FASTQ, before the first step of both engines
    for run in (mr.run_snakemake, mr.run_nextflow):
        text = inspect.getsource(run)
        assert text.index("_check_peak_samples(config, postprocess, no_step)") < text.index("STARTING PREPROCESSING")
