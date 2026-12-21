import copy
import json
import os
from pathlib import Path

import pytest

pytest.importorskip("snakemake")

import MONSDA.Params as mp  # noqa: E402
import MONSDA.Utils as mu  # noqa: E402
import MONSDA.Workflows as mw  # noqa: E402

REPO = Path(__file__).resolve().parents[1]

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


@pytest.mark.parametrize("tool", ["macs2", "macs3"])
def test_snakemake_templates_use_one_pool(tool):
    text = (REPO / "workflows" / f"{tool}.smk").read_text()
    assert "PEAKPOOL = config.get('SAMPLES', get_samples_postprocess(config, 'PEAKS'))" in text
    assert "set_pairing(PEAKPOOL, config)" in text
    assert "get_pairing(wildcards.file, wildcards.type, config, PEAKPOOL, scombo)" in text
    assert "set_pairing(SAMPLES" not in text


# --------------------------------------------------------------------------- #
# Configured controls have to exist, COMPARABLE has to be sane
# --------------------------------------------------------------------------- #


def _nf_params(tmp_path, monkeypatch, conds, comparable, exclude=None):
    monkeypatch.chdir(tmp_path)
    cfg, _ = make_cfg(conds, comparable)
    if exclude is not None:
        cfg["PEAKS"]["EXCLUDE"] = exclude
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


def test_nextflow_same_ip_name_in_two_conditions_is_an_error(tmp_path, monkeypatch):
    with pytest.raises(mu.ConfigError, match="Snakemake only"):
        _nf_params(
            tmp_path,
            monkeypatch,
            {"A": ["ip1", "in1"], "B": ["ip1", "in1"]},
            {SC("A", "ip1"): "in1", SC("B", "ip1"): "in1"},
        )


# --------------------------------------------------------------------------- #
# PEAKS follows the local-overrides-global SEQUENCING strategy
# --------------------------------------------------------------------------- #


def _seq_cfg(mapping=None, peaks=None, peaks_tool=None, peaks_cond=None):
    cfg, _ = make_cfg({"A": ["ip1", "in1"]})
    cfg["SETTINGS"]["A"]["SEQUENCING"] = "paired"
    cfg["MAPPING"] = {"TOOLS": {"star": "STAR"}, "A": {"star": {"OPTIONS": {"INDEX": "", "MAP": ""}}}}
    if mapping:
        cfg["MAPPING"]["SEQUENCING"] = mapping
    if peaks:
        cfg["PEAKS"]["SEQUENCING"] = peaks
    if peaks_cond:
        cfg["PEAKS"]["A"]["SEQUENCING"] = peaks_cond
    if peaks_tool:
        cfg["PEAKS"]["A"]["macs2"]["SEQUENCING"] = peaks_tool
    cfg["PEAKS"]["TOOLS"] = {"macs2": "macs2"}
    return cfg


def _smk_peaks_paired(cfg):
    """the lookup of header.smk, evaluated on a config"""
    import MONSDA.Utils as mu_

    setup = ("A",)
    penv = "macs2"
    pconf = mu_.sub_dict(cfg["PEAKS"], setup)
    pseq = pconf.get(
        "SEQUENCING", pconf[penv].get("SEQUENCING", cfg["PEAKS"].get("SEQUENCING"))
    )
    mseq = None
    if "MAPPING" in cfg:
        mconf = mu_.sub_dict(cfg["MAPPING"], setup)
        mseq = mconf["star"].get("SEQUENCING", mconf.get("SEQUENCING", cfg["MAPPING"].get("SEQUENCING")))
    mp_, ms_ = mp.resolve_sequencing(mseq, "paired", "")
    return mp.resolve_sequencing(pseq, mp_, ms_)[0]


@pytest.mark.parametrize(
    "kw, expected",
    [
        ({}, "paired"),
        ({"mapping": "single"}, "single"),
        ({"mapping": "single", "peaks": "paired"}, "paired"),
        ({"mapping": "single", "peaks": "paired", "peaks_tool": "single"}, "single"),
        ({"peaks": "single", "peaks_cond": "paired"}, "paired"),
    ],
)
def test_peaks_pairedness_is_the_same_in_both_engines(tmp_path, monkeypatch, kw, expected):
    cfg = _seq_cfg(**kw)
    assert _smk_peaks_paired(cfg) == expected
    monkeypatch.chdir(tmp_path)
    (tmp_path / "FASTQ" / "A").mkdir(parents=True)
    for x in ("ip1", "in1"):
        (tmp_path / "FASTQ" / "A" / f"{x}.fastq.gz").touch()
    cfg.update(
        {
            "BINS": "",
            "MAXTHREADS": "2",
            "PEAKSENV": "macs2",
            "PEAKSBIN": "macs2",
            "MAPPINGENV": "star",
            "MAPPINGBIN": "STAR",
        }
    )
    f = tmp_path / "config.json"
    f.write_text(json.dumps(cfg))
    ret = mw.nf_fetch_params(str(f), condition=("A",), combi=("combo", ""))
    assert ret["PEAKPAIRED"] == expected


@pytest.mark.parametrize("tool", ["macs2", "macs3"])
def test_smk_mapmode_uses_the_peaks_resolved_pairedness(tool):
    text = (REPO / "workflows" / f"{tool}.smk").read_text()
    assert "'BAMPE' if PEAKS_PAIRED == 'paired' and 'unique' not in wildcards.type" in text
    assert "paired == 'paired'" not in text.replace("PEAKS_PAIRED == 'paired'", "")


@pytest.mark.parametrize(
    "kw, expected",
    [
        ({}, None),
        ({"mapping": "single"}, "single"),
        ({"mapping": "single", "peaks": "paired"}, "paired"),
    ],
)
def test_peaks_subconfig_carries_the_mapping_sequencing(tmp_path, monkeypatch, kw, expected):
    """the PEAKS sub-config has no MAPPING section, so the fallback is carried in it"""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "FASTQ" / "A").mkdir(parents=True)
    for x in ("ip1", "in1"):
        (tmp_path / "FASTQ" / "A" / f"{x}.fastq.gz").touch()
    cfg = _seq_cfg(**kw)
    cfg["WORKFLOWS"] = "MAPPING,PEAKS"
    cfg["MAXTHREADS"] = "2"
    cfg["BINS"] = ""
    _, confs = mw.create_subworkflow(cfg, "PEAKS", [("A",)], ["macs2"], "POST")
    assert confs[0]["PEAKS"].get("SEQUENCING") == expected
