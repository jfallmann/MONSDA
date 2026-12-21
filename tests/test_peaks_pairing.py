import copy
import json
import os

import pytest

pytest.importorskip("snakemake")

import MONSDA.Params as mp  # noqa: E402
import MONSDA.Workflows as mw  # noqa: E402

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
    assert mp.get_peak_controls(CONFIG) == {"in1"}


def test_get_peak_controls_condition_level():
    cfg = copy.deepcopy(CONFIG)
    cfg["PEAKS"][COND]["COMPARABLE"] = {"ip2": "in2"}
    assert mp.get_peak_controls(cfg) == {"in1", "in2"}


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
