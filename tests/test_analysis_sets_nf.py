"""Analysis sets (``SET`` in SETTINGS) for the Nextflow engine.

The counterparts of the generation tests of ``test_analysis_sets.py``: ``nf_make_post`` groups
the conditions of a post-processing step by analysis set with the helpers of the Snakemake
generation, every set is a sub-workflow of its own per step and tool. Its files are named
``set-<name>_*``, its parameter ``SCOMBO`` is ``{combo}`` of the Snakemake sub-workflow of the
same set (``<combination>/<tool>-<set>``, the directory of its results) and ``COMBO`` is
``{scombo}``; the sub-config and the parameters hold the samples, controls, labels and
comparisons of the set only. A config without SET is generated as before.

The last part runs DE on consensus peaks for two sets with both engines (fake tools, as
``test_de_peaks_nf_run.py``) and the summary of the Nextflow run: two sets write files of the
same names, which must neither overwrite nor replace each other.
"""

import gzip
import inspect
import json
import os
import re
import shlex
import shutil
from pathlib import Path

import pytest

pytest.importorskip("snakemake.utils")

import test_analysis_sets as tas  # noqa: E402
import test_de_peaks_nf_run as dnr  # noqa: E402

import MONSDA.Params as mp  # noqa: E402
import MONSDA.RunMONSDA as mr  # noqa: E402
import MONSDA.Utils as mu  # noqa: E402
import MONSDA.Workflows as mw  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
ID = tas.ID
NAMES = tas.NAMES
FILTER = tas.FILTER


def _jobs(config, step, engine, combinations=True):
    """The jobs of a step as RunMONSDA asks for them, in the current directory."""
    conds = mp.get_conditions(config)
    _pre, sub, _post = mw.get_processes(config)
    combos = mw.get_combo(sub, config, conds) if combinations else None
    samples = mp.get_samples_postprocess(config, step)
    if engine == "smk":
        mp.create_skeleton("SubSnakes", None)
        jobs = mw.make_post(step, config, samples, conds, "SubSnakes", "INFO", combinations=combos)
    else:
        mp.create_skeleton("SubFlows", None)
        jobs = mw.nf_make_post(step, config, samples, conds, "SubFlows", "INFO", combinations=combos)
    assert jobs is not None
    return jobs


def _setup(config, tmp_path, monkeypatch):
    tas._fastq(tmp_path, monkeypatch, config)
    monkeypatch.setattr(mw, "workflowpath", str(REPO / "workflows"))
    monkeypatch.setattr(mw, "envpath", str(REPO / "envs") + os.sep)


def _nf(config, step, tmp_path, monkeypatch, combinations=True):
    """Generate the Nextflow sub-workflows of a step:
    {file name: (text, sub-config, parameters, tool parameters)}."""
    _setup(config, tmp_path, monkeypatch)
    found = {}
    for nfo, confo, tpl, para in _jobs(config, step, "nf", combinations):
        # both files of a sub-workflow carry the same name
        assert os.path.basename(confo) == os.path.basename(nfo).replace("_subflow.nf", "_subconfig.json")
        found[os.path.basename(nfo)] = (Path(nfo).read_text(), json.loads(Path(confo).read_text()), para, tpl)
    return found


def _smk(config, step, combinations=True):
    """The Snakemake sub-workflows of the same config, in the current directory:
    {file name with the Nextflow ending: (combo, scombo, sub-config)}."""
    found = {}
    for smko, confo in _jobs(config, step, "smk", combinations):
        text = Path(smko).read_text()
        combo = re.findall(r"(?m)^combo = '([^']*)'$", text)[-1]
        scombo = re.findall(r"(?m)^scombo = '([^']*)'$", text)[-1]
        name = os.path.basename(smko).replace("_subsnake.smk", "_subflow.nf")
        found[name] = (combo, scombo, json.loads(Path(confo).read_text()))
    return found


def _packed(para, key):
    """A JSON parameter as Nextflow gets it from the shell."""
    words = shlex.split(para[key])
    assert len(words) == 1, words
    return json.loads(words[0])


def _same_directories(nf, smk):
    """SCOMBO and COMBO of every Nextflow sub-workflow are {combo} and {scombo} of the
    Snakemake sub-workflow of the same name: the templates build every path from them."""
    assert sorted(nf) == sorted(smk)
    for name in nf:
        para, combo, scombo = nf[name][2], smk[name][0], smk[name][1]
        assert para.get("SCOMBO") == combo, name
        assert (para.get("COMBO") or "") == scombo, name


# --------------------------------------------------------------------------- #
# Startup: the guard is gone, the checks are the shared ones
# --------------------------------------------------------------------------- #


def test_nextflow_is_not_stopped_on_a_set():
    """Nextflow knows analysis sets: the startup check has no engine and no message for one."""
    assert list(inspect.signature(mp.check_analysis_sets).parameters) == ["config"]
    source = inspect.getsource(mp.check_analysis_sets)
    assert "nextflow" not in source.lower()
    config = tas.cfg(sets={"wt": "a", "ko": "b"})
    assert mp.check_analysis_sets(config) == {(ID, "wt"): "a", (ID, "ko"): "b"}


def test_startup_checks_are_the_same_for_both_engines():
    """One call each in main, before the engine is chosen; none of them is told the engine."""
    source = inspect.getsource(mr.main)
    engine = source.index("if not knownargs.nextflow:")
    for call in ("mp.check_analysis_sets(config)", "mp.check_de_counton(config)", "mp.check_de_exclude(config)",
                 "mp.check_peak_options(config)"):
        assert source.count(call) == 1, call
        assert source.index(call) < engine, call
    # and the generation of Nextflow groups with the helper of the Snakemake generation
    for function in (mw.make_post, mw.nf_make_post):
        assert "mp.analysis_sets(config, postworkflow, every)" in inspect.getsource(function), function.__name__
    for function in (mw._make_post_set, mw._nf_make_post_set):
        text = inspect.getsource(function)
        assert text.count("_in_set(") == 2, function.__name__
        assert text.count("mp.set_tool_dir(toolenv, setname)") == 2, function.__name__
        assert "mp.set_file_prefix(setname)" in text, function.__name__
        assert text.count("_name_set(config, sconf, setname, ") == 2, function.__name__


def test_mixed_config_stops_nextflow_too(tmp_path, monkeypatch):
    """The grouping itself refuses conditions with and without SET in one step, whoever asks."""
    config = tas.cfg(sets={"wt": "a"})
    _setup(config, tmp_path, monkeypatch)
    conds = mp.get_conditions(config)
    _pre, sub, _post = mw.get_processes(config)
    mp.create_skeleton("SubFlows", None)
    with pytest.raises(mu.ConfigError, match=r"PEAKS.*E/ko.*no SET"):
        mw.nf_make_post("PEAKS", config, mp.get_samples_postprocess(config, "PEAKS"), conds, "SubFlows", "INFO",
                        combinations=mw.get_combo(sub, config, conds))
    assert not list(Path("SubFlows").glob("*PEAKS*"))


# --------------------------------------------------------------------------- #
# PEAKS
# --------------------------------------------------------------------------- #


def _peaks_config():
    """sigma (wt, ko) and fnr, the inputs of all IPs in a condition without SET and PEAKS entry."""
    config = tas.with_inputs(tas.cfg(conds=("wt", "ko", "fnr", "inp"), sets={"wt": "sigma", "ko": "sigma", "fnr": "fnr"}))
    for cond in ("wt", "ko"):
        config["SETTINGS"][ID][cond]["SAMPLES"] = ["ip1", "ip2"]
        config["SETTINGS"][ID][cond]["GROUPS"] = [cond, cond]
    config["PEAKS"][ID]["fnr"]["macs3"]["OPTIONS"]["FILTER"] = "-q 10"
    return config


def test_peaks_is_generated_once_per_set(tmp_path, monkeypatch):
    config = _peaks_config()
    files = _nf(config, "PEAKS", tmp_path, monkeypatch)
    assert sorted(files) == ["set-fnr_star_PEAKS_macs3_subflow.nf", "set-sigma_star_PEAKS_macs3_subflow.nf"]
    assert sorted(x.name for x in Path("SubFlows").glob("*PEAKS*")) == [
        "set-fnr_star_PEAKS_macs3_subconfig.json", "set-fnr_star_PEAKS_macs3_subflow.nf",
        "set-sigma_star_PEAKS_macs3_subconfig.json", "set-sigma_star_PEAKS_macs3_subflow.nf",
    ]
    _text, sub, para, tpl = files["set-sigma_star_PEAKS_macs3_subflow.nf"]
    assert para["COMBO"] == "star" and para["SCOMBO"] == "star/macs3-sigma"
    assert sub["ANALYSISSET"] == "sigma" and sub["PEAKSENV"] == "macs3"
    assert sorted(sub["SETTINGS"][ID]) == ["ko", "wt"] and sorted(sub["PEAKS"][ID]) == ["ko", "wt"]
    sigma = [f"{ID}/{c}/{x}" for c in ("wt", "ko") for x in ("ip1", "ip2")]
    assert sub["SAMPLES"] == sigma
    assert sorted(sub["CONTROLSAMPLES"]) == sorted(f"{ID}/{c}/{x}" for c in ("fnr", "inp") for x in NAMES[c])
    assert sub["CONTROLFILTER"] == {"macs3": {f"{ID}/inp/in1": FILTER, f"{ID}/inp/in2": FILTER}}
    # the parameters name the samples of the set and nothing of the other one
    assert para["LONGSAMPLES"] == para["SAMPLES"] == ",".join(sorted(sigma))
    # the first condition of the set carries the run, as without sets
    assert para["CONDITION"] == para["SETS"] and para["CONDITION"] in (f"{ID}/wt", f"{ID}/ko")
    assert sorted(para["PEAKSAMPLES"].split(",")) == [f"{x}:{ID}/inp/in{x[-1]}" for x in sorted(sigma)]
    assert para["PEAKHUB"] == "sigma"
    bams = _packed(para, "PEAKBAMS")
    assert sorted(bams) == sorted(sigma + [f"{ID}/inp/in1", f"{ID}/inp/in2"])
    assert {x["filter"] for x in bams.values()} == {FILTER}
    assert _packed(para, "PEAKCONSENSUS")["samples"] == sorted(sigma)
    summary = _packed(para, "PEAKSUMMARY")
    assert summary["samples"] == sorted(sigma) and summary["controlbams"] == [f"{ID}/inp/in1", f"{ID}/inp/in2"]
    assert json.loads(shlex.split(tpl)[shlex.split(tpl).index("--macs3_condparams") + 1]).keys() == {f"{ID}/wt", f"{ID}/ko"}
    # the other set: its own copy of the shared control, with the FILTER of its IP
    _text, sub, para, tpl = files["set-fnr_star_PEAKS_macs3_subflow.nf"]
    assert para["COMBO"] == "star" and para["SCOMBO"] == "star/macs3-fnr"
    assert sub["ANALYSISSET"] == "fnr" and sorted(sub["SETTINGS"][ID]) == ["fnr"]
    assert sub["SAMPLES"] == [f"{ID}/fnr/ip1", f"{ID}/fnr/ip2"]
    assert sub["CONTROLFILTER"] == {"macs3": {f"{ID}/inp/in1": "-q 10", f"{ID}/inp/in2": "-q 10"}}
    assert para["PEAKHUB"] == "fnr" and para["CONDITION"] == f"{ID}/fnr"
    bams = _packed(para, "PEAKBAMS")
    assert sorted(bams) == [f"{ID}/fnr/ip1", f"{ID}/fnr/ip2", f"{ID}/inp/in1", f"{ID}/inp/in2"]
    assert {x["filter"] for x in bams.values()} == {"-q 10"}
    assert json.loads(shlex.split(tpl)[shlex.split(tpl).index("--macs3_condparams") + 1]).keys() == {f"{ID}/fnr"}


def test_peaks_sub_configs_and_directories_are_the_ones_of_snakemake(tmp_path, monkeypatch):
    config = _peaks_config()
    nf = _nf(config, "PEAKS", tmp_path, monkeypatch)
    smk = _smk(config, "PEAKS")
    _same_directories(nf, smk)
    for name in nf:
        assert nf[name][1] == smk[name][2], name
    assert {x[2]["SCOMBO"] for x in nf.values()} == {"star/macs3-sigma", "star/macs3-fnr"}


def test_set_at_the_id_level_generates_one_set(tmp_path, monkeypatch):
    files = _nf(tas.cfg(idset="all"), "PEAKS", tmp_path, monkeypatch)
    assert list(files) == ["set-all_star_PEAKS_macs3_subflow.nf"]
    _text, sub, para, _tpl = files["set-all_star_PEAKS_macs3_subflow.nf"]
    assert sub["ANALYSISSET"] == "all" and "CONTROLFILTER" not in sub and sub.get("CONTROLSAMPLES", []) == []
    assert para["SCOMBO"] == "star/macs3-all" and para["PEAKHUB"] == "all"


def test_ip_in_one_set_and_control_in_another(tmp_path, monkeypatch):
    """The control is filtered in the set that uses it, with the FILTER of its own entry."""
    config = tas.cfg(conds=("wt", "fnr"), sets={"wt": "sigma", "fnr": "fnr"})
    config["PEAKS"][ID]["wt"]["macs3"]["OPTIONS"]["FILTER"] = "-q 10"
    config["PEAKS"][ID]["fnr"]["COMPARABLE"] = {"ip1": f"{ID}/wt/in1", "ip2": f"{ID}/wt/in1"}
    files = _nf(config, "PEAKS", tmp_path, monkeypatch)
    _text, sub, para, _tpl = files["set-fnr_star_PEAKS_macs3_subflow.nf"]
    assert sub["CONTROLFILTER"] == {"macs3": {f"{ID}/wt/in1": "-q 10"}}
    bams = _packed(para, "PEAKBAMS")
    assert bams[f"{ID}/wt/in1"]["filter"] == "-q 10" and bams[f"{ID}/fnr/ip1"]["filter"] == FILTER
    assert para["PEAKSAMPLES"] == f"{ID}/fnr/ip1:{ID}/wt/in1,{ID}/fnr/ip2:{ID}/wt/in1"
    assert "CONTROLFILTER" not in files["set-sigma_star_PEAKS_macs3_subflow.nf"][1]


def test_sets_do_not_leak_between_the_sub_configs_of_a_step(tmp_path, monkeypatch):
    config = tas.with_inputs(tas.cfg(conds=("wt", "ko", "inp"), sets={"wt": "a", "ko": "b"}))
    config["PEAKS"][ID]["ko"]["COMPARABLE"] = {"ip1": "in1", "ip2": "in1"}
    files = _nf(config, "PEAKS", tmp_path, monkeypatch)
    assert "CONTROLFILTER" in files["set-a_star_PEAKS_macs3_subflow.nf"][1]
    assert "CONTROLFILTER" not in files["set-b_star_PEAKS_macs3_subflow.nf"][1]
    assert files["set-b_star_PEAKS_macs3_subflow.nf"][1]["ANALYSISSET"] == "b"


def test_report_title_and_hub_name_the_set(tmp_path, monkeypatch):
    """Title of the MultiQC report and name of the hub come from the functions the Snakemake
    templates call, on the sub-config of the set."""
    config = tas.cfg(sets={"wt": "sigma", "ko": "other"})
    config["PEAKS"]["CHIPQC"] = True
    for cond in ("wt", "ko"):
        config["PEAKS"][ID][cond]["macs3"]["OPTIONS"]["MULTI"] = "--title ChIP_QC"
    files = _nf(config, "PEAKS", tmp_path, monkeypatch)
    for name, title in (("sigma", "ChIP_QC sigma"), ("other", "ChIP_QC other")):
        _text, sub, para, _tpl = files[f"set-{name}_star_PEAKS_macs3_subflow.nf"]
        meta = _packed(para, "PEAKQCMETA")
        assert meta["run"]["MULTI"] == f"--title '{title}'"
        assert meta["run"]["MULTI"] == mp.peak_qc_run_option(meta["samples"], sub, "macs3", "MULTI")
        assert para["PEAKHUB"] == mp.peak_hub_id(sub["SAMPLES"], sub) == name
        assert len(meta["samples"]) == 3 and all(x.startswith(f"{ID}/{'wt' if name == 'sigma' else 'ko'}/") for x in meta["samples"])
    # the label of the hub is built from both in the template
    for tool in ("macs2", "macs3"):
        text = (REPO / "workflows" / f"{tool}.nf").read_text()
        assert "--hublonglabel 'PEAKS ${SCOMBO} ${PEAKHUB}'" in text, tool


def test_without_an_upstream_combination_the_set_still_has_its_directory(tmp_path, monkeypatch):
    """Post-processing only: Snakemake writes below <tool>-<set>, so does Nextflow."""
    config = tas.cfg(sets={"wt": "a", "ko": "b"}, workflows="PEAKS")
    del config["MAPPING"]
    nf = _nf(config, "PEAKS", tmp_path, monkeypatch, combinations=False)
    assert sorted(nf) == ["set-a_PEAKS_macs3_subflow.nf", "set-b_PEAKS_macs3_subflow.nf"]
    para = nf["set-a_PEAKS_macs3_subflow.nf"][2]
    assert para["SCOMBO"] == "macs3-a" and "COMBO" not in para
    assert nf["set-a_PEAKS_macs3_subflow.nf"][1]["ANALYSISSET"] == "a"
    assert sorted(nf["set-b_PEAKS_macs3_subflow.nf"][1]["SETTINGS"][ID]) == ["ko"]
    _same_directories(nf, _smk(config, "PEAKS", combinations=False))


# --------------------------------------------------------------------------- #
# A config without SET
# --------------------------------------------------------------------------- #


def test_without_set_nothing_changes(tmp_path, monkeypatch):
    config = tas.with_step(tas.with_de(tas.cfg()), "TRACKS")
    for cond in ("wt", "ko"):
        config["SETTINGS"][ID][cond]["SAMPLES"] = ["ip1", "ip2"]
        config["SETTINGS"][ID][cond]["GROUPS"] = [cond, cond]
    config["PEAKS"]["COMPARABLE"] = {}
    _setup(config, tmp_path, monkeypatch)
    names = {}
    for step in ("PEAKS", "DE", "TRACKS"):
        for nfo, confo, _tpl, para in _jobs(config, step, "nf"):
            names[os.path.basename(nfo)] = para
            assert "ANALYSISSET" not in json.loads(Path(confo).read_text()), nfo
    assert sorted(names) == [
        "allconditions_star_DE_deseq2_subflow.nf", "allconditions_star_DE_edger_subflow.nf",
        "allconditions_star_PEAKS_macs3_subflow.nf", "allconditions_star_TRACKS_ucsc_subflow.nf",
    ]
    assert names["allconditions_star_PEAKS_macs3_subflow.nf"]["SCOMBO"] == "star/macs3"
    assert names["allconditions_star_PEAKS_macs3_subflow.nf"]["PEAKHUB"] == "E_ko-E_wt"
    assert names["allconditions_star_DE_deseq2_subflow.nf"]["SCOMBO"] == "star/deseq2_DE"
    assert _packed(names["allconditions_star_DE_deseq2_subflow.nf"], "DEPEAKS")["dir"] == "PEAKS/star/macs3"
    assert names["allconditions_star_TRACKS_ucsc_subflow.nf"]["SCOMBO"] == "star/ucsc"
    # the name the template gave the hub before it was a parameter
    tracks = names["allconditions_star_TRACKS_ucsc_subflow.nf"]
    assert tracks["TRACKSHUB"] == tracks["SETS"].replace(os.sep, "_") and tracks["TRACKSHUB"] in ("E_wt", "E_ko")
    assert "TRACKSHUBOPTS" not in names["allconditions_star_TRACKS_ucsc_subflow.nf"]
    assert all(x["COMBO"] == "star" for x in names.values())


def test_without_set_and_combination_the_parameters_are_as_before(tmp_path, monkeypatch):
    config = tas.cfg(workflows="PEAKS")
    del config["MAPPING"]
    nf = _nf(config, "PEAKS", tmp_path, monkeypatch, combinations=False)
    assert list(nf) == ["allconditions_PEAKS_macs3_subflow.nf"]
    para = nf["allconditions_PEAKS_macs3_subflow.nf"][2]
    assert "SCOMBO" not in para and "COMBO" not in para


# --------------------------------------------------------------------------- #
# DE on consensus peaks
# --------------------------------------------------------------------------- #


def _de_config():
    """Two sets with both groups of the comparison each: sigma (wt, ko) and b (fnr, inp)."""
    config = tas.cfg(conds=("wt", "ko", "fnr", "inp"), sets={"wt": "sigma", "ko": "sigma", "fnr": "b", "inp": "b"})
    config["SETTINGS"][ID]["inp"]["SAMPLES"] = ["ip1", "ip2"]
    config["SETTINGS"][ID]["inp"]["GROUPS"] = ["ko", "ko"]
    config["SETTINGS"][ID]["fnr"]["GROUPS"] = ["wt", "wt"]
    for cond in ("wt", "ko"):
        config["SETTINGS"][ID][cond]["SAMPLES"] = ["ip1", "ip2"]
        config["SETTINGS"][ID][cond]["GROUPS"] = [cond, cond]
    config["PEAKS"]["COMPARABLE"] = {}
    return tas.with_de(config)


def test_de_on_peaks_is_generated_per_set(tmp_path, monkeypatch):
    config = _de_config()
    nf = _nf(config, "DE", tmp_path, monkeypatch)
    assert sorted(nf) == [
        "set-b_star_DE_deseq2_subflow.nf", "set-b_star_DE_edger_subflow.nf",
        "set-sigma_star_DE_deseq2_subflow.nf", "set-sigma_star_DE_edger_subflow.nf",
    ]
    smk = _smk(config, "DE")
    _same_directories(nf, smk)
    for setname, conds in (("sigma", ("wt", "ko")), ("b", ("fnr", "inp"))):
        for tool in ("deseq2", "edger"):
            name = f"set-{setname}_star_DE_{tool}_subflow.nf"
            text, sub, para, _tpl = nf[name]
            assert "def de_peak_meta(){" in text, name
            assert sub == smk[name][2], name
            assert sub["ANALYSISSET"] == setname and sorted(sub["SETTINGS"][ID]) == sorted(conds)
            assert para["COMBO"] == "star" and para["SCOMBO"] == f"star/{tool}_DE-{setname}"
            known = _packed(para, "DEPEAKS")
            samples = [f"{ID}/{c}/{x}" for c in conds for x in ("ip1", "ip2")]
            # the PEAKS run of the same set, as DEPEAKDIR of the Snakemake template
            assert known["dir"] == mp.de_peak_dir(sub, "star") == f"PEAKS/star/macs3-{setname}"
            assert sorted(known["samples"]) == sorted(samples) and sorted(known["sample"]) == sorted(samples)
            # the count tables of the rule prepare_count_table, {combo} with the set
            counts = ",".join(f"DE/star/{tool}_DE-{setname}/Featurecounts/{x}_mapped_sorted_unique.counts.gz"
                              for x in known["samples"])
            assert known["reps"]["args"][0] == "-r=" + counts
            # the groups of the samples of this set, in the order of its conditions
            assert known["samples"] == samples and known["reps"]["args"][1] == "-c=wt,wt,ko,ko"
            reps = mp.get_reps_file(counts.split(","), sub, "DE")
            assert known["reps"]["file"] == reps[1:]
            # COMPARABLE is global, every set gets it
            assert known["compare"] == "wt-vs-ko:wt-vs-ko" and known["comps"] == ["wt-vs-ko"]
    files = {x[2]["DEPEAKS"] for x in nf.values()}
    assert len(files) == 4


def test_de_parameter_reads_the_directory_from_the_shared_helper():
    source = "".join(inspect.getsource(mw.nf_de_peaks).split())
    assert "peakdir=mp.de_peak_dir(config,scombo)" in source
    assert "combo=os.sep.join([xforxin[scombo,mp.set_tool_dir(toolenv,config.get(mp.SET_CONFIG_KEY))]ifx])" in source


def test_gene_mode_de_samples_are_the_ones_of_the_set(tmp_path, monkeypatch):
    """Outside the ChIP path, but generated per set as well: DESAMPLES and the replicates."""
    config = _de_config()
    del config["DE"]["COUNTON"]
    nf = _nf(config, "DE", tmp_path, monkeypatch)
    assert sorted(nf) == [
        "set-b_star_DE_deseq2_subflow.nf", "set-b_star_DE_edger_subflow.nf",
        "set-sigma_star_DE_deseq2_subflow.nf", "set-sigma_star_DE_edger_subflow.nf",
    ]
    para = nf["set-b_star_DE_deseq2_subflow.nf"][2]
    assert para["DESAMPLES"] == para["LONGSAMPLES"] == f"{ID}/fnr/ip1,{ID}/fnr/ip2,{ID}/inp/ip1,{ID}/inp/ip2"
    assert para["SCOMBO"] == "star/deseq2_DE-b" and "DEPEAKS" not in para
    assert "-c wt,wt,ko,ko " in para["DEREPS"]


# --------------------------------------------------------------------------- #
# TRACKS
# --------------------------------------------------------------------------- #


def test_tracks_is_generated_per_set(tmp_path, monkeypatch):
    config = tas.with_step(tas.cfg(sets={"wt": "a", "ko": "b"}), "TRACKS", options={"UCSC": "-n x"})
    nf = _nf(config, "TRACKS", tmp_path, monkeypatch)
    assert sorted(nf) == ["set-a_star_TRACKS_ucsc_subflow.nf", "set-b_star_TRACKS_ucsc_subflow.nf"]
    smk = _smk(config, "TRACKS")
    assert sorted(smk) == sorted(nf)
    _text, sub, para, tpl = nf["set-b_star_TRACKS_ucsc_subflow.nf"]
    assert sub == smk["set-b_star_TRACKS_ucsc_subflow.nf"][2]
    assert sub["ANALYSISSET"] == "b" and sorted(sub["SETTINGS"][ID]) == ["ko"]
    assert para["COMBO"] == "star" and para["SCOMBO"] == "star/ucsc-b"
    assert para["LONGSAMPLES"] == ",".join(f"{ID}/ko/{x}" for x in sorted(NAMES["ko"]))
    # one hub per set: prefix of the hub files and labels as the Snakemake rule gets them
    assert "TRACKS/" + para["TRACKSHUB"] == mp.track_hub_uid(sub, para["SETS"]) == "TRACKS/set-b_"
    assert shlex.split(para["TRACKSHUBOPTS"]) == [mp.track_hub_options(sub, "")]
    assert mp.track_hub_options(sub, "") == "-b 'b' --hubshortlabel 'b' --hublonglabel 'TRACKS b'"
    # the options of the hub call and the file that marks a track as listed, per sample
    assert _packed(para, "TRACKMETA") == {f"{ID}/ko/{x}": {"options": "-n x", "done": "trackdone"} for x in NAMES["ko"]}
    assert nf["set-a_star_TRACKS_ucsc_subflow.nf"][2]["TRACKSHUB"] == "set-a_"


def test_tracks_of_the_inputs_are_part_of_every_set_that_uses_them(tmp_path, monkeypatch):
    """The inputs in a condition without SET and with an entry in TRACKS: the same grouping and
    the same sub-configs as for Snakemake, the hub task of each set gets their tracks."""
    config = tas.with_step(tas.with_inputs(tas.cfg(conds=("wt", "ko", "inp"), sets={"wt": "a", "ko": "b"})), "TRACKS")
    nf = _nf(config, "TRACKS", tmp_path, monkeypatch)
    smk = _smk(config, "TRACKS")
    assert sorted(nf) == sorted(smk) == ["set-a_star_TRACKS_ucsc_subflow.nf", "set-b_star_TRACKS_ucsc_subflow.nf"]
    for name, own in (("a", "wt"), ("b", "ko")):
        _text, sub, para, _tpl = nf[f"set-{name}_star_TRACKS_ucsc_subflow.nf"]
        assert sub == smk[f"set-{name}_star_TRACKS_ucsc_subflow.nf"][2]
        assert sub["ANALYSISSET"] == name and sub["SHAREDCONDITIONS"] == [f"{ID}/inp"]
        wanted = {f"{ID}/{c}/{x}" for c in (own, "inp") for x in NAMES[c]}
        assert set(para["LONGSAMPLES"].split(",")) == wanted
        assert para["TRACKSHUB"] == f"set-{name}_" and para["SCOMBO"] == f"star/ucsc-{name}"
        done = {k: v["done"] for k, v in _packed(para, "TRACKMETA").items()}
        assert done == {x: mp.track_done_flag(sub, x) for x in wanted}
        assert done[f"{ID}/inp/in1"] == f"set-{name}.trackdone" and done[f"{ID}/{own}/ip1"] == "trackdone"


def test_track_hub_of_the_template_comes_from_the_parameters():
    """uid and options of GenerateTrack of ucsc.smk are track_hub_uid, track_hub_options and
    the tool options of the condition of the sample (key UCSC, else TRACKS); the Nextflow
    template gets their results and makes the call of the Snakemake rule."""
    text = (REPO / "workflows" / "ucsc.nf").read_text()
    assert "TRACKSHUB = get_always('TRACKSHUB')" in text
    assert "TRACKSHUBOPTS = get_always('TRACKSHUBOPTS') ?: ''" in text
    assert 'def uid = "TRACKS/" + (TRACKSHUB ?: SETS.replace(File.separator, "_"))' in text
    assert "-i $uid -e 1 -f STDIN -u '' -g $HUBGENOME $TRACKSHUBOPTS ${meta.options} && touch ${fw}.${meta.done}" in text
    assert "HUBGENOME = get_always('REFDIR')" in text and "CONDITION" not in text
    source = "".join(inspect.getsource(mw.nf_fetch_params).split())
    assert 'retconf["TRACKSHUB"]=os.path.basename(mp.track_hub_uid(config,SETS))' in source
    assert 'hubopts=mp.track_hub_options(config,"")' in source
    assert '"options":mp.track_options(config,sample)' in source and '"done":mp.track_done_flag(config,sample)' in source
    config = tas.with_step(tas.cfg(), "TRACKS", options={"TRACKS": "-n old"})
    assert mp.track_options(config, f"{ID}/wt/ip1") == "-n old"
    config["TRACKS"][ID]["wt"]["ucsc"]["OPTIONS"]["UCSC"] = ""
    assert mp.track_options(config, f"{ID}/wt/ip1") == "" and mp.track_options(config, f"{ID}/ko/ip1") == "-n old"


# --------------------------------------------------------------------------- #
# Two sets side by side: DE on consensus peaks with both engines, and the summary
# --------------------------------------------------------------------------- #

SETS = {"sigma": ("wt", "ko"), "b": ("fnr", "inp")}
BAMTYPE = "sorted_unique"
# the rendering of the summary: every figure the report includes has to be a file where it
# is rendered, as for knitr; the report lists what was staged for it
FAKE_SUMMARY = r"""#!/usr/bin/env bash
if [[ "$1" == --vanilla && "$2" == -e ]]; then
    echo "Rscript $*" >> "$FAKE_CALLS"
    while IFS= read -r fig; do
        [[ -s "$fig" ]] || { echo "fake rmarkdown: cannot find the file $fig" >&2; exit 1; }
    done < <(grep -oE "^fig\.[0-9]+ <- '[^']+'" summary.Rmd | sed -E "s/^fig\.[0-9]+ <- '//; s/'$//")
    { grep -E "^#+ " summary.Rmd; find -L . -type f \( -name '*.png' -o -name '*.pdf' -o -name '*.tsv.gz' \) | sort; } > SUMMARY.html
    exit 0
fi
"""


@pytest.fixture
def bindir(tmp_path):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    if not shutil.which("snakemake"):
        pytest.skip("snakemake not on PATH")
    path = tmp_path / "bin"
    path.mkdir()
    fake_r = FAKE_SUMMARY + dnr.FAKE_R.split("\n", 1)[1]
    for tool, script in (("featureCounts", dnr._fake_featurecounts()), ("samtools", dnr.dep.FAKE_SAMTOOLS), ("Rscript", fake_r)):
        (path / tool).write_text(script)
        (path / tool).chmod(0o755)
    return path


def _peak_tree(root, config):
    """The files of the PEAKS run of each set that DE reads."""
    for setname, conds in SETS.items():
        peakdir = root / "PEAKS" / "star" / f"macs3-{setname}"
        for cond in conds:
            for name in mu.sub_dict(config["SETTINGS"], [ID, cond])["SAMPLES"]:
                bam = peakdir / "FILTERED" / ID / cond / f"{name}_mapped_{BAMTYPE}.bam"
                bam.parent.mkdir(parents=True, exist_ok=True)
                bam.write_text(f"bam of {cond}/{name} in {setname}\n")
        (peakdir / "CONSENSUS").mkdir(parents=True, exist_ok=True)
        # the sets have consensus sets of their own: three peaks and two
        saf = dnr.SAF if setname == "sigma" else dnr.SAF.rsplit("peak_000003", 1)[0]
        (peakdir / "CONSENSUS" / f"consensus_{BAMTYPE}.saf").write_text(saf)
        (peakdir / "CONSENSUS" / f"consensus_{BAMTYPE}.gtf.gz").write_bytes(
            gzip.compress(b'chr1\tx\texon\t11\t60\t.\t+\t.\tgene_id "peak_000001";\n'))


def _left(root):
    """What a run leaves below DE, LOGS and REPORTS: path -> content, without what differs
    between two runs (run directory, time of a log line, see test_de_peaks_nf_run)."""
    found = {}
    for top in ("DE", "LOGS", "REPORTS"):
        for path in sorted((root / top).rglob("*")):
            # LOGS/MONSDA.log: the log of RmdCreator.py, for Nextflow in the directory of its task
            if not path.is_file() or path.name in ("summary.Rmd", "SUMMARY.html", "make_rmd.log", "MONSDA.log"):
                continue
            data = path.read_bytes()
            if path.name.endswith(".gz"):
                data = gzip.decompress(data)
            text = data.decode().replace(str(root), "<RUN>")
            text = re.sub(r"<FileHandler <RUN>/work/\w\w/\w+/LOGS/MONSDA\.log ", "<FileHandler <RUN>/LOGS/MONSDA.log ", text)
            found[str(path.relative_to(root))] = re.sub(r"(?m)^\d\d-\d\d \d\d:\d\d ", "", text)
    return found


def _de_jobs(config, root, monkeypatch, engine):
    _setup(config, root, monkeypatch)
    jobs = {os.path.basename(job[0]).rsplit("_", 1)[0]: job for job in _jobs(config, "DE", engine)}
    assert sorted(jobs) == ["set-b_star_DE_deseq2", "set-b_star_DE_edger", "set-sigma_star_DE_deseq2", "set-sigma_star_DE_edger"]
    return jobs


@pytest.mark.engine
def test_two_sets_run_side_by_side_with_both_engines(tmp_path, bindir, monkeypatch, tree_paths):
    """Both sets write files of the same names below their own directory, with both engines
    the same files with the same content; the summary of the Nextflow run renders with the
    files of both sets and has a heading per set."""
    config = _de_config()
    config["BINS"] = str(REPO / "scripts")
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    smkjobs = _de_jobs(config, smk, monkeypatch, "smk")
    nfjobs = _de_jobs(config, nf, monkeypatch, "nf")
    for root in (nf, smk):
        _peak_tree(root, config)
    # one tool is enough for the paths of a set, both sets for what they share
    for name in ("set-sigma_star_DE_deseq2", "set-b_star_DE_deseq2"):
        done = dnr._snakemake(smk, bindir, smkjobs[name])
        assert done.returncode == 0, done.stdout + done.stderr
        done = dnr._nextflow(nf, bindir, nfjobs[name])
        assert done.returncode == 0, done.stdout + done.stderr
    published, expected = _left(nf), _left(smk)
    assert sorted(published) == sorted(expected)
    for path in published:
        assert published[path] == expected[path], path
    # every file is below the directory of its set, and both sets have the same file names
    bysets = {setname: sorted(x.replace(f"deseq2_DE-{setname}", "deseq2_DE-SET") for x in published
                              if f"/deseq2_DE-{setname}" in x) for setname in SETS}
    assert sum(len(x) for x in bysets.values()) == len(published)
    names = {setname: sorted(re.sub(rf"{ID}/\w+/", "", x) for x in found) for setname, found in bysets.items()}
    assert names["sigma"] == names["b"] and len(names["b"]) > 20
    # the count table of a set holds the peaks of its own consensus set and its own samples
    for setname, peaks in (("sigma", 3), ("b", 2)):
        table = published[f"DE/star/deseq2_DE-{setname}/Tables/star_COUNTS.gz"].splitlines()
        assert len(table) == peaks + 1, table
        snippet = published[f"REPORTS/SUMMARY/RmdSnippets/star/deseq2_DE-{setname}.Rmd"]
        assert f"## DESEQ2 {setname}  {{.tabset}}" in snippet
        assert f"<RUN>/DE/star/deseq2_DE-{setname}/Figures/DE_DESEQ2_star_wt-vs-ko_figure_MA.png" in snippet
        other = "b" if setname == "sigma" else "sigma"
        assert f"deseq2_DE-{other}" not in snippet
    calls = [x for x in dnr._nf_calls(nf) if x.startswith("featureCounts")]
    assert len(calls) == 8
    for call in calls:
        setname = "sigma" if "macs3-sigma/CONSENSUS" in call else "b"
        assert f"-a PEAKS/star/macs3-{setname}/CONSENSUS/consensus_{BAMTYPE}.saf" in call, call
        assert f"PEAKS/star/macs3-{setname}/FILTERED/" in call and f"DE/star/deseq2_DE-{setname}/Featurecounts/" in call, call

    # the summary of the Nextflow run: one report over both sets
    monkeypatch.chdir(nf)
    combos = mw.get_combo(mw.get_processes(config)[1], config, mp.get_conditions(config))
    jobs = mw.nf_make_summary(config, "SubFlows", "INFO", combinations=combos)
    assert jobs and len(jobs) == 1, jobs
    rmd = (nf / "REPORTS/SUMMARY/summary.Rmd").read_text()
    assert rmd.count("# Differential Gene Expression") == 1
    assert "## DESEQ2 sigma  {.tabset}" in rmd and "## DESEQ2 b  {.tabset}" in rmd
    done = dnr._nextflow(nf, bindir, jobs[0])
    assert done.returncode == 0, done.stdout + done.stderr
    report = (nf / "REPORTS/SUMMARY/SUMMARY.html").read_text().splitlines()
    assert "## DESEQ2 sigma  {.tabset} " in report and "## DESEQ2 b  {.tabset} " in report
    # the log of the rendering is published where the rule make_rmd of Snakemake writes it
    assert (nf / "LOGS/REPORTS/SUMMARY/SUMMARY/summary/make_rmd.log").is_file()
    # the figures and tables of both sets were staged, none replaced the one of the other set
    onfile = [x for x in published if re.search(r"/(Figures/.*\.(png|pdf)|Tables/.*\.tsv\.gz)$", x)]
    staged = [x for x in report if x.startswith("./figs/") or x.startswith("./tables/")]
    assert len(staged) == len(onfile) and len(onfile) == 2 * len([x for x in onfile if "deseq2_DE-sigma" in x])
    ma = [x for x in staged if x.endswith("/DE_DESEQ2_star_wt-vs-ko_figure_MA.png")]
    assert len(ma) == 2 and ma[0] != ma[1]
    # a name that two sets share is not staged under the name alone
    assert "./DE_DESEQ2_star_wt-vs-ko_figure_MA.png" not in report


@pytest.mark.engine
def test_summary_keeps_the_plain_names_of_gene_mode(tmp_path, bindir, monkeypatch, tree_paths):
    """The snippets of the gene mode templates name the staged files by their names alone
    (rendered in the directory of the task): such a name stays where only one file has it."""
    monkeypatch.chdir(tmp_path)
    config = tas.with_de(tas.cfg(), counton=None)
    tas._fastq(tmp_path, monkeypatch, config)
    mp.create_skeleton("SubFlows", None)
    for tool in ("deseq2_DE", "edger_DE"):
        figs = tmp_path / "DE" / "star" / tool / "Figures"
        figs.mkdir(parents=True)
        (figs / f"DE_{tool}_star_wt-vs-ko_figure_MA.png").write_text("picture\n")
        tabs = tmp_path / "DE" / "star" / tool / "Tables"
        tabs.mkdir(parents=True)
        (tabs / f"DE_{tool}_star_wt-vs-ko_table_results.tsv.gz").write_bytes(gzip.compress(b"x\n"))
        snippet = tmp_path / "REPORTS/SUMMARY/RmdSnippets/star" / f"{tool}.Rmd"
        snippet.parent.mkdir(parents=True, exist_ok=True)
        snippet.write_text(f"# Differential Gene Expression {{.tabset}} \n\n## {tool}  {{.tabset}} \n\n"
                           f"fig.1 <- 'DE_{tool}_star_wt-vs-ko_figure_MA.png'\n")
    combos = mw.get_combo(mw.get_processes(config)[1], config, mp.get_conditions(config))
    jobs = mw.nf_make_summary(config, "SubFlows", "INFO", combinations=combos)
    done = dnr._nextflow(tmp_path, bindir, jobs[0])
    assert done.returncode == 0, done.stdout + done.stderr
    report = (tmp_path / "REPORTS/SUMMARY/SUMMARY.html").read_text().splitlines()
    for tool in ("deseq2_DE", "edger_DE"):
        assert f"./DE_{tool}_star_wt-vs-ko_figure_MA.png" in report
        assert f"./DE_{tool}_star_wt-vs-ko_table_results.tsv.gz" in report
    # two sets with a file of the same name: neither is staged under the name alone, a
    # snippet that names it that way stops the rendering instead of showing the other set
    for setname in ("a", "b"):
        figs = tmp_path / "DE" / "star" / f"deseq2_DE-{setname}" / "Figures"
        figs.mkdir(parents=True)
        (figs / "DE_deseq2_DE_star_wt-vs-ko_figure_MA.png").write_text(f"picture of {setname}\n")
    jobs = mw.nf_make_summary(config, "SubFlows", "INFO", combinations=combos)
    done = dnr._nextflow(tmp_path, bindir, jobs[0])
    assert done.returncode != 0
    # the template sends what the rendering says to the log of the task
    said = "".join(path.read_text() for path in (tmp_path / "work").glob("*/*/log"))
    assert "cannot find the file DE_deseq2_DE_star_wt-vs-ko_figure_MA.png" in said
