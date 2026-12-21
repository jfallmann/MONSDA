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


def _fastq(tmp_path, monkeypatch, conds=("A", "B")):
    """Run directory with the FASTQ files of the samples, the samples are searched there."""
    tmp_path.mkdir(parents=True, exist_ok=True)
    monkeypatch.chdir(tmp_path)
    for cond in conds:
        (tmp_path / "FASTQ" / cond).mkdir(parents=True, exist_ok=True)
        for name in NAMES:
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
    # without the DE entry of B only its control is left of B, and that is no DE sample
    del config["DE"]["B"]
    assert sorted(mp.get_samples_postprocess(config, "DE")) == ["A/in1", "A/ip1", "A/ip2"]


def test_sample_excluded_from_peaks_cannot_be_a_de_sample(tmp_path, monkeypatch):
    _fastq(tmp_path, monkeypatch)
    config = cfg()
    config["PEAKS"]["EXCLUDE"] = ["ip2"]
    with pytest.raises(mu.ConfigError, match="A/ip2.*B/ip2"):
        mp.get_samples_postprocess(config, "DE")
    config["DE"]["EXCLUDE"] = ["ip2"]
    assert sorted(mp.get_samples_postprocess(config, "DE")) == ["A/ip1", "B/ip1"]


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


def test_peak_mode_is_not_available_for_nextflow():
    """Snakemake only so far: Nextflow would count on genes under the label of peaks."""
    with pytest.raises(mu.ConfigError, match="DE.COUNTON.*Nextflow"):
        mp.check_de_counton(cfg(), nextflow=True)
    assert mp.check_de_counton(cfg(counton=None), nextflow=True) == "genes"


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
    source = inspect.getsource(mr.run_snakemake)
    call = source.index("_check_de_peak_samples(config, postprocess)")
    assert source.index("SAMPLES = mp.get_samples(config)") < call
    for later in ("STARTING PREPROCESSING", "mw.make_sub(", "mw.make_post("):
        assert call < source.index(later), later
    # and the checks that need no sample at the start of main
    main = inspect.getsource(mr.main)
    assert "mp.check_de_counton(config, nextflow=knownargs.nextflow)" in main


# --------------------------------------------------------------------------- #
# Sub-config and generated workflow of the DE step
# --------------------------------------------------------------------------- #


def _generate(config, tmp_path, monkeypatch):
    """Generate the Snakemake sub-workflows of DE, returns {tool: (text, sub-config)}."""
    _fastq(tmp_path, monkeypatch)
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
    for tool, (_text, sub) in _generate(cfg(counton=None), tmp_path, monkeypatch).items():
        assert "COUNTON" not in sub["DE"] and "PEAKTOOL" not in sub["DE"], tool
        assert sorted(sub["SAMPLES"]) == sorted(f"{c}/{n}" for c in "AB" for n in NAMES), tool
        assert mp.de_counton(sub) == "genes"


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
    assert "from MONSDA.Params import de_counton, resolve_peak_env" in text
    head = text.split("rule themall:")[0]
    assert "resolve_peak_env(config)" in head
    assert '"/CONSENSUS/consensus_"+DEPEAKTYPE+".saf"' in head
    assert '"/CONSENSUS/consensus_"+DEPEAKTYPE+".gtf.gz"' in head
    assert '"/FILTERED/{file}_mapped_"+DEPEAKTYPE+".bam"' in head
    assert "DEPEAKTYPE = 'sorted_unique_dedup' if usededup else 'sorted_unique'" in head
    # the controls are left out through SAMPLES of the sub-config
    assert "DESAMPLES = samplecond(config['SAMPLES'] if DEONPEAKS else SAMPLES, config)" in head
    assert "file=DESAMPLES)" in _rule(text, "prepare_count_table")
    # the generator drops everything after two slashes outside of a string
    assert not [x for x in text.splitlines() if x.lstrip().startswith("#") and "//" in x]


@pytest.mark.parametrize("name", DE_TEMPLATES)
def test_templates_count_on_the_saf_in_one_rule(name):
    """One featureCounts rule for both modes, tests/test_Workflows.py pins the number of
    its paired-end switches."""
    text = _template(name)
    assert text.count("-F SAF") == 1
    fc = _rule(text, "featurecount_unique")
    assert "saf = '-F SAF' if DEONPEAKS else ''" in fc
    assert "reads = DEPEAKBAM if DEONPEAKS else " in fc
    assert "anno  = DEPEAKSAF if DEONPEAKS else rules.decompress_annotation.output.anno" in fc
    assert "stranded = lambda x: '-s 0' if DEONPEAKS else '-s 1' if DE_STRANDED == 'fr' else '-s 2' if DE_STRANDED == 'rf' else ''" in fc
    assert "paired   = lambda x: '-p --countReadPairs' if DE_PAIRED == 'paired' else ''" in fc
    # the empty set is caught before the call
    shell = fc.split("shell:")[1]
    assert shell.index("consensus peak set is empty") < shell.index("{params.countb}")
    # in the call the QUANT options come first, what peak mode fixes after them
    call = shell.split("{params.countb}")[1]
    assert call.index("{params.cpara}") < call.index("{params.stranded}") < call.index("{params.saf}") < call.index("-a {input.anno}")
    # the annotation is not decompressed in peak mode
    assert "if not DEONPEAKS:\n    rule decompress_annotation:" in text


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

SAF = "PEAKS/map/macs3/CONSENSUS/consensus_sorted_unique.saf"
BAM = "PEAKS/map/macs3/FILTERED/A/ip1_mapped_sorted_unique.bam"
PREFIX = "DE/map/deseq2/Featurecounts/A/ip1"
CTS = PREFIX + "_mapped_sorted_unique.counts.gz"
LOG = "LOGS/map/deseq2/A/ip1/DE/deseq2/featurecounts_unique.log"
SAF_HEADER = "GeneID\tChr\tStart\tEnd\tStrand\n"
EMPTY = "ERROR: consensus peak set is empty, nothing to count"


def _shell(name):
    """The shell of the featureCounts rule: the string literal that follows its 'shell:'."""
    line = _rule(_template(name), "featurecount_unique").split("shell:")[1].splitlines()[0]
    return ast.literal_eval(line.strip())


def _count(tmp_path, name, saf, peakmode=True, cpara="-O", paired=""):
    """Run the shell in tmp_path, returns (process, list of the featureCounts calls)."""
    bindir = tmp_path / "bin"
    bindir.mkdir(exist_ok=True)
    (bindir / "featureCounts").write_text(FAKE_FC)
    (bindir / "featureCounts").chmod(0o755)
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
            countb="featureCounts", cpara=cpara, paired=paired, stranded="-s 0" if peakmode else "",
            saf="-F SAF" if peakmode else "", sortmem=1, prefix=PREFIX),
        log=LOG,
        threads=1,
    )
    calls = tmp_path / "calls.txt"
    runenv = dict(os.environ, FAKE_CALLS=str(calls))
    runenv["PATH"] = str(bindir) + os.pathsep + runenv["PATH"]
    # Snakemake runs the shell of a rule in bash strict mode
    proc = subprocess.run(
        ["bash", "-c", "set -euo pipefail; " + cmd], cwd=tmp_path, env=runenv, capture_output=True, text=True,
        timeout=60)
    return proc, (calls.read_text().splitlines() if calls.exists() else [])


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
def test_shell_in_gene_mode_has_no_peak_arguments(tmp_path, name):
    """The guard reads the annotation only in peak mode, a GTF is no SAF."""
    gtf = 'chr1\tx\texon\t11\t60\t.\t+\t.\tgene_id "g1";\n'
    proc, calls = _count(tmp_path, name, gtf, peakmode=False, cpara="-t exon -g gene_id")
    assert proc.returncode == 0, proc.stderr
    assert len(calls) == 1
    args = calls[0].split()
    assert "-F" not in args and "SAF" not in args and "-s" not in args
    assert EMPTY not in proc.stderr
