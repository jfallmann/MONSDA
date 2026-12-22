"""The PEAKS step of the Nextflow MACS templates against the Snakemake templates.

Snakemake is the reference. These checks read the templates only (no snakemake, no
nextflow, no tool): the set of rules and processes, the script of a process against the
shell of its rule, the paths that are written and published, and where the per sample
settings come from. ``test_peaks_nf_run.py`` and ``test_peaks_nf_consensus_idr.py`` run
the processes.

A Snakemake rule of the PEAKS step without a Nextflow process fails
``test_every_snakemake_rule_has_a_nextflow_process`` unless it is listed in
``NF_PENDING``, and a listed rule that got its process fails it as well, so the list can
only shrink.
"""

import ast
import inspect
import re
from pathlib import Path

import pytest

import MONSDA.Workflows as mw
from MONSDA.Utils import comment_remover

REPO = Path(__file__).resolve().parents[1]
WORKFLOWS = REPO / "workflows"
TOOLS = ["macs2", "macs3"]

# genome preparation, shared with other steps and not part of the comparison
SHARED = {"manipulate_genome.smk", "manipulate_genome.nf"}

# rules of the Snakemake PEAKS step that have no Nextflow process yet
NF_PENDING = {
    "PeakQC_samtools", "PeakQC_preseq", "PeakQC_crosscorr", "PeakQC_bigwig", "PeakQC_fingerprint",
    "PeakQC_correlation", "PeakQC_profile", "PeakQC_annotate", "PeakQC_annotate_consensus",
    "PeakQC_tables", "PeakQC_multiqc",
}


def _read(name):
    return (WORKFLOWS / name).read_text()


def _smk_includes(tool):
    return [x for x in re.findall(r'^include: "([\w.]+)"', _read(f"{tool}.smk"), flags=re.M) if x not in SHARED]


def _nf_includes(tool):
    found = re.findall(r'^include \{[^}]*\} from "([\w.]+)"', _read(f"{tool}.nf"), flags=re.M)
    return [x for x in found if x not in SHARED]


def _rules(name):
    return set(re.findall(r"^\s*rule (\w+):", _read(name), flags=re.M)) - {"themall"}


def _processes(name):
    return set(re.findall(r"^process (\w+)\s*\{", _read(name), flags=re.M))


def _smk_rule(template, rule):
    """Source of one rule of a Snakemake template, up to the next rule or unindented line
    (the rules of peakidr.smk are indented, they are below a condition)."""
    return re.split(r"\n(?=\S|\s*rule \w+:)", _read(template).split(f"rule {rule}:")[1], maxsplit=1)[0]


def _smk_shell(template, rule):
    """The shell of a rule: the string literals that follow its 'shell:'."""
    lines = []
    for line in _smk_rule(template, rule).split("shell:")[1].splitlines():
        if line.strip() and not line.strip().startswith('"'):
            break
        lines.append(line)
    return ast.literal_eval("(" + "\n".join(lines) + ")")


def _nf_process(template, process):
    """Source of one process of a Nextflow template without comments."""
    body = "process " + process + "{" + _read(template).split(f"process {process}{{")[1]
    body = re.split(r"\n(?=process |workflow |def |// )", body, maxsplit=1)[0]
    return "\n".join(comment_remover(body.splitlines()))


def _nf_script(template, process):
    parts = _nf_process(template, process).split('"""')
    assert len(parts) == 3, (template, process)
    return parts[1].strip()


def _translate(shell, mapping):
    """The shell of a Snakemake rule as the script of a Nextflow process.

    mapping is an ordered list of (text of the Snakemake shell, Nextflow text), every
    entry has to occur. What is left must hold no placeholder of Snakemake; its braces,
    backslashes and dollars are written as a Groovy string needs them.
    """
    marks = {}
    for i, (old, new) in enumerate(mapping):
        assert old in shell, old
        mark = f"\x00{i}\x00"
        marks[mark] = new
        shell = shell.replace(old, mark)
    assert not re.search(r"\{(?:input|output|params|log|threads|wildcards)\b", shell), shell
    shell = shell.replace("{{", "{").replace("}}", "}")
    shell = shell.replace("\\", "\\\\").replace("$", "\\$")
    for mark, new in marks.items():
        shell = shell.replace(mark, new)
    return shell


def _nf_path(path):
    """A path of the Snakemake MACS templates in the notation of the Nextflow ones.
    {combo} of a PEAKS template is the mapping combo with the peak caller, SCOMBO in
    Nextflow, and {scombo} the mapping combo, COMBO in Nextflow."""
    names = {"scombo": "${COMBO}", "combo": "${SCOMBO}", "file": "${sample}", "type": "${type}", "pair": "${pair}"}
    return re.sub(r"\{\{(\w+)\}\}|\{(\w+)\}", lambda m: names[m.group(1) or m.group(2)], path)


# --------------------------------------------------------------------------- #
# Rules and processes
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("tool", TOOLS)
def test_every_snakemake_rule_has_a_nextflow_process(tool):
    smk = [f"{tool}.smk"] + _smk_includes(tool)
    nf = [f"{tool}.nf"] + _nf_includes(tool)
    # guard against patterns that silently find nothing
    assert smk[1:] == ["peakfilter.smk", "peakconsensus.smk", "peakidr.smk", "peakqc.smk"], smk
    assert nf[1:] == ["peakfilter.nf", "peakconsensus.nf", "peakidr.nf"], nf
    rules = set().union(*(_rules(x) for x in smk))
    processes = set().union(*(_processes(x) for x in nf))
    assert {"FilterPeakBam", "FindPeaks", "GenerateTrack"} <= rules, rules
    assert processes - rules == set(), "process without a rule"
    missing = rules - processes
    assert missing - NF_PENDING == set(), "Snakemake rule without a Nextflow process"
    assert NF_PENDING - missing == set(), "has a process now, take it off NF_PENDING"


@pytest.mark.parametrize("tool", TOOLS)
def test_included_templates_hold_the_same_rules(tool):
    """<name>.smk and <name>.nf are one unit of the step in both engines: an included
    Nextflow template has the Snakemake template of the same name with the same rules,
    apart from the ones that are still pending."""
    for name in _nf_includes(tool):
        smk = name.replace(".nf", ".smk")
        assert smk in _smk_includes(tool), name
        assert _rules(smk) - NF_PENDING == _processes(name), name
    # a Snakemake include without Nextflow template has pending rules only
    for name in _smk_includes(tool):
        if name.replace(".smk", ".nf") not in _nf_includes(tool):
            assert _rules(name) <= NF_PENDING, name


def test_includes_are_resolved_for_the_peaks_templates():
    """MONSDA writes the included file into the generated workflow: the line has to end
    with the file name, see fixinclude() in Workflows.py."""
    for tool in TOOLS:
        lines = [x for x in _read(f"{tool}.nf").splitlines() if x.startswith("include ")]
        assert 'include { FilterPeakBam } from "peakfilter.nf"' in lines, tool
        assert 'include { PeakConsensus } from "peakconsensus.nf"' in lines, tool
        assert 'include { PeakIDR; PeakIDRSummary } from "peakidr.nf"' in lines, tool
        for line in lines:
            assert (WORKFLOWS / line.split()[-1].strip('"')).is_file(), line
        # peakidr.nf uses the functions of peakconsensus.nf, the order of Snakemake
        assert lines.index('include { PeakConsensus } from "peakconsensus.nf"') < lines.index(
            'include { PeakIDR; PeakIDRSummary } from "peakidr.nf"'), tool
    # no include inside the included file, those are not resolved
    for name in ("peakfilter.nf", "peakconsensus.nf", "peakidr.nf"):
        assert not re.search(r"^include ", _read(name), flags=re.M), name


def test_macs2_template_is_the_macs3_template():
    """FindPeaks stays in the template of its tool, as in Snakemake. The two files differ
    by the name of the tool and by MACS3_NUM_THREADS, which MACS2 does not read."""
    macs3 = _read("macs3.nf")
    assert macs3.count("export MACS3_NUM_THREADS=${task.cpus}; ") == 1
    assert _read("macs2.nf") == macs3.replace("export MACS3_NUM_THREADS=${task.cpus}; ", "").replace("macs3", "macs2")
    # and so do the Snakemake rules
    smk3, smk2 = _smk_rule("macs3.smk", "FindPeaks"), _smk_rule("macs2.smk", "FindPeaks")
    assert smk2 == smk3.replace("export MACS3_NUM_THREADS={threads}; ", "").replace("macs3", "macs2")


# --------------------------------------------------------------------------- #
# FilterPeakBam
# --------------------------------------------------------------------------- #

# The task builds the paths of the Snakemake rule below its work directory (the staged
# mapped BAM and its index are linked to MAPPED/<combo>/...), then runs the shell of the
# rule. Snakemake runs a shell with pipefail, Nextflow does not.
FILTER_SETUP = (
    "set -o pipefail; mkdir -p TMP \\$(dirname ${mb}) \\$(dirname ${ob}) \\$(dirname ${ol}); "
    'ln -sfn "\\$PWD/${bam}" ${mb}; ${lnbai}'
)

# placeholders of the rule and what the process puts there
FILTER_MAP = [
    # the staged blacklist is read, the path of the config is named in the log
    ("gzip -cdf {input.blacklist}", "gzip -cdf ${blf}"),
    ("-abam stdin -b {input.blacklist}", "-abam stdin -b ${blf}"),
    ("{input.blacklist}", "${bl}"),
    ("{input.bam}", "${mb}"),
    ("{output.bam}", "${ob}"),
    ("{output.bai}", "${oi}"),
    ("{log}", "${ol}"),
    ("{params.filter:q}", "${fq}"),
    ("{params.filter}", "${pf}"),
    ("{params.layout}", "${layout}"),
    ("{params.link}", "${link}"),
    ("{params.bins}", "${BINS}"),
]


def test_filterpeakbam_script_is_the_shell_of_the_rule():
    assert _nf_script("peakfilter.nf", "FilterPeakBam") == FILTER_SETUP + _translate(
        _smk_shell("peakfilter.smk", "FilterPeakBam"), FILTER_MAP)


def test_filterpeakbam_paths_are_the_ones_of_the_rule():
    rule = _smk_rule("peakfilter.smk", "FilterPeakBam")
    process = _nf_process("peakfilter.nf", "FilterPeakBam")
    mapped = re.search(r'input:\s+bam = expand\("([^"]+)", scombo=scombo\)', rule).group(1)
    bam = re.search(r'output:\s+bam = "([^"]+)"', rule).group(1)
    bai = re.search(r'bai = "([^"]+)"', rule).group(1)
    log = re.search(r'log:\s+"([^"]+)"\+PEAKENV\+"([^"]+)"', rule)
    # PEAKENV of the Snakemake header is PEAKSENV in Nextflow
    log = _nf_path(log.group(1)) + "${PEAKSENV}" + _nf_path(log.group(2))
    assert _nf_path(mapped) == "MAPPED/${COMBO}/${sample}_mapped_${type}.bam"
    assert _nf_path(bam) == "PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_${type}.bam"
    assert log == "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/filterpeakbam_${type}.log"
    # the variables of the script
    assert f'def mb = "{_nf_path(mapped)}"' in process
    assert f'def ob = "{_nf_path(bam)}"' in process
    assert bai == bam + ".bai" and "def oi = ob+'.bai'" in process
    assert f'def ol = "{log}"' in process
    # declared outputs, published under the name they have in the task
    assert (f'tuple val(sample), val(type), path("{_nf_path(bam)}"), path("{_nf_path(bai)}"), emit: bam'
            in process)
    assert f'path "{log}", emit: log' in process
    assert re.search(
        r'publishDir "\$\{workflow\.workDir\}/\.\./" , mode: \'link\',\s+saveAs: \{filename ->\s+'
        r'if \(filename\.startsWith\("PEAKS/\$\{SCOMBO\}/FILTERED/"\)\)\s+filename\s+'
        r'else if \(filename\.startsWith\("LOGS/\$\{SCOMBO\}/"\)\)\s+filename\s+\}', process), process
    # params.link of the rule: from the directory of the filtered BAM to the mapped one
    assert "link = lambda wildcards, input, output: os.path.relpath(str(input.bam), os.path.dirname(output.bam))" in rule
    assert "def link = '../' * (ob.tokenize('/').size() - 1) + mb" in process
    # same env, one task per BAM
    assert 'conda:  "bedtools.yaml"' in rule and 'conda "bedtools.yaml"' in process
    assert "threads: 1" in rule and "cpus 1" in process


def test_filterpeakbam_settings_come_from_params_py():
    """FILTER, BLACKLIST and the read layout follow the sample. Snakemake asks
    MONSDA.Params in the rule, Nextflow gets the answers of the same functions as the
    parameter PEAKBAMS (nf_peak_bams). They are an input of the process: a value that
    its script only looks up is no part of the task hash, with -resume the BAMs of the
    old FILTER would be kept (Snakemake runs a job again when its params change)."""
    rule = _smk_rule("peakfilter.smk", "FilterPeakBam")
    assert "blacklist = lambda wildcards: peak_blacklist(wildcards.file, config) or []" in rule
    assert "filter = lambda wildcards: peak_filter(wildcards.file, config, PEAKENV)" in rule
    assert "layout = lambda wildcards: peak_sequencing(wildcards.file, config, PEAKENV, PEAKCONTROLPOOL)" in rule
    source = inspect.getsource(mw.nf_peak_bams)
    assert "filter=mp.peak_filter(sample, config, toolenv)" in source
    assert "blacklist=mp.peak_blacklist(sample, config)" in source
    assert "layout=mp.peak_sequencing(sample, config, toolenv, pool)" in source
    process = _nf_process("peakfilter.nf", "FilterPeakBam")
    assert ("tuple val(sample), val(type), val(meta), path(bam, stageAs: 'mapped/*'), "
            "path(bai, stageAs: 'mapped/*'), path(blacklist, stageAs: 'blacklist/*')") in process
    assert "sample_meta" not in process and "sample_params" not in process
    assert "def pf = meta.filter ?: ''" in process and "def fq = shell_quote(pf)" in process
    assert "def bl = meta.blacklist ?: ''" in process and "def blf = bl ? blacklist.toString() : ''" in process
    assert "def layout = meta.layout ?: ''" in process
    # nothing of it is worked out again in Groovy: no option or config key is read here
    text = "\n".join(comment_remover(_read("peakfilter.nf").splitlines()))
    for name in ("get_always", "sample_params", "condparams", "SEQUENCING", "PEAKPAIRED"):
        assert name not in text, name
    assert sorted(set(re.findall(r"sample_meta\('(\w+)'", text))) == ["PEAKBAMS"]
    assert sorted(set(re.findall(r"\bmeta\.(\w+)", text))) == ["blacklist", "filter", "layout"]
    inputs = text.split("def peak_filter_inputs(entries, types){")[1].split("\n}")[0]
    assert "def known = sample_meta('PEAKBAMS', sample)" in inputs
    assert ("def meta = [filter: known.filter ?: '', blacklist: known.blacklist ?: '', layout: known.layout ?: '']"
            in inputs)
    assert "return tuple(sample, type, meta, bam, bai.exists() ? bai : [], blacklist)" in inputs
    header = _read("header.nf")
    assert "def sample_meta(name, sample){" in header and "def shell_quote(text){" in header


def test_filterpeakbam_runs_for_every_ip_and_control_once():
    """Snakemake filters what FindPeaks asks for: the BAM of the IP and of its control,
    for every BAM type. PEAKSAMPLES holds 'ip' or 'ip:control'."""
    text = _read("peakfilter.nf")
    body = text.split("def peak_filter_inputs(entries, types){")[1].split("\n}")[0]
    assert "entries.collect{ entry -> entry.tokenize(':') }.flatten().unique()" in body
    assert 'sample_files(mapdir, sample, "_mapped_"+type+".bam")[0]' in body
    assert 'def mapdir = "MAPPED/${COMBO}"' in body
    # a blacklist that is named has to exist, as an input of the rule
    assert "checkIfExists: true" in body
    for tool in TOOLS:
        macs = _read(f"{tool}.nf")
        assert "FilterPeakBam(peak_filter_inputs(PEAKSAMPLES.toList(), PEAKTYPES))" in macs, tool
        assert "FindPeaks(peak_call_inputs(PEAKSAMPLES.toList(), PEAKTYPES, FilterPeakBam.out.bam).map{" in macs, tool


# --------------------------------------------------------------------------- #
# FindPeaks
# --------------------------------------------------------------------------- #

FIND_MAP = [
    # MACS writes into the task directory, what it wrote in an earlier run is published
    ("rm -f {params.outdir}/{params.outname}_peaks.* {params.outdir}/{params.outname}_summits.bed",
     "rm -f ${stale}_peaks.* ${stale}_summits.bed"),
    # the control: its staged file is read, the log names the filtered BAM as Snakemake does
    ('[[ -n "{input.control}" && -z "$(samtools view {input.control} ', '[[ -n "$ctlbam" && -z "\\$(samtools view $cb '),
    ("control {input.control} has no reads", "control $ctlbam has no reads"),
    ('"File {input.bam} empty"', '"File $ipbam empty"'),
    ("{input.bam}", "$bam"),
    ("{params.pairing}", "$bc"),
    ("--outdir {params.outdir} ", "--outdir . "),
    ("gzip -f {params.outdir}/{params.outname}_peaks.{params.peakext}", "gzip -f ${on}_peaks.$pe"),
    ("{params.outname}_peaks.{params.peakext}.gz", "${on}_peaks.${pe}.gz"),
    ("{params.outname}", "$on"),
    ("{params.peak}", "$PEAKSBIN"),
    ("{params.mapmode}", "$mapmode"),
    ("{params.ppara}", "$peakparams"),
    ("{output.peak}", "$oz"),
    ("{log}", "$ol"),
    ("{threads}", "${task.cpus}"),
]


@pytest.mark.parametrize("tool", TOOLS)
def test_findpeaks_script_is_the_shell_of_the_rule(tool):
    mapping = [x for x in FIND_MAP if tool == "macs3" or x[0] != "{threads}"]
    assert _nf_script(f"{tool}.nf", "FindPeaks") == _translate(_smk_shell(f"{tool}.smk", "FindPeaks"), mapping)


@pytest.mark.parametrize("tool", TOOLS)
def test_findpeaks_variables_are_the_params_of_the_rule(tool):
    rule = _smk_rule(f"{tool}.smk", "FindPeaks")
    process = _nf_process(f"{tool}.nf", "FindPeaks")
    # the filtered BAMs, of the IP and of the control
    bam = re.search(r'input:\s+bam = expand\("([^"]+)", combo=combo\)', rule).group(1)
    assert _nf_path(bam) == "PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_${type}.bam"
    assert f'def ipbam = "{_nf_path(bam)}"' in process
    assert "def ctlbam = ctl ? \"PEAKS/${SCOMBO}/FILTERED/${ctl}_mapped_${type}.bam\" : ''" in process
    assert ("tuple val(sample), val(type), val(peakparams), val(mapmode), path(bam), val(ctl), "
            "path(control, stageAs: 'control/*')") in process
    # pairing: -c <control> or nothing
    assert "def cb = control ? control.toString() : ''" in process and "def bc = cb ? '-c '+cb : ''" in process
    # outname, peakext, ppara
    assert "outname = lambda wildcards: os.path.basename(wildcards.file)+'_peak_'+wildcards.type" in rule
    assert "def on = name_of(sample)+'_peak_'+type" in process
    assert "def pe = peakparams.tokenize().contains('--broad') ? 'broadPeak' : 'narrowPeak'" in process
    # ppara: FINDPEAKS of the condition of the sample. mapmode: BAM or BAMPE, peak_bam_format
    # per sample and BAM type, computed at generation. Both are inputs of the process, a
    # value that its script only looks up is no part of the task hash (-resume)
    assert ("mapmode = lambda wildcards: peak_bam_format(wildcards.file, wildcards.type, config, PEAKENV, "
            "PEAKCONTROLPOOL)") in rule
    assert "mp.peak_bam_format(ip, bamtype, config, toolenv, pool)" in inspect.getsource(mw.nf_peak_bams)
    assert "sample_meta" not in process and "sample_params" not in process and "get_always" not in process
    assert (f"tuple(sample, type, sample_params('{tool}', 'FINDPEAKS', sample), "
            "sample_meta('PEAKBAMS', sample).format[type], bam, ctl, control)") in _read(f"{tool}.nf")
    assert "PEAKPAIRED" not in _read(f"{tool}.nf")
    # the files of an earlier run are the published ones
    peak = re.search(r'output:\s+peak = "([^"]+)"', rule).group(1)
    assert _nf_path(peak) == "PEAKS/${SCOMBO}/${sample}_peak_${type}.bed.gz"
    assert 'def stale = "${workflow.workDir}/../PEAKS/${SCOMBO}/${sample}_peak_${type}"' in process
    # published: the peak file under the name of the rule, the files of MACS next to it, the log
    log = re.search(r'log:\s+"([^"]+)"', rule).group(1)
    assert f'if (filename == "${{name_of(sample)}}_peak_${{type}}.bed.gz")      "{_nf_path(peak)}"' in process
    assert f'else if (filename.endsWith(".log"))        "{_nf_path(log)}"' in process
    assert 'else        "PEAKS/${SCOMBO}/${cond_of(sample)}/${filename}"' in process
    assert 'path "*_peak_${type}_*", optional: true, emit: macs' in process
    assert "threads: 1" in rule and "cpus 1" in process


def test_peak_bam_types_are_the_ones_of_snakemake():
    """PEAKTYPES of the templates and the BAM types nf_peak_bams gets are one list."""
    for tool in TOOLS:
        smk = _read(f"{tool}.smk")
        assert "type=['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']" in smk, tool
        assert "type=['sorted', 'sorted_unique']" in smk, tool
        assert ("PEAKTYPES = RUNDEDUP == 'enabled' ? ['sorted', 'sorted_unique', 'sorted_dedup', "
                "'sorted_unique_dedup'] : ['sorted', 'sorted_unique']") in _read(f"{tool}.nf"), tool
    assert mw.NF_PEAKTYPES == ("sorted", "sorted_unique")
    assert mw.NF_PEAKTYPES_DEDUP == ("sorted", "sorted_unique", "sorted_dedup", "sorted_unique_dedup")
    assert "NF_PEAKTYPES_DEDUP if rundedup else NF_PEAKTYPES" in inspect.getsource(mw.nf_fetch_params)


# --------------------------------------------------------------------------- #
# PeakConsensus, PeakIDR, PeakIDRSummary
# --------------------------------------------------------------------------- #


def _setup(out):
    """What the three scripts do before the shell of their rule: pipefail as in Snakemake,
    the log of a failed task on stderr (Nextflow does not publish it), the directories of
    the outputs and of the log, and the staged inputs at the paths of the rule."""
    return (
        "set -o pipefail; trap 'rc=\\$?; if [[ \\$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; "
        "mkdir -p \\$(dirname ${" + out + "}) \\$(dirname ${ol}); ${links}"
    )


CONSENSUS_MAP = [
    ("{params.bins}", "${BINS}"),
    ("{params.peaks:q}", "${pq}"),
    ("{params.samples:q}", "${sq}"),
    ("{params.groups:q}", "${gq}"),
    ("{params.minreps}", "${minreps}"),
    ("{params.prefix:q}", "${xq}"),
    ("{log}", "${ol}"),
]

IDR_MAP = [
    ("{input.a}", "${pa}"),
    ("{input.b}", "${pb}"),
    ("{output.txt}", "${ot}"),
    ("{output.ilog}", "${oi}"),
    ("{output.idr}", "${oz}"),
    ("{log}", "${ol}"),
    ("{params.ptype}", "${ptype}"),
    ("{params.opts}", "${opts}"),
    ("{wildcards.pair}", "${pair}"),
]

IDRTABLE_MAP = [
    ("{params.bins}", "${BINS}"),
    ("{input.idr}", "${fl}"),
    ("{output.tab}", "${ot}"),
    ("{log}", "${ol}"),
    ("{wildcards.type}", "${type}"),
]

PUBLISH = (
    r'publishDir "\$\{workflow\.workDir\}/\.\./" , mode: \'link\',\s+saveAs: \{filename ->\s+'
    r'if \(filename\.startsWith\("PEAKS/\$\{SCOMBO\}/%s/"\)\)\s+filename\s+'
    r'else if \(filename\.startsWith\("LOGS/\$\{SCOMBO\}/"\)\)\s+filename\s+\}'
)


def _smk_log(rule):
    """The log of a rule of the included templates, PEAKENV of the Snakemake header is
    PEAKSENV in Nextflow."""
    log = re.search(r'log:\s+"([^"]+)"\+PEAKENV\+"([^"]+)"', rule)
    return _nf_path(log.group(1)) + "${PEAKSENV}" + _nf_path(log.group(2))


@pytest.mark.parametrize("template,process,out,mapping", [
    ("peakconsensus", "PeakConsensus", "px", CONSENSUS_MAP),
    ("peakidr", "PeakIDR", "oz", IDR_MAP),
    ("peakidr", "PeakIDRSummary", "ot", IDRTABLE_MAP),
])
def test_consensus_and_idr_scripts_are_the_shells_of_the_rules(template, process, out, mapping):
    assert _nf_script(f"{template}.nf", process) == _setup(out) + _translate(
        _smk_shell(f"{template}.smk", process), mapping)


def test_peakconsensus_paths_are_the_ones_of_the_rule():
    rule = _smk_rule("peakconsensus.smk", "PeakConsensus")
    process = _nf_process("peakconsensus.nf", "PeakConsensus")
    # the peak files of the samples, in the notation of the rule
    peaks = re.search(r'input:\s+peaks = expand\("([^"]+)", combo=combo, file=PEAKIPS\)', rule).group(1)
    assert _nf_path(peaks) == "PEAKS/${SCOMBO}/${sample}_peak_${type}.bed.gz"
    assert f'def pk = meta.samples.collect{{ sample -> "{_nf_path(peaks)}" }}' in process
    assert "peaks = lambda wildcards, input: ','.join(input.peaks)" in rule
    assert "def links = peak_stage_links(pk, peaks)" in process and "def pq = shell_quote(pk.join(','))" in process
    # the four files and the log
    outputs = re.findall(r'(\w+) = "(PEAKS/\{combo\}/CONSENSUS/[^"]+)"', rule)
    assert [x[0] for x in outputs] == ["bed", "saf", "gtf", "tab"]
    paths = [_nf_path(x[1]) for x in outputs]
    assert paths == ["PEAKS/${SCOMBO}/CONSENSUS/consensus_${type}" + x for x in (".bed.gz", ".saf", ".gtf.gz", ".boolean.tsv.gz")]
    assert ("tuple val(type), " + ", ".join(f'path("{x}")' for x in paths) + ", emit: consensus") in process
    assert "prefix = lambda wildcards, output: output.bed[:-len('.bed.gz')]" in rule
    assert 'def px = "PEAKS/${SCOMBO}/CONSENSUS/consensus_${type}"' in process and "def xq = shell_quote(px)" in process
    log = _smk_log(rule)
    assert log == "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakconsensus_${type}.log"
    assert f'def ol = "{log}"' in process and f'path "{log}", emit: log' in process
    # published under the name they have in the task
    assert re.search(PUBLISH % "CONSENSUS", process), process
    # same env, one task per BAM type
    assert 'conda:  "base.yaml"' in rule and 'conda "base.yaml"' in process
    assert 'container: "oras://jfallmann/monsda:base"' in rule and 'container "oras://jfallmann/monsda:"+"base"' in process
    assert "threads: 1" in rule and "cpus 1" in process


def test_peakconsensus_settings_come_from_params_py():
    """The samples of the set, their labels and groups and minreps: Snakemake asks
    MONSDA.Params when the sub-workflow starts, Nextflow gets the answers of the same
    functions as the parameter PEAKCONSENSUS (nf_peak_consensus). They are an input of the
    process: with -resume a changed minreps or group has to build the set again."""
    smk = _read("peakconsensus.smk")
    assert "PEAKIPS = sorted(set(samplecond(PEAKSAMPLES, config)))" in smk
    assert "PEAKLABELS = peak_labels(PEAKIPS)" in smk
    assert "PEAKGROUPS = [x.replace(',', '_') for x in peak_groups(PEAKIPS, config)]" in smk
    assert "PEAKMINREPS = peak_minreps(PEAKIPS, config, PEAKENV)" in smk
    rule = _smk_rule("peakconsensus.smk", "PeakConsensus")
    assert "samples = ','.join(PEAKLABELS)" in rule and "groups = ','.join(PEAKGROUPS)" in rule
    assert "minreps = PEAKMINREPS" in rule
    source = inspect.getsource(mw.nf_peak_consensus)
    assert "samples = sorted(set(ips))" in source
    assert "labels = mp.peak_labels(samples)" in source
    assert 'groups = [x.replace(",", "_") for x in mp.peak_groups(samples, config)]' in source
    assert "minreps = mp.peak_minreps(samples, config, toolenv)" in source
    fetch = "".join(inspect.getsource(mw.nf_fetch_params).split())
    assert 'retconf["PEAKCONSENSUS"]=shlex.quote(json.dumps(nf_peak_consensus(mp.samplecond(PEAKSAMPLES,config),config,PEAKSENV)))' in fetch
    process = _nf_process("peakconsensus.nf", "PeakConsensus")
    assert "tuple val(type), val(meta), path(peaks, stageAs: 'peaks/?/*')" in process
    assert "def sq = shell_quote(meta.labels.join(','))" in process
    assert "def gq = shell_quote(meta.groups.join(','))" in process
    assert "def minreps = meta.minreps" in process
    assert sorted(set(re.findall(r"\bmeta\.(\w+)", process))) == ["groups", "labels", "minreps", "samples"]
    for name in ("get_always", "peak_run_meta", "sample_params", "sample_meta"):
        assert name not in process, name
    # nothing of it is worked out again in Groovy: no option or config key is read here
    text = "\n".join(comment_remover(_read("peakconsensus.nf").splitlines()))
    for name in ("sample_params", "condparams", "GROUPS", "minreps=", "replaceAll"):
        assert name not in text, name
    assert re.findall(r"get_always\(([^)]*)\)", text) == ["name"]
    assert re.findall(r"peak_run_meta\('(\w+)'\)", text) == ["PEAKCONSENSUS"]
    inputs = text.split("def peak_consensus_inputs(types, peaks){")[1].split("\n}")[0]
    assert "def known = peak_run_meta('PEAKCONSENSUS')" in inputs
    assert ("def meta = [samples: known.samples as List, labels: known.labels as List, groups: known.groups as List, "
            "minreps: known.minreps as int]") in inputs
    assert "peak_files_by_type(types, keyed, meta.samples, 'peak_consensus_inputs')" in inputs
    # one set per BAM type of the run, always, as in themall of Snakemake
    for tool in TOOLS:
        macs = _read(f"{tool}.nf")
        assert "\n    PeakConsensus(peak_consensus_inputs(PEAKTYPES, FindPeaks.out.peak))\n" in macs, tool
        smkmacs = _read(f"{tool}.smk")
        assert smkmacs.count('expand("PEAKS/{combo}/CONSENSUS/consensus_{type}.{ext}", combo=combo, type=[') == 4, tool


def test_peakidr_paths_are_the_ones_of_the_rules():
    rule = _smk_rule("peakidr.smk", "PeakIDR")
    process = _nf_process("peakidr.nf", "PeakIDR")
    # the published peak files of the two samples of the pair
    for key, var in (("a", "pa"), ("b", "pb")):
        peak = re.search(
            key + r' = lambda wildcards: expand\("([^"]+)", combo=combo, file=PEAKIDRPAIRS\[wildcards\.pair\]\[\d\], '
            r'type=wildcards\.type\)', rule).group(1)
        assert _nf_path(peak) == "PEAKS/${SCOMBO}/${sample}_peak_${type}.bed.gz"
        assert f'def {var} = "{_nf_path(peak).replace("${sample}", "${meta." + key + "}")}"' in process
    assert "def links = peak_stage_links([pa, pb], [peaka, peakb])" in process
    outputs = dict(re.findall(r'(\w+) = (?:temp\()?"(PEAKS/\{combo\}/IDR/[^"]+)"', rule))
    assert sorted(outputs) == ["idr", "ilog", "txt"]
    idr, ilog, txt = (_nf_path(outputs[x]) for x in ("idr", "ilog", "txt"))
    assert idr == "PEAKS/${SCOMBO}/IDR/${pair}_${type}.idr.txt.gz"
    assert ilog == "PEAKS/${SCOMBO}/IDR/${pair}_${type}.idr.log" and txt == idr[:-len(".gz")]
    log = _smk_log(rule)
    assert log == "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/IDR/${pair}_${type}.log"
    for var, path in (("oz", idr), ("oi", ilog), ("ot", txt), ("ol", log)):
        assert f'def {var} = "{path}"' in process, var
    assert f'tuple val(pair), val(type), path("{idr}"), emit: idr' in process
    assert f'path "{ilog}", emit: ilog' in process
    assert f'path "{log}", emit: log' in process
    # the result before gzip is temp() in Snakemake and no output here
    assert f'txt = temp("{outputs["txt"]}")' in rule
    assert f'"{txt}")' not in process and f'path "{txt}"' not in process
    # idr --plot writes <output file>.png, no output of the rule but left next to the result
    assert f'path "{txt}.png", optional: true, emit: plot' in process
    assert re.search(PUBLISH % "IDR", process), process
    assert 'conda:  "idr.yaml"' in rule and 'conda "idr.yaml"' in process
    assert 'container: "oras://jfallmann/monsda:idr"' in rule and 'container "oras://jfallmann/monsda:"+"idr"' in process
    assert "threads: 1" in rule and "cpus 1" in process

    rule = _smk_rule("peakidr.smk", "PeakIDRSummary")
    process = _nf_process("peakidr.nf", "PeakIDRSummary")
    results = re.search(r'input:\s+idr = expand\("([^"]+)", combo=combo, pair=sorted\(PEAKIDRPAIRS\)\)', rule).group(1)
    assert _nf_path(results) == idr
    assert f'def results = pairs.collect{{ pair -> "{idr}" }}' in process
    assert "def links = peak_stage_links(results, idr)" in process and "def fl = results.join(' ')" in process
    table = _nf_path(re.search(r'output:\s+tab = "([^"]+)"', rule).group(1))
    assert table == "PEAKS/${SCOMBO}/IDR/idr_${type}_mqc.tsv"
    log = _smk_log(rule)
    assert log == "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakidr_${type}.log"
    assert f'def ot = "{table}"' in process and f'def ol = "{log}"' in process
    assert f'tuple val(type), path("{table}"), emit: table' in process
    assert f'path "{log}", emit: log' in process
    assert re.search(PUBLISH % "IDR", process), process
    assert 'conda:  "base.yaml"' in rule and 'conda "base.yaml"' in process
    assert "threads: 1" in rule and "cpus 1" in process


def test_peakidr_settings_come_from_params_py():
    """The replicate pairs, the type of their peak files and the idr arguments: Snakemake
    asks MONSDA.Params when the sub-workflow starts and in the rule, Nextflow gets the
    answers of the same functions as the parameter PEAKIDRPAIRS (nf_peak_idr). What a pair
    needs is an input of its task: with -resume a changed tool option IDR has to run idr
    again."""
    smk = _read("peakidr.smk")
    assert "PEAKIDRPAIRS = peak_idr_names(get_idr_pairs(PEAKPOOL, config, PEAKCONTROLPOOL))" in smk
    rule = _smk_rule("peakidr.smk", "PeakIDR")
    assert "ptype = lambda wildcards: peak_idr_filetype(PEAKIDRPAIRS[wildcards.pair], config, PEAKENV)" in rule
    assert "opts = lambda wildcards: peak_idr_options(PEAKIDRPAIRS[wildcards.pair], config, PEAKENV)" in rule
    source = inspect.getsource(mw.nf_peak_idr)
    assert "if not mp.peak_idr(config):\n        return None" in source
    assert "names = mp.peak_idr_names(mp.get_idr_pairs(samples, config, pool))" in source
    assert "for name in sorted(names):" in source
    assert "ptype=mp.peak_idr_filetype(names[name], config, toolenv)" in source
    assert "opts=mp.peak_idr_options(names[name], config, toolenv)" in source
    # PEAKPOOL and PEAKCONTROLPOOL of the Snakemake template
    fetch = inspect.getsource(mw.nf_fetch_params)
    assert "idrpairs = nf_peak_idr(pairsamples, config, PEAKSENV, controlpool)" in fetch
    assert 'pairsamples = config.get("SAMPLES", postsamples)' in fetch
    assert 'controlpool = list(pairsamples) + list(config.get("CONTROLSAMPLES") or [])' in fetch
    for tool in TOOLS:
        smkmacs = _read(f"{tool}.smk")
        assert "PEAKPOOL = config.get('SAMPLES', get_samples_postprocess(config, 'PEAKS'))" in smkmacs, tool
        assert "PEAKCONTROLPOOL = PEAKPOOL + config.get('CONTROLSAMPLES', [])" in smkmacs, tool
    process = _nf_process("peakidr.nf", "PeakIDR")
    assert ("tuple val(pair), val(type), val(meta), path(peaka, stageAs: 'a/*'), path(peakb, stageAs: 'b/*')"
            in process)
    assert "def ptype = meta.ptype ?: ''" in process and "def opts = meta.opts ?: ''" in process
    assert sorted(set(re.findall(r"\bmeta\.(\w+)", process))) == ["a", "b", "opts", "ptype"]
    table = _nf_process("peakidr.nf", "PeakIDRSummary")
    assert "tuple val(type), val(pairs), path(idr, stageAs: 'idr/?/*')" in table
    for name in ("get_always", "peak_run_meta", "sample_params", "sample_meta"):
        assert name not in process and name not in table, name
    # nothing of it is worked out again in Groovy: no option or config key is read here
    text = "\n".join(comment_remover(_read("peakidr.nf").splitlines()))
    for name in ("get_always", "sample_params", "condparams", "GROUPS", "--broad", "FINDPEAKS", "replaceAll", "_vs_"):
        assert name not in text, name
    assert set(re.findall(r"peak_run_meta\('(\w+)'\)", text)) == {"PEAKIDRPAIRS"}
    inputs = text.split("def peak_idr_inputs(types, peaks){")[1].split("\n}")[0]
    assert "def pairs = peak_run_meta('PEAKIDRPAIRS').pairs as List" in inputs
    assert ("tuple(entry.name, type, [a: entry.a, b: entry.b, ptype: entry.ptype ?: '', opts: entry.opts ?: ''], "
            "peaka, peakb)") in inputs
    tables = text.split("def peak_idr_tables(types, results){")[1].split("\n}")[0]
    assert "def names = (peak_run_meta('PEAKIDRPAIRS').pairs as List).collect{ entry -> entry.name }" in tables
    assert "peak_files_by_type(types, keyed, names, 'peak_idr_tables')" in tables


def test_idr_is_opt_in_in_both_engines():
    """PEAKS.IDR switches the pairs and the tables on. In Snakemake the rules are below
    'if PEAKIDR:' and the tables are targets of themall only then; Nextflow sets the
    parameter PEAKIDR only then and calls the processes only with it."""
    smk = _read("peakidr.smk")
    assert smk.count("\nif PEAKIDR:\n") == 1
    assert smk.index("\nif PEAKIDR:\n") < smk.index("rule PeakIDR:") < smk.index("rule PeakIDRSummary:")
    fetch = inspect.getsource(mw.nf_fetch_params)
    assert ('            if idrpairs is not None:\n'
            '                retconf["PEAKIDR"] = "enabled"\n'
            '                retconf["PEAKIDRPAIRS"] = shlex.quote(json.dumps(idrpairs))\n') in fetch
    assert fetch.count('"PEAKIDR"') == 1 and fetch.count('"PEAKIDRPAIRS"') == 1
    for tool in TOOLS:
        smkmacs = _read(f"{tool}.smk")
        assert "PEAKIDR = peak_idr(config)" in smkmacs, tool
        assert smkmacs.count('expand("PEAKS/{combo}/IDR/idr_{type}_mqc.tsv", combo=combo, type=[') == 4, tool
        assert smkmacs.count("] if PEAKIDR else []),") == 4, tool
        macs = _read(f"{tool}.nf")
        assert "\nPEAKIDR = get_always('PEAKIDR') ?: null\n" in macs, tool
        assert (
            "    if (PEAKIDR){\n"
            "        PeakIDR(peak_idr_inputs(PEAKTYPES, FindPeaks.out.peak))\n"
            "        PeakIDRSummary(peak_idr_tables(PEAKTYPES, PeakIDR.out.idr))\n"
            "    }\n") in macs, tool
        assert macs.count("PeakIDR(") == 1 and macs.count("PeakIDRSummary(") == 1, tool


def test_no_job_on_fewer_files_than_expected():
    """Snakemake does not start a job with a missing input. The channel functions collect
    the files of a BAM type and compare them with the names MONSDA resolved: a sample of
    the set without peak file or a pair without result stops the run, also when nothing
    arrives for a type."""
    text = "\n".join(comment_remover(_read("peakconsensus.nf").splitlines()))
    body = text.split("def peak_files_by_type(types, keyed, names, what){")[1].split("\n}")[0]
    assert "groupTuple(by: 0)" in body and "size:" not in body
    assert "Channel.fromList(types).map{ type -> tuple(type, true) }.join(grouped, remainder: true)" in body
    assert "if ((names as Set) != (got.keySet() as Set)){" in body and "throw new Exception(" in body
    assert "return tuple(type, names.collect{ name -> got[name] })" in body
    links = text.split("def peak_stage_links(paths, staged){")[1].split("\n}")[0]
    assert "if (paths.size() != found.size()){" in links and "throw new Exception(" in links


# --------------------------------------------------------------------------- #
# Unique reads of the mapping step
# --------------------------------------------------------------------------- #


def test_uniqsam_names_the_mapper():
    """UniqueSam_woPicard.sh picks the filter for unique reads by mapper. Snakemake hands
    it MAPPED/<combo>/..., a path that holds the mapper. The file staged by Nextflow does
    not, and bwa was only named when it was not the first tool of the combo; minimap and
    bowtie2 never."""
    script = (REPO / "scripts" / "Shells" / "UniqueSam_woPicard.sh").read_text()
    known = re.findall(r'\[\[ "\$1" == \*(\w+)\* \]\] \|\| \[\[ "\$specialmappers" == \*(\w+)\* \]\]', script)
    assert known == [("bwa", "bwa"), ("minimap", "minimap"), ("bowtie2", "bowtie2")], known
    assert 'specialmappers="${4:-}"' in script
    process = _nf_process("mapping.nf", "uniqsam")
    assert "def mapper = get_always('MAPPINGENV') ?: ''" in process
    assert "$BINS/Shells/UniqueSam_woPicard.sh $sam $uniq ${task.cpus} $mapper 2> uniq.log" in process
    assert "indexOf('-bwa')" not in _read("mapping.nf")
    # the env of the mapper is a parameter of the mapping sub-workflows, the templates of
    # the mappers the script knows read it and carry the name it looks for
    for mapper, _ in known:
        templates = sorted(x.name for x in WORKFLOWS.glob(f"*{mapper}*.nf"))
        assert templates, mapper
        for name in templates:
            assert "get_always('MAPPINGENV')" in _read(name), name
    smk = _read("mapping.smk")
    assert "UniqueSam_woPicard.sh {input.sortedsam} {output.uniqsam} {threads} 2> {log}" in smk
