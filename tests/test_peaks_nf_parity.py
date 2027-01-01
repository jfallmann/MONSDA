"""The PEAKS step of the Nextflow MACS templates against the Snakemake templates.

Snakemake is the reference. These checks read the templates only (no snakemake, no
nextflow, no tool): the set of rules and processes, the script of a process against the
shell of its rule, the paths that are written and published, and where the per sample
settings come from. ``test_peaks_nf_run.py``, ``test_peaks_nf_consensus_idr.py`` and
``test_peaks_nf_qc.py`` run the processes.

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
# The templates of macs2 are those of macs3 up to the name of the tool and MACS3_NUM_THREADS,
# test_macs2_template_is_the_macs3_template compares the whole files. The parametrised
# tests therefore run for macs3 only.
ONE_TOOL = ["macs3"]

# genome preparation, shared with other steps and not part of the comparison
SHARED = {"manipulate_genome.smk", "manipulate_genome.nf"}

# rules of the Snakemake PEAKS step that have no Nextflow process yet: none
NF_PENDING = set()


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


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_every_snakemake_rule_has_a_nextflow_process(tool):
    smk = [f"{tool}.smk"] + _smk_includes(tool)
    nf = [f"{tool}.nf"] + _nf_includes(tool)
    # guard against patterns that silently find nothing
    assert smk[1:] == ["peakfilter.smk", "peakconsensus.smk", "peakidr.smk", "peaksummary.smk", "peakqc.smk"], smk
    assert nf[1:] == ["peakfilter.nf", "peakconsensus.nf", "peakidr.nf", "peaksummary.nf", "peakqc.nf"], nf
    rules = set().union(*(_rules(x) for x in smk))
    processes = set().union(*(_processes(x) for x in nf))
    assert {"FilterPeakBam", "FindPeaks", "GenerateTrack", "PeakSummary", "PeakQC_multiqc"} <= rules, rules
    assert processes - rules == set(), "process without a rule"
    missing = rules - processes
    assert missing - NF_PENDING == set(), "Snakemake rule without a Nextflow process"
    assert NF_PENDING - missing == set(), "has a process now, take it off NF_PENDING"


@pytest.mark.parametrize("tool", ONE_TOOL)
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
        assert 'include { PeakSummary } from "peaksummary.nf"' in lines, tool
        assert 'include { PEAKQC } from "peakqc.nf"' in lines, tool
        for line in lines:
            assert (WORKFLOWS / line.split()[-1].strip('"')).is_file(), line
        # peakidr.nf uses the functions of peakconsensus.nf, the order of Snakemake
        assert lines.index('include { PeakConsensus } from "peakconsensus.nf"') < lines.index(
            'include { PeakIDR; PeakIDRSummary } from "peakidr.nf"'), tool
        # and so do peaksummary.nf and peakqc.nf, which also uses peak_filter_inputs of
        # peakfilter.nf and gets the table of PeakSummary
        assert lines[-2:] == ['include { PeakSummary } from "peaksummary.nf"', 'include { PEAKQC } from "peakqc.nf"'], tool
    # no include inside the included file, those are not resolved
    for name in ("peakfilter.nf", "peakconsensus.nf", "peakidr.nf", "peaksummary.nf", "peakqc.nf"):
        assert not re.search(r"^include ", _read(name), flags=re.M), name


def test_macs2_template_is_the_macs3_template():
    """FindPeaks stays in the template of its tool, as in Snakemake. The two files differ
    by the name of the tool and by MACS3_NUM_THREADS, which MACS2 does not read."""
    macs3 = _read("macs3.nf")
    assert macs3.count("export MACS3_NUM_THREADS=${task.cpus}; ") == 1
    assert _read("macs2.nf") == macs3.replace("export MACS3_NUM_THREADS=${task.cpus}; ", "").replace("macs3", "macs2")
    # and so do the Snakemake templates, the whole files
    smk3 = _read("macs3.smk")
    assert smk3.count("export MACS3_NUM_THREADS={threads}; ") == 1
    assert "export MACS3_NUM_THREADS={threads}; " in _smk_rule("macs3.smk", "FindPeaks")
    assert _read("macs2.smk") == smk3.replace("export MACS3_NUM_THREADS={threads}; ", "").replace("macs3", "macs2")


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
        # peak_qc_filter_inputs: nothing without the QC, see test_peakqc_samples_are_the_ones_of_snakemake
        assert ("FilterPeakBam(peak_filter_inputs(PEAKSAMPLES.toList(), PEAKTYPES).mix(peak_qc_filter_inputs()))"
                in macs), tool
        assert "FindPeaks(peak_call_inputs(PEAKSAMPLES.toList(), PEAKTYPES, FilterPeakBam.out.bam).map{" in macs, tool


# --------------------------------------------------------------------------- #
# FindPeaks
# --------------------------------------------------------------------------- #

FIND_MAP = [
    # MACS writes into the task directory, what it wrote in an earlier run is published
    ("rm -f {params.outdir}/{params.outname}_peaks.* {params.outdir}/{params.outname}_summits.bed",
     "rm -f ${stale}_peaks.* ${stale}_summits.bed"),
    # the control: its staged file is read, the log names the filtered BAM as Snakemake does
    ('[[ -n "{input.control}" ]]; then cfirst=$(samtools view $counted {input.control} ',
     '[[ -n "$ctlbam" ]]; then cfirst=\\$(samtools view \\$counted $cb '),
    ("control {input.control} has no $what", "control $ctlbam has no \\$what"),
    # the messages name the filtered BAM of the IP, the path of the rule
    ("calling {input.bam} WITHOUT control", "calling $ipbam WITHOUT control"),
    ("could not build its model for {input.bam},", "could not build its model for $ipbam,"),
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


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_findpeaks_script_is_the_shell_of_the_rule(tool):
    mapping = [x for x in FIND_MAP if tool == "macs3" or x[0] != "{threads}"]
    # Snakemake runs a shell with pipefail, Nextflow does not
    assert _nf_script(f"{tool}.nf", "FindPeaks") == "set -o pipefail; " + _translate(
        _smk_shell(f"{tool}.smk", "FindPeaks"), mapping)


@pytest.mark.parametrize("tool", ONE_TOOL)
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
    # keyed by sample and BAM type, the QC picks the reports of MACS from it (_peaks.xls)
    assert 'tuple val(sample), val(type), path("*_peak_${type}_*"), optional: true, emit: macs' in process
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
# ChIP QC: the rules of peakqc.smk
# --------------------------------------------------------------------------- #

QC_RULES = [
    "PeakQC_samtools", "PeakQC_preseq", "PeakQC_crosscorr", "PeakQC_bigwig", "PeakQC_fingerprint",
    "PeakQC_correlation", "PeakQC_profile", "PeakQC_annotate", "PeakQC_annotate_consensus",
    "PeakQC_tables", "PeakQC_multiqc",
]

# The log of a failed task on stderr. Four rules set a trap on EXIT themselves, which
# removes their temporary directory and would replace the one of the setup: in the
# process that trap does both.
QC_TMPD_TRAP = (
    "trap 'rm -rf \"$tmpd\"' EXIT",
    "trap 'rc=\\$?; rm -rf \"\\$tmpd\"; if [[ \\$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT",
)

# The report rule removes the directory MultiQC reads on EXIT. The task is inside that
# directory when it ends, so the trap of the process names the log by its absolute path.
QC_SCAN_TRAP = (
    "trap 'rm -rf \"$SCAN\"' EXIT",
    "trap 'rc=\\$?; rm -rf \"\\$SCAN\"; if [[ \\$rc -ne 0 && -s \"\\$TOP/${ol}\" ]]; then cat \"\\$TOP/${ol}\" >&2; fi' EXIT",
)

# HOMER runs in a directory of its own and gets the genome by its absolute path,
# params.fa of the rule
QC_GENOME = 'genome="\\$PWD/${fa}"; '

QC_ANNOTATE_MAP = [
    QC_TMPD_TRAP,
    ("{input.pk}", "${pk}"),
    # the staged annotation is read
    ("gzip -cdf {params.anno}", "gzip -cdf ${af}"),
    ("{params.fa}", '"\\$genome"'),
    ("{params.fmt}", "${fmt}"),
    ("{params.apara}", "${opts}"),
    ("{output.anno}", "${oa}"),
    ("{log}", "${ol}"),
]

# process -> (first output its directory is made for, TMP of the rule, text after the
# links, placeholders of the rule and what the process puts there)
QC_SCRIPTS = {
    "PeakQC_samtools": ("of", False, "", [
        ("{input.bam}", "${ib}"),
        ("{output.flagstat}", "${of}"),
        ("{output.idxstats}", "${oi}"),
        ("{output.stats}", "${ot}"),
        ("{log}", "${ol}"),
    ]),
    "PeakQC_preseq": ("oc", False, "", [
        ("{params.paired}", "${paired}"),
        ("{output.lc}", "${oc}"),
        ("{params.ppara}", "${opts}"),
        ("{input.bam}", "${ib}"),
        ("{log}", "${ol}"),
    ]),
    "PeakQC_crosscorr": ("os", True, "", [
        ("{input.bam}", "${ib}"),
        ("{output.pdf}", "${op}"),
        ("{output.spp}", "${os}"),
        ("{params.cpara}", "${opts}"),
        ("{log}", "${ol}"),
    ]),
    "PeakQC_bigwig": ("ow", False, "", [
        ("{input.bam}", "${ib}"),
        ("{output.bw}", "${ow}"),
        ("{params.pext}", "${extend}"),
        ("{threads}", "${task.cpus}"),
        ("{log}", "${ol}"),
    ]),
    "PeakQC_fingerprint": ("ow", False, "", [
        ("{params.labels}", "${labels}"),
        ("{input.bams}", "${fl}"),
        ("{output.raw}", "${ow}"),
        ("{output.metrics}", "${om}"),
        ("{output.pdf}", "${op}"),
        ("{params.pext}", "${extend}"),
        ("{threads}", "${task.cpus}"),
        ("{params.fpara}", "${opts}"),
        ("{log}", "${ol}"),
    ]),
    "PeakQC_correlation": ("on", False, "", [
        ("{params.labels}", "${labels}"),
        ("{input.bams}", "${fl}"),
        ("{output.npz}", "${on}"),
        ("{output.tab}", "${ot}"),
        ("{output.pdf}", "${op}"),
        ("{threads}", "${task.cpus}"),
        ("{params.cpara}", "${opts}"),
        ("{params.ppara}", "${plot}"),
        ("{log}", "${ol}"),
    ]),
    "PeakQC_profile": ("om", True, "", [
        QC_TMPD_TRAP,
        # the staged annotation is read, the message names the path of the config
        ("gzip -cdf {params.anno}", "gzip -cdf ${af}"),
        ("{params.anno}", "${anno}"),
        ("{params.labels}", "${labels}"),
        ("{input.bw}", "${fl}"),
        ("{output.mat}", "${om}"),
        ("{output.tab}", "${ot}"),
        ("{output.pdf}", "${op}"),
        ("{threads}", "${task.cpus}"),
        ("{params.ppara}", "${opts}"),
        ("{log}", "${ol}"),
    ]),
    "PeakQC_annotate": ("oa", True, QC_GENOME, QC_ANNOTATE_MAP),
    "PeakQC_annotate_consensus": ("oa", True, QC_GENOME, QC_ANNOTATE_MAP),
    "PeakQC_tables": ("of", True, "", [
        QC_TMPD_TRAP,
        ("rm -f {output}", "rm -f ${outs}"),
        ("{params.labels}", "${labels}"),
        ("{input.bams}", "${bl}"),
        ("{input.peaks}", "${pl}"),
        ("{input.homer}", "${hl}"),
        # the summary of the peak calls (PeakSummary) and its lines for the BAM type of the QC
        ("{input.summary}", "${ps}"),
        ("{params.qctype}", "${type}"),
        ("{params.bins}", "${BINS}"),
        ("{output.frip}", "${of}"),
        ("{output.peakcount}", "${oc}"),
        ("{output.summary}", "${om}"),
        ("{output.anno}", "${oa}"),
        ("{log}", "${ol}"),
    ]),
    "PeakQC_multiqc": ("oh", True, "", [
        QC_SCAN_TRAP,
        ("{output.html}", "${oh}"),
        ("{params.labels}", "${labels}"),
        ("{input.flagstat}", "${fl}"),
        ("{input.idxstats}", "${xl}"),
        ("{input.stats}", "${sl}"),
        ("{input.spp}", "${cl}"),
        ("{input.lc}", "${ll}"),
        ("{input.runqc}", "${rl}"),
        ("{input.idr}", "${il}"),
        ("{params.iplabels}", "${iplabels}"),
        ("{input.peaks}", "${pl}"),
        ("{params.mpara}", "${opts}"),
        ("{log}", "${ol}"),
    ]),
}

# process -> (key of its output, name of the output channel, outputs of the rule and the
# variables of the script that hold their paths)
QC_OUTPUTS = {
    "PeakQC_samtools": ("val(sample), val(type)", "qc", [("flagstat", "of"), ("idxstats", "oi"), ("stats", "ot")]),
    "PeakQC_preseq": ("val(sample)", "qc", [("lc", "oc")]),
    "PeakQC_crosscorr": ("val(sample), val(type)", "qc", [("spp", "os"), ("pdf", "op")]),
    "PeakQC_bigwig": ("val(sample), val(type)", "qc", [("bw", "ow")]),
    "PeakQC_fingerprint": ("val(type)", "qc", [("raw", "ow"), ("metrics", "om"), ("pdf", "op")]),
    "PeakQC_correlation": ("val(type)", "qc", [("npz", "on"), ("tab", "ot"), ("pdf", "op")]),
    "PeakQC_profile": ("val(type)", "qc", [("mat", "om"), ("tab", "ot"), ("pdf", "op")]),
    "PeakQC_annotate": ("val(sample), val(type)", "qc", [("anno", "oa")]),
    "PeakQC_annotate_consensus": ("val(type)", "anno", [("anno", "oa")]),
    "PeakQC_tables": ("val(type)", "qc", [("frip", "of"), ("peakcount", "oc"), ("summary", "om")]),
}

QC_FILTERED = "PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_${type}.bam"
QC_PEAK = "PEAKS/${SCOMBO}/${sample}_peak_${type}.bed.gz"


def _qc_setup(out, tmp=False, extra=""):
    """_setup() with the directory TMP of the rules that write temporary files."""
    return _setup(out).replace("mkdir -p ", "mkdir -p TMP " if tmp else "mkdir -p ") + extra


def _qc_section(rule, name):
    """One section of a rule of peakqc.smk: what follows 'input:', 'output:', ..."""
    parts = re.split(r"^\s+(input|output|log|conda|container|threads|params|shell):", "\n" + rule, flags=re.M)
    found = dict(zip(parts[1::2], parts[2::2]))
    assert list(found)[-1] == "shell", list(found)
    return found[name]


def _qc_entries(rule, name):
    """The entries 'name = expression' of a section of a rule, in their order."""
    entries = []
    for line in _qc_section(rule, name).splitlines():
        line = line.strip().rstrip(",")
        if line:
            entries.append(tuple(line.split(" = ", 1)))
    assert entries and all(len(x) == 2 for x in entries), (name, entries)
    return entries


def _qc_path(expr):
    """A path of peakqc.smk in the notation of the Nextflow template:
    "QC/PEAKS/{combo}/{file}_"+PEAKQCTYPE+".bw" is QC/PEAKS/${SCOMBO}/${sample}_${type}.bw,
    PEAKENV of the Snakemake header is PEAKSENV."""
    text = expr.strip().replace('"+PEAKQCTYPE+"', "{type}").replace('"+PEAKENV+"', "\x00")
    assert re.fullmatch(r'"[^"+]+"', text), expr
    return _nf_path(text[1:-1]).replace("\x00", "${PEAKSENV}")


def _qc_expand(expr, samples):
    """The pattern of an expand() over 'samples' and the BAM type of the QC, in the
    notation of the Nextflow template."""
    found = re.fullmatch(r'expand\("([^"]+)", combo=combo, file=(\w+), type=PEAKQCTYPE\)', expr)
    assert found and found.group(2) == samples, expr
    return _nf_path(found.group(1))


def _qc_publish(*dirs):
    lines = [r'if \(filename\.startsWith\("%s"\)\)\s+filename\s+' % re.escape(x) for x in dirs + ("LOGS/${SCOMBO}/",)]
    return (r'publishDir "\$\{workflow\.workDir\}/\.\./" , mode: \'link\',\s+saveAs: \{filename ->\s+'
            + "else ".join(lines) + r"\}")


def _qc_text():
    return "\n".join(comment_remover(_read("peakqc.nf").splitlines()))


def _qc_workflow():
    return _qc_text().split("workflow PEAKQC{")[1]


def test_peakqc_rules_are_the_ones_of_this_file():
    """Guard for the tables of this section: every rule of peakqc.smk is compared."""
    assert sorted(_rules("peakqc.smk")) == sorted(QC_RULES) == sorted(QC_SCRIPTS)
    assert sorted(_processes("peakqc.nf")) == sorted(QC_RULES)
    assert sorted(QC_OUTPUTS) == sorted(set(QC_RULES) - {"PeakQC_multiqc"})
    # the order of the template is the order of the rules
    text = _read("peakqc.nf")
    assert [text.index(f"process {x}{{") for x in QC_RULES] == sorted(text.index(f"process {x}{{") for x in QC_RULES)


@pytest.mark.parametrize("name", QC_RULES)
def test_peakqc_scripts_are_the_shells_of_the_rules(name):
    out, tmp, extra, mapping = QC_SCRIPTS[name]
    shell = _smk_shell("peakqc.smk", name)
    # a rule with temporary files, and only such a rule, gets the directory TMP
    assert ("TMP" in shell) == tmp, name
    assert _nf_script("peakqc.nf", name) == _qc_setup(out, tmp, extra) + _translate(shell, mapping)


def test_peakqc_annotation_rules_share_their_shell():
    """One table of placeholders for the two HOMER rules: their shells are the same."""
    assert _smk_shell("peakqc.smk", "PeakQC_annotate") == _smk_shell("peakqc.smk", "PeakQC_annotate_consensus")
    assert _nf_script("peakqc.nf", "PeakQC_annotate") == _nf_script("peakqc.nf", "PeakQC_annotate_consensus")
    # a directory is removed on EXIT in exactly the rules whose trap is replaced: a
    # temporary one, and in the report rule the directory MultiQC reads
    for name in QC_RULES:
        traps = [x for x in (QC_TMPD_TRAP, QC_SCAN_TRAP) if x in QC_SCRIPTS[name][3]]
        assert _smk_shell("peakqc.smk", name).count("trap '") == len(traps), name
        assert (QC_SCAN_TRAP in traps) == (name == "PeakQC_multiqc"), name


@pytest.mark.parametrize("name", sorted(QC_OUTPUTS))
def test_peakqc_outputs_and_logs_are_the_ones_of_the_rule(name):
    key, emit, variables = QC_OUTPUTS[name]
    rule = _smk_rule("peakqc.smk", name)
    process = _nf_process("peakqc.nf", name)
    outputs = _qc_entries(rule, "output")
    if name == "PeakQC_tables":
        # the third table only with an annotation, an optional output of its own
        assert outputs.pop() == ("anno", '["QC/PEAKS/{combo}/annotation_mqc.tsv"] if PEAKQCANNO else []')
        anno = "QC/PEAKS/${SCOMBO}/annotation_mqc.tsv"
        assert f"def oa = meta.anno ? \"{anno}\" : ''" in process
        assert f'path "{anno}", optional: true, emit: anno' in process
        # {output} of the shell, in the order of the rule
        assert "def outs = [of, oc, om, oa].findAll{ entry -> entry }.join(' ')" in process
    assert [x[0] for x in outputs] == [x[0] for x in variables]
    paths = [_qc_path(x[1]) for x in outputs]
    for (_, var), path in zip(variables, paths):
        assert f'def {var} = "{path}"' in process, var
    assert f"tuple {key}, " + ", ".join(f'path("{x}")' for x in paths) + f", emit: {emit}" in process
    # a file of a sample keeps the path of the sample, a file of the run sits in the directory
    where = "PEAKS/${SCOMBO}/CONSENSUS/" if name == "PeakQC_annotate_consensus" else "QC/PEAKS/${SCOMBO}/"
    persample = key.startswith("val(sample)")
    for path in paths:
        assert path.startswith(where + ("${sample}" if persample else "")) and ("${sample}" in path) == persample, path
    log = _qc_path(_qc_section(rule, "log"))
    assert log.startswith("LOGS/${SCOMBO}/" + ("${sample}/" if persample else "") + "PEAKS/${PEAKSENV}/peakqc_"), log
    assert f'def ol = "{log}"' in process and f'path "{log}", emit: log' in process
    # published under the name they have in the task
    assert re.search(_qc_publish(where), process), process


@pytest.mark.parametrize("name", QC_RULES)
def test_peakqc_envs_and_threads_are_the_ones_of_the_rule(name):
    rule = _smk_rule("peakqc.smk", name)
    process = _nf_process("peakqc.nf", name)
    env = re.search(r'"(\w+)\.yaml"', _qc_section(rule, "conda")).group(1)
    assert (WORKFLOWS.parent / "envs" / f"{env}.yaml").is_file(), env
    assert f'conda "{env}.yaml"' in process
    assert f'container: "oras://jfallmann/monsda:{env}"' in rule
    assert f'container "oras://jfallmann/monsda:"+"{env}"' in process
    # MAXTHREAD of the Snakemake header is THREADS of header.nf
    threads = _qc_section(rule, "threads").strip()
    assert {"1": "cpus 1", "MAXTHREAD": "cpus THREADS"}[threads] in process, threads
    assert "\nTHREADS = get_always('MAXTHREAD')\n" in _read("header.nf")
    # the deepTools calls are the ones with threads
    assert (threads == "MAXTHREAD") == (env == "deeptools"), name


def test_peakqc_inputs_are_the_files_of_the_rules():
    """The files a rule reads, at the paths of the rule below the work directory of the
    task (peak_stage_links)."""
    rules = {x: _smk_rule("peakqc.smk", x) for x in QC_RULES}
    inputs = {x: dict(_qc_entries(rules[x], "input")) for x in QC_RULES}
    process = {x: _nf_process("peakqc.nf", x) for x in QC_RULES}
    # one sample: the filtered BAM of the QC type, with its index where the tool reads it
    for name, index in (("PeakQC_samtools", True), ("PeakQC_crosscorr", False), ("PeakQC_bigwig", True)):
        assert _qc_path(inputs[name]["bam"]) == QC_FILTERED, name
        assert sorted(inputs[name]) == (["bai", "bam"] if index else ["bam"]), name
        assert f'def ib = "{QC_FILTERED}"' in process[name], name
        links = "peak_stage_links([ib, ib+'.bai'], [bam, bai])" if index else "peak_stage_links([ib], bam)"
        assert f"def links = {links}" in process[name], name
        if index:
            assert _qc_path(inputs[name]["bai"]) == QC_FILTERED + ".bai", name
    # preseq reads the unique reads with their duplicates, whatever the type of the QC
    unique = "PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_sorted_unique.bam"
    assert _qc_path(inputs["PeakQC_preseq"]["bam"]) == unique and list(inputs["PeakQC_preseq"]) == ["bam"]
    assert f'def ib = "{unique}"' in process["PeakQC_preseq"]
    assert "def links = peak_stage_links([ib], bam)" in process["PeakQC_preseq"]
    assert "val(type)" not in process["PeakQC_preseq"]
    # all samples of the QC in one call
    for name in ("PeakQC_fingerprint", "PeakQC_correlation"):
        assert _qc_expand(inputs[name]["bams"], "PEAKQCSAMPLES") == QC_FILTERED, name
        assert _qc_expand(inputs[name]["bais"], "PEAKQCSAMPLES") == QC_FILTERED + ".bai", name
        assert f'def ib = meta.samples.collect{{ sample -> "{QC_FILTERED}" }}' in process[name], name
        assert ("def links = peak_stage_links(ib, bams)+peak_stage_links(ib.collect{ entry -> entry+'.bai' }, bais)"
                in process[name]), name
        assert "def fl = ib.join(' ')" in process[name] and "def labels = meta.labels.join(' ')" in process[name], name
    track = _qc_expand(inputs["PeakQC_profile"]["bw"], "PEAKQCSAMPLES")
    assert track == _qc_path(dict(_qc_entries(rules["PeakQC_bigwig"], "output"))["bw"])
    assert f'def iw = meta.samples.collect{{ sample -> "{track}" }}' in process["PeakQC_profile"]
    assert "def links = peak_stage_links(iw, bws)" in process["PeakQC_profile"]
    assert "def fl = iw.join(' ')" in process["PeakQC_profile"]
    # HOMER: the peak file of the sample or the consensus set, the unzipped genome
    assert _qc_path(inputs["PeakQC_annotate"]["pk"]) == QC_PEAK
    consensus = _qc_path(inputs["PeakQC_annotate_consensus"]["pk"])
    assert consensus == "PEAKS/${SCOMBO}/CONSENSUS/consensus_${type}.bed.gz"
    for name, peak in (("PeakQC_annotate", QC_PEAK), ("PeakQC_annotate_consensus", consensus)):
        assert inputs[name]["fa"] == "rules.UnzipGenome.output.fa", name
        assert "fa = lambda wildcards, input: os.path.abspath(str(input.fa))" in rules[name], name
        assert f'def pk = "{peak}"' in process[name] and "def links = peak_stage_links([pk], peak)" in process[name], name
        assert "path(peak, stageAs: 'peak/*'), path(fa), path(annotation, stageAs: 'annotation/*')" in process[name], name
        assert "def af = annotation.toString()" in process[name], name
    # the tables: BAM, peaks and annotation of every IP sample, in the order of the labels
    tables = inputs["PeakQC_tables"]
    assert _qc_expand(tables["bams"], "PEAKIPS") == QC_FILTERED and _qc_expand(tables["peaks"], "PEAKIPS") == QC_PEAK
    assert tables["homer"].endswith(" if PEAKQCANNO else []")
    homer = _qc_expand(tables["homer"][:-len(" if PEAKQCANNO else []")], "PEAKIPS")
    assert homer == _qc_path(dict(_qc_entries(rules["PeakQC_annotate"], "output"))["anno"])
    text = process["PeakQC_tables"]
    assert f'def ib = meta.samples.collect{{ sample -> "{QC_FILTERED}" }}' in text
    assert f'def pk = meta.samples.collect{{ sample -> "{QC_PEAK}" }}' in text
    assert f'def ih = meta.anno ? meta.samples.collect{{ sample -> "{homer}" }} : []' in text
    # and the summary of the peak calls, the table of PeakSummary
    assert list(tables) == ["bams", "peaks", "homer", "summary"]
    summary = _qc_path(tables["summary"])
    assert summary == _nf_path(dict(_qc_entries(_smk_rule("peaksummary.smk", "PeakSummary"), "output"))["tab"].strip('"'))
    assert f'def ps = "{summary}"' in text
    assert ("def links = peak_stage_links(ib, bams)+peak_stage_links(pk, peaks)+peak_stage_links(ih, homer)"
            "+peak_stage_links([ps], summary)") in text
    assert "def bl = ib.join(' ')" in text and "def pl = pk.join(' ')" in text and "def hl = ih.join(' ')" in text
    assert ("tuple val(type), val(meta), path(bams, stageAs: 'bams/?/*'), path(peaks, stageAs: 'peaks/?/*'), "
            "path(homer, stageAs: 'homer/?/*'), path(summary, stageAs: 'summary/*')") in text
    # {params.qctype} of the rule is the BAM type of the task
    assert "qctype = PEAKQCTYPE" in rules["PeakQC_tables"]
    workflow = _qc_workflow()
    assert ("PeakQC_tables(ipbams.join(ippeaks).join(homer).combine(summary.map{ table -> [table] }).map{ "
            "type, found, called, annotated, table ->") in workflow
    assert "tuple(type, [samples: ips, labels: iplabels, anno: qc.anno ? true : false], found, called, annotated, table)" in workflow


def test_peakqc_multiqc_reads_the_qc_files_of_the_run():
    """The rule links the inputs MultiQC has a use for into a directory of its own, a sample
    under its label, and runs MultiQC there. The task puts the QC files of the tasks of this
    run at the paths they have in the rules below its work directory and runs the shell of
    the rule on them: the lists of the rule are the lists of the script. Nothing but the
    report, its data and the log is published."""
    rule = _smk_rule("peakqc.smk", "PeakQC_multiqc")
    process = _nf_process("peakqc.nf", "PeakQC_multiqc")
    inputs = dict(_qc_entries(rule, "input"))
    assert list(inputs) == ["qc", "flagstat", "idxstats", "stats", "spp", "lc", "runqc", "peaks", "idr"]
    assert inputs["qc"] == "PEAKQCFILES"
    # the files of the samples of the QC, in the order of their labels
    persample = [("flagstat", "fs", "fl"), ("idxstats", "xs", "xl"), ("stats", "ss", "sl"), ("spp", "cs", "cl"), ("lc", "ls", "ll")]
    named = []
    for name, var, joined in persample:
        if name == "lc":
            found = re.fullmatch(r'expand\("([^"]+)", combo=combo, file=PEAKQCSAMPLES\)', inputs[name])
            assert found, inputs[name]
            path = _nf_path(found.group(1))
        else:
            path = _qc_expand(inputs[name], "PEAKQCSAMPLES")
        named.append(path[len("QC/PEAKS/${SCOMBO}/"):])
        assert f'def {var} = meta.qcsamples.collect{{ sample -> "{path}" }}' in process, name
        assert f"def {joined} = {var}.join(' ')" in process, name
    assert "labels = ' '.join(PEAKQCLABELS)," in rule and "iplabels = ' '.join(PEAKLABELS)" in rule
    assert "def labels = meta.labels.join(' ')" in process and "def iplabels = meta.iplabels.join(' ')" in process
    # the files of the run, two more with an annotation
    found = re.fullmatch(r'expand\("QC/PEAKS/\{combo\}/\{name\}", combo=combo, name=\[(.+)\] \+ \(\[(.+)\] if PEAKQCANNO else \[\]\)\)',
                         inputs["runqc"])
    assert found, inputs["runqc"]

    def listed(text):
        return [x.replace("'+PEAKQCTYPE+'", "${type}").strip("'") for x in text.split(", ")]

    def groovy(entries):
        return "[" + ", ".join(f'"{x}"' if "${" in x else f"'{x}'" for x in entries) + "]"

    always, withanno = listed(found.group(1)), listed(found.group(2))
    assert always == ["fingerprint_${type}.raw.txt", "fingerprint_${type}.qcmetrics.txt", "correlation_${type}.tab",
                      "frip_mqc.tsv", "peakcount_mqc.tsv", "peak_summary_mqc.tsv"]
    assert withanno == ["profile_${type}.tab", "annotation_mqc.tsv"]
    assert (f"def rs = ({groovy(always)} + (meta.anno ? {groovy(withanno)} : []))"
            '.collect{ name -> "QC/PEAKS/${SCOMBO}/${name}".toString() }') in process
    assert "def rl = rs.join(' ')" in process
    # a file the rule names that no task of the run wrote: Snakemake would not start the job
    assert ("def missing = (fs+xs+ss+cs+ls+rs).collect{ entry -> entry.toString() }"
            ".findAll{ entry -> !meta.files.contains(entry) }") in process
    assert 'throw new Exception("PeakQC_multiqc: no QC file "+missing)' in process
    assert _qc_expand(inputs["peaks"], "PEAKIPS") == QC_PEAK
    assert inputs["idr"] == 'expand("PEAKS/{combo}/IDR/idr_{type}_mqc.tsv", combo=combo, type=PEAKQCTYPE) if PEAKIDR else []'
    table = "PEAKS/${SCOMBO}/IDR/idr_${type}_mqc.tsv"
    assert f'tuple val(type), path("{table}"), emit: table' in _nf_process("peakidr.nf", "PeakIDRSummary")
    assert f'def idrs = meta.idr ? ["{table}"] : []' in process and "def il = idrs.join(' ')" in process
    assert f'def pk = meta.samples.collect{{ sample -> "{QC_PEAK}" }}' in process and "def pl = pk.join(' ')" in process
    # the report of MACS is looked for next to the peak file: x=${peaks[$i]%.bed.gz}_peaks.xls
    written = QC_PEAK[:-len(".bed.gz")] + "_peaks.xls"
    assert "x=${{peaks[$i]%.bed.gz}}_peaks.xls" in rule
    assert f'def xls = meta.reports.collect{{ sample -> "{written}" }}' in process
    assert ("def links = peak_stage_links(meta.files, qc)+peak_stage_links(idrs, idr)+peak_stage_links(xls, macs)"
            in process)
    assert ("tuple val(type), val(meta), path(qc, stageAs: 'qc/?/*'), path(idr, stageAs: 'idr/?/*'), "
            "path(macs, stageAs: 'macs/?/*')") in process
    # the report, as the rule names it; MULTI must not rename it (-n after the option)
    assert _qc_entries(rule, "output") == [("html", 'report("QC/Multi/PEAKS/{combo}/multiqc_report.html", category="QC")')]
    html = "QC/Multi/PEAKS/${SCOMBO}/multiqc_report.html"
    log = _qc_path(_qc_section(rule, "log"))
    assert log == "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakqc_multiqc.log"
    assert f'def oh = "{html}"' in process and f'path "{html}", emit: html' in process
    assert f'def ol = "{log}"' in process and f'path "{log}", emit: log' in process
    # MultiQC reads a directory made for the run and removed afterwards; besides the report
    # the shell writes its data (-z) and nothing else that is kept
    shell = _smk_shell("peakqc.smk", "PeakQC_multiqc")
    assert 'SCAN=$(mktemp -d -p "$TOP/TMP" peakqc_multiqc.XXXXXX); trap \'rm -rf "$SCAN"\' EXIT' in shell
    assert 'cd "$SCAN" && multiqc -f {params.mpara} ' in shell
    assert ' -z -o "$OUT" . ' in shell and '"data_dir_name: multiqc_data"' in shell
    assert "cp -f" not in shell
    assert 'path "QC/Multi/PEAKS/${SCOMBO}/multiqc_data.zip", optional: true, emit: data' in process
    assert re.findall(r"emit: (\w+)", process) == ["html", "data", "log"]
    assert "def top" not in process and "workflow.workDir" not in process.split("script:")[1]
    assert re.search(_qc_publish("QC/Multi/PEAKS/${SCOMBO}/"), process), process
    # the QC files: every one of the run at the path it has below the work directory of the
    # task that wrote it, which is the path of its rule
    text = _qc_text()
    path = text.split("def peak_qc_task_path(found){")[1].split("\n}")[0]
    assert "def below = workflow.workDir.relativize(found)" in path
    assert "return below.subpath(2, below.getNameCount()).toString()" in path and "throw new Exception(" in path
    report = text.split("def peak_qc_report_inputs(qc, ips, iplabels, qcfiles, idrtables, macs){")[1].split("\n}")[0]
    assert "[peak_qc_task_path(entry), entry]" in report and ".toSorted{ a, b -> a[0] <=> b[0] }" in report
    assert "idrtables.filter{ type, table -> type == qc.type }" in report
    assert "macs.filter{ sample, type, written -> type == qc.type }" in report
    assert "entry.getName().endsWith('_peaks.xls')" in report
    assert ("def meta = [files: files.collect{ entry -> entry[0] }, qcsamples: qc.samples, labels: qc.labels, "
            "samples: ips, iplabels: iplabels, reports: xls.collect{ entry -> entry[0] }, idr: idr ? true : false, "
            "anno: qc.anno ? true : false, opts: qc.run.MULTI ?: '']") in report
    # what the script reads of it, and nothing it would have to look up
    assert sorted(set(re.findall(r"\bmeta\.(\w+)", process))) == [
        "anno", "files", "idr", "iplabels", "labels", "opts", "qcsamples", "reports", "samples"]
    assert "get_always" not in process and "peak_run_meta" not in process
    # the files the rule waits for are the outputs of the processes the report waits for
    workflow = _qc_workflow()
    assert ("qcfiles = PeakQC_samtools.out.qc.mix(PeakQC_preseq.out.qc, PeakQC_crosscorr.out.qc, PeakQC_bigwig.out.qc, "
            "PeakQC_fingerprint.out.qc, PeakQC_correlation.out.qc, annofiles, PeakQC_tables.out.qc, "
            "PeakQC_tables.out.anno)") in workflow
    assert "annofiles = PeakQC_profile.out.qc.mix(PeakQC_annotate.out.qc)" in workflow
    assert "PeakQC_multiqc(peak_qc_report_inputs(qc, ips, iplabels, qcfiles, idrtables, macs))" in workflow
    smk = _read("peakqc.smk")
    files = smk.split("PEAKQCFILES = (")[1].split("rule PeakQC_multiqc:")[0]
    waited = set()
    for pattern, names, values in re.findall(r'expand\("QC/PEAKS/\{combo\}/([^"]+)", combo=combo[^\n]*?(ext|table)=\[([^\]]+)\]\)', files):
        for value in re.findall(r"'([^']+)'", values):
            waited.add(_nf_path(pattern.replace("{" + names + "}", value)))
    waited |= {_nf_path(x) for x in re.findall(r'expand\("QC/PEAKS/\{combo\}/([^"]+)", combo=combo(?:, file=\w+)?(?:, type=PEAKQCTYPE)?\)', files)}
    written = set()
    for name in set(QC_OUTPUTS) - {"PeakQC_annotate_consensus"}:
        written |= {_qc_path(x[1])[len("QC/PEAKS/${SCOMBO}/"):] for x in _qc_entries(_smk_rule("peakqc.smk", name), "output")
                    if not x[1].startswith("[")}
    written.add("annotation_mqc.tsv")
    # the rule does not wait for the plot of the cross-correlation, the report does not read it
    assert written - waited == {"${sample}_${type}.spp.pdf"}, (written - waited, waited - written)
    assert waited - written == set()
    # and the files the report rule names for MultiQC are among them
    assert set(named + always + withanno) <= waited, set(named + always + withanno) - waited
    # the annotated consensus sets are a target of the run and no file of that directory
    assert 'expand("PEAKS/{combo}/CONSENSUS/consensus_{type}.annotatePeaks.txt", combo=combo, type=PEAKQCTYPES)' in files


def test_peakqc_settings_come_from_params_py():
    """BAM type, samples, labels, annotation, read layouts and tool options of the QC:
    Snakemake asks MONSDA.Params when the sub-workflow starts and in the rules, Nextflow
    gets the answers of the same functions as the parameter PEAKQCMETA (nf_peak_qc). What
    a task needs is its input meta: with -resume a changed option runs it again."""
    smk = _read("peakqc.smk")
    source = "".join(inspect.getsource(mw.nf_peak_qc).split())

    def same(snakemake, python):
        assert snakemake in smk, snakemake
        assert "".join(python.split()) in source, python

    same("PEAKQCTYPE = 'sorted_unique_dedup' if rundedup else 'sorted_unique'",
         'qctype = "sorted_unique_dedup" if rundedup else "sorted_unique"')
    same("PEAKQCSAMPLES = sorted(set(PEAKIPS) | set(get_peak_controls(config, PEAKPOOL, PEAKCONTROLPOOL)))",
         "qcsamples = sorted(set(ips) | set(mp.get_peak_controls(config, samples, pool)))")
    same("PEAKQCLABELS = peak_labels(PEAKQCSAMPLES)", "labels = mp.peak_labels(qcsamples)")
    same("PEAKQCANNO = ANNOTATION if ANNOTATION and isinstance(ANNOTATION, str) else None",
         "anno = (os.path.abspath(annotation) if annotation and isinstance(annotation, str) else None)")
    same(r"PEAKQCANNOFMT = '-gff3' if PEAKQCANNO and re.search(r'\.gff3?(\.gz)?$', PEAKQCANNO, flags=re.IGNORECASE) else '-gtf'",
         r'"-gff3" if re.search(r"\.gff3?(\.gz)?$", anno, flags=re.IGNORECASE) else "-gtf"')
    same("PEAKQCEXTEND = '--extendReads' if peak_all_paired(PEAKQCSAMPLES, config, PEAKENV, PEAKCONTROLPOOL) else ''",
         '"--extendReads" if mp.peak_all_paired(qcsamples, config, toolenv, pool) else ""')
    # options of the calls for all samples
    for key, name in (("FINGERPRINT", "fpara"), ("CORRELATION", "cpara"), ("CORRPLOT", "ppara"), ("PROFILE", "ppara"),
                      ("MULTI", "mpara")):
        assert f"{name} = peak_qc_run_option(PEAKQCSAMPLES, config, PEAKENV, '{key}')" in smk, key
    assert mw.NF_PEAKQC_RUN_OPTIONS == ("FINGERPRINT", "CORRELATION", "CORRPLOT", "MULTI")
    same("peak_qc_run_option(PEAKQCSAMPLES, config, PEAKENV, 'MULTI')",
         "(key, mp.peak_qc_run_option(qcsamples, config, toolenv, key)) for key in NF_PEAKQC_RUN_OPTIONS")
    same("ppara = peak_qc_run_option(PEAKQCSAMPLES, config, PEAKENV, 'PROFILE')",
         'run["PROFILE"] = mp.peak_qc_run_option(qcsamples, config, toolenv, "PROFILE")')
    # ANNOTATE of the consensus set: all IP samples have to agree, not the controls
    same("apara = peak_qc_run_option(PEAKIPS, config, PEAKENV, 'ANNOTATE')",
         'run["ANNOTATE"] = mp.peak_qc_run_option(ips, config, toolenv, "ANNOTATE")')
    # options and read layout of one sample
    same("paired = lambda wildcards: '-P' if peak_sequencing(wildcards.file, config, PEAKENV, PEAKCONTROLPOOL) == 'paired' else ''",
         'if mp.peak_sequencing(sample, config, toolenv, pool) == "paired": entry["paired"] = True')
    same("pext = lambda wildcards: '--extendReads' if peak_sequencing(wildcards.file, config, PEAKENV, PEAKCONTROLPOOL) == 'paired' else ''",
         "for sample in qcsamples:")
    for key, name in (("PRESEQ", "ppara"), ("CROSSCORR", "cpara"), ("ANNOTATE", "apara")):
        assert f"{name} = lambda wildcards: peak_qc_option(wildcards.file, config, PEAKENV, '{key}')" in smk, key
    assert mw.NF_PEAKQC_SAMPLE_OPTIONS == ("PRESEQ", "CROSSCORR")
    assert "".join("for key in NF_PEAKQC_SAMPLE_OPTIONS: entry[key] = mp.peak_qc_option(sample, config, toolenv, key)".split()) in source
    assert "".join('if anno and sample in ips: entry["ANNOTATE"] = mp.peak_qc_option(sample, config, toolenv, "ANNOTATE")'.split()) in source
    # PEAKPOOL, PEAKCONTROLPOOL, PEAKIPS, rundedup and ANNOTATION of the Snakemake side
    fetch = "".join(inspect.getsource(mw.nf_fetch_params).split())
    assert ("qcmeta=nf_peak_qc(pairsamples,mp.samplecond(PEAKSAMPLES,config),config,PEAKSENV,controlpool,rundedup,"
            "ANNOTATION,)") in fetch
    # the annotation of the run: PEAKS.ANNOTATION, else GTF of the sample settings, GFF if
    # there is no GTF, in both engines
    assert "    if ANNOPEAK and ANNOPEAK != '':\n        ANNOTATION = ANNOPEAK\n    else:\n" in _read("header.smk")
    assert "ifANNOPEAK:ANNOTATION=ANNOPEAKelse:" in fetch
    assert 'ANNOTATION=(ANNO.get("GTF")if"GTF"inANNOandANNO.get("GTF")!=""elseANNO.get("GFF"))' in fetch
    assert "ANNOTATION = ANNO.get('GTF') if 'GTF' in ANNO and ANNO.get('GTF') != '' else ANNO.get('GFF')" in _read("header.smk")

    # in the template: nothing of it is worked out again, no option or config key is read
    text = _qc_text()
    for name in ("sample_params", "condparams", "SEQUENCING", "PEAKPAIRED", "replaceAll", "gff", "RUNDEDUP"):
        assert name not in text, name
    assert not re.search(r"\bsample_meta\(", text)
    assert re.findall(r"get_always\(([^)]*)\)", text) == []
    assert sorted(set(re.findall(r"peak_run_meta\('(\w+)'\)", text))) == ["PEAKCONSENSUS", "PEAKQCMETA"]
    known = text.split("def peak_qc_meta(){")[1].split("\n}")[0]
    assert "def known = peak_run_meta('PEAKQCMETA')" in known
    assert ("return [type: known.type, samples: known.samples as List, labels: known.labels as List, "
            "extend: known.extend ?: '',") in known
    persample = text.split("def peak_qc_sample_meta(qc, sample, key = null){")[1].split("\n}")[0]
    assert "def known = qc.sample[sample.toString()] ?: [:]" in persample
    assert "return [paired: known.paired ? true : false, opts: key ? (known[key] ?: '') : '']" in persample
    # what the script of a process reads of its input meta, and nothing else
    used = {
        "PeakQC_samtools": [],
        "PeakQC_preseq": ["opts", "paired"],
        "PeakQC_crosscorr": ["opts"],
        "PeakQC_bigwig": ["paired"],
        "PeakQC_fingerprint": ["extend", "labels", "opts", "samples"],
        "PeakQC_correlation": ["labels", "opts", "plot", "samples"],
        "PeakQC_profile": ["anno", "labels", "opts", "samples"],
        "PeakQC_annotate": ["annofmt", "opts"],
        "PeakQC_annotate_consensus": ["annofmt", "opts"],
        "PeakQC_tables": ["anno", "labels", "samples"],
        "PeakQC_multiqc": ["anno", "files", "idr", "iplabels", "labels", "opts", "qcsamples", "reports", "samples"],
    }
    for name in QC_RULES:
        process = _nf_process("peakqc.nf", name)
        assert sorted(set(re.findall(r"\bmeta\.(\w+)", process))) == used[name], name
        assert ("val(meta)" in process) == bool(used[name]), name
        for lookup in ("peak_run_meta", "peak_qc_meta", "peak_qc_sample_meta", "get_always"):
            assert lookup not in process, (name, lookup)
        assert not re.search(r"\bqc\.(?!yaml)", process), name
    assert "def paired = meta.paired ? '-P' : ''" in _nf_process("peakqc.nf", "PeakQC_preseq")
    assert "def extend = meta.paired ? '--extendReads' : ''" in _nf_process("peakqc.nf", "PeakQC_bigwig")
    assert "def extend = meta.extend ?: ''" in _nf_process("peakqc.nf", "PeakQC_fingerprint")
    assert "def fmt = meta.annofmt" in _nf_process("peakqc.nf", "PeakQC_annotate")
    assert "def anno = meta.anno" in _nf_process("peakqc.nf", "PeakQC_profile")
    # the workflow hands every process the values of its rule
    workflow = _qc_workflow()
    for line in (
        "tuple(sample, peak_qc_sample_meta(qc, sample, 'PRESEQ'), bam)",
        "tuple(sample, type, peak_qc_sample_meta(qc, sample, 'CROSSCORR'), bam)",
        "tuple(sample, type, peak_qc_sample_meta(qc, sample), bam, bai)",
        "[samples: qc.samples, labels: qc.labels, extend: qc.extend, opts: qc.run.FINGERPRINT ?: '']",
        "[samples: qc.samples, labels: qc.labels, opts: qc.run.CORRELATION ?: '', plot: qc.run.CORRPLOT ?: '']",
        "[samples: qc.samples, labels: qc.labels, anno: qc.anno, opts: qc.run.PROFILE ?: '']",
        "[annofmt: qc.annofmt, opts: peak_qc_sample_meta(qc, sample, 'ANNOTATE').opts]",
        "[annofmt: qc.annofmt, opts: qc.run.ANNOTATE ?: '']",
        "[samples: ips, labels: iplabels, anno: qc.anno ? true : false]",
    ):
        assert workflow.count(line) == 1, line


def test_peakqc_samples_are_the_ones_of_snakemake():
    """The rules per sample run for the IP samples and their controls (PEAKQCSAMPLES), the
    annotation and the tables for the IP samples (PEAKIPS, PEAKLABELS of the consensus
    set), all on the BAM type of the QC; preseq on sorted_unique."""
    smk = _read("peakqc.smk")
    files = smk.split("PEAKQCFILES = (")[1].split("rule PeakQC_multiqc:")[0]
    assert ("file=PEAKQCSAMPLES, type=PEAKQCTYPE, ext=['flagstat', 'idxstats', 'stats', 'spp.out', 'bw'])" in files)
    assert 'expand("QC/PEAKS/{combo}/{file}.lc_extrap.txt", combo=combo, file=PEAKQCSAMPLES)' in files
    assert ('expand("QC/PEAKS/{combo}/{file}_peak_{type}.annotatePeaks.txt", combo=combo, file=PEAKIPS, type=PEAKQCTYPE)'
            in files)
    assert "labels = ' '.join(PEAKLABELS)" in _smk_rule("peakqc.smk", "PeakQC_tables")
    for name in ("PeakQC_fingerprint", "PeakQC_correlation", "PeakQC_profile"):
        assert "labels = ' '.join(PEAKQCLABELS)" in _smk_rule("peakqc.smk", name), name
    workflow = _qc_workflow()
    assert "qc = peak_qc_meta()" in workflow
    assert "ips = peak_run_meta('PEAKCONSENSUS').samples as List" in workflow
    assert "iplabels = peak_run_meta('PEAKCONSENSUS').labels as List" in workflow
    assert "PEAKIPS = sorted(set(samplecond(PEAKSAMPLES, config)))" in _read("peakconsensus.smk")
    assert "PEAKLABELS = peak_labels(PEAKIPS)" in _read("peakconsensus.smk")
    assert "bams = peak_qc_bams(filtered, qc.samples, qc.type)" in workflow
    assert "PeakQC_samtools(bams)" in workflow
    assert "PeakQC_preseq(peak_qc_bams(filtered, qc.samples, 'sorted_unique').map{" in workflow
    assert "PeakQC_crosscorr(bams.map{" in workflow and "PeakQC_bigwig(bams.map{" in workflow
    # one call for all samples: the files in the order of the labels, a missing one stops the run
    assert ("allbams = peak_files_by_type(qctype, bams.map{ sample, type, bam, bai -> tuple(type, sample, [bam, bai]) }, "
            "qc.samples, 'PEAKQC BAMs')") in workflow
    assert "PeakQC_fingerprint(allbams.map{" in workflow and "PeakQC_correlation(allbams.map{" in workflow
    assert ("PeakQC_profile(peak_files_by_type(qctype, PeakQC_bigwig.out.qc.map{ sample, type, bw -> tuple(type, sample, bw) }, "
            "qc.samples, 'PEAKQC signal tracks').map{") in workflow
    assert ("ipbams = peak_files_by_type(qctype, peak_qc_bams(filtered, ips, qc.type).map{ sample, type, bam, bai -> "
            "tuple(type, sample, bam) }, ips, 'PEAKQC BAMs of the tables')") in workflow
    assert ("ippeaks = peak_files_by_type(qctype, peaks.filter{ sample, type, peak -> type == qc.type }.map{ sample, type, peak -> "
            "tuple(type, sample, peak) }, ips, 'PEAKQC peaks of the tables')") in workflow
    assert ("homer = peak_files_by_type(qctype, PeakQC_annotate.out.qc.map{ sample, type, anno -> tuple(type, sample, anno) }, "
            "ips, 'PEAKQC annotation of the tables')") in workflow
    assert "PeakQC_annotate(peaks.filter{ sample, type, peak -> type == qc.type }.combine(genome).map{" in workflow
    # the consensus set of every BAM type of the run is annotated, PEAKQCTYPES
    assert ("PEAKQCTYPES = ['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup'] if rundedup else "
            "['sorted', 'sorted_unique']") in smk
    assert "PeakQC_annotate_consensus(consensus.combine(genome).map{ type, bed, saf, gtf, tab, fa ->" in workflow
    text = _qc_text()
    bams = text.split("def peak_qc_bams(filtered, samples, type){")[1].split("\n}")[0]
    assert ("return filtered.filter{ sample, bamtype, bam, bai -> bamtype == type && wanted.contains(sample.toString()) }"
            in bams)
    # a control of the pool that no IP of the run uses is a sample of the QC in Snakemake
    # (get_peak_controls reads the pool): its BAMs are filtered for the QC, the BAM type of
    # the QC and the one preseq reads
    source = "".join(inspect.getsource(mw.nf_peak_qc).split())
    assert "called=set(ips)|{mp.resolve_peak_control(x,config,pool)forxinips}" in source
    assert 'meta["filteronly"]=[xforxinqcsamplesifxnotincalled]' in source
    fetch = "".join(inspect.getsource(mw.nf_fetch_params).split())
    assert 'NF_PEAKTYPES_DEDUPifrundedupelseNF_PEAKTYPES,qcmeta["filteronly"]ifqcmetaelse(),' in fetch
    assert "for sample in others:\n        add(sample)" in inspect.getsource(mw.nf_peak_bams)
    inputs = text.split("def peak_qc_filter_inputs(){")[1].split("\n}")[0]
    assert "if (!PEAKCHIPQC){\n        return Channel.empty()\n    }" in inputs
    assert "return peak_filter_inputs(qc.filteronly, [qc.type, 'sorted_unique'].unique())" in inputs


def test_chipqc_is_opt_in_in_both_engines():
    """PEAKS.CHIPQC switches the QC on. In Snakemake the rules are below 'if PEAKCHIPQC:'
    and their files are targets of themall only then; Nextflow sets the parameters
    PEAKCHIPQC and PEAKQCMETA only then and calls the workflow PEAKQC only with them."""
    smk = _read("peakqc.smk")
    assert smk.count("\nif PEAKCHIPQC:\n") == 1
    assert smk.index("\nif PEAKCHIPQC:\n") < min(smk.index(f"rule {x}:") for x in QC_RULES)
    assert not re.search(r"^rule ", smk, flags=re.M)
    assert "if not mp.peak_chipqc(config):\n        return None" in inspect.getsource(mw.nf_peak_qc)
    fetch = inspect.getsource(mw.nf_fetch_params)
    assert ('            if qcmeta is not None:\n'
            '                retconf["PEAKCHIPQC"] = "enabled"\n'
            '                retconf["PEAKQCMETA"] = shlex.quote(json.dumps(qcmeta))\n') in fetch
    assert fetch.count('"PEAKCHIPQC"') == 1 and fetch.count('"PEAKQCMETA"') == 1
    for tool in TOOLS:
        smkmacs = _read(f"{tool}.smk")
        assert "PEAKCHIPQC = peak_chipqc(config)" in smkmacs, tool
        assert smkmacs.count("lambda wildcards: PEAKQCTARGETS if PEAKCHIPQC else []") == 4, tool
        macs = _read(f"{tool}.nf")
        assert "\nPEAKCHIPQC = get_always('PEAKCHIPQC') ?: null\n" in macs, tool
        assert (
            "    if (PEAKCHIPQC){\n"
            "        PEAKQC(FilterPeakBam.out.bam, FindPeaks.out.peak, FindPeaks.out.macs, PeakConsensus.out.consensus, "
            "PEAKIDR ? PeakIDRSummary.out.table : Channel.empty(), PeakSummary.out.tab, UnzipGenome.out.unzipped)\n"
            "    }\n") in macs, tool
        assert macs.count("PEAKQC(") == 1 and "PeakQC_" not in macs, tool
    # the parameter of the QC is no global of a template: MONSDA would write params.g<name>
    # for it everywhere, see nf_paramize
    assert "PEAKQCMETA" not in re.findall(r"^(\w+) = ", _read("macs3.nf") + _read("header.nf"), flags=re.M)
    workflow = _qc_text().split("workflow PEAKQC{")[1]
    assert re.search(r"take:\s+filtered\s+peaks\s+macs\s+consensus\s+idrtables\s+summary\s+genome\s+main:", workflow)
    assert "emit:\n    report = PeakQC_multiqc.out.html" in workflow


def test_peakqc_profile_and_annotation_need_an_annotation():
    """Without annotation Snakemake has no rule for the profile and for HOMER, the tables
    get no HOMER files and write no third table. Nextflow calls the three processes only
    with qc.anno, which nf_peak_qc sets only for a run with annotation."""
    smk = _read("peakqc.smk")
    annotated = smk.split("\n    if PEAKQCANNO:\n")[1].split("\n    rule PeakQC_tables:")[0]
    assert sorted(re.findall(r"^        rule (\w+):", annotated, flags=re.M)) == [
        "PeakQC_annotate", "PeakQC_annotate_consensus", "PeakQC_profile"]
    assert len(re.findall(r"^    rule (\w+):", smk, flags=re.M)) == len(QC_RULES) - 3
    source = inspect.getsource(mw.nf_peak_qc)
    assert '    if anno:\n        meta["anno"] = anno\n        meta["annofmt"] = (' in source
    assert "PEAKQC: no annotation, the profile over genes and the annotation of " in source
    assert "log.warning('PEAKQC: no annotation, the profile over genes and the annotation of the peaks are left out')" in smk
    workflow = _qc_workflow()
    block = workflow.split("    if (qc.anno){\n")[1]
    with_anno, without = block.split("    } else {\n")
    without = without.split("\n    }\n")[0]
    assert "annotation = file(qc.anno, checkIfExists: true)" in with_anno
    for name in ("PeakQC_profile(", "PeakQC_annotate(", "PeakQC_annotate_consensus("):
        assert workflow.count(name) == 1 and with_anno.count(name) == 1, name
    assert "homer = Channel.fromList(qctype).map{ type -> tuple(type, []) }" in without
    assert "annofiles = Channel.empty()" in without
    assert ("PeakQC_tables(ipbams.join(ippeaks).join(homer).combine(summary.map{ table -> [table] }).map{ "
            "type, found, called, annotated, table ->") in workflow.split("    } else {\n")[1]


# --------------------------------------------------------------------------- #
# PeakSummary: the rule of peaksummary.smk
# --------------------------------------------------------------------------- #

SUMMARY_MAP = [
    QC_TMPD_TRAP,
    ("{params.bins}", "${BINS}"),
    ("{params.samples}", "${samples}"),
    ("{params.controls}", "${controllist}"),
    ("{params.types}", "${types}"),
    ("{params.formats}", "${formats}"),
    ("{params.bamdir}", "${bamdir}"),
    ("{input.bams}", "${bl}"),
    ("{input.peaks}", "${pl}"),
    ("{output.tab}", "${ot}"),
    ("{log}", "${ol}"),
]

SUMMARY_BAM = "PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_${type}.bam"


def test_peaksummary_script_is_the_shell_of_the_rule():
    shell = _smk_shell("peaksummary.smk", "PeakSummary")
    assert "mktemp -d -p TMP peaksummary.XXXXXX" in shell and shell.count("trap '") == 1
    assert _nf_script("peaksummary.nf", "PeakSummary") == _qc_setup("ot", True) + _translate(shell, SUMMARY_MAP)


def test_peaksummary_paths_are_the_ones_of_the_rule():
    """Filtered BAMs of the IP samples and of their controls with the indices, and the peak
    files, at the paths of the rule below the work directory of the task; table and log of
    the rule, published under their names."""
    rule = _smk_rule("peaksummary.smk", "PeakSummary")
    process = _nf_process("peaksummary.nf", "PeakSummary")
    inputs = dict(_qc_entries(rule, "input"))
    assert list(inputs) == ["bams", "bais", "controls", "controlbais", "peaks"]

    def pattern(expr, samples):
        found = re.fullmatch(r'expand\("([^"]+)", combo=combo, file=(.+), type=PEAKSUMMARYTYPES\)', expr)
        assert found and found.group(2) == samples, expr
        return _nf_path(found.group(1))

    once = "sorted(set(PEAKSUMMARYCONTROLS) - {'-'})"
    assert pattern(inputs["bams"], "PEAKIPS") == SUMMARY_BAM == QC_FILTERED
    assert pattern(inputs["bais"], "PEAKIPS") == SUMMARY_BAM + ".bai"
    assert pattern(inputs["controls"], once) == SUMMARY_BAM
    assert pattern(inputs["controlbais"], once) == SUMMARY_BAM + ".bai"
    assert pattern(inputs["peaks"], "PEAKIPS") == QC_PEAK
    # params.bamdir of the rule, PEAKFILTERDIR of peakfilter.smk
    assert "bamdir = PEAKFILTERDIR" in rule
    assert 'PEAKFILTERDIR = "PEAKS/"+combo+"/FILTERED"' in _read("peakfilter.smk")
    assert 'def bamdir = "PEAKS/${SCOMBO}/FILTERED"' in process
    bam = SUMMARY_BAM.replace("PEAKS/${SCOMBO}/FILTERED", "${bamdir}")
    # expand(): sample by sample, the BAM types of a sample in their order
    each = '.collectMany{ sample -> meta.types.collect{ type -> "%s" } }'
    assert "def ib = meta.samples" + each % bam in process
    assert "def pk = meta.samples" + each % QC_PEAK in process
    assert "def cb = meta.controlbams" + each % bam in process
    assert ("def links = peak_stage_links(ib, bams)+peak_stage_links(ib.collect{ entry -> entry+'.bai' }, bais)"
            "+peak_stage_links(cb, controls)+peak_stage_links(cb.collect{ entry -> entry+'.bai' }, controlbais)"
            "+peak_stage_links(pk, peaks)") in process
    assert ("tuple val(meta), path(bams, stageAs: 'bams/?/*'), path(bais, stageAs: 'bais/?/*'), "
            "path(controls, stageAs: 'controls/?/*'), path(controlbais, stageAs: 'controlbais/?/*'), "
            "path(peaks, stageAs: 'peaks/?/*')") in process
    assert "def bl = ib.join(' ')" in process and "def pl = pk.join(' ')" in process
    # params of the rule
    for name, value, groovy in (("samples", "' '.join(PEAKIPS)", "def samples = meta.samples.join(' ')"),
                                ("controls", "' '.join(PEAKSUMMARYCONTROLS)", "def controllist = meta.controls.join(' ')"),
                                ("types", "' '.join(PEAKSUMMARYTYPES)", "def types = meta.types.join(' ')"),
                                ("formats", "' '.join(PEAKSUMMARYFORMATS)", "def formats = meta.formats.join(' ')")):
        assert f"{name} = {value}" in rule, name
        assert groovy in process, name
    assert sorted(set(re.findall(r"\bmeta\.(\w+)", process))) == ["controlbams", "controls", "formats", "samples",
                                                                  "types"]
    # table and log
    assert _qc_entries(rule, "output") == [("tab", '"PEAKS/{combo}/peak_summary.tsv"')]
    table = "PEAKS/${SCOMBO}/peak_summary.tsv"
    log = _qc_path(_qc_section(rule, "log"))
    assert log == "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peaksummary.log"
    assert f'def ot = "{table}"' in process and f'path "{table}", emit: tab' in process
    assert f'def ol = "{log}"' in process and f'path "{log}", emit: log' in process
    assert re.search(r'publishDir "\$\{workflow\.workDir\}/\.\./" , mode: \'link\',\s+saveAs: \{filename ->\s+'
                     r'if \(filename == "%s"\)\s+filename\s+else if \(filename\.startsWith\("LOGS/\$\{SCOMBO\}/"\)\)\s+filename\s+\}'
                     % re.escape(table), process), process
    assert 'conda:  "base.yaml"' in rule and 'conda "base.yaml"' in process
    assert 'container: "oras://jfallmann/monsda:base"' in rule and 'container "oras://jfallmann/monsda:"+"base"' in process
    assert "threads: 1" in rule and "cpus 1" in process


def test_peaksummary_settings_come_from_params_py():
    """The IP samples, the control FindPeaks gets for each of them, the BAM types and the
    format MACS reads each call in (reads are counted for BAM, fragments for BAMPE):
    Snakemake asks MONSDA.Params when the sub-workflow starts, Nextflow gets the answers of
    the same functions as the parameter PEAKSUMMARY (nf_peak_summary). They are an input
    of the task."""
    smk = _read("peaksummary.smk")
    assert ("PEAKSUMMARYTYPES = ['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup'] if rundedup else "
            "['sorted', 'sorted_unique']") in smk
    assert "PEAKSUMMARYCONTROLS = peak_summary_controls(PEAKIPS, config, PEAKCONTROLPOOL)" in smk
    assert ("PEAKSUMMARYFORMATS = peak_summary_formats(PEAKIPS, PEAKSUMMARYTYPES, config, PEAKENV, PEAKCONTROLPOOL)"
            in smk)
    assert "PEAKIPS = sorted(set(samplecond(PEAKSAMPLES, config)))" in _read("peakconsensus.smk")
    assert mw.NF_PEAKTYPES == ("sorted", "sorted_unique")
    assert mw.NF_PEAKTYPES_DEDUP == ("sorted", "sorted_unique", "sorted_dedup", "sorted_unique_dedup")
    source = inspect.getsource(mw.nf_peak_summary)
    assert "samples = sorted(set(ips))" in source
    assert "controls = mp.peak_summary_controls(samples, config, pool)" in source
    assert 'controlbams=sorted(set(controls) - {"-"}),' in source and "types=list(types)," in source
    assert "formats=mp.peak_summary_formats(samples,list(types),config,toolenv,pool)," in "".join(source.split())
    # the function FindPeaks asks for the format of a call, in both engines
    assert "peak_bam_format(x, bamtype, config, tool, pool)" in inspect.getsource(mw.mp.peak_summary_formats)
    fetch = "".join(inspect.getsource(mw.nf_fetch_params).split())
    assert ('retconf["PEAKSUMMARY"]=shlex.quote(json.dumps(nf_peak_summary(mp.samplecond(PEAKSAMPLES,config),config,'
            "PEAKSENV,controlpool,NF_PEAKTYPES_DEDUPifrundedupelseNF_PEAKTYPES,)))") in fetch
    assert fetch.count('"PEAKSUMMARY"') == 1
    # nothing of it is worked out again in Groovy: no option or config key is read
    text = "\n".join(comment_remover(_read("peaksummary.nf").splitlines()))
    for name in ("get_always", "sample_params", "condparams", "COMPARABLE", "RUNDEDUP", "replaceAll"):
        assert name not in text, name
    assert set(re.findall(r"peak_run_meta\('(\w+)'\)", text)) == {"PEAKSUMMARY"}
    known = text.split("def peak_summary_meta(){")[1].split("\n}")[0]
    assert ("return [samples: known.samples as List, controls: known.controls as List, "
            "controlbams: known.controlbams as List, types: known.types as List, formats: known.formats as List]") in known
    # the files of the task in the order of the rule, and no task on fewer files
    inputs = text.split("def peak_summary_inputs(filtered, peaks){")[1].split("\n}")[0]
    assert "def ipkeys = meta.samples.collectMany{ sample -> meta.types.collect{ type -> sample+' '+type } }" in inputs
    assert "def ctlkeys = meta.controlbams.collectMany{ sample -> meta.types.collect{ type -> sample+' '+type } }" in inputs
    assert ".toList()" in inputs and "peak_summary_pick(bypeak, ipkeys, 'peak file')" in inputs
    pick = text.split("def peak_summary_pick(found, names, what){")[1].split("\n}")[0]
    assert "throw new Exception(" in pick and "return names.collect{ name -> found[name] }" in pick


def test_peak_summary_parameter_of_a_run(monkeypatch):
    """nf_peak_summary: every IP once and sorted, its control at the same position ('-'
    without one) as MONSDA.Params names it, every control BAM once, and the MACS format of
    every call (sample by sample, BAM type by BAM type) as peak_bam_format gives it."""
    calls = []

    def controls(samples, config, pool):
        calls.append((list(samples), pool))
        return ["A/in1", "-", "A/in1", "B/in2"]

    def bam_format(sample, bamtype, config, tool, pool=None):
        calls.append((sample, bamtype, tool, pool))
        return "BAMPE" if sample.startswith("A/") else "BAM"

    monkeypatch.setattr(mw.mp, "peak_summary_controls", controls)
    monkeypatch.setattr(mw.mp, "peak_bam_format", bam_format)
    meta = mw.nf_peak_summary(["B/ip2", "A/ip1", "A/ip2", "B/ip1", "A/ip1"], {}, "macs3", ["pool"], mw.NF_PEAKTYPES)
    samples = ["A/ip1", "A/ip2", "B/ip1", "B/ip2"]
    assert calls == [(samples, ["pool"])] + [(x, t, "macs3", ["pool"]) for x in samples for t in mw.NF_PEAKTYPES]
    assert dict(meta) == {"samples": samples, "controls": ["A/in1", "-", "A/in1", "B/in2"],
                          "controlbams": ["A/in1", "B/in2"], "types": ["sorted", "sorted_unique"],
                          "formats": ["BAMPE", "BAMPE", "BAMPE", "BAMPE", "BAM", "BAM", "BAM", "BAM"]}


def test_peaksummary_is_part_of_every_peaks_run():
    """The table is a target of themall with and without CHIPQC, the process is called
    outside of the QC. The lines of the rule for a call without its control or without reads
    are in the output of the run: Snakemake runs the rule itself (localrules), Nextflow
    hands the lines of the log to log.warn."""
    smk = _read("peaksummary.smk")
    assert "\nlocalrules: PeakSummary\n" in smk and "| tee -a {log} >&2" in _smk_shell("peaksummary.smk", "PeakSummary")
    assert not re.search(r"^if ", smk, flags=re.M)
    text = "\n".join(comment_remover(_read("peaksummary.nf").splitlines()))
    lines = text.split("def peak_summary_lines(logs){")[1].split("\n}")[0]
    assert ("return logs.subscribe{ found -> found.readLines().findAll{ line -> line.trim() }"
            ".each{ line -> log.warn(line) } }") in lines
    for tool in TOOLS:
        assert _read(f"{tool}.smk").count('expand("PEAKS/{combo}/peak_summary.tsv", combo=combo),') == 4, tool
        workflow = "\n".join(comment_remover(_read(f"{tool}.nf").splitlines())).split("workflow PEAKS{")[1]
        call = ("    PeakSummary(peak_summary_inputs(FilterPeakBam.out.bam, FindPeaks.out.peak))\n"
                "    peak_summary_lines(PeakSummary.out.log)\n")
        assert workflow.count(call) == 1 and workflow.count("PeakSummary(") == 1, tool
        # not below a condition, and before the QC that reads the table
        assert workflow.index(call) < workflow.index("    if (PEAKCHIPQC){\n"), tool
        assert "PeakSummary.out.tab, UnzipGenome.out.unzipped)" in workflow, tool


# --------------------------------------------------------------------------- #
# Unique reads of the mapping step
# --------------------------------------------------------------------------- #


def test_uniqsam_names_the_mapper_and_the_mode():
    """UniqueSam_woPicard.sh picks the filter for unique reads by mapper and keeps complete
    pairs or single reads: both engines name the mapper (argument 4, the path of the input
    is only a guess without it and the file staged by Nextflow does not hold the mapper)
    and the mode (argument 5, pairs or reads)."""
    script = (REPO / "scripts" / "Shells" / "UniqueSam_woPicard.sh").read_text()
    assert 'mapper="${4:-}"\nmode="${5:-}"\n' in script
    known = re.findall(r'if \[\[ "\$mapper" == \*(\w+)\* \]\]', script)
    assert known == ["bwa", "minimap", "bowtie2"], known
    assert 'if [[ "$mode" != pairs && "$mode" != reads ]]' in script
    # the Snakemake rule
    rule = _smk_rule("mapping.smk", "uniqsam")
    assert "mapper = MAPPERENV," in rule and "uniquemode = UNIQUEMODE" in rule
    assert _smk_shell("mapping.smk", "uniqsam") == (
        "{params.bins}/Shells/UniqueSam_woPicard.sh {input.sortedsam} {output.uniqsam} {threads} "
        "{params.mapper} {params.uniquemode} 2> {log}")
    # and the process: same call, the mapper is the env of the mapping step
    process = _nf_process("mapping.nf", "uniqsam")
    assert "def mapper = get_always('MAPPINGENV') ?: ''" in process
    assert _nf_script("mapping.nf", "uniqsam") == (
        "$BINS/Shells/UniqueSam_woPicard.sh $sam $uniq ${task.cpus} $mapper $UNIQUEMODE 2> uniq.log")
    assert "indexOf('-bwa')" not in _read("mapping.nf")
    # the env of the mapper is a parameter of the mapping sub-workflows, the templates of
    # the mappers the script knows read it and carry the name it looks for
    for mapper in known:
        templates = sorted(x.name for x in WORKFLOWS.glob(f"*{mapper}*.nf"))
        assert templates, mapper
        for name in templates:
            assert "get_always('MAPPINGENV')" in _read(name), name


def test_unique_mode_comes_from_params_py():
    """Complete pairs for paired-end data unless UNIQUEPAIRS of MAPPING is off for the
    condition: Snakemake works that out when the sub-workflow starts, Nextflow gets the
    answer of the same function as the parameter MAPPINGUNIQUEMODE. It is a global of the
    template, not a lookup in the script of the process."""
    smk = _read("mapping.smk")
    assert ("UNIQUEMODE = 'pairs' if MAPPING_PAIRED == 'paired' and mapping_uniquepairs(config, SETUP) == 'on' "
            "else 'reads'") in smk
    fetch = "".join(inspect.getsource(mw.nf_fetch_params).split())
    assert ('retconf["MAPPINGUNIQUEMODE"]=("pairs"ifMAPPING_PAIRED=="paired"'
            'andmp.mapping_uniquepairs(config,SETUP)=="on"else"reads")') in fetch
    assert fetch.count("MAPPINGUNIQUEMODE") == 1
    text = "\n".join(comment_remover(_read("mapping.nf").splitlines()))
    assert "UNIQUEMODE = get_always('MAPPINGUNIQUEMODE') ?: 'reads'" in text.splitlines()
    assert text.count("MAPPINGUNIQUEMODE") == 1 and "UNIQUEPAIRS" not in text
    # MONSDA turns the global into a parameter of the generated workflow, the script of
    # the process refers to it
    generated = mw.nf_paramize(_read("mapping.nf"))
    assert "params.gUNIQUEMODE = get_always('MAPPINGUNIQUEMODE') ?: 'reads'" in generated
    assert "$mapper ${params.gUNIQUEMODE} 2> uniq.log" in generated
