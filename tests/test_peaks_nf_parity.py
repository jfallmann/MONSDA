"""The PEAKS step of the Nextflow MACS templates against the Snakemake templates.

Snakemake is the reference. These checks read the templates only (no snakemake, no
nextflow, no tool): the set of rules and processes, the script of a process against the
shell of its rule, the paths that are written and published, and where the per sample
settings come from. ``test_peaks_nf_run.py`` runs the processes.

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
    "PeakConsensus",
    "PeakIDR", "PeakIDRSummary",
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
    """Source of one rule of a Snakemake template, up to the next unindented line."""
    return re.split(r"\n(?=\S)", _read(template).split(f"rule {rule}:")[1], maxsplit=1)[0]


def _smk_shell(template, rule):
    return ast.literal_eval("(" + _smk_rule(template, rule).split("shell:")[1] + ")")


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
    names = {"scombo": "${COMBO}", "combo": "${SCOMBO}", "file": "${sample}", "type": "${type}"}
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
    assert "peakfilter.nf" in nf, nf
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
        for line in lines:
            assert (WORKFLOWS / line.split()[-1].strip('"')).is_file(), line
    # no include inside the included file, those are not resolved
    assert not re.search(r"^include ", _read("peakfilter.nf"), flags=re.M)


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
