"""DE on consensus peaks: the Nextflow templates against the Snakemake templates.

Snakemake is the reference. Peak mode (DE.COUNTON "peaks") is a branch of ``deseq2_DE.smk``
and ``edger_DE.smk``; for Nextflow it has templates of its own, ``deseq2_DE_peaks.nf`` and
``edger_DE_peaks.nf``, the templates of gene mode are not touched. These checks read the
templates only (no snakemake, no nextflow, no tool): the set of rules and processes, the
script of a process against the shell of its rule, the paths that are written and
published, where the settings come from, and what MONSDA generates for a config.
``test_de_peaks_nf_run.py`` runs both engines.

A Snakemake rule without a Nextflow process fails
``test_every_snakemake_rule_has_a_nextflow_process`` unless it is one of the rules that
cannot run in peak mode, and those are checked to be out of reach there.
"""

import inspect
import json
import os
import re
import shlex
from pathlib import Path

import pytest
import test_de_on_peaks as dep
import test_peaks_nf_parity as pk

import MONSDA.Params as mp
import MONSDA.Workflows as mw
from MONSDA.Utils import comment_remover

TOOLS = ["deseq2", "edger"]
# the R process of the tool and the output of it that is filtered
RUN = {"deseq2": ("run_deseq2", "tbl"), "edger": ("run_edger", "sort")}
FILTERLOG = {"deseq2": "filter_deseq2.log", "edger": "filter_edgerDE.log"}
PROCESSES = ["featurecount_unique", "prepare_count_table", "RUN", "filter_significant", "create_summary_snippet"]

# rules of the Snakemake templates that cannot run in peak mode, see
# test_rules_without_process_cannot_run_in_peak_mode
NOT_IN_PEAK_MODE = {"decompress_annotation", "decompress_genome", "postde"}


def _smk(tool):
    return f"{tool}_DE.smk"


def _nf(tool):
    return f"{tool}_DE_peaks.nf"


def _names(tool):
    return [RUN[tool][0] if x == "RUN" else x for x in PROCESSES]


def _text(tool):
    return "\n".join(comment_remover(pk._read(_nf(tool)).splitlines()))


def _workflow(tool):
    return _text(tool).split("workflow DE{")[1]


def _function(tool, head):
    return _text(tool).split(head)[1].split("\n}")[0]


def _de_path(path):
    """A path of the Snakemake DE templates in the notation of the Nextflow ones. {combo}
    of a DE template is the mapping combo with the DE tool, SCOMBO in Nextflow, and
    {scombo} the mapping combo, COMBO in Nextflow."""
    names = {"scombo": "${COMBO}", "combo": "${SCOMBO}", "file": "${sample}", "comparison": "${comparison}", "i": "${i}",
             "sort": "PValueSorted"}
    return re.sub(r"\{(\w+)\}", lambda m: names[m.group(1)], path)


def _section(rule, name):
    return pk._qc_section(rule, name)


# --------------------------------------------------------------------------- #
# Rules and processes
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("tool", TOOLS)
def test_every_snakemake_rule_has_a_nextflow_process(tool):
    rules = pk._rules(_smk(tool))
    processes = pk._processes(_nf(tool))
    # guard against patterns that silently find nothing
    assert {"featurecount_unique", "prepare_count_table", RUN[tool][0], "filter_significant"} <= rules, rules
    assert processes - rules == set(), "process without a rule"
    assert rules - processes == NOT_IN_PEAK_MODE, "Snakemake rule without a Nextflow process"
    assert sorted(processes) == sorted(_names(tool))
    # the order of the template is the order of the rules
    text = pk._read(_nf(tool))
    found = [text.index(f"process {x}{{") for x in _names(tool)]
    assert found == sorted(found)
    assert "\nworkflow DE{\n    take: collection\n" in text


@pytest.mark.parametrize("tool", TOOLS)
def test_rules_without_process_cannot_run_in_peak_mode(tool):
    smk = pk._read(_smk(tool))
    # the annotation is the SAF of the consensus set, nothing is unzipped
    assert "\nif not DEONPEAKS:\n    rule decompress_annotation:\n" in smk
    assert "anno  = DEPEAKSAF if DEONPEAKS else rules.decompress_annotation.output.anno" in smk
    # the genome is unzipped for other count tools than featureCounts, which peak mode refuses
    counted, other = smk.split("\nif COUNTTOOL == 'featureCounts':\n")[2].split("\nelse:\n", 1)
    assert "rule decompress_genome:" in other.split("\nrule prepare_count_table:")[0]
    assert "rule decompress_genome:" not in counted
    check = inspect.getsource(mp.check_de_counton)
    assert 'if counttool != "featureCounts":' in check and "counted with featureCounts only" in check
    assert "COUNTBIN, COUNTENV = ['featureCounts'" in smk
    text = _text(tool)
    assert "\nCOUNTBIN = 'featureCounts'\n" in text and "\nCOUNTENV = 'countreads_de'\n" in text
    # DE.POSTDE is refused in peak mode
    assert "\nif postde_enabled:\n    rule postde:\n" in smk
    assert "DE.POSTDE is enabled and DE.COUNTON is 'peaks'" in check
    assert "postde_flag = '1' if postde_enabled else '0'" in smk
    # and the refusals are the same for both engines
    assert list(inspect.signature(mp.check_de_counton).parameters) == ["config"]


def test_edger_template_is_the_deseq2_template():
    """Two templates as in Snakemake. What does not belong to the tool is the same text:
    the processes but for the name of the tool in the logs and results, and the functions.
    The targets of the tool and the workflow that wires them differ."""
    deseq2, edger = pk._read(_nf("deseq2")), pk._read(_nf("edger"))
    mark = "// The targets of rule themall of "
    assert deseq2.count(mark) == 1 and edger.count(mark) == 1
    shared = (deseq2.split(mark)[0].replace("filter_deseq2.log", "filter_edgerDE.log").replace("deseq2", "edger")
              .replace("DESeq2", "edgeR").replace("DESEQ2", "EDGER")
              .replace("    path(meta.tbl), emit: tbl\n", "    path(meta.sort), emit: sort\n"))
    assert shared == edger.split(mark)[0]
    assert _function("deseq2", "def de_target_files(targets, names){") == _function("edger", "def de_target_files(targets, names){")
    # and so are the shells of the Snakemake rules
    for rule in ("featurecount_unique", "prepare_count_table", "filter_significant", "create_summary_snippet"):
        assert pk._smk_shell(_smk("deseq2"), rule) == pk._smk_shell(_smk("edger"), rule), rule
    assert pk._smk_shell(_smk("deseq2"), "run_deseq2").replace("{input.cnt}", "{input.tbl}") == pk._smk_shell(
        _smk("edger"), "run_edger")


def test_gene_mode_templates_are_not_the_ones_of_peak_mode():
    """MONSDA takes <tool>_DE_peaks.nf for a run in peak mode and <tool>_DE.nf otherwise."""
    # nf_make_post is one run of _nf_make_post_set per analysis set
    source = inspect.getsource(mw._nf_make_post_set)
    assert source.count('depeaks = subwork == "DE" and mp.de_counton(config) == "peaks"') == 2
    assert source.count('subname = toolenv + ("_peaks.nf" if depeaks else ".nf")') == 2
    assert "subname = toolenv + \".nf\"" not in source
    # a condition that holds only controls of the peak calling needs no entry in DE
    assert source.count("all_conditions = mp.de_peak_conditions(config, all_conditions)") == 1
    assert source.count(" conditions = mp.de_peak_conditions(config, conditions)") == 1
    # make_post is one run of _make_post_set per analysis set
    smkpost = inspect.getsource(mw._make_post_set)
    assert smkpost.count("all_conditions = mp.de_peak_conditions(config, all_conditions)") == 1
    assert smkpost.count(" conditions = mp.de_peak_conditions(config, conditions)") == 1
    for tool in TOOLS:
        gene = pk._read(f"{tool}_DE.nf")
        for name in ("DEPEAKS", "de_peak_meta", "featurecount_unique", "SAF"):
            assert name not in gene, (tool, name)
        assert (pk.WORKFLOWS / _nf(tool)).is_file()


# --------------------------------------------------------------------------- #
# The scripts are the shells of the rules
# --------------------------------------------------------------------------- #

# What a script does before the shell of its rule: pipefail as in Snakemake, the log of a
# failed task on stderr (Nextflow does not publish it), the directories of the outputs and
# of the log (%s, Snakemake makes them for a job), and the staged inputs at the paths of
# the rule.
SETUP = ("set -o pipefail; trap 'rc=\\$?; if [[ \\$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; "
         "mkdir -p %s\\$(dirname ${ol}); ")

# process -> (directories of the outputs, text after them, placeholders of the rule and
# what the process puts there)
SCRIPTS = {
    "featurecount_unique": ("TMP \\$(dirname ${oc}) ", "${links}", [
        ("{params.prefix}", "${px}"),
        ("{params.countb}", "${COUNTBIN}"),
        ("{params.cpara}", "${quant}"),
        ("{params.paired}", "${paired}"),
        # params.stranded of peak mode
        ("{params.stranded}", "-s 0 -F SAF"),
        ("{input.anno}", "${ia}"),
        ("{input.reads}", "${ib}"),
        ("{output.tmph}", "${oh}"),
        ("{output.tmpc}", "${og}"),
        ("{output.tmp}", "${ot}"),
        ("{output.cts}", "${oc}"),
        ("{params.sortmem}", "${sortmem}"),
        ("{threads}", "${task.cpus}"),
        ("{log}", "${ol}"),
    ]),
    # the arguments file of the rule is written by the task
    "prepare_count_table": ("TMP \\$(dirname ${ot}) ", "${links}${args}", [
        ("{params.bins}", "${BINS}"),
        ("{params.dereps}", "@${rf}"),
        ("{output.tbl}", "${ot}"),
        ("{output.anno}", "${oa}"),
        ("{log}", "${ol}"),
    ]),
    "RUN": ("${od}/Figures ${od}/Tables ", "${links}", [
        # DE.POSTDE is refused in peak mode
        ("{postde_flag}", "0"),
        ("{params.bins}", "${BINS}/${DEBIN}"),
        ("{input.anno}", "${ia}"),
        ("{input.cnt}", "${ic}"),
        # params.ref of peak mode: the absolute path of the consensus GTF
        ("{params.ref}", '"\\$PWD/${ig}"'),
        ("{params.outdir}", "${od}"),
        ("{params.compare}", "${compare}"),
        ("{params.pcombo}", "${pcombo}"),
        ("{threads}", "${task.cpus}"),
        ("{params.depara}", "${depara}"),
        ("{log}", "${ol}"),
    ]),
    "filter_significant": ("${od}/Tables ", "${links}", [
        ("{input.tbl}", "${tl}"),
        ("{output.sig}", "${sl}"),
        ("{output.sig_d}", "${dl}"),
        ("{output.sig_u}", "${ul}"),
        ("{params.bins}", "${BINS}"),
        ("{params.pv_cut}", "${pv}"),
        ("{params.lfc_cut}", "${lfc}"),
        ("{log}", "${ol}"),
    ]),
    "create_summary_snippet": ("\\$(dirname ${oo}) ", "", [
        ("{params.bins}", "${BINS}"),
        ("{params.abspathfiles}", "${fl}"),
        ("{output}", "${oo}"),
        ("{DEENV}", "${DEENV}"),
        ("{log}", "${ol}"),
    ]),
}


@pytest.mark.parametrize("tool", TOOLS)
@pytest.mark.parametrize("name", PROCESSES)
def test_scripts_are_the_shells_of_the_rules(tool, name):
    dirs, after, mapping = SCRIPTS[name]
    rule = RUN[tool][0] if name == "RUN" else name
    shell = pk._smk_shell(_smk(tool), rule)
    if name == "RUN" and tool == "edger":
        mapping = [(("{input.tbl}", new) if old == "{input.cnt}" else (old, new)) for old, new in mapping]
    if name == "featurecount_unique":
        # the checks of peak mode are a param of the rule, the text de_peak_guard returns
        # for its annotation, BAM, log, threads and the sample (the message for a BAM
        # without reads names it, in the form DE.EXCLUDE takes)
        assert shell.count("{params.peakcheck}{params.countb} ") == 1
        assert ("peakcheck = lambda wildcards, input, threads: de_peak_guard(input.anno, input.reads, "
                "DECOUNTLOG.format(combo=wildcards.combo, file=wildcards.file), threads, wildcards.file) "
                "if DEONPEAKS else ''") in pk._smk_rule(_smk(tool), rule)
        guard = mp.de_peak_guard("{input.anno}", "{input.reads}", "{log}", "{threads}", "{wildcards.file}")
        assert guard.count("{input.anno}") == 1 and guard.count("{input.reads}") == 2 and guard.count("{log}") == 3
        assert guard.count("list the sample {wildcards.file} in DE.EXCLUDE") == 1
        shell = shell.replace("{params.peakcheck}", guard)
        mapping = mapping + [("{wildcards.file}", "${sample}")]
    # TMP: the directory of sort in the count rule, and of the arguments file of the table
    assert dirs.startswith("TMP ") == (name in ("featurecount_unique", "prepare_count_table")), name
    assert ("-T TMP " in shell) == (name == "featurecount_unique")
    assert '"TMP", "reps_" + analysis + "_" + get_dict_hash({"c": content}) + ".args"' in inspect.getsource(mp.get_reps_file)
    assert pk._nf_script(_nf(tool), rule) == SETUP % dirs + after + pk._translate(shell, mapping)


# --------------------------------------------------------------------------- #
# Paths, logs, envs and threads of the processes
# --------------------------------------------------------------------------- #

# overwrite: with -resume a task of an earlier run is taken from the cache and its files
# have to replace the published ones of the last run, see
# test_changed_option_takes_effect_in_a_resumed_run
PUBLISH = (r'publishDir "\$\{workflow\.workDir\}/\.\./" , mode: \'link\', overwrite: true,\s+saveAs: \{filename ->\s+'
           r'if \(filename\.startsWith\("%s"\)\)\s+filename\s+'
           r'else if \(filename\.startsWith\("LOGS/\$\{SCOMBO\}/"\)\)\s+filename\s+\}')

ENVS = {'""+COUNTENV+".yaml"': "COUNTENV", '""+DEENV+".yaml"': "DEENV"}
# MAXTHREAD of the Snakemake header is THREADS of header.nf
THREADS = {
    "MAXTHREAD": "cpus THREADS",
    "1": "cpus 1",
    "int(MAXTHREAD-1) if int(MAXTHREAD-1) >= 1 else 1": "cpus Math.max((THREADS as int) - 1, 1)",
}


def _log(rule):
    """The log of a rule in the notation of the Nextflow templates."""
    text = _section(rule, "log").strip()
    found = re.fullmatch(r'(?:expand\()?"([^"]+)"(?:, combo=combo\))?', text)
    assert found, text
    return _de_path(found.group(1))


@pytest.mark.parametrize("tool", TOOLS)
@pytest.mark.parametrize("name", PROCESSES)
def test_envs_threads_and_logs_are_the_ones_of_the_rule(tool, name):
    rulename = RUN[tool][0] if name == "RUN" else name
    rule = pk._smk_rule(_smk(tool), rulename)
    process = pk._nf_process(_nf(tool), rulename)
    env = ENVS[_section(rule, "conda").strip()]
    assert (env == "COUNTENV") == (name == "featurecount_unique")
    assert f'conda "${env}"+".yaml"' in process
    assert f'container: "oras://jfallmann/monsda:"+{env}+""' in rule
    assert f'container "oras://jfallmann/monsda:"+"${env}"' in process
    assert THREADS[_section(rule, "threads").strip()] in process
    assert "\nTHREADS = get_always('MAXTHREAD')\n" in pk._read("header.nf")
    assert "cache 'lenient'" in process
    # the log, written at the path of the rule and published as it is
    if name == "featurecount_unique":
        log = _de_path(re.search(r'DECOUNTLOG = "([^"]+)"', pk._read(_smk(tool))).group(1))
        assert _section(rule, "log").strip() == "DECOUNTLOG"
        assert log == f"LOGS/${{SCOMBO}}/${{sample}}/DE/{tool}/featurecounts_{tool}_unique.log"
    else:
        log = _log(rule)
        assert log.startswith(f"LOGS/${{SCOMBO}}/DE/{tool}/"), log
    if name == "filter_significant":
        assert log.endswith("/" + FILTERLOG[tool])
    assert f'def ol = "{log}"' in process and f'path "{log}", emit: log' in process
    where = {
        "featurecount_unique": "DE/${SCOMBO}/Featurecounts/", "prepare_count_table": "DE/${SCOMBO}/Tables/",
        "RUN": "DE/${SCOMBO}/", "filter_significant": "DE/${SCOMBO}/Tables/",
        "create_summary_snippet": "REPORTS/SUMMARY/RmdSnippets/",
    }[name]
    assert re.search(PUBLISH % re.escape(where), process), process
    assert process.count("publishDir ") == 1, name


@pytest.mark.parametrize("tool", TOOLS)
def test_count_paths_are_the_ones_of_the_rule(tool):
    smk = pk._read(_smk(tool))
    rule = pk._smk_rule(_smk(tool), "featurecount_unique")
    process = pk._nf_process(_nf(tool), "featurecount_unique")
    # the files of the PEAKS run: DEPEAKDIR and DEPEAKTYPE are dir and type of DEPEAKS
    assert 'DEPEAKBAM = DEPEAKDIR+"/FILTERED/{file}_mapped_"+DEPEAKTYPE+".bam"' in smk
    assert 'DEPEAKSAF = DEPEAKDIR+"/CONSENSUS/consensus_"+DEPEAKTYPE+".saf"' in smk
    assert "reads = DEPEAKBAM if DEONPEAKS else " in rule
    assert 'def ib = "${meta.dir}/FILTERED/${sample}_mapped_${meta.type}.bam"' in process
    assert 'def ia = "${meta.dir}/CONSENSUS/consensus_${meta.type}.saf"' in process
    assert "def links = de_stage_links([ib, ia], [reads, anno])" in process
    assert "tuple val(sample), val(meta), path(reads, stageAs: 'reads/*'), path(anno, stageAs: 'anno/*')" in process
    # the count table with its summary; the BAM type of the run is in its name
    assert ('cts   = "DE/{combo}/Featurecounts/{file}_mapped_sorted_unique.counts.gz" if not usededup else '
            '"DE/{combo}/Featurecounts/{file}_mapped_sorted_unique_dedup.counts.gz"') in rule
    assert "DEPEAKTYPE = 'sorted_unique_dedup' if usededup else 'sorted_unique'" in smk
    assert 'prefix = lambda wildcards: "DE/"+combo+"/Featurecounts/"+wildcards.file' in rule
    assert 'def px = "DE/${SCOMBO}/Featurecounts/${sample}"' in process
    assert 'def oc = "${px}_mapped_${meta.type}.counts.gz"' in process
    cts = "DE/${SCOMBO}/Featurecounts/${sample}_mapped_${meta.type}.counts.gz"
    assert f'tuple val(sample), path("{cts}"), emit: cts' in process
    assert f'path "{cts}.summary", emit: summary' in process
    assert "mv {output.tmp}.summary {output.cts}.summary" in pk._smk_shell(_smk(tool), "featurecount_unique")
    # temp() of the rule: written next to the count table, no output of the process
    for key, var, ext in (("tmp", "ot", "_tmp.counts"), ("tmph", "oh", "_tmp.head.gz"), ("tmpc", "og", "_tmp.count.gz")):
        assert f'{key}{" " * (5 - len(key))} = temp("DE/{{combo}}/Featurecounts/{{file}}{ext}")' in rule, key
        assert f'def {var} = "${{px}}{ext}"' in process, key
        assert ext + '"' not in process.split("script:")[0], key
    # params of the rule
    assert "countb = COUNTBIN," in rule
    assert "stranded = lambda x: '-s 0 -F SAF' if DEONPEAKS else " in rule
    assert "sortmem = get_sortmem," in rule
    assert "return max(int(mem_str) -2, 4)" in pk._read("header.smk")
    assert "def sortmem = Math.max((task.memory.toGiga() as int) - 2, 4)" in process
    assert "memory { 16.GB * (1 << ((task.attempt ?: 1) - 1)) }" in process
    assert "def quant = meta.quant ?: ''" in process
    assert "def paired = meta.paired ? '-p --countReadPairs' : ''" in process


@pytest.mark.parametrize("tool", TOOLS)
def test_table_paths_are_the_ones_of_the_rule(tool):
    rule = pk._smk_rule(_smk(tool), "prepare_count_table")
    process = pk._nf_process(_nf(tool), "prepare_count_table")
    # the count tables of the DE samples, in their order
    assert "cnd  = expand(rules.featurecount_unique.output.cts, combo=combo, file=DESAMPLES)" in rule
    assert ('def ic = meta.samples.collect{ sample -> "DE/${SCOMBO}/Featurecounts/${sample}_mapped_${meta.type}.counts.gz" }'
            in process)
    assert "def links = de_stage_links(ic, counts)" in process
    assert "tuple val(meta), path(counts, stageAs: 'counts/?/*')" in process
    outputs = dict(re.findall(r'(\w+)\s+= "(DE/\{combo\}/Tables/[^"]+)"', rule))
    assert sorted(outputs) == ["anno", "tbl"]
    tbl, anno = _de_path(outputs["tbl"]), _de_path(outputs["anno"])
    assert tbl == "DE/${SCOMBO}/Tables/${COMBO}_COUNTS.gz" and anno == "DE/${SCOMBO}/Tables/${COMBO}_ANNOTATION.gz"
    assert f'def ot = "{tbl}"' in process and f'def oa = "{anno}"' in process
    assert f'tuple path("{tbl}"), path("{anno}"), emit: tables' in process
    # build_count_table.py writes the names of the samples next to the table, no output of the rule
    assert 'outfile = table.replace("COUNTS.gz", "SampleDict.gz")' in (
        pk.REPO / "scripts" / "Analysis" / "build_count_table.py").read_text()
    assert 'path "DE/${SCOMBO}/Tables/${COMBO}_SampleDict.gz", optional: true, emit: sdict' in process
    # the replicates: the arguments file of get_reps_file, written by the task from its lines
    assert "dereps = lambda wildcards, input: get_reps_file(input.cnd, config, 'DE')," in rule
    assert "def rf = meta.reps.file" in process and "def args = de_args_file(rf, meta.reps.args)" in process
    body = _function(tool, "def de_args_file(name, args){")
    assert body.strip() == ("return \"printf '%s\\\\n' \"+args.collect{ entry -> shell_quote(entry) }.join(' ')+\" > \""
                            "+shell_quote(name)+\"; \"")
    reps = inspect.getsource(mp.get_reps_file)
    assert 'lines.append(toks[i] + "=" + toks[i + 1])' in reps and 'content = "\\n".join(lines) + "\\n"' in reps
    assert 'return "@" + fn' in reps


def _targets(tool):
    """rule themall of the Snakemake template: name -> (patterns, per comparison, with
    another name for a run with control genes)."""
    themall = pk._read(_smk(tool)).split("rule themall:")[1].split("\n\n")[0]
    targets = {}
    for line in themall.strip().splitlines():
        found = re.match(r"\s*(?:input:\s+)?(\w+)\s*= (.*?),?$", line)
        assert found, line
        targets[found.group(1)] = (re.findall(r'expand\("([^"]+)"', found.group(2)),
                                   bool(re.search(r"comparison ?= ?compstr", found.group(2))),
                                   " if not usespike else " in found.group(2))
    return targets


@pytest.mark.parametrize("tool", TOOLS)
def test_targets_are_the_ones_of_themall(tool):
    """de_targets of the template names the files as rule themall does. With control genes
    (usespike) the result tables and what is filtered from them are the normalised ones."""
    smk = _targets(tool)
    assert list(smk)[-2:] == ["Rmd", "postde"] and len(smk) == 15
    body = _function(tool, "def de_targets(comps, spike){")
    assert "def norm = spike ? '_norm' : ''" in body
    nf = {}
    for line in body.split("def targets = [")[1].split("\n    ]")[0].strip().splitlines():
        found = re.match(r"\s*(\w+): (.*?),?$", line)
        assert found, line
        nf[found.group(1)] = found.group(2)
    # every target but the snippet, in the order of the rule
    assert list(nf) == list(smk)[:-2]
    for name, value in nf.items():
        patterns, percomparison, spike = smk[name]
        pattern = re.search(r'"([^"]+)"', value).group(1)
        assert len(patterns) == (2 if spike else 1), name
        if spike:
            assert [_de_path(x) for x in patterns] == [pattern.replace("${norm}", ""), pattern.replace("${norm}", "_norm")], name
        else:
            assert [_de_path(x) for x in patterns] == [pattern], name
        if percomparison:
            assert value == f'comps.collect{{ comparison -> "{pattern}" }}', name
            assert "${comparison}" in pattern
        elif "${i}" in pattern:
            assert name == "heat" and 'i=[1,2,3,"-samplebysample"]' in pk._read(_smk(tool))
            assert value == f"[1, 2, 3, '-samplebysample'].collect{{ i -> \"{pattern}\" }}"
        else:
            assert value == f'["{pattern}"]', name
    assert sorted(x for x in nf if "${norm}" in nf[x]) == sorted(
        ["sig", "sig_d", "sig_u"] + (["tbl"] if tool == "deseq2" else ["res", "sort"]))
    # usespike and the names of the comparisons come from MONSDA.Params, see DEPEAKS
    assert "targets = de_targets(de.comps, de.spike)" in _workflow(tool)
    # the snippet: a file per combo
    assert smk["Rmd"] == (["REPORTS/SUMMARY/RmdSnippets/{combo}.Rmd"], False, False)
    process = pk._nf_process(_nf(tool), "create_summary_snippet")
    assert 'def oo = "REPORTS/SUMMARY/RmdSnippets/${SCOMBO}.Rmd"' in process
    assert 'path "REPORTS/SUMMARY/RmdSnippets/${SCOMBO}.Rmd", emit: snps' in process
    assert "output: rules.themall.input.Rmd" in pk._smk_rule(_smk(tool), "create_summary_snippet")


@pytest.mark.parametrize("tool", TOOLS)
def test_r_process_writes_the_outputs_of_the_rule(tool):
    name, filtered = RUN[tool]
    rule = pk._smk_rule(_smk(tool), name)
    process = pk._nf_process(_nf(tool), name)
    workflow = _workflow(tool)
    # inputs: the two tables and the GTF of the consensus set, at the paths of the rule
    assert f"{'cnt ' if tool == 'deseq2' else 'tbl '} = expand(rules.prepare_count_table.output.tbl, combo=combo, scombo=scombo)" in rule
    assert "anno = expand(rules.prepare_count_table.output.anno, combo=combo, scombo=scombo)" in rule
    assert "pgtf = DEPEAKGTF if DEONPEAKS else []" in rule
    assert 'DEPEAKGTF = DEPEAKDIR+"/CONSENSUS/consensus_"+DEPEAKTYPE+".gtf.gz"' in pk._read(_smk(tool))
    assert 'def ic = "DE/${SCOMBO}/Tables/${COMBO}_COUNTS.gz"' in process
    assert 'def ia = "DE/${SCOMBO}/Tables/${COMBO}_ANNOTATION.gz"' in process
    assert 'def ig = "${meta.dir}/CONSENSUS/consensus_${meta.type}.gtf.gz"' in process
    assert "def links = de_stage_links([ic, ia, ig], [cnt, anno, pgtf])" in process
    assert ("tuple val(meta), path(cnt, stageAs: 'tables/*'), path(anno, stageAs: 'tables/*'), "
            "path(pgtf, stageAs: 'peaks/*')") in process
    # params
    assert "ref = os.path.abspath(DEPEAKGTF) if DEONPEAKS else ANNOTATION," in rule
    assert "outdir = 'DE/'+combo," in rule and 'def od = "DE/${SCOMBO}"' in process
    assert "pcombo = scombo if scombo != '' else 'none'," in rule and "def pcombo = COMBO ?: 'none'" in process
    assert "compare = comparison," in rule and "def compare = meta.compare" in process
    assert "def depara = meta.depara ?: ''" in process
    assert re.search(r"bins\s+= str\.join\(os\.sep, ?\[BINS, DEBIN\]\),", rule)
    # outputs: the targets the rule names, one by one, so that a missing one fails the task
    outputs = re.findall(r"(\w+)\s*= rules\.themall\.input\.(\w+)", _section(rule, "output"))
    assert all(a == b for a, b in outputs) and len(outputs) == 10
    assert "bundle = expand(" in _section(rule, "output")
    names = ", ".join(f"'{a}'" for a, _ in outputs)
    unique = ".unique()" if tool == "deseq2" else ""
    assert f"declared = de_target_files(targets, [{names}]){unique}" in workflow
    assert "path(meta.declared), emit: declared" in process
    assert f"path(meta.{filtered}), emit: {filtered}" in process
    assert f"{filtered}: targets.{filtered}, declared: declared], cnt, anno, gtf)" in workflow
    if tool == "deseq2":
        # heat and heats of the rule name the picture of the samples twice
        targets = _targets(tool)
        assert targets["heats"][0][0] == targets["heat"][0][0].replace("{i}", "-samplebysample")
    # what the R script writes besides is published as Snakemake leaves it in the directory
    prefix = "DE_DESEQ2_" if tool == "deseq2" else "DE_EDGER_"
    assert f'path "DE/${{SCOMBO}}/Tables/{prefix}*", emit: tables' in process
    assert f'path "DE/${{SCOMBO}}/Figures/{prefix}*", emit: figures' in process
    assert 'path "DE/${SCOMBO}/Rplots.pdf", optional: true, emit: rplots' in process
    assert all(x[0].startswith(("DE/{combo}/" + prefix, "DE/{combo}/Tables/" + prefix, "DE/{combo}/Figures/" + prefix))
               for a, _ in outputs for x in [_targets(tool)[a][0]])


@pytest.mark.parametrize("tool", TOOLS)
def test_filter_reads_and_writes_the_tables_of_the_rule(tool):
    name, filtered = RUN[tool]
    rule = pk._smk_rule(_smk(tool), "filter_significant")
    process = pk._nf_process(_nf(tool), "filter_significant")
    workflow = _workflow(tool)
    assert f"input:  tbl = rules.{name}.output.{filtered}" in rule
    assert re.search(r"output: sig = rules\.themall\.input\.sig,\s+sig_d = rules\.themall\.input\.sig_d,\s+"
                     r"sig_u = rules\.themall\.input\.sig_u\n", rule)
    assert (f"filter_significant({name}.out.{filtered}.map{{ found ->\n"
            f"        tuple([tbl: targets.{filtered}, sig: targets.sig, sig_d: targets.sig_d, sig_u: targets.sig_u, "
            "pv: de.pv, lfc: de.lfc], found)\n    })") in workflow
    assert "tuple val(meta), path(tbl, stageAs: 'tbl/?/*')" in process
    assert "def links = de_stage_links(meta.tbl, tbl)" in process
    for var, key in (("tl", "tbl"), ("sl", "sig"), ("dl", "sig_d"), ("ul", "sig_u")):
        assert f"def {var} = meta.{key}.join(' ')" in process
    for key in ("sig", "sig_d", "sig_u"):
        assert f"path(meta.{key}), emit: {key}" in process
    assert "pv_cut = get_cutoff_as_string(config, 'DE', 'padj')," in rule and "def pv = meta.pv" in process
    assert "lfc_cut = get_cutoff_as_string(config, 'DE', 'lfc')," in rule and "def lfc = meta.lfc" in process


@pytest.mark.parametrize("tool", TOOLS)
def test_snippet_names_the_inputs_of_the_rule(tool):
    """The rule hands RmdCreator.py the absolute paths of its inputs, the results in the
    run directory. The process names the same files where they are published and waits for
    the tasks that write them."""
    name, _filtered = RUN[tool]
    rule = pk._smk_rule(_smk(tool), "create_summary_snippet")
    process = pk._nf_process(_nf(tool), "create_summary_snippet")
    workflow = _workflow(tool)
    inputs = []
    for line in _section(rule, "input").splitlines():
        line = line.strip().rstrip(",")
        if not line or line.startswith("#"):
            continue
        found = re.fullmatch(r"rules\.(\w+)\.(?:output|input)\.(\w+)", line)
        assert found, line
        inputs.append(found.groups())
    names = [x[1] for x in inputs]
    assert names[-1 if tool == "deseq2" else -4] == "session"
    assert {x[0] for x in inputs} == ({name, "themall"} if tool == "deseq2" else {name, "filter_significant"})
    quoted = ", ".join(f"'{x}'" for x in names)
    assert f"reported = de_target_files(targets, [{quoted}])" in workflow
    assert "tuple([files: reported], found)" in workflow
    if tool == "deseq2":
        # the filtered tables are commented out in the rule
        assert "# rules.filter_significant.output.sig," in rule
        assert "create_summary_snippet(run_deseq2.out.declared.map{ found ->" in workflow
    else:
        assert ("create_summary_snippet(run_edger.out.declared.combine(filter_significant.out.sig.combine("
                "filter_significant.out.sig_d).combine(filter_significant.out.sig_u)).map{ found ->") in workflow
    assert "abspathfiles = lambda w, input: [os.path.abspath(x) for x in input]" in rule
    assert "def top = workflow.workDir.parent" in process
    assert "def fl = meta.files.collect{ entry -> \"${top}/${entry}\" }.join(' ')" in process
    assert "tuple val(meta), path(results, stageAs: 'results/?/*')" in process
    assert "return names.collect{ name -> targets[name] }.flatten()" in _function(tool, "def de_target_files(targets, names){")


# --------------------------------------------------------------------------- #
# Where the settings come from
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("tool", TOOLS)
def test_settings_come_from_params_py(tool):
    """Samples, files of the PEAKS run, read layouts, tool options, replicates, comparisons
    and cutoffs: Snakemake asks MONSDA.Params when the sub-workflow starts and in the
    rules, Nextflow gets the answers of the same functions as the parameter DEPEAKS
    (nf_de_peaks). What a task needs is its input meta: with -resume a changed option runs
    it again."""
    smk = pk._read(_smk(tool))
    source = "".join(inspect.getsource(mw.nf_de_peaks).split())

    def same(snakemake, python):
        assert snakemake in smk, snakemake
        assert "".join(python.split()) in source, python

    same("DEBIN, DEENV = env_bin_from_config(config", 'tool = toolenv.split("_")[0]')
    # the samples in DE.EXCLUDE are no DE samples
    same("DESAMPLES = without_excluded(samplecond(config['SAMPLES'] if DEONPEAKS else SAMPLES, config), config, 'DE')",
         'samples = mp.without_excluded(mp.samplecond(config["SAMPLES"], config), config, "DE")')
    same("usededup = config.get('RUNDEDUP', False)", 'usededup = config.get("RUNDEDUP", False)')
    same("DEPEAKTOOL = resolve_peak_env(config)", "peaktool = mp.resolve_peak_env(config)")
    # the PEAKS run of the same analysis set: one helper knows the path, for both engines
    same("DEPEAKDIR = os.sep.join([x for x in ['PEAKS', scombo, resolve_peak_env(config, rundir=True)] if x])",
         "peakdir = mp.de_peak_dir(config, scombo)")
    assert ('return os.sep.join(\n        [x for x in ["PEAKS", scombo, resolve_peak_env(config, rundir=True)] if x]\n    )'
            in inspect.getsource(mp.de_peak_dir))
    same("DEPEAKTYPE = 'sorted_unique_dedup' if usededup else 'sorted_unique'",
         'peaktype = "sorted_unique_dedup" if usededup else "sorted_unique"')
    same("cpara = lambda wildcards: tool_params(wildcards.file, None, config, \"DE\", DEENV.split('_')[0])['OPTIONS'].get('QUANT', \"\"),",
         'quant = mp.tool_params(sample, None, config, "DE", tool)["OPTIONS"].get("QUANT", "")')
    same("paired   = lambda wildcards: '-p --countReadPairs' if (peak_sequencing(wildcards.file, config, DEPEAKTOOL) "
         "if DEONPEAKS else DE_PAIRED) == 'paired' else '',",
         'if mp.peak_sequencing(sample, config, peaktool) == "paired": entry["paired"] = True')
    # the replicates of the count tables of the rule, {combo} of Snakemake
    same("dereps = lambda wildcards, input: get_reps_file(input.cnd, config, 'DE'),",
         'repsfile = mp.get_reps_file(counts, config, "DE")[1:]')
    same('cts   = "DE/{combo}/Featurecounts/{file}_mapped_sorted_unique.counts.gz" if not usededup else',
         'counts = [f"DE/{combo}/Featurecounts/{x}_mapped_{peaktype}.counts.gz" for x in samples]')
    assert "combo=os.sep.join([xforxin[scombo,mp.set_tool_dir(toolenv,config.get(mp.SET_CONFIG_KEY))]ifx])" in source
    # {combo} of Snakemake is the tool below the mapping combo; for an analysis set the
    # tool with the set, for both engines (ANALYSISSET of the sub-config)
    for function in (mw._make_post_set, mw._nf_make_post_set):
        post = inspect.getsource(function)
        assert "tooldir = mp.set_tool_dir(toolenv, setname)" in post, function.__name__
        assert "str.join(os.sep, [str(envlist[i]), tooldir])" in post, function.__name__
    assert mp.set_tool_dir("deseq2_DE", None) == "deseq2_DE"
    same("comparison = comparable_as_string(config, 'DE', DESAMPLES)",
         'comparison = mp.comparable_as_string(config, "DE", samples)')
    same('compstr = [i.split(":")[0] for i in comparison.split(",")]',
         'meta["comps"] = [i.split(":")[0] for i in comparison.split(",")]')
    # the tool option DE of the first DE sample, and whether it names control genes
    same("depara = lambda wildcards: tool_params(DESAMPLES[0], None, config, \"DE\", DEENV.split('_')[0])['OPTIONS'].get('DE', \"\")",
         'depara = mp.tool_params(samples[0], None, config, "DE", tool)["OPTIONS"].get("DE", "")')
    same("usespike = True if \"controlgenes=\" in tool_params(DESAMPLES[0], None, config, \"DE\", DEENV.split('_')[0])"
         "['OPTIONS'].get('DE', \"\") else False",
         'meta["spike"] = True if "controlgenes=" in depara else False')
    same("pv_cut = get_cutoff_as_string(config, 'DE', 'padj'),", 'meta["pv"] = mp.get_cutoff_as_string(config, "DE", "padj")')
    same("lfc_cut = get_cutoff_as_string(config, 'DE', 'lfc'),", 'meta["lfc"] = mp.get_cutoff_as_string(config, "DE", "lfc")')

    # the parameter: only in peak mode, with DEENV and the mapping combo of the run. The
    # replicates of gene mode (all samples of the run) are not passed then
    fetch = "".join("".join(x for x in inspect.getsource(mw.nf_fetch_params).splitlines() if not x.strip().startswith("#")).split())
    assert ('ifx=="DE"andmp.de_counton(config)=="peaks":retconf["DEPEAKS"]=shlex.quote(json.dumps(nf_de_peaks('
            'config,mp.env_bin_from_config(config,x)[1],combi[0]ifcombiandcombi[0]else"",)))else:counted=LONGSAMPLES') in fetch
    assert fetch.count('"DEPEAKS"') == 1 and fetch.count('retconf[x+"REPS"]') == 1
    # gene mode: the samples in DE.EXCLUDE are no DE samples there either, DESAMPLES of the
    # Snakemake template is a parameter of the Nextflow one, see test_gene_mode_excludes_samples
    assert ('else:counted=LONGSAMPLESifx=="DE":counted=mp.without_excluded(LONGSAMPLES,config,x)'
            'retconf["DESAMPLES"]=str.join(",",counted)REPS=mp.get_reps('
            '[s+"_mapped_sorted_unique.counts.gz"forsincounted],config,x,"nf",)') in fetch
    assert 'comparison=mp.comparable_as_string(config,x,countedifx=="DE"elseNone)' in fetch
    assert "DEONPEAKS = de_counton(config) == 'peaks'" in smk

    # in the template: nothing of it is worked out again, no option or config key is read
    text = _text(tool)
    assert sorted(re.findall(r"get_always\('(\w+)'\)", text)) == ["DEBIN", "DEENV", "DEPEAKS"]
    assert re.findall(r"^(\w+) = ", text, flags=re.M) == ["DEENV", "DEBIN", "COUNTBIN", "COUNTENV"]
    for name in ("sample_params", "sample_meta", "condparams", "SEQUENCING", "DEPAIRED", "DESTRANDED", "RUNDEDUP", "DEREPS",
                 "DECOMP", "DEPVAL", "DELFC", "rep_args", "replaceAll", "controlgenes", "_dedup", "sorted_unique", "LONGSAMPLES"):
        assert name not in text, name
    # the parameter is no global of a template: MONSDA would write params.g<name> for it
    # everywhere, see nf_paramize
    assert "DEPEAKS" not in re.findall(r"^(\w+) = ", text + pk._read("header.nf"), flags=re.M)
    known = _function(tool, "def de_peak_meta(){")
    assert "def packed = get_always('DEPEAKS')" in known and "throw new Exception(" in known
    assert ("return [dir: known.dir, type: known.type, samples: known.samples as List, sample: known.sample ?: [:], "
            "reps: [file: known.reps.file, args: known.reps.args as List], compare: known.compare, comps: known.comps as List, "
            "spike: known.spike ? true : false, depara: known.depara ?: '', pv: known.pv, lfc: known.lfc]") in known
    count = _function(tool, "def de_count_meta(de, sample){")
    assert "if (!de.sample.containsKey(sample.toString())){" in count and "throw new Exception(" in count
    assert "return [dir: de.dir, type: de.type, quant: known.quant ?: '', paired: known.paired ? true : false]" in count

    # what the script of a process reads of its input meta, and nothing else
    used = {
        "featurecount_unique": ["dir", "paired", "quant", "type"],
        "prepare_count_table": ["reps", "samples", "type"],
        "RUN": ["compare", "declared", "depara", "dir", RUN[tool][1], "type"],
        "filter_significant": ["lfc", "pv", "sig", "sig_d", "sig_u", "tbl"],
        "create_summary_snippet": ["files"],
    }
    for name in PROCESSES:
        process = pk._nf_process(_nf(tool), RUN[tool][0] if name == "RUN" else name)
        assert sorted(set(re.findall(r"\bmeta\.(\w+)", process))) == used[name], name
        assert "val(meta)" in process, name
        for lookup in ("get_always", "de_peak_meta", "de_count_meta", "de_targets", "params."):
            assert lookup not in process, (name, lookup)
        assert not re.search(r"\bde\.", process), name
    # the workflow hands every process the values of its rule
    workflow = _workflow(tool)
    assert "de = de_peak_meta()" in workflow and "DESAMPLES = de.samples" in workflow
    for line in (
        'tuple(sample, de_count_meta(de, sample), sample_files(de.dir+"/FILTERED", sample, "_mapped_"+de.type+".bam")[0], saf)',
        "tuple([samples: DESAMPLES, type: de.type, reps: de.reps], found)",
        "tuple([dir: de.dir, type: de.type, compare: de.compare, depara: de.depara, ",
    ):
        assert workflow.count(line) == 1, line


@pytest.mark.parametrize("tool", TOOLS)
def test_no_job_on_other_files_than_the_ones_of_the_run(tool):
    """Snakemake does not start a job with a missing input. The files of the PEAKS run have
    to be there when the workflow starts, and the count table is built from the tables of
    exactly the DE samples, in their order."""
    workflow = _workflow(tool)
    assert 'saf = de_peak_file(de, "consensus_${de.type}.saf")' in workflow
    assert 'gtf = de_peak_file(de, "consensus_${de.type}.gtf.gz")' in workflow
    # a file that is missing stops the run with the reason, the PEAKS run to do first
    body = _function(tool, "def de_peak_file(de, name){")
    assert 'def found = file("${workflow.workDir}/../${de.dir}/CONSENSUS/${name}")' in body
    assert "if (!found.exists()){" in body and "throw new Exception(" in body
    assert "The PEAKS run that writes ${de.dir} has to end before this run starts" in body
    assert "featurecount_unique(Channel.fromList(DESAMPLES).map{ sample ->" in workflow
    assert "prepare_count_table(de_count_files(featurecount_unique.out.cts, DESAMPLES).map{ found ->" in workflow
    header = pk._read("header.nf")
    assert "def sample_files(root, sample, suffix){" in header
    assert "throw new Exception(\"sample_files: no file found for sample '\"+sample+\"' with '\"+pattern+\"'\")" in header
    body = _function(tool, "def de_count_files(counted, samples){")
    assert "counted.map{ sample, cts -> [sample.toString(), cts] }.toList().map{ rows ->" in body
    assert "if ((samples as Set) != (got.keySet() as Set)){" in body and "throw new Exception(" in body
    assert "return samples.collect{ sample -> got[sample] }" in body
    links = _function(tool, "def de_stage_links(paths, staged){")
    assert "if (paths.size() != found.size()){" in links and "throw new Exception(" in links
    # as the function of the PEAKS templates
    peaks = "\n".join(comment_remover(pk._read("peakconsensus.nf").splitlines()))
    assert links.replace("de_stage_links", "peak_stage_links") == peaks.split("def peak_stage_links(paths, staged){")[1].split("\n}")[0]


# --------------------------------------------------------------------------- #
# What MONSDA generates
# --------------------------------------------------------------------------- #


def _generated(config, tmp_path, monkeypatch, names=None):
    """The DE sub-workflows of a config for both engines:
    {tool: (text of the Nextflow file, its parameters, sub-config of the Snakemake file)}."""
    smk = dep._generate(config, tmp_path, monkeypatch, names=names)
    conditions = mp.get_conditions(config)
    _pre, sub, _post = mw.get_processes(config)
    combos = mw.get_combo(sub, config, conditions)
    samples = mp.get_samples_postprocess(config, "DE")
    mp.create_skeleton("SubFlows", None)
    jobs = mw.nf_make_post("DE", config, samples, conditions, "SubFlows", "INFO", combinations=combos)
    assert jobs and len(jobs) == 2, jobs
    ret = {}
    for nfo, _confo, _tpl, para in jobs:
        tool = "deseq2" if "_DE_deseq2_" in os.path.basename(nfo) else "edger"
        ret[tool] = (Path(nfo).read_text(), para, smk[tool][1])
    assert sorted(ret) == TOOLS
    return ret


def _depeaks(para):
    """The parameter as Nextflow gets it from the shell."""
    words = shlex.split(para["DEPEAKS"])
    assert len(words) == 1, words
    return json.loads(words[0])


def _from_snakemake(sub, tool, scombo="star"):
    """What the Snakemake template works out of its sub-config, in the form of DEPEAKS."""
    samples = mp.without_excluded(mp.samplecond(sub["SAMPLES"], sub), sub, "DE")
    peaktool = mp.resolve_peak_env(sub)
    peaktype = "sorted_unique_dedup" if sub.get("RUNDEDUP", False) else "sorted_unique"
    persample = {}
    for sample in samples:
        persample[sample] = {}
        quant = mp.tool_params(sample, None, sub, "DE", tool)["OPTIONS"].get("QUANT", "")
        if quant:
            persample[sample]["quant"] = quant
        if mp.peak_sequencing(sample, sub, peaktool) == "paired":
            persample[sample]["paired"] = True
    reps = mp.get_reps_file([f"DE/{scombo}/{tool}_DE/Featurecounts/{x}_mapped_{peaktype}.counts.gz" for x in samples], sub, "DE")
    comparison = mp.comparable_as_string(sub, "DE", samples)
    depara = mp.tool_params(samples[0], None, sub, "DE", tool)["OPTIONS"].get("DE", "")
    return {
        "dir": f"PEAKS/{scombo}/{peaktool}", "type": peaktype, "samples": samples, "sample": persample,
        "reps": {"file": reps[1:], "args": Path(reps[1:]).read_text().splitlines()},
        "compare": comparison, "comps": [x.split(":")[0] for x in comparison.split(",")],
        "spike": "controlgenes=" in depara, "depara": depara,
        "pv": mp.get_cutoff_as_string(sub, "DE", "padj"), "lfc": mp.get_cutoff_as_string(sub, "DE", "lfc"),
    }


def test_peak_mode_generates_the_peak_templates(tmp_path, monkeypatch):
    for tool, (text, para, sub) in _generated(dep.cfg(), tmp_path, monkeypatch).items():
        assert "process featurecount_unique{" in text and f"process run_{tool}{{" in text, tool
        assert "def de_peak_meta(){" in text and "workflow {\n" in text, tool
        assert "DEREPS" not in para, tool
        assert para["COMBO"] == "star" and para["SCOMBO"] == f"star/{tool}_DE", tool
        known = _depeaks(para)
        assert known == _from_snakemake(sub, tool), tool
        # and in plain words
        assert known["dir"] == "PEAKS/star/macs3" and known["type"] == "sorted_unique"
        assert known["samples"] == ["A/ip1", "A/ip2", "B/ip1", "B/ip2"]
        assert known["sample"] == {x: {"quant": "-O"} for x in known["samples"]}
        counts = ",".join(f"DE/star/{tool}_DE/Featurecounts/{x}_mapped_sorted_unique.counts.gz" for x in known["samples"])
        assert known["reps"]["args"] == ["-r=" + counts, "-c=g,g,h,h", "-t=std,std,std,std", "-b=1,1,1,1",
                                         "--paired=single,single,single,single"]
        assert re.fullmatch(r"TMP/reps_DE_[0-9a-f]{64}\.args", known["reps"]["file"])
        assert known["compare"] == "A-vs-B:g-vs-h" and known["comps"] == ["A-vs-B"]
        assert known["spike"] is False and known["depara"] == ""
        # cutoffs as the strings of the config, a parameter of their own would reach
        # Nextflow as a number
        assert known["pv"] == "0.05" and known["lfc"] == "1.5"


def test_gene_mode_generates_the_gene_templates(tmp_path, monkeypatch):
    for tool, (text, para, _sub) in _generated(dep.cfg(counton=None), tmp_path, monkeypatch).items():
        assert "DEPEAKS" not in para and "DEPEAKS" not in text, tool
        assert "de_peak_meta" not in text and "process featurecount_unique{" not in text, tool
        assert para["DEREPS"].startswith("'-r in1_mapped_sorted_unique.counts.gz,ip1_mapped_sorted_unique.counts.gz,"), tool
        assert "-c g_in,g,g,h_in,h,h " in para["DEREPS"], tool
        # the body of the generated file is the template of gene mode
        template = "\n".join(comment_remover(pk._read(f"{tool}_DE.nf").splitlines()))
        for line in template.splitlines():
            if line.startswith("process "):
                assert line in text, (tool, line)
        # without DE.EXCLUDE the DE samples are the samples of the run
        assert para["DESAMPLES"] == para["LONGSAMPLES"] == "A/in1,A/ip1,A/ip2,B/in1,B/ip1,B/ip2", tool


@pytest.mark.parametrize("comparable", [True, False], ids=["comparable", "all_vs_all"])
def test_gene_mode_excludes_samples(tmp_path, monkeypatch, comparable):
    """DE.EXCLUDE in gene mode. Snakemake takes the samples out in the template (DESAMPLES)
    and compares the groups that are left; Nextflow gets the same samples as the parameter
    DESAMPLES, counts those, and its replicates and comparisons are the ones of these
    samples. The other samples of the run stay what they are (LONGSAMPLES)."""
    for tool in TOOLS:
        smk = pk._read(f"{tool}_DE.smk")
        assert ("DESAMPLES = without_excluded(samplecond(config['SAMPLES'] if DEONPEAKS else SAMPLES, config), "
                "config, 'DE')") in smk, tool
        assert "comparison = comparable_as_string(config, 'DE', DESAMPLES)" in smk, tool
        template = "\n".join(comment_remover(pk._read(f"{tool}_DE.nf").splitlines()))
        assert "DESAMPLES = get_always('DESAMPLES') ? get_always('DESAMPLES').split(',') : LONGSAMPLES" in template.splitlines(), tool
        assert template.count("MAPPEDSAMPLES = DESAMPLES.collect{") == 3 and "LONGSAMPLES.collect{" not in template, tool
    config = dep.cfg(counton=None)
    config["DE"]["EXCLUDE"] = ["B/ip2", "in1"]
    if not comparable:
        del config["DE"]["COMPARABLE"]
    for tool, (text, para, sub) in _generated(config, tmp_path, monkeypatch).items():
        assert para["LONGSAMPLES"] == "A/in1,A/ip1,A/ip2,B/in1,B/ip1,B/ip2", tool
        assert para["DESAMPLES"] == "A/ip1,A/ip2,B/ip1", tool
        # the sub-config of Snakemake gives the same samples and the same comparisons
        assert sub["DE"]["EXCLUDE"] == ["B/ip2", "in1"], tool
        desamples = mp.without_excluded(para["LONGSAMPLES"].split(","), sub, "DE")
        assert ",".join(desamples) == para["DESAMPLES"], tool
        assert para["DECOMP"] == mp.comparable_as_string(sub, "DE", desamples), tool
        assert para["DECOMP"] == ("A-vs-B:g-vs-h" if comparable else "g-vs-h:g-vs-h,h-vs-g:h-vs-g"), tool
        assert para["DECOMPS"] == ",".join(x.split(":")[0] for x in para["DECOMP"].split(",")), tool
        # replicates: the count tables of the DE samples and their groups
        assert para["DEREPS"].startswith(
            "'-r ip1_mapped_sorted_unique.counts.gz,ip2_mapped_sorted_unique.counts.gz,ip1_mapped_sorted_unique.counts.gz "), tool
        assert "-c g,g,h " in para["DEREPS"] and "in1" not in para["DEREPS"], tool
        # the generated workflow counts the DE samples
        assert ("params.gDESAMPLES = get_always('DESAMPLES') ? get_always('DESAMPLES').split(',') : params.gLONGSAMPLES"
                in text), tool
        assert text.count("MAPPEDSAMPLES = params.gDESAMPLES.collect{") == 3, tool
        assert "params.gLONGSAMPLES.collect{" not in text, tool


def test_exclude_check_runs_for_both_engines():
    """A comparison left without samples stops the run before anything is generated, for
    Nextflow as for Snakemake: both read DE.EXCLUDE."""
    import MONSDA.RunMONSDA as mr

    assert list(inspect.signature(mp.check_de_exclude).parameters) == ["config"]
    main = inspect.getsource(mr.main)
    assert main.count("mp.check_de_exclude(config)") == 1 and "check_de_exclude(config, nextflow" not in main
    assert main.index("mp.check_de_counton(config)") < main.index("mp.check_de_exclude(config)")
    config = dep.cfg(counton=None)
    config["SETTINGS"]["B"]["GROUPS"] = ["h", "h2", "h_in"]
    config["DE"]["COMPARABLE"] = {"x": [["g"], ["h2"]]}
    config["DE"]["EXCLUDE"] = ["B/ip2"]
    with pytest.raises(dep.mu.ConfigError, match="comparison x of DE.COMPARABLE names the group h2"):
        mp.check_de_exclude(config)


def test_settings_of_the_peaks_run_reach_the_parameter(tmp_path, monkeypatch):
    """Layout per sample, tool options per condition, deduplicated BAMs, control genes,
    several comparisons: the answers are the ones the Snakemake sub-config gives."""
    config = dep.cfg()
    config["WORKFLOWS"] = "MAPPING,DEDUP,PEAKS,DE"
    config["DEDUP"] = {"TOOLS": {"picard": "picard"}}
    for cond in "AB":
        config["DEDUP"][cond] = {"picard": {"OPTIONS": {"JAVA": "", "DEDUP": ""}}}
    config["PEAKS"]["SEQUENCING"] = "single"
    config["PEAKS"]["B"]["macs3"]["SEQUENCING"] = "paired"
    config["DE"]["COMPARABLE"] = {"A-vs-B": [["g"], ["h"]], "B-vs-A": [["h"], ["g"]]}
    for tool in TOOLS:
        config["DE"]["A"][tool]["OPTIONS"]["DE"] = "controlgenes=spike.txt"
        config["DE"]["B"][tool]["OPTIONS"]["QUANT"] = "-O --fraction"
    for tool, (_text, para, sub) in _generated(config, tmp_path, monkeypatch).items():
        assert para["COMBO"] == "star-picard" and para["SCOMBO"] == f"star-picard/{tool}_DE", tool
        known = _depeaks(para)
        assert known == _from_snakemake(sub, tool, scombo="star-picard"), tool
        assert known["dir"] == "PEAKS/star-picard/macs3" and known["type"] == "sorted_unique_dedup"
        assert known["sample"] == {
            "A/ip1": {"quant": "-O"}, "A/ip2": {"quant": "-O"},
            "B/ip1": {"quant": "-O --fraction", "paired": True}, "B/ip2": {"quant": "-O --fraction", "paired": True},
        }
        assert known["reps"]["args"][0].endswith("B/ip2_mapped_sorted_unique_dedup.counts.gz")
        assert known["compare"] == "A-vs-B:g-vs-h,B-vs-A:h-vs-g" and known["comps"] == ["A-vs-B", "B-vs-A"]
        assert known["spike"] is True and known["depara"] == "controlgenes=spike.txt"


def test_condition_with_controls_only_is_no_de_condition(tmp_path, monkeypatch):
    """The inputs are the samples of a condition without entry in PEAKS and DE: generated
    without it, as for Snakemake."""
    generated = _generated(dep.cfg_inputs(), tmp_path, monkeypatch, names=dep.INPUT_NAMES)
    for tool, (_text, para, sub) in generated.items():
        known = _depeaks(para)
        assert known == _from_snakemake(sub, tool), tool
        assert known["samples"] == ["A/ip1", "A/ip2", "B/ip1", "B/ip2"], tool
        assert "C/" not in para["DEPEAKS"] and "C/" not in para["SAMPLES"], tool
