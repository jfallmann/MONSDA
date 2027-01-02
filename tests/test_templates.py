"""Static convention checks on the workflow templates.

These do not need snakemake, nextflow or any tool binary, they only read the
templates in ``workflows/``. Each check corresponds to a class of bug that has
already shipped at least once, see the docstrings of the individual tests.
"""

import gzip
import re
import shlex
import subprocess
from pathlib import Path

import pytest

import MONSDA.Params
import MONSDA.Workflows
from MONSDA.Utils import comment_remover

REPO = Path(__file__).resolve().parents[1]
WORKFLOWS = REPO / "workflows"

UPSTREAM = "(?:MAPPED|TRIMMED_FASTQ|DEDUP_FASTQ|UNMAPPED)"
POSTDIR = re.compile(r'"(?:COUNTS|DE|DEU|DAS|DTU|PEAKS|TRACKS|FUSIONS|CIRCS|BED)/')

SECTION = re.compile(r"^\s*(\w+):")
SECTION_KEYS = {
    "input", "output", "log", "params", "conda", "container", "threads",
    "shell", "run", "script", "message", "priority", "resources", "benchmark",
    "group", "retries", "wildcard_constraints", "shadow", "envmodules",
    "cache", "default_target", "localrule", "wrapper", "notebook",
}
EXPAND = re.compile(r'expand\(\s*(?:f?")([^"]*)"\s*,\s*([^)]*)\)')
RULEHEAD = re.compile(r"^(\s*)(?:rule|checkpoint)\s+(\w+)\s*:\s*$")

NFWORKFLOW = re.compile(
    r"^workflow\s+(?:COUNTING|DE|DEU|DAS|DTU|PEAKS|TRACKS|FUSIONS|CIRCS)\s*\{"
)
NFUPSTREAM = re.compile(UPSTREAM + r"/\$\{SCOMBO\}")


def _string_literals(text):
    """(line, source text) of every string literal of a Python or Snakemake source. From
    Python 3.12 on an f-string is no STRING token but a run of tokens from FSTRING_START to
    FSTRING_END: it is given as a whole, with the literals of its replacement fields."""
    import io
    import tokenize

    fstart, fend = getattr(tokenize, "FSTRING_START", None), getattr(tokenize, "FSTRING_END", None)
    lines = text.splitlines(keepends=True)
    depth, first = 0, None
    for tok in tokenize.generate_tokens(io.StringIO(text).readline):
        if fstart is not None and tok.type == fstart:
            if depth == 0:
                first = tok.start
            depth += 1
        elif fend is not None and tok.type == fend:
            depth -= 1
            if depth == 0:
                part = lines[first[0] - 1:tok.end[0]]
                part[-1] = part[-1][:tok.end[1]]
                part[0] = part[0][first[1]:]
                yield first[0], "".join(part)
        elif tok.type == tokenize.STRING and depth == 0:
            yield tok.start[0], tok.string


def _invalid_escapes(text, name):
    """The string literals Python warns about: each is compiled with warnings as errors."""
    import warnings

    bad = []
    for line, literal in _string_literals(text):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            try:
                compile(literal, name, "eval")
            except SyntaxError as err:
                bad.append(f"{name}:{line}: {err.msg}")
    return bad


def test_smk_templates_hold_no_invalid_escape_sequence():
    """Python keeps the backslash of an escape it does not know (``\\_``, ``\\s``, ``\\.`` in
    the sed and perl calls of a shell) and warns: every start of a generated workflow that
    holds such a line printed ``SyntaxWarning: invalid escape sequence``, and Python says
    such a literal will be an error. The templates write that backslash twice, which is
    the same string. Every string literal is compiled with warnings as errors."""
    bad = []
    for path in sorted(WORKFLOWS.glob("*.smk")):
        bad += _invalid_escapes(path.read_text(), path.name)
    assert not bad, bad


@pytest.mark.parametrize("source,lines", [
    ('a = "x\\_y"\n', [1]),
    ('a = 1\nb = f"x\\_{a}"\n', [2]),
    ('a = 1\nb = f"""{a}\n  x\\.{a}"""\n', [2]),
    ('a = 1\nb = f"{a:>{a}}{f"{a}\\s"}"\n', [2]),
    ('a = 1\nb = f"{"x\\_y"}{a}"\n', [2]),
    ('a = "x\\\\_y"\nb = f"x\\\\_{a}\\n"\nc = r"x\\_y"\nd = rf"x\\_{a}"\n', []),
])
def test_the_check_of_the_escape_sequences_reads_every_kind_of_literal(source, lines):
    """A plain literal and an f-string (also one over two lines, a nested one and a literal
    in a replacement field) with an invalid escape are found; a backslash that is written
    twice and a raw literal are none."""
    import sys

    if sys.version_info < (3, 12) and 'f"{' in source:
        pytest.skip("a quote of the same kind inside an f-string needs Python 3.12")
    found = _invalid_escapes(source, "x.smk")
    assert [int(x.split(":")[1]) for x in found] == lines, found


def _postprocess_smk():
    """Templates that write into a postprocessing result directory."""
    return sorted(p for p in WORKFLOWS.glob("*.smk") if POSTDIR.search(p.read_text()))


def _postprocess_nf():
    """Templates that define a postprocessing sub-workflow."""
    out = []
    for path in sorted(WORKFLOWS.glob("*.nf")):
        lines = path.read_text().split("\n")
        start = next((i for i, l in enumerate(lines) if NFWORKFLOW.match(l)), None)
        if start is not None:
            out.append((path, lines, start))
    return out


def test_postprocess_smk_inputs_use_scombo():
    """Upstream inputs of a postprocessing rule live under the mapping combo.

    In a postprocessing sub-workflow ``combo`` is ``<mappingcombo>/<tool>`` and
    ``scombo`` is ``<mappingcombo>``, so anything read back from ``MAPPED/``,
    ``TRIMMED_FASTQ/`` or ``DEDUP_FASTQ/`` has to be expanded with ``scombo``.
    Using ``{combo}`` there looks for the files under a subdirectory named after
    the postprocessing tool, which never exists.
    """
    bad = []
    for path in _postprocess_smk():
        section = None
        for lineno, line in enumerate(path.read_text().split("\n"), 1):
            if line.lstrip().startswith("#"):
                continue
            match = SECTION.match(line)
            if match and match.group(1) in SECTION_KEYS:
                section = match.group(1)
            elif line and not line[0].isspace():
                section = None
            if section != "input":
                continue
            for call in EXPAND.finditer(line):
                pattern, kwargs = call.group(1), call.group(2)
                for placeholder in re.findall(UPSTREAM + r"/\{(s?combo)\}", pattern):
                    bound = re.search(r"\b%s\s*=\s*(\w+)" % placeholder, kwargs)
                    if (bound.group(1) if bound else None) != "scombo":
                        bad.append(
                            f"{path.name}:{lineno}: upstream {{{placeholder}}} is not "
                            f"bound to scombo"
                        )
            if re.search(UPSTREAM + r"/\{combo\}", EXPAND.sub("", line)):
                bad.append(
                    f"{path.name}:{lineno}: upstream path uses {{combo}}, expand it "
                    f"with scombo instead: {line.strip()[:80]}"
                )
    assert not bad, "postprocessing inputs read from the wrong combo:\n" + "\n".join(bad)


def test_smk_rules_have_a_body():
    """A rule header directly followed by another header is a copy/paste slip.

    ``annotatebed.smk`` carried a duplicated ``rule BamToBed:`` line, which the
    snakemake parser happily accepts, silently dropping one of the two.
    """
    bad = []
    for path in sorted(WORKFLOWS.glob("*.smk")):
        previous = None
        for lineno, line in enumerate(path.read_text().split("\n"), 1):
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            match = RULEHEAD.match(line)
            if match and previous is not None:
                bad.append(
                    f"{path.name}:{lineno}: rule {match.group(2)!r} directly follows "
                    f"rule header {previous!r}, the first one has no body"
                )
            previous = match.group(2) if match else None
    assert not bad, "rule without a body:\n" + "\n".join(bad)


def test_postprocess_nf_builds_its_own_channels():
    """Postprocessing nextflow workflows must not consume ``collection``.

    ``RunMONSDA`` calls every postprocessing sub-workflow as ``SUBWORK(dummy())``
    where ``dummy`` is just ``LOGS/MONSDA.log``. A workflow that filters or maps
    ``collection`` therefore ends up with an empty channel and silently runs on
    no sample at all. The upstream files have to be listed from ``*SAMPLES``.
    """
    bad = []
    for path, lines, start in _postprocess_nf():
        body = [l for l in lines[start:] if not re.match(r"^\s*take:\s*collection", l)]
        source = "\n".join(body)
        if re.search(r"\bcollection\b", source):
            bad.append(
                f"{path.name}: consumes 'collection', which only ever carries the "
                f"MONSDA log dummy"
            )
        if not re.search(r"\b(\w*SAMPLES\b|dtu_reads\()", source):
            bad.append(f"{path.name}: builds no input channel from a *SAMPLES list")
    assert not bad, "postprocessing workflow never reaches a sample:\n" + "\n".join(bad)


def test_postprocess_nf_upstream_paths_use_combo():
    """In nextflow the combo variables carry the opposite meaning.

    ``--COMBO`` is the mapping combo and ``--SCOMBO`` is
    ``<mappingcombo>/<tool>``, so upstream files are read from ``${COMBO}`` and
    only results are published under ``${SCOMBO}``.
    """
    bad = []
    for path, lines, start in _postprocess_nf():
        for lineno, line in enumerate(lines[start:], start + 1):
            if NFUPSTREAM.search(line):
                bad.append(
                    f"{path.name}:{lineno}: upstream path uses ${{SCOMBO}}, must be "
                    f"${{COMBO}}: {line.strip()[:80]}"
                )
    assert not bad, "upstream nextflow path uses the wrong combo:\n" + "\n".join(bad)


def test_picard_dedup_adds_missing_read_groups():
    for name in ("picard_dedup.smk", "picard_dedup.nf"):
        text = (WORKFLOWS / name).read_text()
        assert "AddOrReplaceReadGroups" in text
        assert "MarkDuplicates" in text


@pytest.mark.parametrize("ext", ["nf", "smk"])
def test_dexseq_annotation_is_read_from_its_file(ext):
    """HTSeq takes an annotation for GFF3 if its name does not end with .gtf or .gtf.gz, a pipe for
    example: the quotes of a GTF stayed in the gene names and featureCounts found none."""
    call = re.search(r"prepare_deu_annotation\.py .*", (WORKFLOWS / f"dexseq_DEU.{ext}").read_text()).group(0)
    assert ("{input.anno} {output.deugtf}" if ext == "smk" else "$anno $da") in call


def test_names_of_joined_genes_are_the_same_in_every_run():
    """The order of a set of names changes from run to run."""
    script = (REPO / "scripts/Analysis/DEU/prepare_deu_annotation.py").read_text()
    joined = re.findall(r"\"\+\"\.join\((\w+)", script)
    assert joined == ["sorted", "sorted"], joined


def test_the_scripts_hold_nothing_that_looks_like_a_comment():
    """MONSDA takes the comments out of a template line by line (comment_remover), and in a
    command ``/* . && mv Report_*/`` is one: ``mv Tables/* . && mv Report_*/* .`` became
    ``mv Tables* .``, which stops the run."""
    for path in sorted(WORKFLOWS.glob("*.nf")) + sorted(WORKFLOWS.glob("*.smk")):
        text = path.read_text()
        scripts = re.findall(r'"""(.*?)"""', text, flags=re.S) if path.suffix == ".nf" else [text]
        for line in "\n".join(scripts).splitlines():
            assert not line.strip() or comment_remover([line]) == [line], (path.name, line)


@pytest.mark.parametrize("name,task", [
    *((name, task) for name in ("deseq2_DE", "edger_DE", "dexseq_DEU", "edger_DEU", "edger_DAS", "diego_DAS") for task in ("filter_significant", "create_summary_snippet")),
    *((name, "create_summary_snippet") for name in ("dexseq_DTU", "drimseq_DTU", "spit_DTU"))])
def test_log_has_the_same_name_with_both_engines(name, task):
    tool, step = name.split("_")
    rule = re.split(rf"rule {task}\w*:", (WORKFLOWS / f"{name}.smk").read_text())[1]
    process = (WORKFLOWS / f"{'dtu_base' if step == 'DTU' else name}.nf").read_text().split(f"process {task}{{")[1]
    process = process.replace('"+"$DTUENV".split(\'_\')[0]+"', tool)
    smk, nf = (re.search(r'"LOGS/([^"]+)"', x)[1] for x in (rule, process))
    assert nf.replace("${SCOMBO}", "{combo}") == smk


def test_the_file_log_of_a_process_is_published():
    """indexOf("log") of this name is 0, not more"""
    lost = [(path.name, task.split("{")[0]) for path in sorted(WORKFLOWS.glob("*.nf")) for task in path.read_text().split("\nprocess ")[1:]
            if 'path "log"' in task and re.search(r"""indexOf\("log"\) *> *0""", task)]
    assert lost == []


def test_diego_nextflow_shell_has_valid_quoting():
    text = (WORKFLOWS / "diego_DAS.nf").read_text()
    assert "awk \\'" not in text
    assert "sed \\'" not in text
    assert "cut -f1" in text


def test_nextflow_shell_avoids_header_channel_names():
    """The generator rewrites bare global channel names (e.g. dummy) to calls,
    which broke `touch Figures/dummy` as `Figures/dummy()` in the DTU shells."""
    header = (WORKFLOWS / "header.nf").read_text()
    chans = set(re.findall(r"^(\w+)\s*=\s*Channel\.", header, re.M))
    pat = re.compile(r"(?:touch|ln -f?s?|mkdir -p)\s+[^\n&;|]*?/(" + "|".join(chans) + r")\b")
    for f in WORKFLOWS.glob("*_DTU.nf"):
        assert not pat.search(f.read_text()), f.name


def test_rep_key_ignores_mapped_suffix():
    """oarfish gene counts are named <sample>.counts.gz while REPS lists the
    featureCounts style <sample>_mapped_sorted_unique.counts.gz."""
    header = (WORKFLOWS / "header.nf").read_text()
    assert "_mapped_sorted(_unique)?$" in header


def test_checks_cover_all_templates():
    """Guard against the selectors silently matching nothing."""
    assert len(_postprocess_smk()) > 20
    assert len(_postprocess_nf()) > 20


def test_multiqc_does_not_ignore_linked_inputs():
    """Nextflow publishes QC files as links, which MultiQC must scan."""
    for name in ("multiqc.nf", "multiqc.smk"):
        text = (WORKFLOWS / name).read_text()
        assert not re.search(r"\bmultiqc\b[^\n]*\s-s(?:\s|$)", text), name


def test_rustqc_multiqc_includes_deduplicated_bams():
    """RustQC's FeatureCounts QC must also run on the deduplicated BAMs."""
    rustqc = (WORKFLOWS / "rustqc.smk").read_text()
    multiqc = (WORKFLOWS / "multiqc.smk").read_text()
    generator = Path(MONSDA.Workflows.__file__).read_text()

    assert '"MAPPED/{combo}/{file}_mapped_{type}_dedup.bam"' in rustqc
    assert "'rustqc_dedupmapped'" in multiqc and "type=['sorted', 'sorted_unique']" in multiqc
    assert generator.count(
        'rustqc_mapping_channel += ".concat(DEDUPBAM.out.dedup)"'
    ) == 2


def test_qc_trimming_and_dedup_use_step_sequencing():
    smk_header = (WORKFLOWS / "header.smk").read_text()
    nf_header = (WORKFLOWS / "header.nf").read_text()
    for name in ("QC_PAIRED", "TRIMMING_PAIRED", "DEDUP_PAIRED"):
        assert name in smk_header
    for name in ("QCPAIRED", "TRIMMINGPAIRED", "DEDUPPAIRED"):
        assert name in nf_header

    assert "QC_PAIRED == 'paired'" in (WORKFLOWS / "fastqc.smk").read_text()
    assert "reads_for_mode(collection, QCPAIRED)" in (WORKFLOWS / "fastqc_dedup.nf").read_text()


    assert "TRIMMING_PAIRED == 'paired'" in (WORKFLOWS / "trimgalore.smk").read_text()
    assert "TRIMMINGPAIRED == 'paired'" in (WORKFLOWS / "trimgalore.nf").read_text()
    assert "DEDUP_PAIRED == 'paired'" in (WORKFLOWS / "umitools.smk").read_text()
    assert "DEDUPPAIRED == 'paired'" in (WORKFLOWS / "umitools.nf").read_text()

    rustqc_smk = (WORKFLOWS / "rustqc.smk").read_text()
    rustqc_nf = (WORKFLOWS / "rustqc.nf").read_text()
    assert "rustqc_stranded(QC_STRANDED)" in rustqc_smk
    assert "rustqc_stranded(QCSTRANDED" in rustqc_nf


@pytest.mark.parametrize("settings,expected", [
    ({}, None),
    ({"ANNOTATION": None}, None),
    ({"ANNOTATION": {}}, None),
    ({"ANNOTATION": {"GTF": "", "GFF": ""}}, ""),
    ({"ANNOTATION": {"GTF": "", "GFF": "a.gff.gz"}}, "a.gff.gz"),
    ({"ANNOTATION": {"GTF": "a.gtf.gz", "GFF": "a.gff.gz"}}, "a.gtf.gz"),
    ({"ANNOTATION": {"GFF": "a.gff.gz"}}, "a.gff.gz"),
])
def test_header_smk_reads_settings_without_annotation(settings, expected):
    """SETTINGS without the key ANNOTATION stopped every sub-workflow with "argument of type
    'NoneType' is not iterable". No annotation is what empty GTF and GFF say as well: the step
    runs without one."""
    lines = (WORKFLOWS / "header.smk").read_text().splitlines()
    anno = [x for x in lines if x.startswith("ANNO = ")]
    assert len(anno) == 1, anno
    # the fallback of every step to the annotation of SETTINGS is the same expression
    fallback = {x.strip() for x in lines if x.strip().startswith("ANNOTATION = ANNO.get(")}
    assert len(fallback) == 1, fallback
    scope = {"SETTINGS": settings}
    exec(anno[0], scope)
    exec(fallback.pop(), scope)
    assert scope["ANNOTATION"] == expected and not (expected is None and scope["ANNOTATION"])


def test_nf_fetch_params_reads_settings_without_annotation():
    """The Nextflow side of the same lines of header.smk: the parameters of a sub-workflow
    are computed with the annotation of SETTINGS, a missing key is no annotation."""
    import inspect

    source = inspect.getsource(MONSDA.Workflows.nf_fetch_params)
    assert 'ANNO = SETTINGS.get("ANNOTATION") or {}' in source
    assert 'SETTINGS.get("ANNOTATION")\n' not in source
    assert "ANNO = SETTINGS.get('ANNOTATION') or {}" in (WORKFLOWS / "header.smk").read_text()


def test_bwa_nf_builds_the_index_with_the_first_word_of_the_binary():
    """The binary of "bwa mem" reaches the template as bwa_mem. MONSDA folds the assignments
    of a global of a template into one when it writes the workflow, so the index binary,
    taken from MAPBIN by a split at '_', saw 'bwa mem' and the index was built with
    'bwa mem index'. bwa.smk builds it with the first word, MAPPERBIN.split(' ')[0]."""
    text = MONSDA.Workflows.nf_paramize((WORKFLOWS / "bwa.nf").read_text())
    lines = text.splitlines()
    mapbin = [x for x in lines if x.startswith("params.gMAPBIN = ")]
    assert len(mapbin) == 1 and "MAPBIN = MAPBIN.replace('_', ' ')" in mapbin[0], mapbin
    idxbin = "params.gIDXBIN = params.gMAPBIN.tokenize('_ ')[0]"
    assert lines.count(idxbin) == 1 and lines.index(mapbin[0]) < lines.index(idxbin)
    assert "${params.gIDXBIN} index -p " in text
    assert "indexer = MAPPERBIN.split(' ')[0]" in (WORKFLOWS / "bwa.smk").read_text()
    # tokenize of Groovy splits at every character of its argument
    for binary in ("bwa_mem", "bwa mem", "bwa"):
        assert [x for x in re.split("[_ ]", binary) if x][0] == "bwa"
    # no other template takes a word of a global at '_' after it was folded
    checked = 0
    for path in sorted(WORKFLOWS.glob("*.nf")):
        template = path.read_text()
        if not re.search(r"^MAPBIN = ", template, flags=re.M):
            continue
        checked += 1
        generated = MONSDA.Workflows.nf_paramize(template)
        assert not re.search(r"^params\.g\w+ = params\.g\w+\.split\('_'\)", generated, flags=re.M), path.name
    assert checked > 10


@pytest.mark.parametrize("mapper", ["star", "rustar"])
def test_star_nf_writes_the_unmapped_reads_of_both_mates(tmp_path, mapper):
    """The single-cell script called ``at`` instead of ``cat`` for the second mate."""
    scripts = re.findall(r"touch \$\{fn\}\.Unmapped.*_R2_unmapped\.fastq\.gz", (WORKFLOWS / f"{mapper}.nf").read_text())
    assert len(scripts) == 2
    for number, script in enumerate(scripts):
        for mate in "12":
            (tmp_path / f"{number}.Unmapped.out.mate{mate}").write_text(f"@r1 {mate}\nACGT\n+\nIIII\n")
        script = script.replace("${fn}", str(number)).replace('\\"', '"').replace("\\\\", "\\")
        subprocess.run(["bash", "-uec", script], cwd=tmp_path, check=True)
        for mate in "12":
            with gzip.open(tmp_path / f"{number}_R{mate}_unmapped.fastq.gz", "rt") as handle:
                assert handle.read() == f"@r1 {mate}\nACGT\n+\nIIII\n"


def test_nf_mapper_and_peak_templates_read_the_option_names_monsda_passes():
    """MONSDA passes the options of a tool as --<tool>_params_<KEY>, the tool being its key
    in TOOLS (nf_tool_params). bwa2.nf and bwameth.nf, copies of bwa.nf, read
    bwa_params_INDEX and bwa_params_MAP, piranha.nf read peaks_PEAKS_params_*: the options
    of the config never reached the tool under Nextflow, while Snakemake applies them
    (tool_params(..., MAPPERENV) and tool_params(..., PEAKENV))."""
    wrong, checked = [], 0
    for path in sorted(WORKFLOWS.glob("*.nf")):
        text = path.read_text()
        step = next((s for s in ("MAPPING", "PEAKS") if f"get_always('{s}ENV')" in text), None)
        read = sorted(set(re.findall(r"get_always\('(\w+?)_params_(\w+)'\)", text)))
        if not step or not read:
            continue
        checked += 1
        # the template of a tool is <tool>.nf, segemehl3bisulfite has segemehl3_bisulfite.nf
        tool = path.stem.replace("_bisulfite", "bisulfite")
        config = {
            "SETTINGS": {"A": {"SAMPLES": ["s1"]}},
            step: {"A": {tool: {"OPTIONS": {key: "-x" for _, key in read}}}},
        }
        passed = shlex.split(MONSDA.Workflows.nf_tool_params("A/s1", "A", config, step, tool, tool, None, None))
        wrong += [f"{path.name}: {prefix}_params_{key}" for prefix, key in read if f"--{prefix}_params_{key}" not in passed]
    assert not wrong, wrong
    assert checked > 15


def test_multiqc_call_is_the_same_in_both_engines():
    """MultiQC puts a title (tool option MULTI) in front of the file name of the report and
    names the data after it. The report is a target of the run, so the name of the report
    and of the data are set after the tool option, in the rule and in the process."""
    [smk] = re.findall(r"(multiqc -f .*?) -o ", (WORKFLOWS / "multiqc.smk").read_text())
    [nf] = re.findall(r"(multiqc -f .*?) -o ", (WORKFLOWS / "multiqc.nf").read_text())
    smk, nf = smk.replace('\\"', '"').replace("{params.qpara}", "MULTI"), nf.replace("$MQCPARAMS", "MULTI")
    assert smk == nf.replace("\\$", "$")
    assert smk.endswith(' MULTI $MODS -n multiqc_report.html --cl-config "data_dir_name: multiqc_data" -k json -z')
    # raw and trimmed reads keep names of their own
    assert "'.idxstats'" in smk and "_trimmed" not in smk


def test_sra_nextflow_prefetch_uses_unambiguous_groovy_filename():
    text = (WORKFLOWS / "sra.nf").read_text()
    assert "${reads}/${reads}.sra" in text


def test_kingfisher_templates_emit_mate_suffixes_like_sra():
    smk = (WORKFLOWS / "kingfisher.smk").read_text()
    nf = (WORKFLOWS / "kingfisher.nf").read_text()
    assert 'expand("FASTQ/{{srafile}}_{read}.fastq.gz", read=[\'R1\',\'R2\'])' in smk
    assert "_1.fastq.gz" in smk and "_R1.fastq.gz" in nf
    assert "workflow FETCH{" in nf
    assert "emit:\n    fetched" in nf
    assert "-f fastq.gz" in smk and "-f fastq.gz" in nf


def test_nf_json_manifests_use_classic_slurper():
    """The LazyMap of JsonSlurper is not thread safe, DEMUX crashed once several pools
    read their manifest concurrently. Nextflow templates parse JSON with JsonSlurperClassic.
    """
    lazy = re.compile(r"\bJsonSlurper\s*\(")
    offenders = sorted(p.name for p in WORKFLOWS.glob("*.nf") if lazy.search(p.read_text()))
    assert offenders == [], offenders
    for name in ("guppy.nf", "dorado.nf", "demux_common.nf"):
        assert "groovy.json.JsonSlurperClassic().parse(" in (WORKFLOWS / name).read_text(), name


def _read_template(name):
    return (WORKFLOWS / name).read_text()


def test_macs_templates_support_broad_peaks():
    """With --broad in FINDPEAKS MACS writes *_peaks.broadPeak and no narrowPeak, so the
    extension must come from a variable instead of being hardcoded in the gzip step.
    """
    for name in ["macs2.smk", "macs3.smk", "macs2.nf", "macs3.nf"]:
        text = _read_template(name)
        assert "_peaks.narrowPeak" not in text, name
        assert "broadPeak" in text and "narrowPeak" in text, name
        # the variable is used in the shell/script, not only defined
        used = "_peaks.{params.peakext}" if name.endswith(".smk") else "_peaks.$pe"
        assert used in text, name
        # exact option match, --broad-cutoff alone does not switch MACS to broad peaks
        if name.endswith(".smk"):
            assert "'--broad' in str(" in text and ".split()" in text, name
        else:
            assert "peakparams.tokenize().contains('--broad')" in text, name


def test_macs_nf_input_format_matches_snakemake():
    """BAMPE for paired data, BAM otherwise, for every BAM type and in both engines (the
    unique BAMs of paired-end data hold complete pairs). The old
    test fn.indexOf("unique") == 0 was never true, so Nextflow always used BAM.
    """
    # Nextflow: the answer of MONSDA.Params.peak_bam_format for the sample and the BAM type,
    # worked out when the workflow is generated (PEAKBAMS). One PEAKPAIRED for the whole
    # run gave every condition the layout of the first one.
    for name in ["macs2.nf", "macs3.nf"]:
        text = _read_template(name)
        assert 'indexOf("unique")' not in text, name
        assert "PEAKPAIRED" not in text, name
        assert "sample_meta('PEAKBAMS', sample).format[type]" in text, name
    # Snakemake: the same function, asked in the rule for the sample and the BAM type; it
    # resolves the layout for the condition of the sample, see test_peaks_pairing
    for name in ["macs2.smk", "macs3.smk"]:
        assert ("mapmode = lambda wildcards: peak_bam_format(wildcards.file, wildcards.type, config, PEAKENV, "
                "PEAKCONTROLPOOL)") in _read_template(name)


def test_peaktobedg_outputs_match_shell():
    """The shell of PeakToBedg writes {output.tre}, the output must be called tre."""
    for name in ["macs2.smk", "macs3.smk", "peaks.smk", "piranha.smk", "scyphy.smk"]:
        assert "trw = temp(" not in _read_template(name), name


def test_macs_nf_options_use_the_tool_specific_param_names():
    """MONSDA passes the tool options as --<tool>_params_<STEP>, so a macs3 template that
    reads macs_params_FINDPEAKS never sees them (and --broad was silently dropped).
    FINDPEAKS is looked up for the condition of each sample, sample_params() of header.nf
    builds the name from the tool.
    """
    for tool in ("macs2", "macs3"):
        text = _read_template(f"{tool}.nf")
        assert f"sample_params('{tool}', 'FINDPEAKS', sample)" in text, tool
        assert f"get_always('{tool}_params_PREPROCESS')" in text, tool
        assert "'macs_params_" not in text, tool


def test_macs_nf_options_follow_the_condition_of_the_sample():
    """Snakemake reads FINDPEAKS with tool_params(wildcards.file, ...), i.e. for the
    condition of each sample. One global option string for the whole post-processing
    sub-workflow gave every condition the options (and --broad) of the first one.
    """
    for smk, nf in MACS_PAIRS:
        tool = smk.split(".")[0]
        smktext, text = _read_template(smk), _read_template(nf)
        # every option set the Snakemake rules look up per sample
        keys = set(re.findall(
            r"tool_params\(wildcards\.file, None, config, \"PEAKS\", PEAKENV\)\.get\('OPTIONS', \{\}\)\.get\('(\w+)'",
            smktext))
        assert keys == {"FINDPEAKS"}, (smk, keys)
        assert smktext.count("tool_params(wildcards.file") == 2, smk
        for key in keys:
            assert f"sample_params('{tool}', '{key}', sample)" in text, (nf, key)
            # no global option string left that a process could use instead
            assert f"get_always('{tool}_params_{key}')" not in text, (nf, key)
        assert "PEAKSPARAMS" not in text, nf
        assert "-f $mapmode $peakparams 2>> $ol" in text, nf
    assert set(MONSDA.Workflows.NF_CONDPARAMS_TOOLS) >= {"macs2", "macs3"}
    header = _read_template("header.nf")
    assert "def sample_params(tool, key, sample){" in header
    assert "get_always(tool+'_condparams')" in header


def test_macs_nf_generatetrack_fails_with_any_failing_call():
    """The GenerateTrackDb.py calls of all samples run in one task. As separate lines only
    the exit status of the last one counted under bash -ue, a failed call for another
    sample went unnoticed. They have to be chained.
    """
    for _, nf in MACS_PAIRS:
        body = _read_template(nf).split("process GenerateTrack{")[1].split("\nworkflow ")[0]
        assert "}.join(' && ')" in body, nf
        assert ".join('\\n" not in body, nf
        assert re.search(r'"""\s+mkdir -p LOGS; touch LOGS/MONSDA\.log\s+\$calls\s+"""', body), nf


def test_macs_smk_writes_one_hub_for_all_conditions():
    """The hub covers all conditions, so its files carry no condition in the name
    (TRACKS/PEAKS/<combo>/{trackdb,genomes,hub}.txt, GenerateTrackDb.py appends the names to
    -i) and its ID and labels are the collapsed conditions, not the first condition or
    the sample that happened to be processed last. One job writes it in sorted order.
    """
    for name in ["macs2.smk", "macs3.smk"]:
        text = _read_template(name)
        tool = name.split(".")[0]
        body = text.split("rule GenerateTrack:")[1]
        assert "SETS" not in body, name
        assert "PEAKHUB = peak_hub_id(PEAKPOOL, config)" in text, name
        assert ("hub = expand(\"TRACKS/PEAKS/{combo}/{hubfile}.txt\", combo=combo, "
                "hubfile=['trackdb', 'genomes', 'hub'])") in body, name
        assert (f"calls = peak_track_calls(samplecond(PEAKSAMPLES, config), PEAKTYPES, combo, '{tool}', "
                "os.path.abspath(BINS), REFDIR, PEAKHUB)") in body, name
        assert 'shell: "rm -f {output.hub}; {params.calls}"' in body, name
        # no wildcards: one job for all samples
        assert "wildcards" not in body and "{file}_peak_{type}.fw.bw.trackdone\", combo=combo" in body, name


MACS_PAIRS = [("macs2.smk", "macs2.nf"), ("macs3.smk", "macs3.nf")]
SMK_MACS_PATH = re.compile(r'"((?:PEAKS|TRACKS/PEAKS|LOGS)/\{combo\}/[^"]*)"')


def _smk_macs_paths(text):
    """Output and log paths of the rules of a macs Snakemake template, in Nextflow
    notation. temp() files and the expand() targets of themall are left out."""
    paths = set()
    for line in text.splitlines():
        if "expand(" in line:
            continue
        for match in SMK_MACS_PATH.finditer(line):
            if line[: match.start()].rstrip().endswith("temp("):
                continue
            paths.add(
                match.group(1)
                .replace("{combo}", "${SCOMBO}")
                .replace("{file}", "${sample}")
                .replace("{type}", "${type}")
            )
    return paths


def test_macs_nf_publishes_by_sample_key():
    """A post-processing sub-workflow covers all conditions, CONDITION is only the first
    one. Publishing below it puts the samples of the other conditions into the wrong
    directory, so every per sample process has to carry the sample key instead.
    """
    for _, name in MACS_PAIRS:
        text = _read_template(name)
        assert "CONDITION" not in text, name
        # logs were tested with filename == ".log" and never published
        assert 'filename == ".log"' not in text, name
        # no pairing of separate forward and reverse channels by arrival order
        assert "collate(" not in text, name
        for process in re.split(r"^process ", text, flags=re.M)[1:]:
            pname = process.split("{")[0].strip()
            body = process.split("\nworkflow ")[0]
            if pname == "GenerateTrack":
                continue
            assert re.search(r"input:\s+tuple val\(sample\), val\(type\), ", body), (name, pname)
            assert re.search(r"output:\s+tuple val\(sample\), val\(type\), ", body), (name, pname)


def test_macs_nf_paths_equal_snakemake():
    """Snakemake is the reference: every output and log path of the macs rules has to be
    a literal publish path of the Nextflow template, with {combo} = ${SCOMBO},
    {file} = ${sample} (the sample key) and {type} = ${type}.
    """
    for smk, nf in MACS_PAIRS:
        paths = _smk_macs_paths(_read_template(smk))
        tool = smk.split(".")[0]
        # guard against a regex that silently finds nothing
        assert "PEAKS/${SCOMBO}/${sample}_peak_${type}.bed.gz" in paths, smk
        assert "PEAKS/${SCOMBO}/${sample}_peak_seq_${type}.bed.gz" in paths, smk
        assert "PEAKS/${SCOMBO}/${sample}_peak_anno_${type}.bed.gz" in paths, smk
        assert "TRACKS/PEAKS/${SCOMBO}/${sample}_peak_${type}.re.bw" in paths, smk
        assert f"LOGS/${{SCOMBO}}/${{sample}}/PEAKS/{tool}/peak2ucsc_${{type}}.log" in paths, smk
        assert len([x for x in paths if x.startswith("LOGS/")]) == 6, sorted(paths)
        text = _read_template(nf)
        for path in sorted(paths):
            assert f'"{path}"' in text, (nf, path)
        # GenerateTrack is one job for all samples in both engines, its paths are expand()
        # targets in Snakemake: marker files next to the bigWig paths and one log per sample
        smktext = _read_template(smk)
        assert f'"LOGS/{{combo}}/{{file}}/PEAKS/{tool}/peaktrack_{{type}}.log", combo=combo' in smktext, smk
        assert f'"LOGS/${{SCOMBO}}/${{sample}}/PEAKS/{tool}/peaktrack_${{type}}.log"' in text, nf
        assert "touch ${fw}.trackdone && touch ${fr}.trackdone" in text, nf


def test_macs_nf_hub_files_equal_snakemake():
    """Hub files TRACKS/PEAKS/<combo>/{trackdb,genomes,hub}.txt with the published bigWig
    paths as bigDataUrl and the hub ID of MONSDA.Params.peak_hub_id, i.e. the commands of
    MONSDA.Params.peak_track_calls (run and compared in test_nf_sample_key.py)."""
    for _, nf in MACS_PAIRS:
        text = _read_template(nf)
        body = text.split("process GenerateTrack{")[1].split("\nworkflow ")[0]
        assert "SETS" not in body, nf
        assert 'def uid = "TRACKS/PEAKS/${SCOMBO}/"\n' in body, nf
        assert ("def opt = \"-b '${PEAKHUB}' --hubshortlabel '${PEAKHUB}' "
                "--hublonglabel 'PEAKS ${SCOMBO} ${PEAKHUB}'\"") in body, nf
        assert "PEAKHUB = get_always('PEAKHUB')" in text, nf
        assert "-i $uid -e 1 -f STDIN -u '' -g $HUBGENOME $opt" in text, nf
        # track name with the condition, as peak_track_calls
        assert "def tn = sample.replaceAll(/[^A-Za-z0-9_]/, '_')+'_peak_'+type" in body, nf
        assert 'echo -e \\"${fw}\\\\t${tn}\\\\n${fr}\\\\t${tn}\\"|python3' in body, nf
        # Snakemake passes the relative REFDIR
        assert "HUBGENOME = get_always('REFDIR')" in text, nf
        assert 'path "TRACKS/PEAKS/${SCOMBO}/*.txt", emit: trackdb' in text, nf


def test_macs_nf_runs_the_steps_of_snakemake():
    for smk, nf in MACS_PAIRS:
        smktext, text = _read_template(smk), _read_template(nf)
        rules = set(re.findall(r"^\s*rule (\w+):", smktext, flags=re.M)) - {"themall"}
        processes = set(re.findall(r"^process (\w+)\s*\{", text, flags=re.M))
        assert rules == processes, (nf, rules ^ processes)
        # peaks are annotated only if PEAKS has its own ANNOTATION, as in Snakemake
        assert "if ANNOPEAK is not None:\n    rule AnnotatePeak:" in smktext, smk
        assert re.search(r"if \(ANNOPEAK\)\{\s+AnnotatePeak\(AddSequenceToPeak\.out\.peak\)\s+\}", text), nf
        assert "ANNOPEAK = get_always('PEAKANNOTATE') ?: null" in text, nf
        # perl errors go to the log, not into the gzip pipe
        assert "AnnotateBed.pl -b $pk -a $PEAKANNO 2> $ol |gzip > $oz" in text, nf
        # MACS peaks carry no read profile in the name column, '-p peak' gives empty tracks
        assert "-p score" in smktext and "-p score" in text, nf
        assert "-p peak" not in text, nf
        # the BAM types of themall
        assert ("PEAKTYPES = RUNDEDUP == 'enabled' ? ['sorted', 'sorted_unique', 'sorted_dedup', "
                "'sorted_unique_dedup'] : ['sorted', 'sorted_unique']") in text, nf


def test_header_nf_has_the_sample_key_helpers():
    text = _read_template("header.nf")
    for helper in ("cond_of(sample)", "name_of(sample)", "sample_files(root, sample, suffix)",
                   "sample_inputs(root, suffix, samples = null)"):
        assert f"def {helper}{{" in text, helper
    body = text.split("def sample_files(")[1].split("\n}")[0]
    assert "throw new Exception" in body


def test_annotate_bed_shells_send_perl_stderr_to_the_log():
    """`perl ... |gzip > out 2> log` binds the redirect to gzip, so perl's own errors and
    progress never reached the log. The redirect has to sit on the perl command."""
    for name in ["macs2.smk", "macs3.smk", "peaks.smk", "piranha.smk", "scyphy.smk", "annotatebed.smk"]:
        lines = [x for x in _read_template(name).splitlines() if "AnnotateBed.pl" in x]
        assert lines, name
        for line in lines:
            perl_cmd, _, rest = line.partition("|gzip")
            assert "2> {log}" in perl_cmd, (name, line)
            assert "2> {log}" not in rest, (name, line)


def _smk_rule(text, name):
    """Source of one rule of a Snakemake template, up to the next unindented line."""
    return re.split(r"\n(?=\S)", text.split(f"rule {name}:")[1], maxsplit=1)[0]


def test_macs_templates_call_on_filtered_bams():
    """Peaks are called on the BAMs of peakfilter.smk, PEAKS/{combo}/FILTERED/, for the IP
    and for its control. The control has to be an input of FindPeaks: a path in params
    only was enough for MAPPED/, which an earlier sub-workflow writes, but nothing would
    build the filtered BAM of a control."""
    for name in ["macs2.smk", "macs3.smk"]:
        text = _read_template(name)
        assert text.count('include: "peakfilter.smk"') == 1, name
        assert text.index('include: "peakfilter.smk"') < text.index("rule FindPeaks:"), name
        rule = _smk_rule(text, "FindPeaks")
        inputs = rule.split("output:")[0]
        assert 'bam = expand("PEAKS/{combo}/FILTERED/{{file}}_mapped_{{type}}.bam", combo=combo)' in inputs, name
        assert ("control = lambda wildcards: peak_control_bam(wildcards.file, wildcards.type, config, "
                "PEAKCONTROLPOOL, bamdir=PEAKFILTERDIR) or []") in inputs, name
        assert "get_pairing(wildcards.file, wildcards.type, config, PEAKCONTROLPOOL, bamdir=PEAKFILTERDIR)" in rule, name
        assert "MAPPED/" not in rule and "scombo" not in rule, name
        # MACS reads the filtered IP, the control comes with the pairing
        # ($control is {params.pairing}, or nothing if the control has no reads)
        assert 'control=\\"{params.pairing}\\"; ' in rule, name
        assert "callpeak -t {input.bam} $control " in rule, name
        assert "peak_control_bam" in text.split("\n")[0], name


def test_peakfilter_smk_writes_the_filtered_bams():
    text = _read_template("peakfilter.smk")
    assert 'PEAKFILTERDIR = "PEAKS/"+combo+"/FILTERED"' in text
    assert re.findall(r"^\s*rule (\w+):", text, flags=re.M) == ["FilterPeakBam"]
    rule = _smk_rule(text, "FilterPeakBam")
    assert 'bam = expand("MAPPED/{scombo}/{{file}}_mapped_{{type}}.bam", scombo=scombo)' in rule
    assert 'bam = "PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam"' in rule
    assert 'bai = "PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam.bai"' in rule
    # samtools and bedtools in one env
    assert 'conda:  "bedtools.yaml"' in rule
    env = (REPO / "envs" / "bedtools.yaml").read_text()
    assert re.search(r"^  - samtools =\d", env, flags=re.M) and re.search(r"^  - bedtools =\d", env, flags=re.M)
    # FILTER and BLACKLIST follow the sample, a sub-workflow covers all conditions
    assert "peak_filter(wildcards.file, config, PEAKENV)" in rule
    assert "peak_blacklist(wildcards.file, config)" in rule
    shell = rule.split("shell:")[1]
    assert "samtools view -b {params.filter} {input.bam}" in shell
    # what bedtools is given of the blacklist is run in test_peak_filter.py
    assert "samtools index {output.bam}" in shell
    assert "ln -s" in shell and "{params.link}" in shell


def test_peakfilter_checks_blacklist_chromosomes():
    """A blacklist with other chromosome names than the BAM (chr1 against 1) removes
    nothing and nobody notices, so that has to stop the rule."""
    text = _read_template("peakfilter.smk")
    assert "ERROR: no blacklist chromosome found in BAM header" in text
    shell = _smk_rule(text, "FilterPeakBam").split("shell:")[1]
    assert "samtools view -H {input.bam}" in shell and "exit 1" in shell
    # checked before anything is filtered
    assert shell.index("ERROR: no blacklist chromosome found in BAM header") < shell.index("bedtools intersect")


CONSENSUS_SUFFIXES = ["bed.gz", "saf", "gtf.gz", "boolean.tsv.gz"]


def test_macs_templates_build_consensus():
    """The MACS templates include peakconsensus.smk and ask for the consensus set of every
    BAM type they call peaks on; the include template names the four output files."""
    for name in ["macs2.smk", "macs3.smk"]:
        text = _read_template(name)
        assert text.count('include: "peakconsensus.smk"') == 1, name
        # the include reads PEAKSAMPLES and PEAKENV
        assert text.index("PEAKSAMPLES = set_pairing(") < text.index('include: "peakconsensus.smk"'), name
        # the rule itself is not part of the macs template (rule set == Nextflow process set)
        assert "rule PeakConsensus" not in text and "PeakConsensus.py" not in text, name
        targets = re.split(r"^\s*rule themall:", text, flags=re.M)[1:]
        assert len(targets) == 4, name
        for target in targets:
            target = target.split("\ninclude:")[0]
            lines = [x for x in target.splitlines() if "CONSENSUS" in x]
            assert len(lines) == 1, (name, lines)
            types = re.search(r"_peak_\{type\}\.bed\.gz\", combo=combo, file=samplecond\(PEAKSAMPLES, config\), "
                              r"type=(\[[^\]]*\])", target).group(1)
            assert (f'expand("PEAKS/{{combo}}/CONSENSUS/consensus_{{type}}.{{ext}}", combo=combo, type={types}, '
                    "ext=['bed.gz', 'saf', 'gtf.gz', 'boolean.tsv.gz'])") in lines[0], (name, lines[0])
    text = _read_template("peakconsensus.smk")
    for suffix in CONSENSUS_SUFFIXES:
        assert f'"PEAKS/{{combo}}/CONSENSUS/consensus_{{type}}.{suffix}"' in text, suffix


def test_peakconsensus_smk_builds_one_set_from_the_ip_samples():
    text = _read_template("peakconsensus.smk")
    assert re.findall(r"^\s*rule (\w+):", text, flags=re.M) == ["PeakConsensus"]
    rule = _smk_rule(text, "PeakConsensus")
    # the IP samples of all conditions; PEAKSAMPLES holds no control
    assert "PEAKIPS = sorted(set(samplecond(PEAKSAMPLES, config)))" in text
    assert "PEAKCONTROLPOOL" not in text and "PEAKPOOL" not in text
    assert 'peaks = expand("PEAKS/{combo}/{file}_peak_{{type}}.bed.gz", combo=combo, file=PEAKIPS)' in rule
    outputs = rule.split("output:")[1].split("log:")[0]
    assert re.findall(r'consensus_\{type\}\.([\w.]+)"', outputs) == CONSENSUS_SUFFIXES
    # one job per BAM type for all samples
    assert "{file}" not in rule.replace("{file}_peak_{{type}}", "")
    assert 'log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/peakconsensus_{type}.log"' in rule
    assert 'conda:  "base.yaml"' in rule and 'container: "oras://jfallmann/monsda:base"' in rule
    # labels, groups and the threshold come from the helpers of MONSDA.Params
    assert text.split("\n")[0] == "from MONSDA.Params import peak_labels, peak_groups, peak_minreps"
    assert "PEAKLABELS = peak_labels(PEAKIPS)" in text
    assert "peak_groups(PEAKIPS, config)" in text
    assert "PEAKMINREPS = peak_minreps(PEAKIPS, config, PEAKENV)" in text
    shell = rule.split("shell:")[1]
    assert "python3 {params.bins}/Analysis/PeakConsensus.py " in shell
    # '=' and quoted: a list that is empty or starts with '-' is no option for argparse
    for arg in ("--peaks={params.peaks:q}", "--samples={params.samples:q}", "--groups={params.groups:q}",
                "--minreps {params.minreps}", "--prefix {params.prefix:q}", "2> {log}"):
        assert arg in shell, arg
    assert (REPO / "scripts" / "Analysis" / "PeakConsensus.py").is_file()


IDR_TABLE = "PEAKS/{combo}/IDR/idr_{type}_mqc.tsv"


def test_macs_templates_idr_is_opt_in():
    """IDR between replicates is switched on with "IDR": true at the top level of PEAKS.
    The MACS templates ask for its table only then. An include is copied into the generated
    file as it is, so it cannot sit below an if: the condition is the first statement of
    peakidr.smk and every rule of it is part of that block."""
    for name in ["macs2.smk", "macs3.smk"]:
        text = _read_template(name)
        assert "peak_idr" in text.split("\n")[0], name
        assert text.count("PEAKIDR = peak_idr(config)") == 1, name
        assert text.index("PEAKSAMPLES = set_pairing(") < text.index("PEAKIDR = peak_idr(config)"), name
        assert text.index("PEAKIDR = peak_idr(config)") < text.index("rule themall:"), name
        assert text.count('include: "peakidr.smk"') == 1, name
        # the include reads PEAKPOOL, PEAKCONTROLPOOL, PEAKENV and follows the consensus set
        assert text.index('include: "peakconsensus.smk"') < text.index('include: "peakidr.smk"'), name
        assert text.index('include: "peakidr.smk"') < text.index("rule FindPeaks:"), name
        # the rules are not part of the macs template (rule set == Nextflow process set)
        assert "rule PeakIDR" not in text and "idr --samples" not in text, name
        targets = re.split(r"^\s*rule themall:", text, flags=re.M)[1:]
        assert len(targets) == 4, name
        for target in targets:
            target = target.split("\ninclude:")[0]
            lines = [x for x in target.splitlines() if "IDR" in x]
            assert len(lines) == 1, (name, lines)
            types = re.search(r"_peak_\{type\}\.bed\.gz\", combo=combo, file=samplecond\(PEAKSAMPLES, config\), "
                              r"type=(\[[^\]]*\])", target).group(1)
            assert f'expand("{IDR_TABLE}", combo=combo, type={types} if PEAKIDR else [])' in lines[0], (name, lines[0])
        # nothing else of the template names IDR
        rest = text.split('include: "peakidr.smk"')[1]
        assert "IDR" not in rest, name
    text = _read_template("peakidr.smk")
    code = [x for x in text.splitlines() if x.strip() and not x.lstrip().startswith("#")]
    assert code[0].startswith("from MONSDA.Params import "), code[0]
    assert code[1] == "if PEAKIDR:", code[1]
    assert all(x.startswith("    ") for x in code[2:]), [x for x in code[2:] if not x.startswith("    ")]
    assert re.findall(r"^\s*rule (\w+):", text, flags=re.M) == ["PeakIDR", "PeakIDRSummary"]
    # the generator drops what follows two slashes outside of a string
    assert not [x for x in text.splitlines() if "//" in re.sub(r'"[^"]*"|\'[^\']*\'', "", x)]


def test_peakidr_smk_runs_idr_for_every_pair():
    text = _read_template("peakidr.smk")
    assert text.split("\n")[0] == (
        "from MONSDA.Params import get_idr_pairs, peak_idr_names, peak_idr_filetype, peak_idr_options, "
        "peak_idr_no_pairs")
    # the pool of set_pairing: controls are resolved in it and left out
    assert "PEAKIDRPAIRS = peak_idr_names(get_idr_pairs(PEAKPOOL, config, PEAKCONTROLPOOL))" in text
    rule = text.split("rule PeakIDR:")[1].split("rule PeakIDRSummary:")[0]
    # the published peak files of the two samples; idr reads a gzip file by its name
    for key in ("a", "b"):
        idx = 0 if key == "a" else 1
        assert (f'{key} = lambda wildcards: expand("PEAKS/{{combo}}/{{file}}_peak_{{type}}.bed.gz", combo=combo, '
                f"file=PEAKIDRPAIRS[wildcards.pair][{idx}], type=wildcards.type)") in rule, key
    assert 'idr = "PEAKS/{combo}/IDR/{pair}_{type}.idr.txt.gz"' in rule
    assert 'ilog = "PEAKS/{combo}/IDR/{pair}_{type}.idr.log"' in rule
    assert 'txt = temp("PEAKS/{combo}/IDR/{pair}_{type}.idr.txt")' in rule
    assert 'log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/IDR/{pair}_{type}.log"' in rule
    assert 'conda:  "idr.yaml"' in rule and 'container: "oras://jfallmann/monsda:idr"' in rule
    # {pair} is <group>/<a>_vs_<b>: only the known pairs and BAM types match
    assert "wildcard_constraints:" in rule and "pair = " in rule and "type = " in rule
    assert "peak_idr_filetype(PEAKIDRPAIRS[wildcards.pair], config, PEAKENV)" in rule
    assert "peak_idr_options(PEAKIDRPAIRS[wildcards.pair], config, PEAKENV)" in rule
    shell = rule.split("shell:")[1]
    assert ("idr --samples {input.a} {input.b} --input-file-type {params.ptype} --rank signal.value "
            "--output-file {output.txt} --log-output-file {output.ilog} {params.opts} ") in shell
    # idr stops below 20 peaks, such a pair is skipped
    assert "-lt 20" in shell and "at least 20 peaks" in shell and "IDR skipped" in shell
    assert "gzip -c {output.txt} > {output.idr}" in shell
    env = (REPO / "envs" / "idr.yaml").read_text()
    assert "  - conda-forge\n  - bioconda\n  - nodefaults\n" in env
    assert re.search(r"^  - idr =\d[\d.]*$", env, flags=re.M), env
    # idr 2.0.4.2 uses numpy.int, which numpy 1.24 removed
    numpy = re.search(r"^  - numpy =(\d+)\.(\d+)[\d.]*$", env, flags=re.M)
    assert numpy and (int(numpy.group(1)), int(numpy.group(2))) < (1, 24), env


def test_peakidr_smk_writes_one_table_per_bam_type():
    text = _read_template("peakidr.smk")
    rule = text.split("rule PeakIDRSummary:")[1]
    assert ('idr = expand("PEAKS/{combo}/IDR/{pair}_{{type}}.idr.txt.gz", combo=combo, '
            "pair=sorted(PEAKIDRPAIRS))") in rule
    assert f'tab = "{IDR_TABLE}"' in rule
    assert 'log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/peakidr_{type}.log"' in rule
    assert 'conda:  "base.yaml"' in rule and 'container: "oras://jfallmann/monsda:base"' in rule
    shell = rule.split("shell:")[1]
    # the table is written by the script of the QC tables, one call per pair after the header
    assert "python3 {params.bins}/Analysis/PeakQCSummary.py idr --type {wildcards.type} --out {output.tab} 2> {log}" in shell
    assert ('python3 {params.bins}/Analysis/PeakQCSummary.py idr --type {wildcards.type} --pair '
            '\\"$(basename \\"$f\\" _{wildcards.type}.idr.txt.gz)\\" --idr \\"$f\\" --out {output.tab} 2>> {log}') in shell
    assert "awk" not in shell
    script = (REPO / "scripts" / "Analysis" / "PeakQCSummary.py").read_text()
    # MultiQC custom content: header lines, then pair, peaks tested, peaks passing IDR 0.05
    for word in ("# id: 'peak_idr_{type}'", "# section_name: ", "# plot_type: 'table'", '"pair", "peaks_tested", '
                 '"peaks_passing_idr_0.05"'):
        assert word in script, word
    # the scaled IDR of column 5 is min(int(-125 log2 IDR), 1000), 540 is IDR 0.05
    assert "IDR_SCORE = 540" in script and "score >= IDR_SCORE" in script


PEAKQC_RULES = ["PeakQC_samtools", "PeakQC_preseq", "PeakQC_crosscorr", "PeakQC_bigwig", "PeakQC_fingerprint",
                "PeakQC_correlation", "PeakQC_profile", "PeakQC_annotate", "PeakQC_annotate_consensus",
                "PeakQC_tables", "PeakQC_multiqc"]
PEAKQC_ENVS = {
    "PeakQC_samtools": "samtools", "PeakQC_preseq": "preseq", "PeakQC_crosscorr": "phantompeakqualtools",
    "PeakQC_bigwig": "deeptools", "PeakQC_fingerprint": "deeptools", "PeakQC_correlation": "deeptools",
    "PeakQC_profile": "deeptools",
    "PeakQC_annotate": "homer", "PeakQC_annotate_consensus": "homer", "PeakQC_tables": "base",
    "PeakQC_multiqc": "qc",
}


def _peakqc_rule(text, name):
    """Source of one rule of peakqc.smk, every rule of it is indented."""
    rest = text.split(f"rule {name}:")[1]
    return re.split(r"\n\s*rule \w+:|\n    PEAKQCFILES = |\n    PEAKQCTARGETS = |\n\s*#", rest, maxsplit=1)[0]


def test_peakqc_is_opt_in():
    """The ChIP QC is switched on with "CHIPQC": true at the top level of PEAKS. The MACS
    templates name peakqc only below that condition: the targets of themall are empty without
    it, and the condition is the first statement of the include, which is copied as it is."""
    for name in ["macs2.smk", "macs3.smk"]:
        text = _read_template(name)
        assert "peak_chipqc" in text.split("\n")[0], name
        assert text.count("PEAKCHIPQC = peak_chipqc(config)") == 1, name
        assert text.index("PEAKSAMPLES = set_pairing(") < text.index("PEAKCHIPQC = peak_chipqc(config)"), name
        assert text.index("PEAKCHIPQC = peak_chipqc(config)") < text.index("rule themall:"), name
        assert text.count('include: "peakqc.smk"') == 1, name
        # the include reads the filtered BAMs, the IP samples of the consensus set and PEAKIDR
        assert text.index('include: "peakidr.smk"') < text.index('include: "peakqc.smk"'), name
        assert text.index('include: "peakqc.smk"') < text.index("rule FindPeaks:"), name
        # the rules are not part of the macs template (rule set == Nextflow process set)
        assert "rule PeakQC" not in text and "QC/PEAKS" not in text and "QC/Multi" not in text, name
        targets = re.split(r"^\s*rule themall:", text, flags=re.M)[1:]
        assert len(targets) == 4, name
        for target in targets:
            target = target.split("\ninclude:")[0]
            lines = [x.strip() for x in target.splitlines() if "PEAKQC" in x or "CHIPQC" in x]
            assert lines == ["lambda wildcards: PEAKQCTARGETS if PEAKCHIPQC else []"], (name, lines)
        # nothing else of the template names the QC
        rest = text.split('include: "peakqc.smk"')[1]
        assert "PEAKQC" not in rest and "CHIPQC" not in rest, name
    text = _read_template("peakqc.smk")
    code = [x for x in text.splitlines() if x.strip() and not x.lstrip().startswith("#")]
    assert code[0].startswith("from MONSDA.Params import "), code[0]
    assert code[1] == "if PEAKCHIPQC:", code[1]
    assert all(x.startswith("    ") for x in code[2:]), [x for x in code[2:] if not x.startswith("    ")]
    assert re.findall(r"^\s*rule (\w+):", text, flags=re.M) == PEAKQC_RULES
    assert "    PEAKQCTARGETS = " in text
    # the generator drops what follows two slashes outside of a string
    assert not [x for x in text.splitlines() if "//" in re.sub(r'"(?:\\.|[^\\"])*"|\'(?:\\.|[^\\\'])*\'', "", x)]


def test_peakqc_preseq_reads_non_dedup_bam():
    """Preseq estimates the complexity of a library from its duplicates, so it reads the
    sorted_unique BAM also when the rest of the QC runs on the deduplicated one."""
    text = _read_template("peakqc.smk")
    assert "PEAKQCTYPE = 'sorted_unique_dedup' if rundedup else 'sorted_unique'" in text
    rule = _peakqc_rule(text, "PeakQC_preseq")
    assert 'input:  bam = "PEAKS/{combo}/FILTERED/{file}_mapped_sorted_unique.bam"' in rule
    assert "PEAKQCTYPE" not in rule and "dedup" not in rule
    assert 'lc = "QC/PEAKS/{combo}/{file}.lc_extrap.txt"' in rule
    # the layout of the condition of the sample, a run covers all conditions
    assert ("paired = lambda wildcards: '-P' if peak_sequencing(wildcards.file, config, PEAKENV, PEAKCONTROLPOOL) "
            "== 'paired' else ''") in rule
    # extra arguments, e.g. -seg_len for pairs that are far apart
    assert "ppara = lambda wildcards: peak_qc_option(wildcards.file, config, PEAKENV, 'PRESEQ')" in rule
    shell = rule.split("shell:")[1]
    assert "if preseq lc_extrap -B {params.paired} -o {output.lc} {params.ppara} {input.bam} 2> {log}; then" in shell
    # a library preseq cannot extrapolate does not stop the run, any other failure does
    data, other = shell.split("else echo")
    assert "elif grep -q -E 'max count before zero is less than min required count|" in data
    assert ": > {output.lc}" in data and "exit" not in data
    assert "exit 1" in other and "tool option PRESEQ" in other and "{output.lc}" not in other


def test_peakqc_smk_runs_on_the_filtered_bams_of_one_type():
    text = _read_template("peakqc.smk")
    assert text.split("\n")[0] == (
        "from MONSDA.Params import get_peak_controls, peak_labels, peak_qc_option, peak_qc_run_option, "
        "peak_sequencing, peak_all_paired")
    # IP samples and their controls, also a control of a condition that is skipped for the tool
    assert ("PEAKQCSAMPLES = sorted(set(PEAKIPS) | set(get_peak_controls(config, PEAKPOOL, PEAKCONTROLPOOL)))"
            in text)
    assert "PEAKQCLABELS = peak_labels(PEAKQCSAMPLES)" in text
    assert "MAPPED/" not in text and "scombo" not in text
    bam = '"PEAKS/{combo}/FILTERED/{file}_mapped_"+PEAKQCTYPE+".bam"'
    for name in ("PeakQC_samtools", "PeakQC_crosscorr", "PeakQC_bigwig"):
        assert f"input:  bam = {bam}" in _peakqc_rule(text, name), name
    run = 'expand("PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam", combo=combo, file=%s, type=PEAKQCTYPE)'
    assert "bams = " + run % "PEAKQCSAMPLES" in _peakqc_rule(text, "PeakQC_fingerprint")
    # FRiP is a number of the IP samples
    assert "bams = " + run % "PEAKIPS" in _peakqc_rule(text, "PeakQC_tables")
    # A rule for the run names its files by the labels of the samples, by position: the
    # labels and every list of files are built from the same list of samples.
    tables = _peakqc_rule(text, "PeakQC_tables")
    assert "PEAKQCSAMPLES" not in tables and "PEAKQCLABELS" not in tables
    assert "labels = ' '.join(PEAKLABELS)" in tables
    assert ('peaks = expand("PEAKS/{combo}/{file}_peak_{type}.bed.gz", combo=combo, file=PEAKIPS, '
            "type=PEAKQCTYPE)") in tables
    assert ('homer = expand("QC/PEAKS/{combo}/{file}_peak_{type}.annotatePeaks.txt", combo=combo, file=PEAKIPS, '
            "type=PEAKQCTYPE) if PEAKQCANNO else []") in tables
    assert tables.count("file=") == 3
    consensus = _read_template("peakconsensus.smk")
    assert "PEAKLABELS = peak_labels(PEAKIPS)" in consensus
    fingerprint = _peakqc_rule(text, "PeakQC_fingerprint")
    assert "labels = ' '.join(PEAKQCLABELS)" in fingerprint
    assert "bais = " + (run % "PEAKQCSAMPLES").replace(".bam", ".bam.bai") in fingerprint
    assert "PEAKIPS" not in fingerprint and "PEAKLABELS" not in fingerprint and fingerprint.count("file=") == 2
    profile = _peakqc_rule(text, "PeakQC_profile")
    assert "labels = ' '.join(PEAKQCLABELS)" in profile
    assert ('bw = expand("QC/PEAKS/{combo}/{file}_{type}.bw", combo=combo, file=PEAKQCSAMPLES, type=PEAKQCTYPE)'
            in profile)
    assert "PEAKIPS" not in profile and "PEAKLABELS" not in profile and profile.count("file=") == 1
    # files of a sample keep its path, files of the run sit in the directory of the combo
    for name, outputs in {
        "PeakQC_samtools": ['"QC/PEAKS/{combo}/{file}_"+PEAKQCTYPE+".flagstat"',
                            '"QC/PEAKS/{combo}/{file}_"+PEAKQCTYPE+".idxstats"',
                            '"QC/PEAKS/{combo}/{file}_"+PEAKQCTYPE+".stats"'],
        "PeakQC_crosscorr": ['"QC/PEAKS/{combo}/{file}_"+PEAKQCTYPE+".spp.out"'],
        "PeakQC_bigwig": ['"QC/PEAKS/{combo}/{file}_"+PEAKQCTYPE+".bw"'],
        "PeakQC_fingerprint": ['"QC/PEAKS/{combo}/fingerprint_"+PEAKQCTYPE+".raw.txt"',
                               '"QC/PEAKS/{combo}/fingerprint_"+PEAKQCTYPE+".qcmetrics.txt"',
                               '"QC/PEAKS/{combo}/fingerprint_"+PEAKQCTYPE+".pdf"'],
        "PeakQC_profile": ['"QC/PEAKS/{combo}/profile_"+PEAKQCTYPE+".mat.gz"',
                           '"QC/PEAKS/{combo}/profile_"+PEAKQCTYPE+".tab"',
                           '"QC/PEAKS/{combo}/profile_"+PEAKQCTYPE+".pdf"'],
        "PeakQC_annotate": ['"QC/PEAKS/{combo}/{file}_peak_"+PEAKQCTYPE+".annotatePeaks.txt"'],
        "PeakQC_annotate_consensus": ['"PEAKS/{combo}/CONSENSUS/consensus_{type}.annotatePeaks.txt"'],
        "PeakQC_tables": ['"QC/PEAKS/{combo}/frip_mqc.tsv"', '"QC/PEAKS/{combo}/peakcount_mqc.tsv"',
                          '"QC/PEAKS/{combo}/peak_summary_mqc.tsv"', '"QC/PEAKS/{combo}/annotation_mqc.tsv"'],
    }.items():
        out = _peakqc_rule(text, name).split("output:")[1].split("log:")[0]
        for path in outputs:
            assert path in out, (name, path)
    # the logs follow the peak calling: below the sample, or below the combo for the run
    for name in PEAKQC_RULES:
        rule = _peakqc_rule(text, name)
        log = re.search(r'log:\s+(".*)', rule).group(1)
        if "{file}" in rule.split("output:")[1].split("log:")[0]:
            assert log.startswith('"LOGS/{combo}/{file}/PEAKS/"+PEAKENV+"/peakqc_'), (name, log)
        else:
            assert log.startswith('"LOGS/{combo}/PEAKS/"+PEAKENV+"/peakqc_'), (name, log)


def test_peakqc_rules_use_pinned_envs():
    text = _read_template("peakqc.smk")
    for name, env in PEAKQC_ENVS.items():
        rule = _peakqc_rule(text, name)
        assert f'conda:  "{env}.yaml"' in rule and f'container: "oras://jfallmann/monsda:{env}"' in rule, name
    for env, tool in {"deeptools": "deeptools", "phantompeakqualtools": "phantompeakqualtools",
                      "preseq": "preseq", "homer": "homer"}.items():
        content = (REPO / "envs" / f"{env}.yaml").read_text()
        assert content.startswith(f"name: {env}\n"), env
        assert "  - conda-forge\n  - bioconda\n  - nodefaults\n" in content, env
        assert re.search(rf"^  - {tool} =\d[\d.]*$", content, flags=re.M), content
        # exact pins only
        assert not re.search(r"^  - \S+( [<>]| *$)", content.split("dependencies:")[1], flags=re.M), content
    # the rules test for an empty BAM with samtools
    for env in ("deeptools", "phantompeakqualtools"):
        assert re.search(r"^  - samtools =\d", (REPO / "envs" / f"{env}.yaml").read_text(), flags=re.M), env


def test_peakqc_tool_calls():
    text = _read_template("peakqc.smk")
    shell = {name: _peakqc_rule(text, name).split("shell:")[1] for name in PEAKQC_RULES}
    assert "samtools flagstat {input.bam} > {output.flagstat}" in shell["PeakQC_samtools"]
    assert "samtools idxstats {input.bam} > {output.idxstats}" in shell["PeakQC_samtools"]
    assert "samtools stats {input.bam} > {output.stats}" in shell["PeakQC_samtools"]
    assert ("run_spp.R -c={input.bam} -savp={output.pdf} -out={output.spp} -tmpdir=TMP {params.cpara} "
            in shell["PeakQC_crosscorr"])
    assert ("bamCoverage -b {input.bam} -o {output.bw} --normalizeUsing CPM {params.pext} -p {threads} "
            in shell["PeakQC_bigwig"])
    assert ("plotFingerprint -b ${{bams[@]}} --labels ${{labels[@]}} --outRawCounts {output.raw} "
            "--outQualityMetrics {output.metrics} --plotFile {output.pdf} {params.pext} -p {threads} "
            "{params.fpara} ") in shell["PeakQC_fingerprint"]
    assert ('computeMatrix scale-regions -S ${{bws[@]}} -R \\"$tmpd/genes.bed\\" --samplesLabel ${{labels[@]}} '
            "-o {output.mat} -p {threads} {params.ppara} ") in shell["PeakQC_profile"]
    assert "plotProfile -m {output.mat} -o {output.pdf} --outFileNameData {output.tab} " in shell["PeakQC_profile"]
    for name in ("PeakQC_annotate", "PeakQC_annotate_consensus"):
        assert "annotatePeaks.pl peaks.bed {params.fa} {params.fmt} annotation {params.apara})" in shell[name], name
        assert "fmt = PEAKQCANNOFMT" in _peakqc_rule(text, name), name
    # HOMER reads GTF or GFF3, the annotation of MONSDA can be either
    assert "PEAKQCANNOFMT = '-gff3' if " in text and "else '-gtf'" in text
    assert "samtools view -c -L " in shell["PeakQC_tables"] and "total=$(samtools view -c ${{bams[$i]}}" in shell["PeakQC_tables"]
    for cmd in ("frip --sample ${{labels[$i]}} --reads-in-peaks $inpeaks --reads-total $total --out {output.frip}",
                "peakcount --sample ${{labels[$i]}} --peaks ${{peaks[$i]}} --out {output.peakcount}",
                "annotation --sample ${{labels[$i]}} --homer ${{homer[$i]}} --out {output.anno}"):
        assert "python3 {params.bins}/Analysis/PeakQCSummary.py " + cmd in shell["PeakQC_tables"], cmd
    # the options of the tools: of the sample for a call per sample, one value for a call per run
    assert "peak_qc_option(wildcards.file, config, PEAKENV, 'CROSSCORR')" in _peakqc_rule(text, "PeakQC_crosscorr")
    assert "peak_qc_option(wildcards.file, config, PEAKENV, 'ANNOTATE')" in _peakqc_rule(text, "PeakQC_annotate")
    assert "peak_qc_run_option(PEAKIPS, config, PEAKENV, 'ANNOTATE')" in _peakqc_rule(text, "PeakQC_annotate_consensus")
    assert "peak_qc_run_option(PEAKQCSAMPLES, config, PEAKENV, 'FINGERPRINT')" in _peakqc_rule(text, "PeakQC_fingerprint")
    assert "peak_qc_run_option(PEAKQCSAMPLES, config, PEAKENV, 'PROFILE')" in _peakqc_rule(text, "PeakQC_profile")
    assert "peak_qc_option(wildcards.file, config, PEAKENV, 'PRESEQ')" in _peakqc_rule(text, "PeakQC_preseq")
    # paired-end data: fragments instead of reads. The layout is that of the sample; the one
    # call for all BAMs extends only if every sample is paired-end
    # (not "extend", Snakemake keeps that name for itself)
    assert ("pext = lambda wildcards: '--extendReads' if peak_sequencing(wildcards.file, config, PEAKENV, "
            "PEAKCONTROLPOOL) == 'paired' else ''") in _peakqc_rule(text, "PeakQC_bigwig")
    assert ("PEAKQCEXTEND = '--extendReads' if peak_all_paired(PEAKQCSAMPLES, config, PEAKENV, PEAKCONTROLPOOL) "
            "else ''") in text
    assert " pext = PEAKQCEXTEND" in _peakqc_rule(text, "PeakQC_fingerprint")
    assert "PEAKS_PAIRED" not in text
    # a failure of run_spp.R and a HOMER that writes nothing
    assert "run_spp.R failed for {input.bam}, writing empty files" in shell["PeakQC_crosscorr"]
    for name in ("PeakQC_annotate", "PeakQC_annotate_consensus"):
        assert "if [[ ! -s {output.anno} ]]; then" in shell[name] and "exit 1; fi; " in shell[name], name


def test_peakqc_profile_and_annotation_need_an_annotation():
    text = _read_template("peakqc.smk")
    assert "PEAKQCANNO = ANNOTATION if ANNOTATION and isinstance(ANNOTATION, str) else None" in text
    guard = text.index("\n    if PEAKQCANNO:\n")
    for name in PEAKQC_RULES:
        inside = name in ("PeakQC_profile", "PeakQC_annotate", "PeakQC_annotate_consensus")
        line = re.search(rf"^( *)rule {name}:", text, flags=re.M)
        assert len(line.group(1)) == (8 if inside else 4), name
        after = inside or name in ("PeakQC_tables", "PeakQC_multiqc")
        assert (text.index(f"rule {name}:") > guard) == after, name
    tables = _peakqc_rule(text, "PeakQC_tables")
    assert "homer = expand(" in tables and "if PEAKQCANNO else []" in tables.split("homer = ")[1].split("\n")[0]
    assert 'anno = ["QC/PEAKS/{combo}/annotation_mqc.tsv"] if PEAKQCANNO else []' in tables
    # the consensus set of every BAM type is annotated
    assert ('expand("PEAKS/{combo}/CONSENSUS/consensus_{type}.annotatePeaks.txt", combo=combo, type=PEAKQCTYPES)'
            in text)


def test_peakqc_correlation_heatmap():
    """Read counts in bins of all IP and control BAMs and their correlation as a heatmap,
    one job for the run on the BAMs of the fingerprint. Part of the QC, so only with CHIPQC."""
    text = _read_template("peakqc.smk")
    # every rule of peakqc.smk is below 'if PEAKCHIPQC:' (test_peakqc_is_opt_in), this one
    # needs no annotation
    line = re.search(r"^( *)rule PeakQC_correlation:", text, flags=re.M)
    assert len(line.group(1)) == 4
    assert text.index("if PEAKCHIPQC:") < text.index("rule PeakQC_correlation:") < text.index("\n    if PEAKQCANNO:\n")
    rule = _peakqc_rule(text, "PeakQC_correlation")
    fingerprint = _peakqc_rule(text, "PeakQC_fingerprint")
    for name in ("bams", "bais"):
        line = [x.strip().removeprefix("input:").strip() for x in fingerprint.splitlines() if f"{name} = expand(" in x]
        assert len(line) == 1 and line[0].rstrip(",") in rule, name
    assert "labels = ' '.join(PEAKQCLABELS)" in rule
    out = rule.split("output:")[1].split("log:")[0]
    for ext in ("npz", "tab", "pdf"):
        assert f'"QC/PEAKS/{{combo}}/correlation_"+PEAKQCTYPE+".{ext}"' in out, ext
    assert 'log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/peakqc_correlation.log"' in rule
    shell = rule.split("shell:")[1]
    assert ("multiBamSummary bins --bamfiles ${{bams[@]}} --labels ${{labels[@]}} --outFileName {output.npz} "
            "-p {threads} {params.cpara} ") in shell
    # the tool option follows the defaults, so that e.g. a later --corMethod pearson wins
    assert ("plotCorrelation --corData {output.npz} --corMethod spearman --whatToPlot heatmap --plotNumbers "
            "--skipZeros --plotFile {output.pdf} --outFileCorMatrix {output.tab} {params.ppara} ") in shell
    assert "peak_qc_run_option(PEAKQCSAMPLES, config, PEAKENV, 'CORRELATION')" in rule
    assert "peak_qc_run_option(PEAKQCSAMPLES, config, PEAKENV, 'CORRPLOT')" in rule
    # paired-end data needs no extra argument here
    assert "pext" not in rule and "extendReads" not in rule
    # fewer than two BAMs with reads: empty files instead of a failing rule
    assert "${{#bams[@]}} -gt 1" in shell
    for name in ("npz", "tab", "pdf"):
        assert f": > {{output.{name}}}" in shell, name
    # the first line of the matrix is what MultiQC searches for (deeptools/plotCorrelationData)
    assert '{{print \\"#plotCorrelation --outFileCorMatrix\\"}}' in shell
    # targets of themall through PEAKQCTARGETS, and inputs of the MultiQC report, which reads the matrix
    files = text.split("PEAKQCFILES = (")[1].split("\n    )")[0]
    assert ('expand("QC/PEAKS/{combo}/correlation_{type}.{ext}", combo=combo, type=PEAKQCTYPE, '
            "ext=['npz', 'tab', 'pdf'])") in files
    assert "PEAKQCTARGETS = PEAKQCFILES + " in text
    assert "input:  qc = PEAKQCFILES," in _peakqc_rule(text, "PeakQC_multiqc")
    for name in ("macs2.smk", "macs3.smk"):
        assert _read_template(name).count("lambda wildcards: PEAKQCTARGETS if PEAKCHIPQC else []") == 4, name


def test_peakqc_multiqc_output_path():
    """One report for the PEAKS run, not one per condition as the report of the QC step."""
    text = _read_template("peakqc.smk")
    assert "QC/Multi/PEAKS/" in text
    assert "QC/Multi/{combo}/{condition}" not in text
    rule = _peakqc_rule(text, "PeakQC_multiqc")
    assert 'output: html = report("QC/Multi/PEAKS/{combo}/multiqc_report.html", category="QC")' in rule
    # themall asks for the report, and the report for every file of the QC
    assert "input:  qc = PEAKQCFILES," in rule
    assert text.count("PEAKQCTARGETS = ") == 1
    assert 'PEAKQCTARGETS = PEAKQCFILES + expand("QC/Multi/PEAKS/{combo}/multiqc_report.html", combo=combo)' in text
    assert text.index("PEAKQCFILES = (") < text.index("rule PeakQC_multiqc:") < text.index("PEAKQCTARGETS = ")


def test_peakqc_multiqc_scans_the_qc_of_the_run():
    text = _read_template("peakqc.smk")
    rule = _peakqc_rule(text, "PeakQC_multiqc")
    shell = rule.split("shell:")[1]
    # MultiQC runs inside a directory of its own with links to the inputs of the rule, a file
    # of a sample named by the label that the tables and the fingerprint use. It read the
    # directory of the QC files before, with every file an earlier run had left there
    assert "SCAN=QC/PEAKS/{wildcards.combo}" not in shell
    assert 'SCAN=$(mktemp -d -p \\"$TOP/TMP\\" peakqc_multiqc.XXXXXX); trap \'rm -rf \\"$SCAN\\"\' EXIT; ' in shell
    # a name ends at the first dot and nothing else is cut from it, a label has no dot
    assert ('cd \\"$SCAN\\" && multiqc -f {params.mpara} --cl-config \\"fn_clean_exts: [\'.\']\\" '
            '--cl-config \\"fn_clean_trim: []\\" ') in shell
    assert "prepend_dirs" not in shell and "extra_fn_clean_exts" not in shell
    assert "-m samtools -m preseq -m phantompeakqualtools -m deeptools -m macs2 -m custom_content " in shell
    assert '-k json -z -o \\"$OUT\\" . ' in shell
    # the file names are set after the tool option: a --title in MULTI must not rename the output
    assert shell.index("{params.mpara}") < shell.index(' -n multiqc_report.html --cl-config \\"data_dir_name: multiqc_data\\" ')
    assert "peak_qc_run_option(PEAKQCSAMPLES, config, PEAKENV, 'MULTI')" in rule
    # linked inputs must not be ignored
    assert not re.search(r"\bmultiqc\b[^\n]*\s-s(?:\s|$)", text)
    # the report of MACS is a by-product of the peak calling. MultiQC takes the name of the
    # sample from a line of that report, so it gets a copy with the label in that line
    assert ('peaks = expand("PEAKS/{combo}/{file}_peak_{type}.bed.gz", combo=combo, file=PEAKIPS, type=PEAKQCTYPE)'
            in rule)
    assert "x=${{peaks[$i]%.bed.gz}}_peaks.xls" in shell and "cp -f $x QC/$x" not in shell
    assert 'sed \\"s/^# name = .*/# name = $l/\\" $x > \\"$SCAN/$l.macs_peaks.xls\\"' in shell
    # the table of the IDR step is part of the report if IDR is switched on
    assert ('idr = expand("PEAKS/{combo}/IDR/idr_{type}_mqc.tsv", combo=combo, type=PEAKQCTYPE) if PEAKIDR else []'
            in rule)


DE_PEAK_TEMPLATES = ["deseq2_DE.smk", "edger_DE.smk"]


def test_de_templates_have_peak_mode():
    """DE counts on the consensus peaks of a PEAKS run with "COUNTON": "peaks".

    The SAF and the filtered BAMs are files of the PEAKS run, read from its directory
    below the mapping combo. They are no MAPPED paths, so the scombo check above does not
    see them: the directory has to be built from scombo, not from combo of the DE step.
    """
    for name in DE_PEAK_TEMPLATES:
        text = _read_template(name)
        assert "-F SAF" in text, name
        assert "CONSENSUS/consensus_" in text, name
        assert "/FILTERED/{file}_mapped_" in text, name
        # the tool is resolved once, the read layout of the filtered BAMs is asked for it too
        assert "DEPEAKTOOL = resolve_peak_env(config)" in text, name
        # the directory of the PEAKS run, with the analysis set of the DE run (mp.de_peak_dir)
        assert "DEPEAKDIR = os.sep.join([x for x in ['PEAKS', scombo, resolve_peak_env(config, rundir=True)] if x])" in text, name
        # the empty consensus set stops the rule before featureCounts is called: the checks of
        # peak mode are the text of MONSDA.Params.de_peak_guard, passed as a param so that the
        # command of gene mode stays the one without them
        assert "de_peak_guard(input.anno, input.reads, " in text, name
        assert "{params.peakcheck}{params.countb} -T {threads}" in text, name
        guard = MONSDA.Params.de_peak_guard("c.saf", "a.bam", "a.log", 1)
        assert "ERROR: consensus peak set is empty, nothing to count" in guard, name
        # peak mode is a branch of the existing rules, no second set of rules
        for rule in ("themall", "prepare_count_table", "filter_significant", "create_summary_snippet"):
            assert text.count(f"rule {rule}:") == 1, (name, rule)
        assert text.count("rule featurecount_unique:") == 2, name
