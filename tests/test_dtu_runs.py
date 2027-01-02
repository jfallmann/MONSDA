"""DTU, and DE, DEU and DAS without a mapping step: what a user's config runs, in both engines."""

import gzip
import json
import re
import shutil
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

import test_summary_report as tsr  # noqa: E402
from test_analysis_sets_nf import FAKE_SUMMARY, bindir  # noqa: E402,F401
from test_de_on_peaks import FAKE_FC  # noqa: E402

import MONSDA.Params as mp  # noqa: E402

ANALYSIS = REPO / "scripts" / "Analysis"
COMP = tsr.COMP


def _lib_paths():
    """(script, its library directory) of the scripts that look for one relative to themselves"""
    for script in sorted(ANALYSIS.rglob("*.py")):
        for lib in re.findall(r'"((?:\.\./)+lib)"', script.read_text()):
            yield pytest.param(script, lib, id=str(script.relative_to(ANALYSIS)))


@pytest.mark.parametrize("script,lib", list(_lib_paths()))
def test_script_finds_its_library(script, lib):
    assert (script.parent / lib / "Logger.py").is_file()


# --------------------------------------------------------------------------- #
# Runs of DTU with stand-ins for salmon and the three scripts
# --------------------------------------------------------------------------- #

SCRIPTS = {"dexseq": "DEXSEQ.R", "drimseq": "DRIMSEQ.R", "spit": "SPIT.py"}
# the quantification of a sample is the text of its reads, below that of the decoy of the index
FAKE_SALMON = r"""#!/usr/bin/env bash
set -e
mode=$1; decoy=/dev/null; reads=()
while (( $# )); do case "$1" in -d) decoy=$2 ;; -i) index=$2 ;; -o) out=$2 ;; -1|-2|-r) reads+=("$2") ;; esac; shift; done
if [[ $mode == index ]]; then cat "$decoy"; mkdir -p "$index"; cat "$decoy" > "$index/decoy"; exit; fi
mkdir -p "$out/aux_info"; cat "$index/decoy" > "$out/quant.sf"; zcat "${reads[@]}" >> "$out/quant.sf"
"""
# the same for long reads, from a BAM file
FAKE_OARFISH = r"""#!/usr/bin/env bash
while (( $# )); do case "$1" in --genome-alignments) bam=$2 ;; --output) out=$2 ;; esac; shift; done
printf 'tname\tlen\tnum_reads\n%s\t100\t5\n' "$(cat "$bam")" > "$out.quant"
"""
FAKE_KALLISTO = r"""#!/usr/bin/env bash
mode=$1; reads=()
while (( $# )); do case "$1" in -i) index=$2 ;; -o) out=$2 ;; *_trimmed.fastq.gz) reads+=("$1") ;; esac; shift; done
if [[ $mode == index ]]; then echo index > "$index"; exit; fi
mkdir -p "$out"; zcat "${reads[@]}" > "$out/abundance.tsv"
"""
# all files of tsr.WRITTEN; a row of a table is a sample with its group and its quantification
FAKE_DTU = r"""
import gzip, sys
from pathlib import Path
written = %r
tool, (anno, gtf, out, comp, combi) = Path(sys.argv[0]).stem, sys.argv[1:6]
table = "sample\tlfc\tadj_pvalue\tpvalue\n"
for row in gzip.open(anno, "rt").read().splitlines()[1:]:
    name, group, quant = row.split("\t")[:3]
    quant = Path(quant) / "quant.sf.gz" if Path(quant).is_dir() else Path(quant)
    table += f"{name} {group} {gzip.open(quant, 'rt').read().split(chr(10))}\t3\t0.01\t0.01\n"
start = f"DTU_{tool}_{combi.replace('none', '')}"
for (group, kind), names in written[tool].items():
    for name in names.replace("*", "").split():
        path = Path(out) / ("Tables" if kind == "table" else "Figures") / f"{start}_{group}_{kind}_{name}"
        path.parent.mkdir(exist_ok=True)
        path.write_bytes(gzip.compress(table.encode()) if name.endswith(".gz") else b"text\n")
(Path(out) / f"{start}_SESSION.gz").write_bytes(gzip.compress(b"session"))
""" % {Path(y).stem: {k: v for k, v in tsr.WRITTEN[f"{x}_DTU"].items() if k[1] != "sig"} for x, y in SCRIPTS.items()}


def _dtu(root, bindir, tool, layout="paired", before=None, reads="FASTQ", names="{}{}", **entry):
    """A config with one DTU tool, the files it starts from and the stand-ins. before: the step
    before it with its tool, reads: the directory that holds the reads, names: those of the samples.
    The files in FASTQ are the newest, as after a copy of them."""
    config = {
        "WORKFLOWS": ",".join([*(before or {}), "DTU"]), "MAXTHREADS": "2", "BINS": str(root / "bins"), "SETTINGS": {"E": {}},
        "DTU": {"TOOLS": {tool: f"Analysis/DTU/{SCRIPTS[tool]}"}, "COMPARABLE": {COMP: [["a"], ["b"]]}, "CUTOFFS": {"pvalue": "0.05", "lfc": "1"}, "E": {}},
        **{step: {"TOOLS": {x: x}, "E": {}} for step, x in (before or {}).items()},
    }
    ends, step = ("_R1", "_R2") if layout == "paired" else ("",), {"FASTQ": ".fastq.gz", "TRIMMED": "_trimmed.fastq.gz", "DEDUP": "_dedup.fastq.gz", "MAPPED": "_mapped_sorted.bam"}
    for group in "ab":
        samples = [names.format(group, x) for x in (1, 2)]
        config["SETTINGS"]["E"][group] = {
            "SAMPLES": samples, "GROUPS": [group] * 2, "SEQUENCING": layout, "REFERENCE": "GENOMES/tx.fa.gz",
            "ANNOTATION": {"GTF": "GENOMES/anno.gtf.gz", "GFF": ""}}
        config["DTU"]["E"][group] = {tool: {"OPTIONS": {}, **entry}}
        for key, x in (before or {}).items():
            config[key]["E"][group] = {x: {"OPTIONS": {}}}
        for folder in (reads, "FASTQ"):
            for name in (f"{x}{end}" for x in samples for end in ends):
                path = root / folder / "E" / group / f"{name}{step[re.split('[_/]', folder)[0]]}"
                path.parent.mkdir(parents=True, exist_ok=True)
                text = f"{group}/{name} of {folder}\n".encode()
                path.write_bytes(text if path.suffix == ".bam" else gzip.compress(text))
    (root / "GENOMES").mkdir()
    for name in ("tx.fa.gz", "anno.gtf.gz"):
        (root / "GENOMES" / name).write_bytes(gzip.compress(b"text\n"))
    (root / "GENOMES/decoy.txt").write_text("decoy\n")
    shutil.copytree(REPO / "scripts", root / "bins")
    for name in SCRIPTS.values():
        (root / "bins/Analysis/DTU" / name).write_text(FAKE_DTU)
    for name, text in (("salmon", FAKE_SALMON), ("kallisto", FAKE_KALLISTO), ("oarfish", FAKE_OARFISH), ("samtools", '#!/bin/bash\ncp "$6" "$5"\n'), ("Rscript", FAKE_SUMMARY + 'while [[ "$1" == --* ]]; do shift; done; exec python3 "$@"\n')):
        (bindir / name).write_text(text)
        (bindir / name).chmod(0o755)
    return config


def _run(config, root, bindir, monkeypatch, engine, step="DTU"):
    """The saved call of a step and its results: path below the directory of the step -> text"""
    if step == "DTU":  # the reads are there
        monkeypatch.setattr(tsr.tas, "_fastq", lambda *_: None)
    call = next(x for x in tsr._save(config, root, monkeypatch, engine) if f"_{step}_" in x)
    done = tsr._call(root, bindir, call)
    found = {}
    for path in (x for x in (root / step).rglob("*") if x.is_file()):
        found[str(path.relative_to(root / step))] = gzip.decompress(path.read_bytes()).decode() if path.name.endswith(".gz") else path.read_text()
    return done, found


# id: tool, layout of the reads, step before DTU, directory of the reads, entry of the tool, quantified reads
RUNS = {
    "paired": ("dexseq", "paired", None, "FASTQ", {}, ["_R1", "_R2"]),
    "single": ("spit", "single", None, "FASTQ", {}, [""]),
    "paired, trimmed": ("drimseq", "paired", {"TRIMMING": "cutadapt"}, "TRIMMED_FASTQ/cutadapt", {}, ["_R1", "_R2"]),
    "single, trimmed": ("dexseq", "single", {"TRIMMING": "cutadapt"}, "TRIMMED_FASTQ/cutadapt", {"DECOY": "GENOMES/decoy.txt"}, [""]),
    "paired, UMIs extracted": ("spit", "paired", {"DEDUP": "umitools"}, "DEDUP_FASTQ/umitools", {}, ["_R1", "_R2"]),
    "mapped, not trimmed": ("dexseq", "single", {"MAPPING": "star"}, "TRIMMED_FASTQ/star", {}, [""]),
    "only R1 of paired": ("drimseq", "paired", None, "FASTQ", {"SEQUENCING": "single"}, ["_R1"]),
}


@pytest.mark.parametrize("engine", ["smk", pytest.param("nf", marks=pytest.mark.engine)])
@pytest.mark.parametrize("run", RUNS)
def test_every_sample_is_quantified_from_its_reads(tmp_path, bindir, monkeypatch, tree_paths, run, engine):
    tool, layout, before, reads, entry, ends = RUNS[run]
    config = _dtu(tmp_path, bindir, tool, layout, before, reads, **entry)
    done, found = _run(config, tmp_path, bindir, monkeypatch, engine)
    assert done.returncode == 0, done.stdout + done.stderr
    combo = "".join(f"{x}/" for x in (before or {}).values()) + f"{tool}_DTU"
    decoy = "decoy\n" if "DECOY" in entry else ""
    quant = {f"{group}{x}": decoy + "".join(f"{group}/{group}{x}{end} of {reads}\n" for end in ends) for group in "ab" for x in (1, 2)}
    for name, text in quant.items():
        for path in (f"{name}/quant.sf.gz", f"{name}_counts.sf.gz"):
            assert found.pop(f"{combo}/salmon/E/{name[0]}/{path}") == text
    tables = {path: text for path, text in found.items() if "_table_" in path and "/Sig" not in path}
    assert len(tables) == len([x for (_, kind), names in tsr.WRITTEN[f"{tool}_DTU"].items() if kind == "table" for x in names.split()])
    rows = "".join(f"{name} {name[0]} {text.split(chr(10))}\t3\t0.01\t0.01\n" for name, text in quant.items())
    assert {text for path, text in tables.items() if path.endswith(".gz")} == {"sample\tlfc\tadj_pvalue\tpvalue\n" + rows}


def test_samples_of_two_conditions_can_have_the_same_name_with_snakemake(tmp_path, bindir, monkeypatch, tree_paths):
    config = _dtu(tmp_path, bindir, "dexseq", "single", names="s{1}")
    done, found = _run(config, tmp_path, bindir, monkeypatch, "smk")
    assert done.returncode == 0, done.stdout + done.stderr
    assert [found[f"dexseq_DTU/salmon/E/{x}/quant.sf.gz"] for x in ("a/s1", "b/s1")] == ["a/s1 of FASTQ\n", "b/s1 of FASTQ\n"]


@pytest.mark.parametrize("before,reads", [
    (None, "FASTQ"), ({"DEDUP": "umitools"}, "DEDUP_FASTQ/umitools"), ({"DEDUP": "umitools", "MAPPING": "hisat2"}, "TRIMMED_FASTQ/umitools-hisat2"),
    ({"TRIMMING": "cutadapt"}, "TRIMMED_FASTQ/cutadapt")], ids=["no step", "DEDUP", "DEDUP and MAPPING", "TRIMMING"])
@pytest.mark.parametrize("tool,layout", [("salmon", "paired"), ("kallisto", "single")])
def test_counting_and_dtu_of_one_run_quantify_the_same_reads(tmp_path, bindir, monkeypatch, tree_paths, tool, layout, before, reads):
    """Snakemake: neither replaces the reads the other one takes, and the same calls again have nothing to do."""
    config = _dtu(tmp_path, bindir, "dexseq", layout, before, reads)
    config["WORKFLOWS"] = ",".join([*(before or {}), "COUNTING", "DTU"])
    config["COUNTING"] = {"TOOLS": {tool: tool}, "E": {x: {tool: {"OPTIONS": {}}} for x in "ab"}}
    monkeypatch.setattr(tsr.tas, "_fastq", lambda *_: None)
    calls = [x for x in tsr._save(config, tmp_path, monkeypatch, "smk") if "_COUNTING_" in x or "_DTU_" in x]
    assert len(calls) == 2
    for again in (False, True):
        for call in calls:
            done = tsr._call(tmp_path, bindir, call)
            assert done.returncode == 0, done.stdout + done.stderr
            assert ("Nothing to be done" in done.stdout + done.stderr) == again, done.stdout + done.stderr
    ends = ["_R1", "_R2"] if layout == "paired" else [""]
    for name in ("a1", "a2", "b1", "b2"):
        found = [x for step in ("COUNTS", "DTU") for x in (tmp_path / step).rglob(f"{name}_counts*.gz")]
        assert len(found) == 2
        assert {gzip.decompress(x.read_bytes()).decode() for x in found} == {"".join(f"{name[0]}/{name}{end} of {reads}\n" for end in ends)}


@pytest.mark.parametrize("engine", ["smk", pytest.param("nf", marks=pytest.mark.engine)])
@pytest.mark.parametrize("step", ["COUNTING", "DTU"])
@pytest.mark.parametrize("layout", ["paired", "single"])
def test_the_reads_can_be_in_the_directory_above_the_condition(tmp_path, bindir, monkeypatch, tree_paths, layout, step, engine):
    config = _dtu(tmp_path, bindir, "dexseq", layout)
    config["WORKFLOWS"] = step
    config["COUNTING"] = {"TOOLS": {"salmon": "salmon"}, "E": {x: {"salmon": {"OPTIONS": {}}} for x in "ab"}}
    for path in list((tmp_path / "FASTQ/E").glob("*/*")):
        path.rename(tmp_path / "FASTQ/E" / path.name)
    monkeypatch.setattr(tsr.tas, "_fastq", lambda *_: None)
    for call in (x for x in tsr._save(config, tmp_path, monkeypatch, engine) if f"_{step}_" in x):
        done = tsr._call(tmp_path, bindir, call)
        assert done.returncode == 0, done.stdout + done.stderr
    for name in ("a1", "a2", "b1", "b2"):
        [found] = (tmp_path / step.replace("COUNTING", "COUNTS")).rglob(f"{name}_counts*.gz")
        assert gzip.decompress(found.read_bytes()).decode() == "".join(f"{name[0]}/{name}{x} of FASTQ\n" for x in (("_R1", "_R2") if layout == "paired" else ("",)))


@pytest.mark.parametrize("before,folder", [({"MAPPING": "star"}, "FASTQ"), ({"DEDUP": "umitools", "MAPPING": "star"}, "DEDUP_FASTQ/umitools-star")], ids=["reads", "UMIs extracted"])
@pytest.mark.parametrize("step", ["COUNTING", "DTU"])
def test_reads_without_a_link_of_the_mapping_are_linked_by_the_quantifier(tmp_path, bindir, monkeypatch, tree_paths, step, before, folder):
    """Snakemake: a condition that is not mapped, and a mapped sample whose link is not there. Links of the mapping stay."""
    links = f"TRIMMED_FASTQ/{'-'.join(before.values())}"
    config = _dtu(tmp_path, bindir, "dexseq", "paired", before, links)
    config["WORKFLOWS"] = ",".join([*before, step])
    config["COUNTING"] = {"TOOLS": {"salmon": "salmon"}, "E": {x: {"salmon": {"OPTIONS": {}}} for x in "ab"}}
    for x in before:
        del config[x]["E"]["b"]
    for path in [*(tmp_path / links / "E/b").iterdir(), tmp_path / links / "E/a/a2_R2_trimmed.fastq.gz"]:
        path.unlink()
    if "DEDUP" in before:
        (tmp_path / folder / "E/a").mkdir(parents=True)
        for end in ("_R1", "_R2"):
            (tmp_path / folder / f"E/a/a2{end}_dedup.fastq.gz").write_bytes(gzip.compress(f"a/a2{end} of {folder}\n".encode()))
    kept = tmp_path / links / "E/a/a1_R1_trimmed.fastq.gz"
    time = kept.stat().st_mtime_ns
    monkeypatch.setattr(tsr.tas, "_fastq", lambda *_: None)
    [call] = [x for x in tsr._save(config, tmp_path, monkeypatch, "smk") if f"_{step}_" in x]
    for again in (False, True):
        done = tsr._call(tmp_path, bindir, call)
        assert done.returncode == 0, done.stdout + done.stderr
        assert ("Nothing to be done" in done.stdout + done.stderr) == again, done.stdout + done.stderr
    assert not kept.is_symlink() and kept.stat().st_mtime_ns == time
    for name, reads in {"a1": links, "a2": folder, "b1": "FASTQ", "b2": "FASTQ"}.items():
        [found] = (tmp_path / step.replace("COUNTING", "COUNTS")).rglob(f"{name}_counts*.gz")
        assert gzip.decompress(found.read_bytes()).decode() == "".join(f"{name[0]}/{name}{x} of {reads}\n" for x in ("_R1", "_R2"))


def test_comparisons_of_all_groups_have_one_order():
    """Without COMPARABLE: the order is part of the calls, another one would run the analysis again."""
    groups = ["d", "b", "e", "a", "c"]
    config = {"SETTINGS": {"E": {x: {"SAMPLES": [x], "GROUPS": [x]} for x in groups}}, "DTU": {"COMPARABLE": {}}}
    pairs = [f"{x}-vs-{y}" for x in sorted(groups) for y in sorted(groups) if x != y]
    assert mp.comparable_as_string(config, "DTU") == ",".join(f"{x}:{x}" for x in pairs)


@pytest.mark.engine
@pytest.mark.parametrize("before,reads,gone", [
    (None, "FASTQ", "FASTQ/E/b/b1_R2.fastq.gz"), ({"TRIMMING": "cutadapt"}, "FASTQ", "TRIMMED_FASTQ/cutadapt/E/a/a1_R1_trimmed.fastq.gz")])
def test_missing_reads_stop_nextflow_with_their_names(tmp_path, bindir, monkeypatch, tree_paths, before, reads, gone):
    config = _dtu(tmp_path, bindir, "dexseq", before=before, reads=reads)
    save = tsr._save
    def unlink_after_save(*args):  # the names of the samples come from the files in FASTQ
        calls = save(*args)
        (tmp_path / gone).unlink(missing_ok=True)
        return calls
    monkeypatch.setattr(tsr, "_save", unlink_after_save)
    done, found = _run(config, tmp_path, bindir, monkeypatch, "nf")
    assert done.returncode != 0 and gone in done.stdout + done.stderr, done.stdout + done.stderr
    assert not [x for x in found if "_table_" in x]


@pytest.mark.engine
def test_long_reads_are_quantified_from_the_mapped_reads_with_both_engines(tmp_path, bindir, monkeypatch, tree_paths):
    left = []
    for engine in ("smk", "nf"):
        root = tmp_path / engine
        root.mkdir()
        config = _dtu(root, bindir, "drimseq", "single", {"MAPPING": "star"}, "MAPPED/star", OPTIONS={"COUNTTOOL": "oarfish"})
        done, found = _run(config, root, bindir, monkeypatch, engine)
        assert done.returncode == 0, done.stdout + done.stderr
        left.append({path: text for path, text in found.items() if not re.search(r"ANNOTATION|\.snakemake", path)})
    assert left[0] == left[1]
    assert "b/b2 of MAPPED/star" in left[1]["star/drimseq_DTU/oarfish/E/b/b2_counts.sf.gz"]
    (root / "MAPPED/star/E/b/b2_mapped_sorted.bam").unlink()
    done, _ = _run(config, root, bindir, monkeypatch, "nf")
    assert done.returncode != 0 and "no file found for sample 'E/b/b2'" in done.stdout + done.stderr


# --------------------------------------------------------------------------- #
# DE, DEU and DAS on BAM files that are there
# --------------------------------------------------------------------------- #


def _analysis(root, step, tool, comparable=None, dedup=False):
    """A config with one tool of a step and the BAM files it starts from, dedup: after DEDUP"""
    entry = {tool: {"OPTIONS": {}}}
    (root / "anno.gtf.gz").write_bytes(gzip.compress(b'chr1 x exon 11 60 . + . gene_id "g1";\n' * 3))
    for group in "ab":
        bam = root / f"MAPPED/{'umitools/' * dedup}E/{group}/{group}1_mapped_sorted_unique{'_dedup' * dedup}.bam"
        bam.parent.mkdir(parents=True)
        bam.write_text("bam\n")
    return {
        "WORKFLOWS": "DEDUP," * dedup + step, "MAXTHREADS": "2", "BINS": str(root / "bins"),
        "SETTINGS": {"E": {x: {"SAMPLES": [f"{x}1"], "GROUPS": [x], "SEQUENCING": "single", "ANNOTATION": {"GTF": "anno.gtf.gz", "GFF": ""}} for x in "ab"}},
        step: {"TOOLS": {tool: f"Analysis/{step}/{tool.upper()}{'.py' if tool == 'diego' else '.R'}"}, "COMPARABLE": comparable or {COMP: [["a"], ["b"]]}, "CUTOFFS": {"padj": "0.05", "lfc": "1"}, "E": {"a": entry, "b": entry}},
        **({"DEDUP": {"TOOLS": {"umitools": "umi_tools"}, "E": {x: {"umitools": {"OPTIONS": {}}} for x in "ab"}}} if dedup else {}),
    }


@pytest.mark.parametrize("step,tool", [("DE", "deseq2"), ("DE", "edger"), ("DEU", "dexseq"), ("DEU", "edger"), ("DAS", "edger"), ("DAS", "diego")])
def test_analysis_without_mapping_is_planned_with_snakemake(tmp_path, bindir, monkeypatch, tree_paths, step, tool):
    """Every file lies below the directory of the tool, the names have no combination."""
    config = _analysis(tmp_path, step, tool)
    done = tsr._call(tmp_path, bindir, tsr._save(config, tmp_path, monkeypatch, "smk")[0] + " -n")
    assert done.returncode == 0, done.stdout + done.stderr
    table = "_junction_table_dexdas.txt.gz" if tool == "diego" else "_COUNTS.gz"
    assert re.search(rf"output: .*\b{step}/{tool}_{step}/Tables/{table}", done.stdout), done.stdout


# DEXSEQ.R: script, samples, counts, annotation, flat annotation, directory, comparisons and combination
FAKE_DEXSEQ = r"""
while [[ "$1" == --* ]]; do shift; done
if (( $# > 10 )); then echo "too many arguments: ${*:11}" >&2; exit 1; fi
cd "$6"; IFS=, read -ra comps <<< "$7"; combi=${8#none}
for comp in "${comps[@]%%:*}"; do
    name=${combi}_$comp; report=DEXSeqReport_$name; mkdir -p "$report/files"
    echo "page of $comp" > "$report/DEXSeq_$name.html"; echo "gene of $comp" > "$report/files/g_table_1.html"
    for x in DispEsts plotMA; do echo "$x of $comp" > "Figures/DEU_DEXSEQ_${name}_figure_$x.png"; done
    printf 'geneID\tdxr1ID\tfile\n' > "Figures/DEU_DEXSEQ_${name}_list_sigGroupsFigures.tsv"
    printf 'groupID\tlog2FoldChange\tpadj\n%s\t3\t0.01\n' "$comp" | gzip > "Tables/DEU_DEXSEQ_${name}_table_results.tsv.gz"
done
echo session | gzip > "DEU_DEXSEQ_${combi}_SESSION.gz"
"""
# the result of a comparison is its base condition and its list of samples
FAKE_DIEGO = r"""#!/bin/bash
while (( $# )); do case "$1" in -b) list=$2 ;; -x) base=$2 ;; -f) figure=$2 ;; esac; shift; done
text="$base of $(tr '\n\t' ',=' < "$list") in $(wc -l) rows"
if [[ -n "$figure" ]]; then echo "$text" > "$figure.pdf"; else printf 'gene\tsignificant\n%s\tyes\n' "$text"; fi
"""
# what a tool leaves for one comparison, next to the files of all comparisons
RESULTS = {
    "diego": ("Figures/DAS_DIEGO_{0}_figure_dendrogram.pdf Figures/DAS_DIEGO_{0}_figure_dendrogram.png Tables/DAS_DIEGO_{0}_table_results.csv "
              "Tables/Sig_DAS_DIEGO_{0}_table_results.csv Tables/{0}_contrast.txt"),
    "dexseq": ("DEXSeqReport_{0}/DEXSeq_{0}.html DEXSeqReport_{0}/files/g_table_1.html Figures/DEU_DEXSEQ_{0}_figure_DispEsts.png "
               "Figures/DEU_DEXSEQ_{0}_figure_plotMA.png Figures/DEU_DEXSEQ_{0}_list_sigGroupsFigures.tsv Tables/DEU_DEXSEQ_{0}_table_results.tsv.gz "
               "Tables/Sig_DEU_DEXSEQ_{0}_table_results.tsv.gz Tables/SigUP_DEU_DEXSEQ_{0}_table_results.tsv.gz Tables/SigDOWN_DEU_DEXSEQ_{0}_table_results.tsv.gz"),
}


@pytest.mark.engine
@pytest.mark.parametrize("step,tool,dedup", [("DEU", "dexseq", False), ("DAS", "diego", False), ("DAS", "diego", True)])
def test_results_of_every_comparison_are_the_same_with_both_engines(tmp_path, bindir, monkeypatch, tree_paths, step, tool, dedup):
    comps = {"day_7_ko-vs-day_0": [["a"], ["b"]], "day_8_ko-vs-day_0": [["b"], ["a"]]}
    (bindir / "featureCounts").write_text(FAKE_FC)
    (bindir / "Rscript").write_text(FAKE_SUMMARY + FAKE_DEXSEQ)
    (bindir / "convert").write_text('#!/bin/bash\ncp "${@: -2:1}" "${@: -1}"\n')
    (bindir / "convert").chmod(0o755)
    left = []
    for engine in ("smk", "nf"):
        root = tmp_path / engine
        root.mkdir()
        config = _analysis(root, step, tool, comps, dedup)
        shutil.copytree(REPO / "scripts", root / "bins")
        # the annotation of the exons, HTSeq is not in the environment of the tests
        (root / "bins/Analysis/DEU/prepare_deu_annotation.py").write_text('#!/bin/bash\ngzip -c < /dev/null | tee "${@: -3:1}" > "${@: -1}"\n')
        (root / "bins/Analysis/DAS/DIEGO.py").write_text(FAKE_DIEGO)
        done, found = _run(config, root, bindir, monkeypatch, engine, step)
        assert done.returncode == 0, done.stdout + done.stderr
        logs = {str(x.relative_to(root)): "" for x in (root / "LOGS").rglob("*.log") if x.name.startswith(("filter_", "create_summary"))}
        assert len(logs) == 2
        left.append(logs | {path: text for path, text in found.items() if "/Featurecounts/" not in path})
    assert sorted(left[1]) == sorted(left[0])
    assert left[1] == left[0]
    combo = "umitools" * dedup
    names = {f"{tool}_{step}/{x}" for comp in comps for x in RESULTS[tool].format(f"{combo}_{comp}").split()}
    assert {str(Path(combo) / x) for x in names} <= set(left[1])


# --------------------------------------------------------------------------- #
# Calls saved before the reads are there
# --------------------------------------------------------------------------- #

# steps that write the files in FASTQ
FIRST = {
    "FETCH": {"TOOLS": {"sra": "sra"}, "E": {x: {"sra": {"OPTIONS": {}}} for x in "ab"}},
    "BASECALL": {"TOOLS": {"dorado": "dorado"}, "E": {x: {"dorado": {"OPTIONS": {"MODEL": "hac"}}} for x in "ab"}},
    "DEMUX": {"TOOLS": {"fqtk": "fqtk"}, "POOLS": {"lane": {
        "TOOL": "fqtk", "INPUT": ["RAW/lane_R1.fastq.gz"], "READ_STRUCTURE": "8B+T", "BARCODES": {"a1": "A" * 8, "a2": "C" * 8, "b1": "G" * 8, "b2": "T" * 8}, "OPTIONS": {}}}},
}


@pytest.mark.parametrize("engine", ["smk", "nf"])
@pytest.mark.parametrize("first,step,tool,layout", [
    ("FETCH", "DE", "deseq2", "paired"), ("FETCH", "DEU", "dexseq", "single"), ("BASECALL", "DAS", "diego", "single"), ("DEMUX", "DTU", "spit", "single")])
def test_calls_saved_before_the_reads_are_there_are_those_saved_after(tmp_path, bindir, monkeypatch, tree_paths, first, step, tool, layout, engine):
    config = _analysis(tmp_path, step, tool)
    config.update({"WORKFLOWS": f"{first},MAPPING,{step}", first: FIRST[first], "MAPPING": {"TOOLS": {"star": "STAR"}, "E": {x: {"star": {"OPTIONS": {}}} for x in "ab"}}})
    reads = []
    for group in "ab":
        config["SETTINGS"]["E"][group].update(SAMPLES=[f"{group}1", f"{group}2"], GROUPS=[group] * 2, SEQUENCING=layout, REFERENCE="tx.fa.gz")
        reads += [tmp_path / f"FASTQ/E/{group}/{group}{n}{end}.fastq.gz" for n in (1, 2) for end in (("_R1", "_R2") if layout == "paired" else ("",))]
        for path in (tmp_path / f"RAW/E/{group}/{group}{n}.pod5" for n in (1, 2)):
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("signal\n")
    (tmp_path / "RAW/lane_R1.fastq.gz").write_bytes(gzip.compress(b"reads\n"))
    monkeypatch.setattr(tsr.tas, "_fastq", lambda *_: None)
    saved = []
    for _ in range(2):
        calls = tsr._save(config, tmp_path, monkeypatch, engine)
        for path in tmp_path.glob("Sub*/*_subconfig.json"):
            content = json.loads(path.read_text())
            content.pop("SAMPLES_PENDING", None)
            path.write_text(json.dumps(content, indent=1, sort_keys=True))
        saved.append(([x for x in calls if f"Pre{first}" not in x and f"pre_{first}" not in x], {x.name: x.read_text() for x in tmp_path.glob("Sub*/*_sub*") if first not in x.name}))
        shutil.rmtree(next(tmp_path.glob("Sub*")))
        (tmp_path / "JOBS/MONSDA.commands").unlink()
        for path in reads:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(gzip.compress(b"read\n"))
    assert any(f"_{step}_{tool}_" in x for x in saved[0][0]), saved[0][0]
    assert saved[0] == saved[1]
