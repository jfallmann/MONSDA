"""Samples with a dot in their name: 'x' and 'x.1' of one condition are two samples in every step."""

import gzip
import os
import re
import shutil
import subprocess
import sys

import pytest

pytest.importorskip("snakemake")

from test_lane_samples import STUB_FASTQC, STUB_MULTIQC  # noqa: E402
from test_qc_combinations import REPO, _commands, _step, root  # noqa: E402,F401

import MONSDA.Params as mp  # noqa: E402
from MONSDA.Workflows import nf_paramize  # noqa: E402

SAMPLES = {"x": 2, "x.1": 3}
# the end of these names is also one a step puts behind a name
ENDINGS = {"y_dedup": 4, "w_mapped_sorted": 5, "z_R1": 6}

# A read keeps its name from the FASTQ to the BAM file, which is text here
STUBS = {
    "fastqc": STUB_FASTQC,
    "multiqc": STUB_MULTIQC,
    "cutadapt": "#!/usr/bin/env bash\nwhile [[ $# -gt 2 ]]; do case $1 in -o) o=$2;; -p) p=$2;; esac; shift; done\n"
                'if [[ -n $p ]]; then cp "$1" "$o"; cp "$2" "$p"; else cp "$2" "$o"; fi; echo report\n',
    "rename": "#!/usr/bin/env perl\n$e = shift; for (@ARGV) { $old = $_; eval $e; rename $old, $_ }\n",
    "pigz": "#!/usr/bin/env bash\nexec gzip\n",
    "bc": "#!/usr/bin/env bash\necho 1\n",
    # a whitelist is the name of a read, and the first one is the last to be ready
    "umi_tools": """#!/usr/bin/env python3
import gzip, shutil, sys, time
args = dict(x.split("=", 1) for x in sys.argv if "=" in x)
open(args["--log"], "w").close()
read = gzip.open(args["--stdin"], "rt").readline() if sys.argv[1] != "dedup" else ""
if sys.argv[1] == "whitelist":
    time.sleep(3 * ("x:" in read))
    sys.exit(open(args["--stdout"], "w").write(read) * 0)
if "--whitelist" in args and ("--error-correct-cell" not in sys.argv or open(args["--whitelist"]).read() != read):
    sys.exit("the whitelist of another sample")
for read, out in (("--stdin", "--stdout"), ("--read2-in", "--read2-out")):
    if read in args:
        shutil.copy(args[read], args[out])
""",
    # the read group is the one of the sample
    "picard": """#!/usr/bin/env python3
import sys
args = dict(zip(sys.argv[2:], sys.argv[3:]))
with open(args["--OUTPUT"], "w") as out:
    if "--RGSM" in args:
        print("@RG", "ID:" + args["--RGID"], "SM:" + args["--RGSM"], sep="\\t", file=out)
    out.write(open(args["--INPUT"]).read())
if "--METRICS_FILE" in args:
    open(args["--METRICS_FILE"], "w").close()
""",
    "bowtie2-build": '#!/usr/bin/env bash\ntouch "${@: -1}.1.bt2"\n',
    "bowtie2": """#!/usr/bin/env python3
import gzip, sys
args = dict(zip(sys.argv[1:], sys.argv[2:]))
with open(args["-S"], "w") as out:
    print("@HD\\tVN:1.6", "@SQ\\tSN:chr1\\tLN:1000", "@PG\\tID:bowtie2\\tPN:bowtie2", sep="\\n", file=out)
    for i, line in enumerate(gzip.open(args.get("-1") or args["-U"], "rt")):
        for flag in ((99, 147) if "-1" in args else (0,)) if i % 4 == 0 else ():
            print(line[1:].strip(), flag, "chr1", 11, 60, "20M", "*", 0, 0, "A" * 20, "I" * 20, "AS:i:0", "NH:i:1", sep="\\t", file=out)
""",
    "samtools": """#!/usr/bin/env python3
import gzip, sys
tool, args = sys.argv[1], sys.argv[2:]
def lines(name):
    data = sys.stdin.buffer.read() if name == "-" else open(name, "rb").read()
    return (gzip.decompress(data) if data[:2] == b"\\x1f\\x8b" else data).decode().splitlines(True)
if tool == "index":
    open(args[0] + ".bai", "w").close()
elif tool == "sort":
    open(args[args.index("-o") + 1], "w").writelines(lines("-"))
elif tool == "faidx":
    open(args[0] + ".fai", "w").write("chr1\\t1000\\t6\\t1000\\t1001\\n")
else:
    flags = [x for x in args if x.startswith("-") and x != "-"]
    header = None if {"-h", "-bS", "-b"} & set(flags) else "-H" in flags
    sys.stdout.writelines(x for x in lines(args[-1]) if header is None or x.startswith("@") == header)
""",
    "featureCounts": """#!/usr/bin/env python3
import os, sys
args, bam = dict(zip(sys.argv[1:], sys.argv[2:])), os.path.basename(sys.argv[-1])
open(args["-a"], "rb").read()
n = sum(not x.startswith("@") for x in open(sys.argv[-1]))
print("# featureCounts", "Geneid\\tChr\\tStart\\tEnd\\tStrand\\tLength\\t" + bam, f"g1\\tchr1\\t11\\t60\\t+\\t50\\t{n}", sep="\\n", file=open(args["-o"], "w"))
print(f"Assigned\\t{n}", file=open(args["-o"] + ".summary", "w"))
""",
    "Rscript": '#!/usr/bin/env bash\ntouch "$3" "$4"\n',
    "bedtools": """#!/usr/bin/env python3
import gzip, sys
args = dict(zip(sys.argv[2:], sys.argv[3:]))
if sys.argv[1] == "bamtobed":
    for line in open(args["-i"]):
        if not line.startswith("@"):
            print("chr1", 10, 30, line.split()[0], 60, "+", sep="\\t")
elif args["-strand"] == "+":
    print("chr1", 10, 30, len(gzip.open(args["-i"], "rt").readlines()), sep="\\t")
""",
    "bedGraphToBigWig": '#!/usr/bin/env bash\ncp "$1" "$3"\n',
}


def _left(root):
    """What a run leaves without logs and indices: path -> text, of the same reads in any order."""
    found = {}
    for top in ("QC", "DEDUP_FASTQ", "TRIMMED_FASTQ", "MAPPED", "UNMAPPED", "COUNTS", "BED", "TRACKS"):
        for path in (x for x in (root / top).rglob("*") if x.is_file()):
            data = path.read_bytes()
            text = (gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data).decode()
            found[str(path.relative_to(root))] = sorted(text.splitlines())
    return found


@pytest.mark.engine
@pytest.mark.parametrize("sequencing,mapped,dedup", [("paired", "paired", "umitools"), ("paired", "single", "umitools"), ("single", "single", "picard")])
def test_both_engines_keep_the_whole_name(root, sequencing, mapped, dedup, monkeypatch):  # noqa: F811
    """Also if only the first of two reads is mapped"""
    bindir = root / "bin"
    bindir.mkdir()
    for name, text in STUBS.items():
        (bindir / name).write_text(text)
        (bindir / name).chmod(0o755)
    left = {}
    for engine in ("smk", "nf"):
        top = root / engine
        top.mkdir()
        monkeypatch.chdir(top)
        commands = _commands(
            top, engine, "QC,TRIMMING,DEDUP,MAPPING,COUNTING,TRACKS", "fastqc", dedup, sequencing, samples=[*SAMPLES, *ENDINGS], BINS=str(REPO / "scripts"),
            DEDUP={**_step(dedup, WHITELIST="--set-cell-number=1", EXTRACT="--extract-method=string", DEDUP=""), "TOOLS": {dedup: {"umitools": "umi_tools"}.get(dedup, dedup)}},
            TRACKS=_step("ucsc", UCSC=""),
            MAPPING={**_step("bowtie2", INDEX="", MAP="", EXTENSION=""), "SEQUENCING": mapped},
            COUNTING={**_step("countreads", QUANT=""), "TOOLS": {"countreads": "featureCounts"}, "FEATURES": {"gene": "gene_id"}})
        for sample, reads in {**SAMPLES, **ENDINGS}.items():
            for path in (top / "FASTQ/Test").glob(f"{sample}[_.][Rf]*"):
                path.write_bytes(gzip.compress(b"".join(b"@%s:r%d\nA\n+\nI\n" % (sample.encode(), i) for i in range(reads))))
        for name, text in (("g.fa.gz", b">chr1\nACGT\n"), ("g.gtf.gz", b"chr1\tx\tgene\t11\t60\t.\t+\t.\tgene_id \"g1\";\n")):
            (top / "GENOMES" / name).write_bytes(gzip.compress(text))
        # a task asks for 16 GB, which the machine of the tests may not have
        (top / "nextflow.config").write_text("executor.memory = '32 GB'\n")
        for command in commands:
            command = re.sub(r" --(conda-frontend|software-deployment-method) conda", "", command)
            done = subprocess.run(command, shell=True, capture_output=True, text=True, timeout=600, env={
                **os.environ, "PATH": os.pathsep.join([str(bindir), os.path.dirname(sys.executable), os.environ["PATH"]]),
                "NXF_OFFLINE": "true", "MQC_ARGV_LOG": str(root / "argv")})
            assert done.returncode == 0, command + done.stdout[-3000:] + done.stderr[-3000:]
        left[engine] = _left(top)
        # each file of one sample has its counterpart
        own = {sample: {re.sub(rf"(^|/){sample}(?!\.1)", r"\1NAME", x) for x in left[engine]} for sample in SAMPLES}
        named = [{x for x in names if "NAME" in x} for names in own.values()]
        assert named[0] == named[1] and len(named[0]) > 50
    # the hub has the label of the track that was written last, the versions the time of the run
    for name in (x for x in left["smk"].keys() & left["nf"].keys() if not x.endswith(("hub.txt", "versions.txt"))):
        assert left["nf"][name] == left["smk"][name], name
    # the files with the counts of a sample are named differently
    single = {x for x in left["smk"].keys() ^ left["nf"].keys() if not x.startswith("COUNTS/")}
    assert not {x for x in single if not re.search("_trimming_report.txt$|/fastqc_data.txt$", x)}


@pytest.mark.engine
def test_the_helpers_of_the_templates_read_the_whole_name(tmp_path):
    header = (REPO / "workflows/header.nf").read_text()
    # fgumi joins the alignments of a sample and its reads with the UMIs
    join = re.search(r"    mapped_ch = .*?paired_ch = .*?\n", (REPO / "workflows/fgumi_dedup.nf").read_text(), re.S)[0]
    (tmp_path / "names.nf").write_text(nf_paramize("PAIRED = 'paired'\nPREDEDUP = 'enabled'\n" + header[
        header.index("def sort_reads("):header.index("//build_count_table.py zips")] + """
workflow {
    Channel.of('x.1_R1.fastq.gz', 'a/x.1_mapped.sam.gz', 'x.1.bam', 'x.1', 'x.sorted.1.log', 'g.2.fa.gz', 'g.2.gtf.gz').map{ name -> 'STEM ' + file_stem(name) }.view()
    Channel.fromPath(fastq_patterns(['x', 'x_R1.2'], 'single')).map{ read -> 'FOUND ' + read.name }.view()
    Channel.of('y_dedup_dedup.fastq.gz', 'x_dedup.1.fastq.gz').map{ name -> 'TRIM ' + trim_stem(name) }.view()
    Channel.of('d_mapped_sorted_mapped_sorted_unique.bam', 'x_mapped_sorted_dedup.bam').map{ name -> 'BAM ' + unsorted_stem(name) }.view()
    reads_for_mode(Channel.of([file('x_R1.2_R2_dedup.fastq.gz'), file('x_R1.2_R1_dedup.fastq.gz')]), 'single').map{ read -> 'READ ' + read.name }.view()
    map = Channel.of('z_R1_mapped_sorted.bam', 'z_mapped_sorted.bam')
    mapu = Channel.of('b_trimmed_mapped_sorted_unique.bam')
    ubam = Channel.of('z_R1_fgumi_extract.bam', 'b_trimmed_fgumi_extract.bam', 'z_fgumi_extract.bam')
""" + join + """
    paired_ch.map{ key, bam, reads -> 'JOIN ' + key + ' ' + bam + ' ' + reads }.view()
}
"""))
    (tmp_path / "FASTQ").mkdir()
    for name in ("x", "x.1", "x_R1.2"):
        for read in ("R1", "R2"):
            (tmp_path / f"FASTQ/{name}_{read}.fastq.gz").touch()
    done = subprocess.run(["nextflow", "run", "names.nf", "-ansi-log", "false", "-work-dir", str(tmp_path / "work")],
                          cwd=tmp_path, capture_output=True, text=True, timeout=300)
    assert done.returncode == 0, done.stdout + done.stderr
    found = {x: re.findall(rf"^{x} (.*)", done.stdout, re.M) for x in ("STEM", "FOUND", "READ", "TRIM", "BAM", "JOIN")}
    assert found["STEM"] == ["x.1_R1", "x.1_mapped", "x.1", "x.1", "x.sorted.1", "g.2", "g.2"]
    assert sorted(found["FOUND"]) == ["x_R1.2_R1.fastq.gz", "x_R1.fastq.gz"] and found["READ"] == ["x_R1.2_R1_dedup.fastq.gz"]
    assert found["TRIM"] == ["y_dedup", "x_dedup.1"] and found["BAM"] == ["d_mapped_sorted_unique", "x_dedup"]
    assert sorted(found["JOIN"]) == [f"{x} {x}_mapped_sorted{u}.bam {x}_fgumi_extract.bam" for x, u in (("b_trimmed", "_unique"), ("z", ""), ("z_R1", ""))]


def test_no_template_cuts_a_file_name_at_its_first_dot():
    """file_stem of header.nf takes the ending of a file off"""
    cuts = re.compile(r"""simpleName|getSimpleName|split\(\s*['"/]\\+\.|tokenize\(\s*['"]\.|%%\.|cut -d ?['"]?\.""")
    assert not [x.name for x in (REPO / "workflows").glob("*.nf") if cuts.search(x.read_text())]
    for cut in ("f.getSimpleName()", "f.simpleName", "f.name.split('\\\\.')[0]", "f.split(/\\./)[0]", "f.tokenize('.')[0]", "${f%%.*}", "cut -d. -f1", "cut -d '.' -f1"):
        assert cuts.search(cut), cut


@pytest.mark.parametrize("extracted", [True, False])
@pytest.mark.parametrize("mode", ["paired", "single"])
def test_trimgalore_keeps_a_dedup_of_the_name(tmp_path, mode, extracted):
    """The commands of the template rename what Trim Galore writes. Behind the name "_dedup" is from the extraction of UMIs."""
    text = (REPO / "workflows/trimgalore.nf").read_text()
    undedup = re.search(r"""undedup = PREDEDUP == 'enabled' \? "(.*)" : ''""", text)[1]
    line = [x for x in text.splitlines() if "&> trim.log" in x][mode == "single"].replace("${undedup}", undedup if extracted else "")
    (tmp_path / "rename").write_text(STUBS["rename"])
    (tmp_path / "rename").chmod(0o755)
    samples, end = ("x", "x_dedup.1", "y_dedup"), "_dedup" if extracted else ""
    for sample in samples:
        for name in [f"{sample}_R{i}{end}_val_{i}" for i in (1, 2)] if mode == "paired" else [f"{sample}{end}_trimmed"]:
            (tmp_path / f"{name}.fq.gz").touch()
            (tmp_path / f"{name}.fastq.gz_trimming_report.txt").touch()
    subprocess.run(line.split("&> trim.log && ")[1].replace("\\\\", "\\"), shell=True, check=True, cwd=tmp_path,
                   env={**os.environ, "PATH": f"{tmp_path}:{os.environ['PATH']}"})
    reads = ("_R1", "_R2") if mode == "paired" else ("",)
    assert {x.name for x in tmp_path.glob("*.gz")} == {f"{x}{i}_trimmed.fastq.gz" for x in samples for i in reads}


@pytest.mark.parametrize("sample,track", [("x", "x"), ("x.1", "x_1"), ("KO.rep1", "KO_rep1"), ("a-b", "a_b")])
@pytest.mark.parametrize("header", ["1", ""])
def test_a_track_has_the_name_of_its_sample(tmp_path, sample, track, header):
    """Letters, digits and "_" at UCSC. The strand is the one of the ending, not a part of the name."""
    files = [f"TRACKS/c/Test/{sample}_mapped_sorted.{strand}.bw" for strand in ("fw", "re")]
    subprocess.run([sys.executable, str(REPO / "scripts/Analysis/GenerateTrackDb.py"), "-i", "t", "-f", "STDIN", "-u", "", "-g", "g",
                    "-b", "h"] + ["-e", header] * bool(header), input="\n".join(files), cwd=tmp_path, text=True, check=True)
    lines = (tmp_path / "ttrackdb.txt").read_text().splitlines()
    number = ("", "") if header else ("1", "2")
    name = f"{track}_mapped_sorted"
    assert [x.split()[1] for x in lines if x.startswith("track ")] == [name] * bool(header) + [name + "_fw" + number[0], name + "_re" + number[1]]
    assert [x.split()[0] for x in lines if "negateValues" in x] == ["#negateValues", "negateValues"]
    assert {x.split()[1] for x in lines if x.startswith("shortLabel ")} == {f"{sample}_mapped_sorted{i}" for i in number}


@pytest.mark.parametrize("sequencing", ["single", "paired"])
def test_samplecond_keeps_the_name(sequencing):
    names = ["WT_R1.2", "x.1", "x"]
    config = {"SETTINGS": {"Test": {"SAMPLES": names, "SEQUENCING": sequencing}}}
    assert mp.samplecond([f"Test/{x}" for x in names], config) == [f"Test/{x}" for x in names]
