# Workflow steps and tools

Full tables with descriptions/links: `docs/source/workflows.rst`. Condensed
reference below: `WORKFLOWS` step name -> `conda-env: executable` pairs you
can put under that step's `TOOLS` key. Env names match a `.yaml` in `envs/`.

| Step | Purpose | `TOOLS` env : bin examples |
|---|---|---|
| `FETCH` | Download from SRA/ENA | `sra: fasterq-dump` (prefetch + fasterq-dump, `OPTIONS.PREFETCH`/`DOWNLOAD`), `kingfisher: kingfisher` (ENA/AWS FASTQ mirrors, falls back to prefetch, roughly 10x faster in one test; `OPTIONS.DOWNLOAD` = extra `kingfisher get` flags, default `-m ena-ftp aws-http prefetch`) |
| `BASECALL` | FAST5/POD5 -> FASTQ | `guppy: $PATH_TO_LOCAL_BIN` (no conda pkg), `dorado: $PATH_TO_LOCAL_BIN` (no conda pkg) |
| `DEMUX` | Demultiplex pooled Illumina data (BCL run folder, FASTQ + index reads or unaligned BAM) into per-sample FASTQ; runs first, not combinable with `FETCH`/`BASECALL` | `fqtk: fqtk`, `multx: fastq-multx`, `bclconvert: $PATH_TO_LOCAL_BIN` (no conda pkg), `bcl2fastq: $PATH_TO_LOCAL_BIN` (no conda pkg); tool chosen per pool |
| `QC` | QC of FASTQ/BAM (runs standalone pre-processing, or again post-processing for any later step) | `fastqc: fastqc` (FASTQ/BAM, includes MultiQC), `rastqc: rastqc` (drop-in for fastqc; one of the two per config, a run with both stops), `rustqc: rustqc` (BAM only, includes MultiQC, has a strandedness guard — aborts the run if inferred strandedness conflicts with `SEQUENCING`) |
| `TRIMMING` | Adapter/quality trimming | `trimgalore: trim_galore`, `cutadapt: cutadapt`, `bbduk: bbduk`, `fastp: fastp` |
| `MAPPING` | Align to reference | `hisat2: hisat2`, `star: STAR` (also used for `STARsolo` single-cell mode), `rustar: rustar` (Rust STAR reimplementation), `segemehl2`/`segemehl3`/`segemehl2bisulfite`/`segemehl3bisulfite: segemehl.x`, `bwa: bwa mem`, `bwa2: bwa-mem2`, `bwameth: bwameth.py`, `bowtie2: bowtie2` (no native stranded-protocol flag, so the strandedness part of `SEQUENCING` is not forwarded to it), `minimap: minimap2` (long-read, use `-x map-ont`/`-x map-pb` in OPTIONS), `salmonalign: salmon` (alignment mode), `rammap: rammap` (long-read, not on bioconda), `piscem: piscem` (single-cell only, emits RAD for `alevinfry`) |
| `DEDUP` | Remove/mark duplicates | `umitools: umi_tools`, `fgumi: fgumi` (UMI extraction + dedup), `picard: picard` (position-based) |
| `COUNTING` | Quantify reads/transcripts | `countreads: featureCounts`, `salmon: salmon` (FASTQ or, via `OPTIONS.BAM = "transcriptome"\|"genome"`, directly from BAM), `kallisto: kallisto`, `oarfish: oarfish` (long-read, from transcriptome BAM), `alevinfry: alevin-fry` (needs a piscem RAD file), `simpleaf: simpleaf` (self-contained single-cell index+map+quant) |
| `TRACKS` | trackdb.txt + BIGWIG for UCSC/genome browsers (`TRACKS/<combo>/<condition>/<sample>_mapped_<type>.{fw,re}.bw`, hub files `TRACKS/<hub>{hub,genomes,trackdb}.txt`, logs `LOGS/<combo>/<condition>/<sample>/TRACKS/ucsc/`; same layout in Snakemake and Nextflow; options of the hub call under `OPTIONS.UCSC`, else `OPTIONS.TRACKS`) | `ucsc: ucsc` |
| `PEAKS` | Peak calling (ChIP/RIP/CLIP) | `piranha: piranha` (CLIP/RIP), `macs2: macs2`/`macs3: macs3` (ChIP TF binding; `COMPARABLE` maps IP to control, see config-guide.md; outputs `PEAKS/<combo>/<condition>/<sample>_peak_<type>...` plus `_peak_seq_` sequences and, with a PEAKS-level `ANNOTATION`, `_peak_anno_`; one UCSC track hub for all conditions at `TRACKS/PEAKS/<combo>/{hub.txt,genomes.txt,trackdb.txt}`, hub ID = sorted conditions joined with `-`; same layout in Snakemake and Nextflow; a condition without a macs entry is skipped; `macs2`/`macs3` also filter reads, build consensus peaks and optionally run IDR and ChIP QC, one run per analysis set if `SET` is used, see "ChIP-seq with MACS" below), `scyphy: piranha` (cyPhyRNA-Seq), `peaks: peaks` (quick/unpublished window scan) |
| `DE` | Differential gene expression | `deseq2`, `edger` (R scripts under `Analysis/DE/`; `COUNTON: "peaks"` counts on the consensus peaks of `macs2`/`macs3` instead of genes, see "ChIP-seq with MACS" below; both accept a `COUNTTOOL` option selecting the counter: `featureCounts` for short reads, default, or `oarfish` for long-read BAMs — oarfish quantifies from the mapped genome BAM and transcript counts are aggregated to gene level; tool options come from `OPTIONS.QUANT`, a legacy `OPTIONS.COUNT` is still accepted as a fallback and `QUANT` wins on conflict; needs replicates in every compared group, for data without replicates `edger` can name `Analysis/DE/EDGER_no_rep.R`, see "DE without replicates" below) |
| `DEU` | Differential exon usage | `dexseq`, `edger` (both accept a `COUNTTOOL` option; only `featureCounts`, the default, is currently implemented) |
| `DAS` | Differential alternative splicing | `edger`, `diego` (both accept a `COUNTTOOL` option; only `featureCounts`, the default, is currently implemented) |
| `DTU` | Differential transcript usage | `dexseq`, `drimseq`, `spit` (all three accept an optional `TERMINUS` option to pre-group transcripts, and a `COUNTTOOL` option selecting the quantifier: `salmon` for short reads, default, or `oarfish` for long-read BAMs; `TERMINUS` only works with `COUNTTOOL: salmon`) |
| `CIRCS` | circRNA detection | `ciri2: $Path_to_CIRI2.pl` (install locally, no conda pkg) |
| `FUSIONS` | Fusion gene detection | `starfusion: STAR-Fusion` — needs `MAPPING` with `star` and chimeric output enabled (`--chimSegmentMin 12 --chimOutType Junctions` in the STAR `MAP` OPTIONS), or set `FUSIONS.OPTIONS.FASTQ = "true"` to run directly on trimmed FASTQ instead. Needs a CTAT genome resource dir in `INDEX` (auto-built from `REFERENCE`+`ANNOTATION` if missing — slow). |
| `DAP` | Differential abundance of proteins/phosphosites from already quantified MS tables (v1: Proteome Discoverer style TMT exports, no raw files, no FASTQ) | `limma: limma` (bioconda, DEP2 statistics, plus site-minus-protein correction and pooled contrasts), `dep2: dep2` (DEP2 from GitHub at a pinned commit, installed after env creation, needs network once). Table leaf of its own next to the RNA-seq leaf: `MASSSPEC` (default `TMT`) instead of `SEQUENCING`, `SAMPLES` = TMT channel ids inside the intensity column names, `GROUPS` = condition, `BATCHES` = plex; a leaf configured for DAP must not be configured for any FASTQ step. Arms, sites, enrichment, time-course clustering and kinase activity go in the tool `OPTIONS`, see `configs/tutorial_dap.json` and the DAP section of `docs/source/workflows.rst`. |

## DE without replicates

Full docs: `docs/source/workflows.rst` ("DE without replicates").

DE needs at least two samples in every compared group. MONSDA does not stop
for it, it logs one `WARNING` per step and analysis set at startup, also with
`--save` (`DE: the group <group> (<sample>) has a single sample and takes part
in the comparison <name>. ...`, with what the configured scripts will do; also
for DEU, DAS, DTU; none if the only configured script is `EDGER_no_rep.R`;
without `COMPARABLE` it names a pair of groups once, the run compares it in
both directions and the record says so; every group of a side with several
groups is looked at, a list or `A+B`, and for DE the record says that the DE
scripts stop for such a comparison: write one group per side in
`DE.COMPARABLE`).
For DE the record says `DE without replicates is not recommended: the
p-values and the FDR of a comparison that is tested with a fixed BCV (fallback
of EDGER.R, EDGER_no_rep.R) are not valid statistics` and ends with the name
of the docs section. `validate_config.py` does not check it.
`EDGER_no_rep.R` in `DE.TOOLS` has a startup `WARNING` of its own, also with
replicates in every group (`DE: DE.TOOLS has "edger":
"Analysis/DE/EDGER_no_rep.R". EDGER_no_rep.R is a workaround for data without
replicates: ...`), and with `DE.POSTDE` enabled it stops MONSDA (`DE config
invalid: DE.POSTDE is enabled and DE.TOOLS has ...`); `validate_config.py`
reports both. With one sample
per group generation and dry run pass, the steps before DE and the counting
run, and the R script of the DE step stops. Ask for the replicates per group
before building the config, and read the `WARNING` records of `monsda --save`.

**Not recommended.** DE without replicates is not recommended. The fallback
of `EDGER.R` and `EDGER_no_rep.R` are workarounds with an assumed dispersion:
their p-values and FDR are not valid statistics. Tell the user so before you
build a DE config in which a compared group has a single sample, and go on
only if the user confirms.

| Samples in the two groups of a comparison | `DESEQ2.R` | `EDGER.R` | `EDGER_no_rep.R` |
|---|---|---|---|
| no group of the run has replicates | stops (`The design matrix has the same number of samples and coefficients to fit`), said before in a block `WARNING: DE WITHOUT REPLICATES, no group has replicates: DESEQ2.R cannot test and will STOP` | stops (`No residual df: setting dispersion to NA`, then error at the BCV plot) | runs, fixed BCV |
| 1 and 1, other groups of the run have replicates | no fallback: stops at this comparison with the error of DESeq2, the comparisons after it are not run and the DE step of `deseq2` fails as a whole (Snakemake removes the declared result tables, also of the comparisons tested before, undeclared ones like `results_noshrink` stay and are no finished result; Nextflow publishes nothing); said before in a block `WARNING: DE WITHOUT REPLICATES, <n> of <m> comparison(s) have no replicates: DESEQ2.R will STOP at <name>` in the first lines of the log and in a block `... comparison <name> has no replicates: DESEQ2.R STOPS here` before the error; no marker file, no table is written with statistics that are not valid | this comparison with a fixed BCV of 0.4 and `exactTest`, said in a block `WARNING: DE WITHOUT REPLICATES, the p-values and the FDR of comparison <name> are NOT valid statistics`; with `controlgenes=` it stops instead; with `DE.POSTDE` enabled it skips this comparison (no result tables, said in the startup `WARNING` as `Analysis/DE/EDGER.R skips such a comparison ...` and in a block `... comparison(s) have no replicates and will be SKIPPED`, the Snakemake rule then fails for the missing tables) | runs, fixed BCV |
| 1 and 2 or more | standard test | standard test | runs, fixed BCV |
| 2 or more in both | standard test | standard test | runs, fixed BCV (the replicates are not used for the dispersion, take a standard script) |

- Message of a failed run: with Snakemake in
  `LOGS/<combo>/<tool>_DE/DE/<tool>/run_<tool>.log`, with Nextflow in the file
  `log` in the work directory of the failed task.
- `Analysis/DE/EDGER_no_rep.R` is the script for data without replicates.
  Select it as `"TOOLS": {"edger": "Analysis/DE/EDGER_no_rep.R"}`: the key
  stays `edger` (env and template `edger_DE`), `deseq2` is left out. Same
  for both engines and for `COUNTON: "peaks"`.
- It estimates no dispersion and tests every comparison of the run with the
  BCV of the DE option `bcv=<number>` (`"OPTIONS": {"DE": "bcv=0.1"}`, same
  value in every condition; default `0.2`; must be a positive number). Typical
  values it prints: 0.4 human, 0.1 genetically identical model organisms, 0.01
  technical replicates. It also reads `design=` and `controlgenes=` (adds
  `_norm` only, no `_ruv`), not `ruvk`.
- Outputs: result tables, sorted tables, `Sig*` tables, MD and Volcano figures
  and the summary as with `EDGER.R`. The DataSet MDS, BCV and QLDisp figures
  are empty placeholders, no CPM/TPM tables, no PostDE bundle: `DE.POSTDE`
  has to stay disabled, MONSDA stops at startup otherwise (the DE step waits
  for the bundle and would fail after the script has run).
- What to tell the user: with a fixed BCV the dispersion is assumed, not
  measured. Fold changes are those of the data, the p-values follow from the
  chosen BCV (smaller BCV, more significant features): they and the FDR are
  not valid statistics. A pilot at best: a ranking of candidates. The same
  holds for the comparisons `EDGER.R` tests with its fallback.
- Where it is said: before the run in the startup `WARNING` of MONSDA above
  (console and `LOGS/MONSDA.log`; it is read from the config and names groups,
  also of a comparison that is then tested as usual or stops). What was
  tested with a fixed BCV is said by the scripts: a block `WARNING: DE WITHOUT
  REPLICATES` in the log (`EDGER.R`: first lines, where the result table of
  the comparison is written, last lines; `EDGER_no_rep.R`: start and end, and
  a line `WARNING: comparison <name> is tested with a fixed BCV ...` each), an
  R warning (R prints the texts only up to ten warnings, the last block does
  not depend on it), and with both engines a file
  `Tables/DE_EDGER_<combo>_<comparison>_table_WARNING_no_replicates_pvalues_not_valid.txt`
  per comparison tested with a fixed BCV. A comparison of one sample against
  a group with replicates is tested as usual and gets none of these. A
  comparison that was skipped (`Error while processing contrast <name>: ...
  Skipping this contrast`, e.g. the fallback with `DE.POSTDE`) has no result
  tables and no file. The last block names as skipped the comparisons that
  were to be tested with a fixed BCV (`EDGER.R`: those of the fallback;
  `EDGER_no_rep.R`: every one); a comparison with replicates that `EDGER.R`
  skipped after an error is named by that error line only. The log: Snakemake
  `LOGS/<combo>/edger_DE/DE/edger/run_edger.log`; Nextflow publishes it at
  that path once the task has ended without error (the log of a failed task
  stays in its work directory). The tables carry no such note: check for the
  file before you report from a DE table. The summary report shows a framed
  box `WARNING: DE without replicates, the p-values and the FDR of this
  comparison are NOT valid statistics` at the start of the section of such a
  comparison, above its figures and tables. It takes that from the file next
  to the tables it shows; with Nextflow and DE on consensus peaks the box is
  missing if the file was not yet published when that part of the report was
  written, so there a comparison without box can still have the file. Nextflow
  does not remove the file of an earlier run: after a rerun in the same
  directory that tested the comparison with replicates the old file is still
  there and no longer true. With DE on consensus peaks the report of the rerun
  still shows the box; with DE on genes it shows none and is right (it reads
  the files of the run itself, and names the file without its directory).
  Remove the old results of the DE step before such a rerun.
- DEU, DAS and DTU have no such script and no such fallback; the startup
  `WARNING` says so for them.

## ChIP-seq with MACS (`PEAKS` with `macs2`/`macs3`, DE on peaks)

Full docs: `docs/source/workflows.rst` ("ChIP-seq with MACS", "DE on consensus
peaks"); keys and levels: `reference/config-guide.md`.

**Engine status.** Everything below works with Snakemake and with
`--nextflow`: same keys, same startup checks, same result and log files. No
Nextflow run needs a `process.memory` in its configuration: the sort calls of
the peak callers and of `TRACKS` with `ucsc` take the memory of the process
if one is set and 4 GB otherwise. `peaks`, `piranha` and `scyphy` do not read
the keys of this part with either engine. The container images of the new ChIP
environments are built with the next release, use conda until then.

One PEAKS run covers all conditions with an entry for the tool; with analysis
sets (`SET` in `SETTINGS`, see `reference/config-guide.md`) there is one run
per set. `<combo>` is the tool combination with the caller (`bwa-picard/macs3`,
with a set `bwa-picard/macs3-<set>`), `<type>` the BAM type
(`sorted`, `sorted_unique`, and with DEDUP `sorted_dedup`, `sorted_unique_dedup`),
`<label>` a sample named by condition path + name with non-alphanumerics as `_`
(`Ecoli_WT_WT_ip1`; equal labels stop MONSDA at startup).

1. **Filter**: `PEAKS/<combo>/FILTERED/<condition>/<sample>_mapped_<type>.bam`
   (+ `.bai`) for every IP and control, from `FILTER` (`samtools view`
   arguments) and `BLACKLIST` (`bedtools intersect -v`); without both a link to
   the mapped BAM. Paired-end: whole pairs are kept. A blacklist with no
   chromosome of the BAM header stops the rule (`ERROR: no blacklist chromosome
   found in BAM header`); `track`, `browser`, `#` and empty lines are skipped.
   A control from a condition outside the run (no entry for the tool, or of
   another set) is filtered with its own `FILTER` if its condition has an entry
   for the tool, else with the `FILTER` of its IPs, which have to agree. That
   holds with and without `SET`: inputs in a condition without entry take the
   `FILTER` of their IPs, an entry for the tool in the condition of the inputs
   replaces it (no `FILTER` in that entry: none). `-F 1804` keeps
   supplementary alignments, `-F 3852` removes them as well.
2. **Peak calling** on the filtered BAMs: `PEAKS/<combo>/<condition>/<sample>_peak_<type>.bed.gz`
   (narrowPeak, or broadPeak with `--broad`) plus the MACS files. A control BAM
   without reads is dropped (call without `-c`, `WARNING: control <bam> has no
   reads, calling <ip bam> WITHOUT control`); an IP BAM without reads gives
   empty outputs. For a paired-end sample (`BAMPE`) that means without a
   fragment MACS counts (first mate of a proper pair, `samtools view -f 3 -F
   2956`; the messages then say `has no fragments`), also if the BAM holds
   other alignments: MACS would end with an error on such a file. If MACS cannot build its model (single-end data, few paired
   peaks, typical for small genomes) the rule fails with `ERROR: <macs> could
   not build its model ... Set the fragment size with --nomodel --extsize <n>
   in the tool option FINDPEAKS`. Paired-end samples are read as `BAMPE` for
   every BAM type, `--nomodel`/`--extsize` have no effect there. The rule
   removes stale MACS outputs, so a rerun after a config change needs no
   cleaning. `PEAKS/<combo>/peak_summary.tsv` lists per IP and BAM type the
   control, `fragments_ip` and `fragments_control`, the number of peaks and a
   status (`called with control`, `called without control: none assigned`,
   `WARNING: called without control: the control has no fragments`, `WARNING:
   not called: the IP has no fragments`; an IP with fewer than 1000 fragments
   has the status of its call as `WARNING: ... the IP has fewer than 1000
   fragments`, its peaks are not usable: check the sample, `PEAKS.EXCLUDE` takes
   it out); the `WARNING` lines are also printed
   in the log of the run. `none assigned` is no `WARNING` line: it is an IP
   without entry in `PEAKS.COMPARABLE`, which stops no run, so check the
   status column for it after the PEAKS step. The fragments are what MACS counts for the call in
   the filtered BAMs: all alignment records of a single-end sample (format
   `BAM`), the read pairs of a paired-end sample (format `BAMPE`, `samtools
   view -c -f 3 -F 2956`, the "total fragments" of the MACS log; half the
   alignment records or less).
3. **Consensus** (always, no switch): `PEAKS/<combo>/CONSENSUS/consensus_<type>.{bed.gz,saf,gtf.gz,boolean.tsv.gz}`.
   Peaks of all IP samples (not controls) are merged; an interval is kept if in
   at least one group `min(minreps, group size)` samples have a peak.
4. **IDR** (`PEAKS.IDR`): every pair of IP replicates of a group, per BAM type:
   `PEAKS/<combo>/IDR/<group>/<a>_vs_<b>_<type>.idr.txt.gz` (+ `.idr.log`) and
   `PEAKS/<combo>/IDR/idr_<type>_mqc.tsv`. idr needs at least 20 peaks per
   sample; smaller pairs give empty results and a zero row. It is a measure, it
   does not change the peak files. In `.idr.log` check the line `Final
   parameter values`: a first value near 0 means the fit is not usable.
5. **ChIP QC** (`PEAKS.CHIPQC`): per sample samtools flagstat/idxstats/stats,
   preseq (always the `sorted_unique` BAM), phantompeakqualtools NSC/RSC,
   CPM bigWig; per run fingerprint, read count correlation (Spearman heatmap),
   profile over genes and HOMER annotation (the last two need an annotation),
   FRiP/peak count/annotation tables, all below `QC/PEAKS/<combo>/`; the report
   is `QC/Multi/PEAKS/<combo>/multiqc_report.html` (fixed name, data in
   `multiqc_data` next to it; it holds the samples of this run only, named by
   label). Reads the `sorted_unique_dedup` BAMs with DEDUP in the workflow,
   else `sorted_unique`. Empty BAMs, samples without peaks and libraries
   preseq or `run_spp.R` cannot evaluate give empty files and stop no rule; a
   wrong argument in `PRESEQ` or `CROSSCORR` fails the rule.
6. **DE on peaks** (`DE.COUNTON: "peaks"`): featureCounts with `-s 0 -F SAF` on
   the filtered BAMs and `consensus_<type>.saf` (`-p --countReadPairs` for paired
   samples, layout taken from the PEAKS run); outputs as for genes below
   `DE/<combination>/<tool>_DE/` (with a set `<tool>_DE-<set>/`, counted on the
   peaks of the same set), feature IDs `consensus_000001`. An empty consensus
   set stops the counting rule (`ERROR: consensus peak set is empty, nothing to
   count`); a counted sample without reads too (`ERROR: no reads in <bam>, list
   the sample <ID>/<condition>/<sample> in DE.EXCLUDE`; the name with its path
   can be put into `DE.EXCLUDE` as it is). With few peaks DESeq2 may fall back
   to gene-wise dispersions and figures may be placeholders, each with a
   `WARNING` in the log. Replicates are the IP samples of a group (controls
   are not counted): with one IP sample per group see "DE without replicates"
   above, MONSDA warns at startup and does not stop.

Mixed layouts in one run are resolved per sample. Startup errors are reported as
`PEAKS config invalid: ...` / `DE config invalid: ...` before any job runs.

**Uniquely mapped reads (`sorted_unique` BAM).** The BAM the later steps (DE,
PEAKS ...) read for unique reads is selected per mapper, in the same way with
both engines: `bwa` (any mapper with `bwa` in its name) no `XA:Z`/`SA:Z` tag,
`minimap` MAPQ >= 60, `bowtie2` aligned (`AS:i`) and no `XS:i` tag (no second
best alignment; `bowtie2` writes no `NH` tag), all others `NH:i:1` (or
`tp:A:P`).

Paired-end data: a pair is unique only if both mates are, the unique BAM holds
complete pairs only. `MAPPING.UNIQUEPAIRS: "off"` (step level or any level of
the condition path, deepest wins; values exactly `"on"`, the default, or
`"off"`) decides every mate on its own, as MONSDA did up to 1.6.3. Any other
value, and the key inside a tool entry or its `OPTIONS`, stops MONSDA at
startup (`MAPPING config invalid: ...`). With `"on"` the step reads the
alignments twice and sorts read names (two sorts of up to 1 GB memory each,
temporary files next to the output).

**Upgrading a run directory of MONSDA <= 1.6.3.** Paired-end unique BAMs
(complete pairs) and the MACS input format of the unique BAM types (`BAMPE`)
changed, so counts and peaks based on them change. Snakemake reruns the
changed steps and everything after them in an existing directory, also for
single-end data (same results there). `--rerun-triggers mtime` at the end of
the `monsda` call avoids the rerun; results of both versions are then mixed.

**Reruns and run time.** `umi_tools dedup` picks the read it keeps of a
duplicate group at random among equally good ones: two runs agree in the read
counts and differ in the reads, unless a seed is set in the tool option
`DEDUP` (`DEDUP.<ID>.<CONDITION>.umitools.OPTIONS.DEDUP: "--random-seed 1"`).
With Snakemake, a run without `--executor` or `--profile` runs one rule that
asks for `MAXTHREADS` threads at a time (startup WARNING `Most rules request
MAXTHREADS ...`); for parallel jobs see "On a cluster" in `reference/cli.md`.

## Changes that are not part of a release yet

What a user sees of the changes after those of "Upgrading a run directory of
MONSDA <= 1.6.3", same lists as in `docs/source/workflows.rst` (anchor
`upgrade-notes-next`). One list per area, in this order: quality control,
counting and differential analyses, tracks and peaks, DEMUX, startup checks,
Nextflow paths. A list is added with its first entry, at the comment line of
its area.

**Quality control.**

- Snakemake, QC with TRIMMING, DEDUP or both and without MAPPING runs. Before,
  it stopped before its first job (`The name multiqc is already used by another
  rule`, `Rule qc_trimmed is not defined in this workflow`).
- Snakemake, `fastqc` and `rustqc` together with MAPPING: FastQC runs as well.
  In v1.4.0 to v1.6.3 it had no job (no `*_fastqc.zip` below `QC/`, a report of
  RustQC only); a new run in the same directory adds it. Nextflow had the job.
- Nextflow, QC with TRIMMING and without MAPPING or DEDUP runs. In v1.5.0 to
  v1.6.3 it stopped in MultiQC (`LOGS/<combination>/<condition>` did not exist).
- Nextflow, QC with `rastqc` runs. Since v1.5.0, its first version, it ended
  with `Unexpected character: '$'`.
- Nextflow, DEDUP with `umitools`, `umicollapse` or `fgumi`: QC of the FASTQ
  files with the extracted UMIs (`*_dedup_fastqc.zip`), as with Snakemake.
- Nextflow, QC with `rustqc` runs. In v1.5.0 to v1.6.3 it did not find its
  annotation (`No such file or directory`).
- QC with TRIMMING: raw and trimmed reads have rows of their own in the MultiQC
  report (`<sample>_R1`, `<sample>_R1_trimmed`). Since v1.5.0 they had one name
  and only one of the two was shown; the FastQC files are right, run MultiQC
  again.
- TRIMMING with `trimgalore`: section `Trim Galore` with all samples in the
  MultiQC report. Missing in v1.5.1 to v1.6.3 (Trim Galore 2). With Nextflow the
  results of `cutadapt` are in the report as well, as with Snakemake.
- `rustqc` as the only QC tool, with TRIMMING or DEDUP and without MAPPING: QC is
  left out with a warning, TRIMMING and the UMI extraction of DEDUP run. Before,
  both engines stopped with an error. DEDUP with `picard` needs MAPPING.
- QC as the only step: same MultiQC report with both engines (tools of the run
  only, sample names without the file ending, `versions.txt` next to it).
  Nextflow reads `MULTI` of `rastqc`.

**Counting and differential analyses.**

- Nextflow counts every feature of `COUNTING.FEATURES`. Before, every call
  counted the last feature of the list: only
  `COUNTS/Featurecounts_<last feature>s` was written. Snakemake was not
  affected. A new COUNTING run in an existing directory adds the other
  features.
- Nextflow generates a COUNTING tool that follows `countreads` in `TOOLS` for
  every combination. Before, it was generated twice for one combination and
  never for another, or (one combination, several features) MONSDA logged an
  `IndexError` and ran no COUNTING at all.
- Snakemake, DEU and DAS with DEDUP: count files in
  `DEU/<combination>/<tool>_DEU/Featurecounts` and
  `DAS/<combination>/<tool>_DAS/Featurecounts`, as without DEDUP and as with
  Nextflow; before below `DE/`. In an older run directory Snakemake counts
  once more and reruns the DEU or DAS analysis; the old count files below
  `DE/` are not read any more.
- DAS with `diego` runs to its end. In v1.5.0 to v1.6.3 both engines stopped in
  `run_diego` (`module 'numpy' has no attribute 'float'`, with Snakemake a
  `MissingOutputException`).
- Snakemake, DAS with DIEGO and DEDUP: `<combination>_samplemap.txt` and
  `<combination>_groupings.txt` in `DAS/<combination>/diego_DAS/Tables` hold
  the sample names, as without DEDUP (before: `None` in the grouping file,
  names ending with `_mapped_sorted_unique_dedup.counts.gz` in the sample
  map). No step reads the content of the two files. A count file of no sample
  of its condition, or a sample without an entry in `GROUPS`, ends the DAS
  workflow of DIEGO before its first job, also in a dry run
  (`InputFunctionException` in rule `create_samplemaps`, the message names the
  sample and its condition).
- Snakemake, COUNTING with `kallisto` and without TRIMMING works and writes
  `<sample>_counts.gz`, as with TRIMMING. Before, it ended with an
  `InputFunctionException` before its first job.
- COUNTING with `kallisto` gets `--fr-stranded` or `--rf-stranded` from
  `SEQUENCING` in `SETTINGS`, paired-end and single-end, both engines. Before,
  these libraries were counted as unstranded without an error, and have to be
  counted again: `rf` with Snakemake, paired-end and single-end (`-rf-stranded`,
  kallisto logs `invalid option` and goes on); `fr` and `rf` single-end reads
  with Nextflow (salmon's `-l SF`/`-l SR`). Single-end reads need `-l` and `-s`
  (fragment length) in `OPTIONS.QUANT`.

- A condition without an entry in the section of a post-processing step is left
  out of it with a warning (`Condition <condition> has no entry for <STEP>,
  skipping <STEP> for its samples`), both engines. Before, only PEAKS with
  `macs2`/`macs3` did so, no workflow was generated for any other step. A
  comparison of DE, DEU, DAS or DTU that names a group only such
  conditions have stops MONSDA at startup (`Config invalid: <STEP>: the
  comparison ...`).
- Nextflow writes `REPORTS/SUMMARY/SUMMARY.html` after every run of DE, DEU, DAS
  or DTU, with its figures, tabs and `SUMMARY_files`. Before, it was not written
  if there was no figure or no `.tsv.gz` table, without an error, and a written
  report had no figures and no tabs.

**Tracks and peaks.**

- `unstranded` as the strand in `SEQUENCING` of a step (e.g.
  `"paired,unstranded"` in `TRACKS`) means no strand, as in `SETTINGS`; at the
  level of the step, of a condition and of a tool, and for the value the steps
  after MAPPING take from `MAPPING`. Before, a Snakemake run of TRACKS with
  such a value ended with a `MissingInputException` for the BED files.
- PEAKS with `piranha` and `peaks` finds peaks again. Before, `piranha` in
  v1.5.1 to v1.6.3 (both engines, wrong `bamtools` in its environment) and
  `piranha` and `peaks` in v1.3.0 to v1.6.3 with Nextflow (the sort calls failed)
  ended without an error and with empty peak files. Run PEAKS again if the
  files `*_peak_*.bed.gz` of all samples are empty.
- Nextflow, PEAKS with `piranha`: the tracks of the peaks hold the height of a
  peak, as with Snakemake, and not 1 for every peak.
- Snakemake, PEAKS with `piranha` or `scyphy` runs with an `ANNOTATION` in
  `PEAKS`. Before, it stopped with `'OutputFiles' object has no attribute 'tre'`.

**DEMUX.**

- fqtk and fastq-multx: a pool fails if an input is missing, cut off or damaged,
  has a malformed record, or does not have the same reads in the same order as
  the others; the `ERROR` line names pool, file and record. Different names for
  the same read need `OPTIONS.IGNORE_NAMES`. Before, a damaged pool could end
  without an error and with a part of its reads (fastq-multx: barcode file cut
  off or shorter; both: malformed record in a pool with one input) or with wrong
  mates (both: other order of the reads). Its FASTQs count as finished. To check
  an older run: number of reads in R1 = (first) `total` in
  `LOGS/DEMUX/<pool>/multx.log`, or the sum of `templates` in
  `DEMUX/<pool>/demux-metrics.txt` for fqtk. This does not show another order of
  the reads, nor a BAM that is cut off (`samtools quickcheck -u <bam>` does).
- fastq-multx with an inline barcode: unmatched reads with 0 or 1 base in R1 stay
  in the second pass. Before, they were lost and, paired-end, all reads the second
  pass took after the first of them had wrong mates, in the sample files too. To
  check an older run: second `total` in its log = `unmatched` of the first table.
  `fastp_pass2.json`/`.html` are not written any more.
- fqtk and fastq-multx: a pool fails with an `ERROR` line if its unaligned BAM is
  cut off or damaged. Before, `samtools fastq` wrote the reads up to a cut
  without an error, sometimes did not end, or failed without a message in the
  output of Nextflow.
- fqtk: unmatched reads are in `DEMUX/<pool>/unmatched_R1.fastq.gz` (paired-end
  also `_R2`), as with multx. Before: `unmatched.R1.fq.gz`, `unmatched.R2.fq.gz`;
  a finished pool keeps these names.

**Startup checks.**

- A config without `SETTINGS`, started without `--samplesheet`, stops with
  `Config invalid: SETTINGS is missing. ...`. Before, it ended in a `KeyError`.
- A name in `WORKFLOWS` that is no step (a typo, `UCSC` for `TRACKS`) stops
  MONSDA (`Config invalid: WORKFLOWS lists <name>, which is no step of MONSDA.
  Known steps: ...`), also with `--save`. Before, it was left out of the run
  without a message.
- A step in `WORKFLOWS` without its section, and a post-processing step whose
  section has an entry for no condition, stop MONSDA (`Config invalid: WORKFLOWS
  lists <STEP>, but ...`). Before, it was a traceback, an error after the mapping,
  or (Snakemake, `QC` before post-processing steps only) no message at all.
- `configs/template_umicollapse.json` has its mapping section as `MAPPING`. It
  was `MAP`, and no workflow could be generated: rename the section in a config
  made from it (the option key `MAP` of a mapper stays).
- A tool in `TOOLS` (or `POSTENV` of a condition) without a template for the
  chosen engine stops MONSDA, also with `--save` (`Config invalid: <STEP> uses
  <tool> (no template <file>), which MONSDA cannot run with <engine>. Tools for
  <STEP> with <engine>: ...`). Before, the generation ended with a traceback.
- `POSTDE` at the top level of the config stops MONSDA (`DE.POSTDE config
  invalid: ...`), it belongs to `DE.POSTDE`. Before, the block was ignored.
- A condition without an entry in `QC`, `TRIMMING`, `MAPPING` or `DEDUP` gets
  none of these steps. A run stops if a later step reads files of it that are
  not on disk (`Config invalid: The condition <condition> has no entry in
  <step>: ...`), `--save` logs a warning. Before, the post-processing waited for
  files no step writes, or was not generated for any condition.
- DEMUX: the same file twice in `INPUT` of a pool is an error. Before, R1 in the
  place of R2 gave samples with the same read as both mates.
- `DEMUX` in `WORKFLOWS` without an entry in `DEMUX.POOLS` (as in
  `configs/template_clean.json`), or a pool without `BARCODES`, stops MONSDA with
  an error. Before, MONSDA logged that all DEMUX outputs are already available
  and ran no demultiplexing.
- Lane files next to an existing `<sample>_R1.fastq.gz` or `<sample>.fastq.gz`
  that are not part of it (a lane that came later) are named in a `WARNING`
  (`... exists and is used as it is, these files are ignored: ...`): delete the
  existing file to merge all lanes. Before, an `INFO` line (`Found split files
  for ...`) came for every paired-end or single-cell sample.
- `FETCH` is skipped with both engines if the FASTQ files of all samples are
  there, both files of a paired-end or single-cell sample and none empty (`All
  SAMPLES already available, skipping FETCH process`). Before, Snakemake started
  a FETCH workflow without jobs, and Nextflow skipped the download of a missing
  second file. Snakemake keeps an empty file: delete it to download it again.

- Options for conda and containers are recognised, see `reference/cli.md`.
  Before, `-with-conda` was added twice (Nextflow refused the run), and
  `-with-apptainer` or `--sdm apptainer` ran with conda options and with the
  scripts of the host.

<!-- Nextflow paths: -->

## DEMUX pools

Samples stay in `SETTINGS` as if already demultiplexed (plain name if unique in
the condition tree, else the `cond/path/sample` key). `DEMUX` holds
`TOOLS` and `POOLS`; each pool has `TOOL` (optional with a single tool),
`INPUT` (FASTQ list, one unaligned `.bam`, or an Illumina run folder for the BCL
tools), `READ_STRUCTURE`, `BARCODES` (dict or TSV `sample<TAB>barcode`),
`LANES` (run folder only) and `OPTIONS` (`MISMATCHES`: `"auto"` or int,
`EXTRA`: str, `IGNORE_NAMES`: `"True"` or empty, fqtk/multx only). Pool names: letters, digits, `.`, `_`, `-`, not starting with
`.` or `-`. See `configs/tutorial_demux.json`.

- Read structure: fqtk syntax, `<n><op>` pairs, op in `T B M S C`, last length
  may be `+`; one per input FASTQ, for run folders one per read of
  `RunInfo.xml` (may be omitted, derived from barcode lengths). One or two `T`
  reads decide single- or paired-end output.
- Barcode: segments in read order joined by `-`, uppercase (`ACGTACGT-TTGACCAA`
  for i7-i5). Letters other than `ACGTN` or wrong segment lengths fail with the
  pool, sample (and expected lengths).
- i5 orientation: enter i5 as the sequencer reads it (as in the index read 2
  FASTQ); fqtk, fastq-multx and bcl2fastq compare it as is. On reverse
  complement i5 instruments that is the reverse complement of the kit sheet
  sequence; bcl-convert may handle the orientation itself depending on version
  and run. If every sample of a pool comes out empty, try the reverse
  complement of i5.
- `MISMATCHES: "auto"` follows the facility rule: 0 if every segment is shorter
  than 7 nt, 2 if every segment is longer than 10 nt, else 1. An integer must
  be >= 0, and at most 2 for bcl-convert/bcl2fastq. fqtk and fastq-multx count
  over all segments together, bcl-convert/bcl2fastq per index: with 1, a read
  with one mismatch in i7 and one in i5 stays unmatched with fqtk and multx.
- `N` in a barcode: any base for fqtk, a mismatch for multx (with
  `MISMATCHES: 0` such a sample gets no reads).
- fqtk and FASTQ from SRA/ENA with the original read name as comment
  (`@SRR1.1 A01234:77:HXX:2:1101:1000:5000 length=80`): the pool fails with
  `Comment in did not have 4 segments`; set `OPTIONS.EXTRA` to
  `--header-format unmodified` (with an `M` segment add `--umi-in-name true`, or
  the UMI is lost). Not needed for a comment without `:` nor for multx.
- fqtk and reads without bases (trimmed files): `had too few bases to demux`; set
  `OPTIONS.EXTRA` to `--skip-reasons too-few-bases`, the reads are then left out.
- multx takes only whole index reads (`<n>B`) or a leading inline R1 barcode
  (`<n>B+T`, two-pass rescue, the unmatched R1 lose their first base); BCL tools
  reject inline barcodes in non-index reads (not supported yet). Anything else
  needs fqtk. A hand-written BCL `READ_STRUCTURE` puts at most one `B` and no
  `T` in each index read, the first barcode segment in the first index read
  (i7); barcode only in index read 2 is rejected.
- Inputs of fqtk and multx pools are checked during the demultiplexing (complete
  files, FASTQ records, same number, names and order of the reads). An `ERROR:
  pool <pool>: <file> ...` line in the engine output means the file has to be
  repaired or copied again. Not visible to the check: changed bases in
  uncompressed files, reads missing in all files alike, a copy of R1 in the place
  of R2 (the same path or a link twice in `INPUT` is an error at the start).
- `do not have the same reads in the same order, read <n> is <a> and <b>`: look at
  the two names. Two different reads: the order is lost, the files have to be
  made again. The same read named in two ways (`read7_1`/`read7_2`, a UMI in some
  of the files only): set `OPTIONS.IGNORE_NAMES` of the pool to `"True"`. Never set
  it to get past the error, mixed up mates are not seen then.
- Outputs: `FASTQ/<cond>/<sample>_R1.fastq.gz` and `_R2` (paired) or
  `<sample>.fastq.gz`; side outputs (reads without a sample: fqtk/multx
  `unmatched_R<n>.fastq.gz`, BCL tools `Undetermined_S0_*`; metrics, fqtk/multx
  barcode files) in `DEMUX/<pool>/`, BCL sample sheets next to the generated
  workflows (`SubSnakes/`/`SubFlows/PreDEMUX_<pool>_SampleSheet.csv`), logs in
  `LOGS/DEMUX/<pool>/<tool>.log`. A sample without reads gets an empty FASTQ
  plus a WARNING; a pool where every sample is empty fails.
- A finished demux (all expected FASTQs present) is skipped by both engines,
  also when the raw pool has been archived. A changed barcode or pool only takes
  effect after deleting the demultiplexed FASTQs of the affected samples.
- Conda only in v1: no fqtk/multx container images are built yet (recipes in
  `containers/apptainer/`), and local bcl-convert/bcl2fastq binaries are not
  visible inside containers.
- Facility BAMs: the index read is taken from the `BC` tag via
  `samtools fastq`; still to be confirmed on a real facility BAM.
- Not yet supported: tool chaining within a pool, AVITI/10x, UMI header
  handling, MultiQC sections for fqtk/multx, Configurator support.

## BASECALL raw signal (`RAW/<condition-path>`)

One basecalling job is generated per biological sample and every raw signal
file of that sample is a tracked input. The selected caller fixes the format:
`guppy` reads `.fast5`, `dorado` reads `.pod5`; files of the other format are
ignored and never mixed into a sample. Each sample owns its raw signal through
exactly one of three sources below `RAW/<condition-path>` (the condition path
of its leaf, e.g. `RAW/Test` for `Test`):

- the single file `<id>.fast5` (`<id>.pod5` for dorado)
- the directory `<id>/`, scanned recursively for the caller's extension
- the explicit list `<id>.fast5.list` (`<id>.pod5.list`), one path per line,
  relative to `RAW/<condition-path>`, for loose files outside a per-sample
  directory

```text
RAW/Test/S1.fast5              # single file, guppy
RAW/Test/S2/run_1.fast5        # recursive directory, guppy
RAW/Test/S3.fast5.list         # explicit list, guppy
RAW/Test/loose/loose_a.fast5
```

with `S3.fast5.list` holding `loose/loose_a.fast5`.

Matching is exact, there is no prefix guessing: `S1` never picks up
`S10.fast5` or `S1_extra.fast5`. MONSDA stops with an actionable error when a
sample has no source, when more than one source exists (ambiguous), when a
listed path is absolute, leaves the condition directory, is missing, is not a
regular file, has the wrong extension or is empty, when a list repeats an
entry, and when one raw file would be claimed by two samples. Output is one
FASTQ per sample, `FASTQ/<condition-path>/<id>.fastq.gz`, in both the
Snakemake and the Nextflow engine.

Notes:

- QC runs automatically again after any processing step if enabled, in
  addition to the optional pre-processing QC pass.
- Single-cell: `piscem` (MAPPING) + `alevinfry` (COUNTING), or the
  self-contained `simpleaf` (COUNTING only); generic post-mapping QC/DEDUP is
  skipped for the RAD-file path.
- Long-read (Nanopore/PacBio): `minimap`/`rammap` (MAPPING) + `oarfish`
  (COUNTING, from transcriptome BAM). `DTU` can also run on long reads by
  setting `COUNTTOOL: oarfish` in each DTU tool's `OPTIONS` (it reuses the
  already-mapped genome BAM instead of a salmon index/quant step). `DE`
  works the same way via `COUNTTOOL: oarfish` in each DE tool's `OPTIONS`
  (oarfish quantifies from the genome BAM, transcript counts are summed to
  gene level into a featureCounts-compatible table).
- Bisulfite: `bwameth` or `segemehl{2,3}bisulfite` for MAPPING.
- Tools marked "no conda pkg" need `ENV`/`BIN` pointing at a locally
  installed executable instead of a bioconda environment name.
- featureCounts count units: the featureCounts calls in `COUNTING`, `DE`,
  `DEU` and `DAS` run with `-p --countReadPairs` when the resolved
  pairedness of the step is `paired`, so counts are fragments (read pairs);
  single-end data is counted per read. No config key and no extra `OPTIONS`
  flag is needed.
- `PostDE` (gProfiler/clusterProfiler/GSVA/decoupleR/dream enrichment on top
  of `DE` with `deseq2`/`edger`) lives under `DE.POSTDE` in the main config,
  not a `WORKFLOWS` entry — see `reference/config-guide.md`. With a
  background configured every analysis runs twice (full gene set +
  background-restricted), outputs in `<entry>/full/` and
  `<entry>/background/`.
