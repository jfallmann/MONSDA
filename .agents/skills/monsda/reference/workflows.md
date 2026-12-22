# Workflow steps and tools

Full tables with descriptions/links: `docs/source/workflows.rst`. Condensed
reference below: `WORKFLOWS` step name -> `conda-env: executable` pairs you
can put under that step's `TOOLS` key. Env names match a `.yaml` in `envs/`.

| Step | Purpose | `TOOLS` env : bin examples |
|---|---|---|
| `FETCH` | Download from SRA/ENA | `sra: fasterq-dump` (prefetch + fasterq-dump, `OPTIONS.PREFETCH`/`DOWNLOAD`), `kingfisher: kingfisher` (ENA/AWS FASTQ mirrors, falls back to prefetch, roughly 10x faster in one test; `OPTIONS.DOWNLOAD` = extra `kingfisher get` flags, default `-m ena-ftp aws-http prefetch`) |
| `BASECALL` | FAST5/POD5 -> FASTQ | `guppy: $PATH_TO_LOCAL_BIN` (no conda pkg), `dorado: $PATH_TO_LOCAL_BIN` (no conda pkg) |
| `DEMUX` | Demultiplex pooled Illumina data (BCL run folder, FASTQ + index reads or unaligned BAM) into per-sample FASTQ; runs first, not combinable with `FETCH`/`BASECALL` | `fqtk: fqtk`, `multx: fastq-multx`, `bclconvert: $PATH_TO_LOCAL_BIN` (no conda pkg), `bcl2fastq: $PATH_TO_LOCAL_BIN` (no conda pkg); tool chosen per pool |
| `QC` | QC of FASTQ/BAM (runs standalone pre-processing, or again post-processing for any later step) | `fastqc: fastqc` (FASTQ/BAM, includes MultiQC), `rustqc: rustqc` (BAM only, includes MultiQC, has a strandedness guard — aborts the run if inferred strandedness conflicts with `SEQUENCING`) |
| `TRIMMING` | Adapter/quality trimming | `trimgalore: trim_galore`, `cutadapt: cutadapt`, `bbduk: bbduk`, `fastp: fastp` |
| `MAPPING` | Align to reference | `hisat2: hisat2`, `star: STAR` (also used for `STARsolo` single-cell mode), `rustar: rustar` (Rust STAR reimplementation), `segemehl2`/`segemehl3`/`segemehl2bisulfite`/`segemehl3bisulfite: segemehl.x`, `bwa: bwa mem`, `bwa2: bwa2-mem`, `bwameth: bwameth.py`, `bowtie2: bowtie2` (no native stranded-protocol flag, so the strandedness part of `SEQUENCING` is not forwarded to it), `minimap: minimap2` (long-read, use `-x map-ont`/`-x map-pb` in OPTIONS), `salmonalign: salmon` (alignment mode), `rammap: rammap` (long-read, not on bioconda), `piscem: piscem` (single-cell only, emits RAD for `alevinfry`) |
| `DEDUP` | Remove/mark duplicates | `umitools: umi_tools`, `fgumi: fgumi` (UMI extraction + dedup), `picard: picard` (position-based) |
| `COUNTING` | Quantify reads/transcripts | `countreads: featureCounts`, `salmon: salmon` (FASTQ or, via `OPTIONS.BAM = "transcriptome"\|"genome"`, directly from BAM), `kallisto: kallisto`, `oarfish: oarfish` (long-read, from transcriptome BAM), `alevinfry: alevin-fry` (needs a piscem RAD file), `simpleaf: simpleaf` (self-contained single-cell index+map+quant) |
| `TRACKS` | trackdb.txt + BIGWIG for UCSC/genome browsers | `ucsc: ucsc` |
| `PEAKS` | Peak calling (ChIP/RIP/CLIP) | `piranha: piranha` (CLIP/RIP), `macs2: macs2`/`macs3: macs3` (ChIP TF binding; `COMPARABLE` maps IP to control, see config-guide.md; outputs `PEAKS/<combo>/<condition>/<sample>_peak_<type>...` plus `_peak_seq_` sequences and, with a PEAKS-level `ANNOTATION`, `_peak_anno_`; one UCSC track hub for all conditions at `TRACKS/PEAKS/<combo>/{hub.txt,genomes.txt,trackdb.txt}`, hub ID = sorted conditions joined with `-`; same layout in Snakemake and Nextflow; a condition without a macs entry is skipped; with Snakemake `macs2`/`macs3` also filter reads, build consensus peaks and optionally run IDR and ChIP QC, see "ChIP-seq with MACS" below), `scyphy: piranha` (cyPhyRNA-Seq), `peaks: peaks` (quick/unpublished window scan) |
| `DE` | Differential gene expression | `deseq2`, `edger` (R scripts under `Analysis/DE/`; with Snakemake `COUNTON: "peaks"` counts on the consensus peaks of `macs2`/`macs3` instead of genes, see "ChIP-seq with MACS" below; both accept a `COUNTTOOL` option selecting the counter: `featureCounts` for short reads, default, or `oarfish` for long-read BAMs — oarfish quantifies from the mapped genome BAM and transcript counts are aggregated to gene level; tool options come from `OPTIONS.QUANT`, a legacy `OPTIONS.COUNT` is still accepted as a fallback and `QUANT` wins on conflict) |
| `DEU` | Differential exon usage | `dexseq`, `edger` (both accept a `COUNTTOOL` option; only `featureCounts`, the default, is currently implemented) |
| `DAS` | Differential alternative splicing | `edger`, `diego` (both accept a `COUNTTOOL` option; only `featureCounts`, the default, is currently implemented) |
| `DTU` | Differential transcript usage | `dexseq`, `drimseq`, `spit` (all three accept an optional `TERMINUS` option to pre-group transcripts, and a `COUNTTOOL` option selecting the quantifier: `salmon` for short reads, default, or `oarfish` for long-read BAMs; `TERMINUS` only works with `COUNTTOOL: salmon`) |
| `CIRCS` | circRNA detection | `ciri2: $Path_to_CIRI2.pl` (install locally, no conda pkg) |
| `FUSIONS` | Fusion gene detection | `starfusion: STAR-Fusion` — needs `MAPPING` with `star` and chimeric output enabled (`--chimSegmentMin 12 --chimOutType Junctions` in the STAR `MAP` OPTIONS), or set `FUSIONS.OPTIONS.FASTQ = "true"` to run directly on trimmed FASTQ instead. Needs a CTAT genome resource dir in `INDEX` (auto-built from `REFERENCE`+`ANNOTATION` if missing — slow). |
| `DAP` | Differential abundance of proteins/phosphosites from already quantified MS tables (v1: Proteome Discoverer style TMT exports, no raw files, no FASTQ) | `limma: limma` (bioconda, DEP2 statistics, plus site-minus-protein correction and pooled contrasts), `dep2: dep2` (DEP2 from GitHub at a pinned commit, installed after env creation, needs network once). Table leaf of its own next to the RNA-seq leaf: `MASSSPEC` (default `TMT`) instead of `SEQUENCING`, `SAMPLES` = TMT channel ids inside the intensity column names, `GROUPS` = condition, `BATCHES` = plex; a leaf configured for DAP must not be configured for any FASTQ step. Arms, sites, enrichment, time-course clustering and kinase activity go in the tool `OPTIONS`, see `configs/tutorial_dap.json` and the DAP section of `docs/source/workflows.rst`. |

## ChIP-seq with MACS (`PEAKS` with `macs2`/`macs3`, DE on peaks)

Full docs: `docs/source/workflows.rst` ("ChIP-seq with MACS", "DE on consensus
peaks"); keys and levels: `reference/config-guide.md`.

**Engine status.** Everything below works with Snakemake only, with Nextflow
it is not available in this version. With
`--nextflow` the PEAKS workflow calls peaks as before and writes no filtered
BAMs, consensus set, IDR or QC; the keys `BLACKLIST`, `IDR`, `CHIPQC` and the
tool options `FILTER`, `CONSENSUS`, `IDR`, `FINGERPRINT`, `PROFILE`,
`CROSSCORR`, `ANNOTATE`, `CORRELATION`, `CORRPLOT`, `PRESEQ`, `MULTI` are
ignored without error or warning (even a wrong value is not checked), and
`DE.COUNTON: "peaks"` is refused at startup. `peaks`, `piranha` and `scyphy`
do not read these keys with either engine.

One PEAKS run covers all conditions with an entry for the tool. `<combo>` is
the tool combination with the caller (`bwa-picard/macs3`), `<type>` the BAM type
(`sorted`, `sorted_unique`, and with DEDUP `sorted_dedup`, `sorted_unique_dedup`),
`<label>` a sample named by condition path + name with non-alphanumerics as `_`
(`Ecoli_WT_WT_ip1`; equal labels stop MONSDA at startup).

1. **Filter**: `PEAKS/<combo>/FILTERED/<condition>/<sample>_mapped_<type>.bam`
   (+ `.bai`) for every IP and control, from `FILTER` (`samtools view`
   arguments) and `BLACKLIST` (`bedtools intersect -v`); without both a link to
   the mapped BAM. Paired-end: whole pairs are kept. A blacklist with no
   chromosome of the BAM header stops the rule (`ERROR: no blacklist chromosome
   found in BAM header`); do not use a BED file with `track`/`browser`/`#` lines.
2. **Peak calling** on the filtered BAMs: `PEAKS/<combo>/<condition>/<sample>_peak_<type>.bed.gz`
   (narrowPeak, or broadPeak with `--broad`) plus the MACS files. A control BAM
   without reads is dropped (call without `-c`, warning in the rule log); an IP
   BAM without reads gives empty outputs. The rule removes stale MACS outputs, so
   a rerun after a config change needs no cleaning.
3. **Consensus** (always, no switch): `PEAKS/<combo>/CONSENSUS/consensus_<type>.{bed.gz,saf,gtf.gz,boolean.tsv.gz}`.
   Peaks of all IP samples (not controls) are merged; an interval is kept if in
   at least one group `min(minreps, group size)` samples have a peak.
4. **IDR** (`PEAKS.IDR`): every pair of IP replicates of a group, per BAM type:
   `PEAKS/<combo>/IDR/<group>/<a>_vs_<b>_<type>.idr.txt.gz` (+ `.idr.log`) and
   `PEAKS/<combo>/IDR/idr_<type>_mqc.tsv`. idr needs at least 20 peaks per
   sample; smaller pairs give empty results and a zero row. It is a measure, it
   does not change the peak files.
5. **ChIP QC** (`PEAKS.CHIPQC`): per sample samtools flagstat/idxstats/stats,
   preseq (always the `sorted_unique` BAM), phantompeakqualtools NSC/RSC,
   CPM bigWig; per run fingerprint, read count correlation (Spearman heatmap),
   profile over genes and HOMER annotation (the last two need an annotation),
   FRiP/peak count/annotation tables, all below `QC/PEAKS/<combo>/`; the report
   is `QC/Multi/PEAKS/<combo>/multiqc_report.html`. Reads the `sorted_unique_dedup`
   BAMs with DEDUP in the workflow, else `sorted_unique`. Empty BAMs and samples
   without peaks give empty files and stop no rule.
6. **DE on peaks** (`DE.COUNTON: "peaks"`): featureCounts with `-s 0 -F SAF` on
   the filtered BAMs and `consensus_<type>.saf` (`-p --countReadPairs` for paired
   samples, layout taken from the PEAKS run); outputs as for genes below
   `DE/<combo>/`, feature IDs `consensus_000001`. An empty consensus set stops
   the counting rule (`ERROR: consensus peak set is empty, nothing to count`);
   a counted sample without reads too (`list the sample in DE.EXCLUDE`).

Mixed layouts in one run are resolved per sample. Startup errors are reported as
`PEAKS config invalid: ...` / `DE config invalid: ...` before any job runs.

**Uniquely mapped reads (`sorted_unique` BAM).** The BAM the later steps (DE,
PEAKS ...) read for unique reads is selected per mapper. With Snakemake: `bwa`
(any mapper with `bwa` in its name) no `XA:Z`/`SA:Z` tag, `minimap` MAPQ >= 60,
`bowtie2` aligned (`AS:i`) and no `XS:i` tag (no second best alignment;
`bowtie2` writes no `NH` tag), all others `NH:i:1` (or `tp:A:P`). With
`--nextflow` this differs in this version, always without an error message:

- `bowtie2`: the unique BAM is still empty.
- `bwa` as first tool of the tool combination (`bwa`, `bwa-picard`: no QC,
  TRIMMING or DEDUP step before MAPPING in `WORKFLOWS`, as in the ChIP-seq
  example config): selected by `NH:i:1`/`tp:A:P`, tags BWA does not write, so
  the unique BAM is empty. With a tool before it (`fastqc-trimgalore-bwa`) BWA
  is selected as with Snakemake.
- `minimap`: selected by `NH:i:1`/`tp:A:P`, which keeps all primary alignments
  whatever their MAPQ.

Use Snakemake if a later step needs the unique reads of one of these mappers.

## DEMUX pools

Samples stay in `SETTINGS` as if already demultiplexed (plain name if unique in
the condition tree, else the `cond/path/sample` key). `DEMUX` holds
`TOOLS` and `POOLS`; each pool has `TOOL` (optional with a single tool),
`INPUT` (FASTQ list, one unaligned `.bam`, or an Illumina run folder for the BCL
tools), `READ_STRUCTURE`, `BARCODES` (dict or TSV `sample<TAB>barcode`),
`LANES` (run folder only) and `OPTIONS` (`MISMATCHES`: `"auto"` or int,
`EXTRA`: str). Pool names: letters, digits, `.`, `_`, `-`, not starting with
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
  be >= 0, and at most 2 for bcl-convert/bcl2fastq. Note that
  fastq-multx `-m` counts mismatches over the union of both index reads, so a
  dual index is stricter with multx than with bcl-convert, bcl2fastq and fqtk
  (per-index semantics).
- multx takes only whole index reads (`<n>B`) or a leading inline R1 barcode
  (`<n>B+T`, two-pass rescue); BCL tools reject inline barcodes in non-index
  reads (not supported yet). Anything else needs fqtk. A hand-written BCL
  `READ_STRUCTURE` puts at most one `B` and no `T` in each index read, the first
  barcode segment in the first index read (i7); barcode only in index read 2 is
  rejected.
- Outputs: `FASTQ/<cond>/<sample>_R1.fastq.gz` and `_R2` (paired) or
  `<sample>.fastq.gz`; side outputs (unmatched reads, metrics, fqtk/multx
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
