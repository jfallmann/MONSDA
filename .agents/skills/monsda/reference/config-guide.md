# config.json anatomy

Full human docs: `docs/source/config.rst`, `docs/source/conditiontree.rst`,
`docs/source/preparation.rst`. This is the condensed, agent-facing version.

## Top level

```json
{
  "WORKFLOWS": "QC,TRIMMING,MAPPING,DEDUP",
  "BINS": "",
  "MAXTHREADS": "20",
  "VERSION": "1.6.0",
  "SETTINGS": { ... },
  "QC": { ... },
  "TRIMMING": { ... },
  "MAPPING": { ... },
  "DEDUP": { ... }
}
```

- `WORKFLOWS`: comma-separated step names, in run order. Every step listed
  here needs a matching top-level key with its own settings, or MONSDA errors.
  A name that is no step stops MONSDA at startup, also with `--save`, and is an
  error of the validator; blanks and empty entries are ignored. So does a step
  (`QC` and all after it) without its section, or a post-processing step whose
  section has an entry for no condition.
  Available steps: see `reference/workflows.md`.
- `VERSION` must equal the installed `MONSDA.__version__` for the interpreter
  that will run the job, or the run aborts.
- `MAXTHREADS` caps `-j` passed on the CLI. Most rules ask for `MAXTHREADS`
  threads, so a Snakemake run without `--executor` or `--profile` runs one such
  rule at a time; for parallel jobs see "On a cluster" in `reference/cli.md`.
- `BINS`: path to custom user scripts; advanced/rare, leave `""` otherwise.

### Rerunning on an existing output directory

Keep the **full, original** `WORKFLOWS` list even if you only want to rerun a
later step (e.g. keep `QC,TRIMMING,MAPPING,DEDUP` even if only `DE` changed).
The tool-key/`combo` directory name is derived from which stages are listed;
dropping an earlier stage changes that name and makes existing outputs look
missing, forcing a full rerun. To skip actually re-executing one rule, add
Snakemake's own `--omit-from <rule>` on the command line instead of editing
`WORKFLOWS`.

## The condition-tree (`SETTINGS`)

```
'ID' -> 'CONDITION' -> 'SETTING' (optional third level)
```

```json
"SETTINGS": {
  "LabA": {
    "wild-type": {
      "SAMPLES": ["Sample_1", "Sample_2"],
      "SEQUENCING": "paired",
      "REFERENCE": "GENOMES/Dm6/dm6.fa.gz",
      "ANNOTATION": {
        "GTF": "GENOMES/Dm6/dm6.gtf.gz",
        "GFF": "GENOMES/Dm6/dm6.gff3.gz"
      }
    }
  }
}
```

- Each leaf of the tree is one independent analysis unit. The tree also
  dictates the **input** directory layout: `FASTQ/<ID>/<CONDITION>/...`
  (MONSDA looks one level above the deepest leaf for input, so adding a
  `SETTING` sub-level for e.g. benchmarking different tool params does not
  require duplicating the FASTQ files).
- `SAMPLES`: one entry per sample, no file extension. What the entry means
  depends on `SEQUENCING`:
  - `paired` and `singlecell`: the bare `<id>` of a pair
    `<id>_R1.fastq.gz`/`<id>_R2.fastq.gz`. MONSDA derives the `_R1`/`_R2`
    suffixes itself, so read tags never appear in the config.
  - `single`: the file stem, i.e. the name without `.fastq.gz`
    (`<id>.fastq.gz`). If that stem itself ends in a literal `_R1`
    (`sample_R1.fastq.gz`), the `_R1` is part of the sample name and is kept.
  - Lane-split files (`<id>_L001_R1.fastq.gz`, and the older reversed
    `<id>_R1_L001.fastq.gz`) are concatenated into the canonical
    `<id>_R1.fastq.gz`/`<id>_R2.fastq.gz` for `paired`/`singlecell` and into
    `<id>.fastq.gz` for `single`, so no manual renaming is needed.
  - Illumina BCL Convert writes `<Sample_ID>_S#_L00#_R#_001.fastq.gz`, or
    without the lane part under `--no-lane-splitting`. One entry covers all
    of it: `381915_S1_L001_R1_001.fastq.gz` and
    `381915_S1_L002_R2_001.fastq.gz` are both sample `381915_S1`. Keep the
    `S#` sample number as part of the name; the trailing `_001` is a file
    counter, not a sample or replicate.
  - Identifiers are not validated, but keep the metadata tokens `_L<digits>`,
    `_R1`/`_R2` and `_001` out of a biological label (`Tumor-L001`, not
    `Tumor_L001`), since they cannot be told apart from file-name syntax.
    Keep identifiers unique across the project; if the same basename is
    reused in different condition directories, the condition position in the
    tree qualifies it, so do not type the condition into `SAMPLES`.
- `SEQUENCING`: `single`, `paired`, or `singlecell`; optionally append
  comma-separated strandedness (`rf` or `fr`, see RSeQC `infer_experiment.py`
  convention) e.g. `"paired,fr"`. Leave strandedness empty or write
  `unstranded` if unstranded (same meaning, also in `SEQUENCING` of a step) —
  MONSDA configures per-tool strandedness flags automatically from this.
  Prefer `fr`/`rf`, every tool knows them. Salmon's words work for some tools
  only: `ISF`/`ISR`/`IU` (paired) and `SF`/`SR`/`U` (single) for salmon,
  salmonalign and DTU, `ISF`/`ISR`/`SF`/`SR` for kallisto, `ISF`/`ISR` for ucsc,
  peaks, piranha, scyphy and, with Nextflow, countreads, DE, DEU, DAS. `ff` is
  for hisat2, paired-end. A word the tool does not know stops MONSDA at startup.
  With `ff` the other steps need a `SEQUENCING` of their own (e.g.
  `paired,unstranded`); salmon, kallisto, peaks, piranha and scyphy read the
  strandedness of `SETTINGS`, for them set `ff` in `MAPPING` only.
- `REFERENCE` / `ANNOTATION.GTF` / `ANNOTATION.GFF` / `INDEX` / `PREFIX` /
  `DECOY`: per-condition defaults, can be overridden per workflow step. `DECOY`
  has one path for each tool in `SETTINGS` (`{"salmon": "<file>"}`), and is a path
  in COUNTING and DTU: at the tool, the condition or directly below the step.
- `INDEX` with the path of a finished index for salmon, kallisto, simpleaf
  (COUNTING) or the salmon of DTU: next to `OPTIONS` in the entry of the tool, or
  at the condition in the step. In `SETTINGS` it is the index of the mapper, only a
  config without a `MAPPING` section gives it to these tools. It is read as it
  is, and has to be the same for all conditions of a run.
- `GROUPS` / `BATCHES` / `TYPES`: optional, same length as `SAMPLES`, used
  by DE/DEU/DAS/DTU design matrices (batch correction, type covariate).
  MONSDA reads them by the position of the sample and does not compare the
  lengths: a sample behind the end of a shorter list has no group (allowed
  for the inputs of a PEAKS run, not for a sample that DE/DEU/DAS/DTU count
  on genes), the batch `1` and the type `std`. The validator warns. Samples
  with the same `GROUPS` label are the replicates of a group: DE needs at
  least two in every compared group. MONSDA does not stop for a compared
  group with a single sample, it logs a `WARNING` at startup; the validator
  does not check it. DE without replicates is not recommended: for such data the
  `DE` `TOOLS` entry is `"edger": "Analysis/DE/EDGER_no_rep.R"` with the DE
  option `bcv=<number>`, a workaround whose p-values and FDR are not valid
  statistics; MONSDA and the validator warn for that entry, and stop for it
  with `DE.POSTDE` enabled. Tell the user and get their confirmation before you write it,
  see `reference/workflows.md` ("DE without replicates"). For
  ChIP-seq with `macs2`/`macs3`, `GROUPS` is also what says which IPs are
  replicates (consensus peaks, IDR, DE on peaks), see "ChIP-seq keys" below.
  `TYPES` is only a DE covariate and does not tell IP from input.
- `IP`: only for `PEAKS` with CLIP-type protocols (`CLIP`, `iCLIP`, `revCLIP`).

Output directories are named by a derived **tool-key/combo**, e.g.
`MAPPING/LabA/wild-type/fastqc-cutadapt-star-umitools/`, built from the
enabled workflow steps + tools so different tool combinations never collide.

## Per-workflow-step blocks

Each step listed in `WORKFLOWS` needs:

```json
"MAPPING": {
  "TOOLS": { "star": "STAR" },
  "LabA": {
    "wild-type": {
      "ENV": "star",
      "BIN": "STAR",
      "star": {
        "OPTIONS": {
          "INDEX": "--some-star-index-flag value",
          "MAP": "--some-star-mapping-flag value"
        }
      }
    }
  }
}
```

- `TOOLS`: map of `conda-env-name: executable-name` for every tool used in
  this step (env name usually equals the bioconda package, see `envs/`).
  A binary name that is known to be wrong stops MONSDA at startup, also with
  `--save` (`TOOLS config invalid: ...`), and is an error of
  `scripts/validate_config.py`: `"bwa2": "bwa2-mem"` (templates up to 1.6.3),
  the message gives the entry to write, `"bwa2": "bwa-mem2"`.
  A tool without a template `workflows/<tool>*.smk` (Snakemake) or `.nf`
  (Nextflow) stops MONSDA at startup too, with the tools the step can use; the
  validator does not know the templates.
- `ENV`/`BIN` at the condition level override the step-level default (useful
  to benchmark two installs of the same tool, or point at a local binary for
  tools without a conda package, e.g. `guppy`, `dorado`).
- `SEQUENCING` can likewise be set at the step level, per condition or inside
  a tool's own block to override the global `SETTINGS.SEQUENCING` for just
  that step, same `"single"/"paired"/"singlecell"[,rf|fr]` syntax. Lookup
  order (both engines, every step): tool block, then condition, then step
  level, then `SETTINGS`. Useful for
  e.g. QuantSeq-style 3' protocols: keep the global value `"paired,rf"` so
  TRIMMING/DEDUP see both reads (read2 carries the UMI), but set
  `"SEQUENCING": "single,rf"` under `MAPPING` (and `COUNTING` if needed) so
  only read1 is actually mapped/counted. Steps downstream of MAPPING (PEAKS,
  TRACKS, COUNTING, CIRCS, FUSIONS, DE, DEU, DAS) default to the resolved
  MAPPING pairedness/strandedness, not the global one, when they don't set
  their own — a MAPPING-level override already propagates to DE/DEU/DAS
  automatically, e.g. so their featureCounts calls use the right `-p`/`-s`
  flags. DTU is the exception: its default salmon path quantifies from the
  trimmed FASTQ (from `FASTQ` in a run without TRIMMING and MAPPING),
  independent of MAPPING, so it falls back to the global value instead.
- `MAPPING.UNIQUEPAIRS` (`"on"`, the default, or `"off"`; step level or any
  level of the condition path, deepest wins; not inside a tool entry): for
  paired-end data `"on"` keeps only complete pairs in the `sorted_unique` BAM
  (a pair is unique only if both mates are), `"off"` decides every mate on its
  own as MONSDA did up to 1.6.3. Any other value (`false`, `"OFF"`) is an
  error at startup. Single-end data is not affected.
- Inside each tool's block, `OPTIONS` holds one key per sub-step (e.g.
  `INDEX` vs `MAP` for a mapper) with a **raw command-line string** of extra
  flags for that tool — exactly as you'd type them, minus anything MONSDA
  derives automatically (paired/stranded flags, threads). Leave `OPTIONS: {}`
  if no extra flags are needed; never invent a flag that isn't in the tool's
  own `--help`.
- `OPTIONS.QUANT` is the documented key for the quantification flags of
  `COUNTING`, `DE`, `DEU`, `DAS` and `DTU`, in both the Snakemake and the
  Nextflow engine. If `QUANT` is missing or blank, MONSDA falls back to a
  non-blank legacy `OPTIONS.COUNT` and logs a warning; the two are never
  merged, so a set `QUANT` simply wins and `COUNT` is dropped. `COUNTTOOL`
  (which counting tool to run, e.g. `featureCounts`/`salmon`) is a separate
  key and is not affected.
- `COMPARABLE` (DE/DEU/DAS/DTU): if omitted/empty, MONSDA generates
  all-vs-all comparisons from `GROUPS`. Otherwise:
  ```json
  "COMPARABLE": { "comparison-name": ["Group1", "Group2"] }
  ```
- `COMPARABLE` for `PEAKS` with `macs2`/`macs3` has a different meaning, a
  dict `"IP sample": "control sample"` (string values, one control per IP,
  lists are rejected):
  ```json
  "COMPARABLE": { "IP1": "Input1", "Cond/IP2": "Input2" }
  ```
  - Samples that occur as a value are controls and are not called; all other
    samples are called as IP. An IP without an entry is called without control
    (runs, but no background correction).
  - A bare name resolves to the sample of that name in the IP's own condition,
    else to the only sample of that name in another condition; a name qualified
    with its condition path (`ID/CONDITION/sample`) is taken as given. Keys can
    be qualified the same way. Several candidates in other conditions need the
    qualified name.
  - A control or key that matches no sample of the step (`EXCLUDE`d samples do
    not count), a sample as its own control and a cycle of controls
    (`"a": "b"`, `"b": "a"`) stop MONSDA at startup, both engines, also with
    `--save`: `PEAKS config invalid: ...`, no traceback. The names are checked
    against the samples `SETTINGS` lists; `validate_config.py` reports the
    same text.
  - `COMPARABLE` inside a condition replaces the step-level one for that
    condition's samples.
  - `--broad` in `FINDPEAKS` (set per condition, both engines) switches that
    condition to broadPeak outputs. The MACS input format (`BAMPE`/`BAM`)
    follows the `SEQUENCING` resolved for `PEAKS`. `FINDPEAKS` must not hold
    what the rule sets itself: `-t`, `-c` (use `COMPARABLE`), `-n`/`--name`,
    `--outdir`, `-f`/`--format` (use `SEQUENCING`) stop MONSDA at startup.
  - A condition without an entry for `macs2` or `macs3` under `PEAKS` is
    skipped for that tool (decided per tool, logged at generation): not called
    by that tool, not in that tool's hub, but its samples can still be named
    as control of an IP of another condition. To skip a MACS tool for a
    condition, omit that tool's entry there. An existing but empty entry
    (`{}`) is not a skip, the tool runs without options. That the entry
    decides per tool holds for `macs2`/`macs3` only.
- A condition without any entry in the section of a post-processing step
  (`COUNTING`, `TRACKS`, `PEAKS`, `DE`, `DEU`, `DAS`, `DTU`, `CIRCS`,
  `FUSIONS`) is left out of the step, which runs for the others; MONSDA logs a
  warning. For `DE` on consensus peaks only a condition without samples to
  count can be left out. A comparison of `DE`, `DEU`, `DAS` or `DTU` that names
  a group only such conditions have, or less than two groups left without
  `COMPARABLE`, stops MONSDA at startup.
- The steps before (`QC`, `TRIMMING`, `MAPPING`, `DEDUP`) need an entry for
  every condition: without one in a single step, none of them is generated for
  the condition. A run stops at startup if a later step reads files of it that
  are not on disk, `--save` logs a warning. Results of the later step that are
  there already do not count.

## Analysis sets (`SET` in `SETTINGS`)

Full docs: `docs/source/config.rst` ("Analysis sets"); complete config:
`configs/tutorial_chipseq_sets.json` (two targets with shared inputs, a second
genome).

A post-processing step analyses **all** conditions with an entry for it in one
run: one consensus peak set, one count table, groups compared across
conditions. Use `SET` whenever one config holds conditions that must not be
analysed together (several ChIP targets, two genomes, two experiments).

```json
"SETTINGS": {
  "Ecoli": {
    "Fnr":   {"SET": "Ecoli-Fnr",  "SAMPLES": ["fnr_aer_ip1", "fnr_ana_ip1"]},
    "ArcA":  {"SET": "Ecoli-ArcA", "SAMPLES": ["arca_aer_ip1", "arca_ana_ip1"]},
    "input": {"SAMPLES": ["aer_input1", "ana_input1"]}
  },
  "Bsub": {
    "SET": "Bsub-Fnr",
    "aerobic":   {"SAMPLES": ["bs_aer_ip1", "bs_aer_input1"]},
    "anaerobic": {"SAMPLES": ["bs_ana_ip1", "bs_ana_input1"]}
  }
}
```

- **Placement:** `SETTINGS.<ID>.SET` or at any level of the condition path;
  it holds for everything below, the deepest level wins. `SETTINGS.SET` (top
  level) is an error.
- **Name:** a string of letters, digits and `-`, starting with a letter or
  digit (`"SET": 1`, `a_b`, `a/b` are errors; so are two names that differ only
  in case).
- **All or none per step:** of the conditions with an entry for a step either
  all have a `SET` or none. A condition without an entry for the step needs
  none (e.g. a condition that only holds shared inputs, without `PEAKS` and
  `DE` entry). A condition with a `SET` and without an entry is left out of
  that step's run of its set; MONSDA warns (`<STEP>: the condition(s) ... have
  a SET and no entry in <STEP>, they are left out ...`), check that this is
  meant and not a mistyped condition key.
- **What a set gets:** its own run of the step. PEAKS: filtered BAMs, peaks,
  one consensus set, IDR, QC, MultiQC report (set name in the title), peak
  summary, hub. DE on peaks: one analysis per set on the peaks of the same
  set. TRACKS: one hub per set (`TRACKS/set-<set>_hub.txt`). Groups only meet
  within a set, so sets can reuse group labels.
- **Paths:** the set is appended to the tool directory:
  `PEAKS/<combination>/macs3-<set>/`, `QC/PEAKS/<combination>/macs3-<set>/`,
  `QC/Multi/PEAKS/<combination>/macs3-<set>/multiqc_report.html`,
  `DE/<combination>/deseq2_DE-<set>/`, `LOGS/<combination>/macs3-<set>/`;
  sub-workflows `set-<set>_<combination>_<STEP>_<tool>_subsnake.smk`.
- **Shared inputs:** (a) a condition of their own without `PEAKS` entry and
  without `SET`: usable as control by IPs of every set of the same genome,
  each set filters (with the `FILTER` of its IPs) and QCs its own copy; (b)
  inputs inside the condition of their IPs belong to that set. A control of a
  condition with another `REFERENCE` than its IP is an error.
- **Inputs with their own `FILTER`:** give the condition of the inputs a
  `PEAKS` entry (`PEAKS.<ID>.<inputs>.<tool>.OPTIONS.FILTER`) and still no
  `SET`. A condition whose samples are all controls of IPs of other
  conditions is in no set, with or without entry; every set then filters its
  copy with that `FILTER`. Nothing else of that entry is read, so it needs no
  other option. With an entry in `TRACKS` (and no `SET`) its tracks are built
  once and listed in the hub of every set that uses one of its samples as a
  control (`PEAKS.COMPARABLE`); it gets no hub of its own. Never give such a
  condition a `SET` of its own:
  `PEAKS: the analysis set '<set>' holds no IP sample ...` (the validator does
  not check this, `monsda --save` does).
- **`COMPARABLE` is global:** `DE.COMPARABLE` (also DEU/DAS/DTU) is handed to
  every set unchanged, so every set needs samples of every group a comparison
  names: use the same group labels in all sets, or an empty `COMPARABLE`.
  Experiments that need different comparisons belong into different configs.
- **Step-level files:** `PEAKS.BLACKLIST` or a step-level `ANNOTATION` used by
  sets of different genomes is an error. `BLACKLIST` goes to the ID or
  condition level (`PEAKS.Ecoli.BLACKLIST`). `ANNOTATION` and `REFERENCE` of
  `PEAKS` go into the entry of each condition (`PEAKS.Ecoli.Fnr.ANNOTATION`)
  or of its tool: at an ID above the conditions they are **not read**, and
  neither is `PEAKS.REFERENCE` at the level of the step; MONSDA only names
  them in a `WARNING` at startup and runs with the value of `SETTINGS`. `DE.POSTDE` with DE sets of different genomes is an error.
- **Verified steps:** PEAKS, TRACKS and DE with `COUNTON: "peaks"`, both
  engines. COUNTING, DE on genes, DEU, DAS, DTU, CIRCS, FUSIONS are generated
  once per set with the warning `analysis sets are not yet verified for
  <STEP>`; tell the user.
- **Also without `SET`:** MONSDA stops at startup (`SETTINGS invalid: ...`) if
  the conditions a post-processing step analyses together differ in
  `REFERENCE` or `ANNOTATION`. The fix is a `SET` per group of conditions that
  belong together. A MAPPING-only config is not affected.
- **Values that differ** between the conditions of one post-processing run
  stop MONSDA at startup, inside a set and without `SET`, if the tool takes
  them once for the run (`Config invalid: <STEP>: the conditions without SET
  (they are analysed together) differ in <key> (<values>). A run of <tool> takes
  this value once for all its conditions. ...`):
  - read layout and strandedness: COUNTING with countreads, salmon and kallisto
    (not salmon on BAM), DE on genes, DEU, DAS, DTU (not with a `COUNTTOOL` for
    long reads). Strandedness only: ucsc (read layout too with an `rf` library),
    peaks, piranha, scyphy. Read layout only: simpleaf, starfusion on FASTQ.
    Neither: MACS, DE on peaks, oarfish, alevinfry, ciri2.
  - every key of `OPTIONS`, also one the tool does not read. Per sample are only
    `UCSC` and `TRACKS` of ucsc, the options of MACS (but those that must agree,
    see below), `QUANT` of DE on peaks, and with Snakemake only: `QUANT`, `PERMIT`,
    `FINDPEAKS`, `PREPROCESS`, `SOFTCLIP`, `CIRC`, `FUSION`.

  The message names the fixes that help. Never write a wrong `SEQUENCING` into
  `SETTINGS` to get past the check. Equal values are right only if the libraries
  are the same: ask the user. Otherwise a `SET` per group of conditions (not if a
  comparison needs the groups of both sides), one `SEQUENCING` in the step for all
  (`paired,unstranded` counts without strand, same read layout only; never for
  ucsc, peaks, piranha and scyphy, it swaps the strands of `rf` libraries), or
  the entries of the conditions that are not alike taken out of the step.
- **Entries a run cannot start with** stop MONSDA as well: a condition with an
  entry in a step but none with `OPTIONS` for one of its tools (not MACS; `{}`
  takes the defaults), and an empty `COUNTTOOL` (take the key out).
- **Compared groups of other libraries** (read layout or strandedness) that the
  run can count are a `WARNING`; tell the user.
- **Existing run directory:** results made without sets stay in
  `<STEP>/<combination>/<tool>/` and are not reused when `SET` is added; the
  sets write to `<tool>-<set>/` and the post-processing runs again. Remove the
  old results or use a new directory.
- The Configurator does not write `SET`; add it by hand.

## ChIP-seq keys (`PEAKS` with `macs2`/`macs3`, DE on peaks)

Full docs: `docs/source/config.rst` ("Keys for ChIP-seq with MACS"),
`docs/source/workflows.rst` ("ChIP-seq with MACS", "DE on consensus peaks"),
`configs/tutorial_chipseq.json`. The keys, the startup checks and the result
files are the same for Snakemake and `--nextflow`. Other peak callers (`peaks`,
`piranha`, `scyphy`) do not read the keys of this section; a warning names
`BLACKLIST`/`IDR`/`CHIPQC` if they are set and such a tool is listed.

### IP, input and replicates

- Every IP and every input is a sample of its condition in `SETTINGS`.
- `GROUPS` (same length as `SAMPLES`, read by position) labels the replicates:
  IP samples with the same label are replicates for the consensus set and the
  IDR. The label is not qualified by the condition, so two conditions with the
  same label form one group. Inputs need an entry as well; give them a label of
  their own (`WT_input`), it is not used by PEAKS. IP samples without a label
  form one group for the consensus set and are in no IDR pair.
- Control assignment is `PEAKS.COMPARABLE` only (`"IP": "control"`, see above):
  there is no key that marks a sample as input, and `TYPES` is not read by
  PEAKS. A sample that is not a value of `COMPARABLE` is called as IP, also an
  input; without any `COMPARABLE` every sample is called as IP without control.
  An IP without entry is called without control: no error, MONSDA names these
  samples in one `WARNING` at startup (`PEAKS: <n> IP samples have no entry in
  PEAKS.COMPARABLE and are called WITHOUT control ...`, or `PEAKS: no sample
  has a control in PEAKS.COMPARABLE ...`). Read that list before a run.
  After the PEAKS step the rows of such an IP in `peak_summary.tsv` have the
  status `called without control: none assigned`.
- `EXCLUDE` (`PEAKS.EXCLUDE`, `DE.EXCLUDE`, same for every step): an entry is
  the bare name (every condition with such a sample) or the name with its
  condition path (`Ecoli/KO/KO_ip2`, one sample). MONSDA's error messages name
  samples with their path, that form can be copied into the list. A
  `DE.EXCLUDE` entry that matches no sample is a warning at startup.
- Taking one IP out of a run needs four edits: (1) the sample into
  `PEAKS.EXCLUDE`, (2) its key out of `PEAKS.COMPARABLE` (a key that matches
  no sample of the step stops MONSDA at startup, an excluded sample is none),
  (3) its input into `PEAKS.EXCLUDE` too, unless another IP uses it: MONSDA
  does not stop here, but an input that is no value of `COMPARABLE` any more
  is called as an IP and its "peaks" enter the consensus set (it is then in
  the startup `WARNING` of the samples called without control), (4) with
  `DE.COUNTON: "peaks"` both samples into `DE.EXCLUDE` as well.
- A control whose BAM has no reads after filtering (paired-end: no read pair
  MACS counts as fragment) is like no control: the IP is called without it,
  with a `WARNING`. An IP with fewer than 1000 fragments is called as well,
  with a `WARNING`: its peaks are not usable, check the sample and take it out
  with `PEAKS.EXCLUDE`. `PEAKS/<combo>/peak_summary.tsv` lists control, fragments
  (reads for single-end, read pairs for paired-end samples) and number of
  peaks of every IP and names these cases. A run started by `monsda` itself
  (no `--save`) logs each such call as its own `WARNING` after the PEAKS run
  and repeats them as the last lines of the run (console and
  `LOGS/MONSDA.log`, both engines): check there before reading peaks.

### Keys and the level each is read at

| Key | Level | Value |
|---|---|---|
| `PEAKS.BLACKLIST` | `PEAKS` or a condition (any level of its path), deepest wins; inside a tool entry or its `OPTIONS` it is an error | one BED file, gzipped or not; alignments overlapping it are removed. Empty/missing: none. The file must exist: a run stops at startup without it, `--save` warns |
| `PEAKS.IDR` | `PEAKS` only; on a condition or directly in a tool entry it is an error | `true`/`false` (default); also `yes,on,1`/`no,off,0`, anything else is an error |
| `PEAKS.CHIPQC` | `PEAKS` only; on a condition or in a tool entry (also its `OPTIONS`) it is an error | same as `IDR`; QC plus one MultiQC report |
| `DE.COUNTON` | `DE` top level only; below it an error | `"genes"` (default) or `"peaks"`; anything else is an error |
| `DE.PEAKTOOL` | `DE` top level only; below it an error | `"macs2"` or `"macs3"`, one of `PEAKS.TOOLS`; optional if `PEAKS.TOOLS` holds one MACS tool, required if both |

Tool options, `PEAKS.<ID>.<CONDITION>.<tool>.OPTIONS.<KEY>` of `macs2`/`macs3`,
each a string of extra command line arguments (empty or missing: none). They
are read in `<tool>.OPTIONS` only, there is no fallback to another level.
Anywhere else (step level, condition level, directly in the tool entry
outside `OPTIONS`) each of them stops MONSDA at startup, e.g.
`PEAKS config invalid: PEAKS.Ecoli.WT.CONSENSUS would be ignored.
CONSENSUS is a tool option (PEAKS.<condition>.<tool>.OPTIONS.CONSENSUS)`.
`validate_config.py` reports the same.

| Option | Passed to | Between conditions |
|---|---|---|
| `FINDPEAKS` | `macs2/macs3 callpeak` (`--broad` gives broadPeak); `-t`, `-c`, `-n`/`--name`, `--outdir`, `-f`/`--format` are set by the rule and stop MONSDA at startup | may differ |
| `FILTER` | `samtools view`, e.g. `-q 30 -F 1804` (keeps supplementary alignments, `-F 3852` removes them as well); must select reads, not change the output (`-c`, `-o`, `-U` and their long forms stop MONSDA at startup). Also filters the control of the IP, see below | may differ |
| `CONSENSUS` | not a command line: `minreps=<n>`, n >= 1, default `minreps=2` (replicates of a group that need the peak; a group smaller than n keeps all its peaks) | must agree |
| `IDR` | `idr`, needs `PEAKS.IDR` | agree within a group |
| `PRESEQ`, `CROSSCORR` | `preseq lc_extrap`, `run_spp.R` | may differ |
| `FINGERPRINT`, `CORRELATION`, `CORRPLOT`, `PROFILE`, `ANNOTATE`, `MULTI` | `plotFingerprint`, `multiBamSummary bins`, `plotCorrelation`, `computeMatrix scale-regions`, HOMER `annotatePeaks.pl`, `multiqc` | must agree |

`PRESEQ` to `MULTI` are read with `PEAKS.CHIPQC` only. "Must agree": one call
covers all conditions; a condition without the option follows the others, two
different values stop MONSDA at startup. The name `IDR` exists twice:
`PEAKS.IDR` is the switch, the tool option `IDR` holds arguments. `FINGERPRINT`
etc. are only used with the QC; profile and annotation of the QC need an
annotation (`PEAKS.ANNOTATION` or the GTF/GFF of `SETTINGS`), without one they
are left out, and `PROFILE`/`ANNOTATE` are then not checked. A wrong
`CROSSCORR` or `PRESEQ` argument fails the rule (`ERROR: preseq lc_extrap
failed ...` in its log); only a library the tool cannot evaluate (too few
reads, no duplicates, no cross-correlation) gives empty files. With analysis
sets "all conditions" means the conditions of one set. `MULTI` may hold a
title (`--title "ChIP QC"`), the file name of the report is fixed. Small
genome: `--numberOfSamples <n>` in `FINGERPRINT` (n times 500 below the genome
size) and `--nomodel --extsize <fragment size>` in `FINDPEAKS` for single-end
data, MACS otherwise fails where it cannot build its model.

`PEAKS.<ID>.<CONDITION>.macs3` without an entry skips the condition for the
tool (see `COMPARABLE` above); its samples can still be controls, and are then
filtered with the `FILTER` of their IP samples (which have to agree within one
run) and the blacklist. That holds with and without `SET`. Only an entry for
the tool in the condition of the inputs changes it: the inputs then take the
`FILTER` of that entry, and none if it has no `FILTER`.

### DE on peaks

`DE.COUNTON: "peaks"` makes DESeq2/edgeR count (featureCounts, `-s 0`, SAF
file) on the consensus peaks and filtered BAMs of the PEAKS run of the same
config. Needs `PEAKS` before `DE` in `WORKFLOWS`, a MACS tool in `PEAKS.TOOLS`,
`COUNTTOOL` `featureCounts` and `DE.POSTDE` not enabled (all stop at startup).
Counted samples are the IPs; the controls of the peak calling are no DE samples,
and a condition that holds only controls needs no `DE` entry. A condition
without `DE` entry that holds any other sample stops MONSDA at startup: add the
entry or put the samples into `DE.EXCLUDE`. A sample of the DE step without
called peaks (e.g. one in `PEAKS.EXCLUDE`) must be in `DE.EXCLUDE` as well.
Groups are the `GROUPS` labels of the counted samples; empty `COMPARABLE`
compares all against all of them, a comparison naming a group without a counted
sample (e.g. the label of the inputs) is an error. Every compared group needs
at least two IP samples; MONSDA only warns for it at startup. With a single IP
sample in a compared group DE is not recommended, the workarounds give no
valid statistics and need the user's confirmation, see
`reference/workflows.md` ("DE without replicates"). Feature IDs are
`consensus_000001` etc. `QUANT` can stay empty. Works with both engines. Do
not switch `COUNTON` in a run directory that already holds DE results together
with `--rerun-triggers mtime`: the count tables have the same names in both
modes and would not be rebuilt.

### Minimal ChIP-seq config

Two conditions, two IPs and two inputs each, bwa + picard, MACS3, IDR, QC and DE
on peaks (the shipped `configs/tutorial_chipseq.json` adds all tool options,
set `VERSION` to the installed version):

```json
{
  "WORKFLOWS": "MAPPING, DEDUP, PEAKS, DE",
  "BINS": "",
  "MAXTHREADS": "8",
  "VERSION": "<installed MONSDA version>",
  "SETTINGS": {
    "Ecoli": {
      "WT": {
        "SAMPLES": ["WT_ip1", "WT_ip2", "WT_input1", "WT_input2"],
        "GROUPS": ["WT", "WT", "WT_input", "WT_input"],
        "SEQUENCING": "single",
        "REFERENCE": "GENOMES/Ecoli/ecoli.fa.gz",
        "ANNOTATION": {"GTF": "GENOMES/Ecoli/ecoli.gtf.gz", "GFF": "GENOMES/Ecoli/ecoli.gff.gz"}
      },
      "KO": {
        "SAMPLES": ["KO_ip1", "KO_ip2", "KO_input1", "KO_input2"],
        "GROUPS": ["KO", "KO", "KO_input", "KO_input"],
        "SEQUENCING": "single",
        "REFERENCE": "GENOMES/Ecoli/ecoli.fa.gz",
        "ANNOTATION": {"GTF": "GENOMES/Ecoli/ecoli.gtf.gz", "GFF": "GENOMES/Ecoli/ecoli.gff.gz"}
      }
    }
  },
  "MAPPING": {
    "TOOLS": {"bwa": "bwa mem"},
    "Ecoli": {
      "WT": {"bwa": {"OPTIONS": {"INDEX": "-a bwtsw", "MAP": ""}}},
      "KO": {"bwa": {"OPTIONS": {"INDEX": "-a bwtsw", "MAP": ""}}}
    }
  },
  "DEDUP": {
    "TOOLS": {"picard": "picard"},
    "Ecoli": {
      "WT": {"picard": {"OPTIONS": {"JAVA": "", "DEDUP": "--VALIDATION_STRINGENCY SILENT"}}},
      "KO": {"picard": {"OPTIONS": {"JAVA": "", "DEDUP": "--VALIDATION_STRINGENCY SILENT"}}}
    }
  },
  "PEAKS": {
    "TOOLS": {"macs3": "macs3"},
    "COMPARABLE": {
      "WT_ip1": "WT_input1", "WT_ip2": "WT_input2",
      "KO_ip1": "KO_input1", "KO_ip2": "KO_input2"
    },
    "BLACKLIST": "GENOMES/Ecoli/blacklist.bed",
    "IDR": true,
    "CHIPQC": true,
    "Ecoli": {
      "WT": {"macs3": {"OPTIONS": {"FINDPEAKS": "-g 4.6e6 --nomodel --extsize 200 -p 1e-3", "FILTER": "-q 30 -F 1804", "CONSENSUS": "minreps=2"}}},
      "KO": {"macs3": {"OPTIONS": {"FINDPEAKS": "-g 4.6e6 --nomodel --extsize 200 -p 1e-3", "FILTER": "-q 30 -F 1804", "CONSENSUS": "minreps=2"}}}
    }
  },
  "DE": {
    "TOOLS": {"deseq2": "Analysis/DE/DESEQ2.R"},
    "COUNTON": "peaks",
    "COMPARABLE": {"WT-vs-KO": [["WT"], ["KO"]]},
    "Ecoli": {
      "WT": {"deseq2": {"OPTIONS": {"COUNTTOOL": "featureCounts", "QUANT": "", "DE": ""}}},
      "KO": {"deseq2": {"OPTIONS": {"COUNTTOOL": "featureCounts", "QUANT": "", "DE": ""}}}
    }
  }
}
```

`scripts/validate_config.py` follows MONSDA's startup checks. Give it
`--nextflow` for a config that is run with Nextflow: what the conditions of a
run have to share depends on the engine. It checks: `DE.COUNTON` value,
`PEAKS` in `WORKFLOWS` before `DE` for `peaks`, `DE.PEAKTOOL` is a MACS tool of
`PEAKS.TOOLS`, `COUNTON`/`PEAKTOOL` below the `DE` top level; every ChIP key of
`PEAKS` at a level where nothing reads it (tool options outside `OPTIONS`,
`IDR`/`CHIPQC` below the step, `BLACKLIST` inside a tool entry); `IDR`/`CHIPQC`
values, `FILTER`/`CONSENSUS` form, QC and IDR option types; the control
assignment of `PEAKS.COMPARABLE` (key or control that matches no sample, a bare
control name that fits several conditions, a sample as its own control, a
cycle; the errors of MONSDA in its words); arguments in `FINDPEAKS` and
`FILTER` that the rules set themselves;
`MAPPING.UNIQUEPAIRS` (value `"on"`/`"off"`, level); `SET` in `SETTINGS` (name,
`SETTINGS.SET`, names that differ only in case, conditions of a step with and
without `SET`); values that differ between the conditions of one run of a step
(see above; it asks the installed MONSDA, without other errors only, and warns
if it cannot be imported: use the Python of the MONSDA environment); `DE.EXCLUDE` (unknown entry is a warning, a group left without
samples in gene mode an error); a missing `BLACKLIST` file (warning: MONSDA
stops a run for it, with `--save` it warns as well), IPs without a control in
`COMPARABLE` (warning) and a step that is not verified with sets (warning).

It is never stricter than MONSDA: where MONSDA reads an option only for some
samples and the script cannot tell, it warns (tool option `IDR` outside a
replicate pair, `PROFILE`/`ANNOTATE` without an annotation).

Only MONSDA itself stops for, at `monsda --save`: a post-processing step of
`WORKFLOWS` whose section has an entry for no condition, differences of the "must
agree" options between conditions, a control that `SETTINGS` lists but that
has no FASTQ file (checked on the files before the first step),
another `COUNTTOOL` than
featureCounts, a condition without `DE` entry that holds samples to
count (DE on peaks), a comparison that loses a group because its conditions have
no entry in the step, a comparison of `DE.COMPARABLE` that names a group without a counted
sample, a sample of the DE step on peaks without called peaks that is not in
`DE.EXCLUDE`, samples that get the same label, and what the conditions of one run
have to share and the validator does not compare (`REFERENCE`, `ANNOTATION`, the
groups of a comparison in every set, the `FILTER` of a shared control). A
validator run without errors is therefore no substitute for `monsda --save`.
Read its `WARNING` records as well: only MONSDA warns for a compared group
with a single sample in DE, DEU, DAS and DTU (`<STEP>: the group <group>
(<sample>) has a single sample ...`), the validator has no such check.

`REFERENCE` and `ANNOTATION` files: the validator warns for every path of
`SETTINGS` that does not exist. MONSDA looks only at the files a step of
`WORKFLOWS` reads (reference: MAPPING, PEAKS, TRACKS, CIRCS, COUNTING with
`oarfish` or with `salmon` and `OPTIONS.BAM`, DE on genes and DTU with
`COUNTTOOL` `oarfish`; annotation: COUNTING with `countreads`, `oarfish` or
`salmon` and `"BAM": "genome"`, DE on genes, DEU, DAS, DTU, CIRCS, PEAKS with an
`ANNOTATION` of its own or with `CHIPQC`, QC with `rustqc` next to MAPPING;
the `GFF` only without a `GTF`), and at a finished `INDEX` for COUNTING or DTU. Not checked, the engine reports them: files
read only to build an index or library next to the reference (`salmon`
without `BAM`, `kallisto`, `simpleaf`, `alevinfry`, DTU with `salmon`, the
annotation of `star` and `rustar`, `starfusion`).
One that is missing stops a run at startup (`Config invalid: File named in the
config that does not exist: <path> (<key>; condition ...; read by ...)`) and is
a `WARNING` with `--save`. A mapper index or other files built from the
reference earlier do not replace it, the run stops for the missing file all the
same.

## Fastest path: samplesheet instead of hand-written SETTINGS

If the user can provide a CSV/TSV, skip writing `SETTINGS` by hand. Columns
(see `configs/samplesheet_template.csv`):

```
CONDITION,SAMPLE,GROUP,SEQUENCING,REFERENCE,GTF,GFF,INDEX,PREFIX,DECOY,TYPE,BATCH,IP,POOL,BARCODE
```

`CONDITION` is a `/`-separated path that becomes the condition-tree branch
(e.g. `FGUMI/WT/dummylevel`). Rows sharing a `CONDITION` are grouped into one
leaf's `SAMPLES` list; only the first row of a group needs the
REFERENCE/GTF/GFF/etc. columns filled in. Pass it to `monsda` directly with
`--samplesheet file.csv` (it populates `SETTINGS` in the given config JSON on
the first run and writes `<config>_with_settings.json` for reuse), or let
`monsda_configure --samplesheet file.csv` do it when scaffolding a brand-new
project.

An optional `MASSSPEC` column (e.g. `TMT`, on the first row of a condition)
marks a proteomics leaf for the table step `DAP`: its `SAMPLES` are the TMT
channel ids, it gets only `SAMPLES`/`GROUPS`/`BATCHES`/`MASSSPEC` and no
sequencing or genome keys. Both configurators write `DAP` only for such leaves
and FASTQ steps only for the others; fill in the table paths in
`DAP.<ID>.<COND>.<tool>.OPTIONS.ARMS` afterwards.

Optional `POOL` and `BARCODE` columns feed the `DEMUX` step: a row with a `POOL`
needs a `BARCODE` (segments joined by `-`) and is merged into
`DEMUX.POOLS.<pool>.BARCODES`; a different barcode for the same sample in the
config is an error. Pool level keys (`TOOL`, `INPUT`, `READ_STRUCTURE`) stay in
the config. `INDEX` is the mapper index, not a barcode.

## PostDE (optional enrichment on top of DE)

Only for the `DE` workflow with `deseq2`/`edger` (not DEU/DAS/DTU). Configured
in the main config under `"DE": {"POSTDE": {...}}` — one block, no separate
JSON file (methods: gProfiler/clusterProfiler/GSVA/decoupleR/dream; top-level
`POSTDE` and a `config` key are rejected). It has its own conda env
(`postde`). Defaults live in `MONSDA/extras/PostDE.py::POSTDE_DEFAULTS` and in
`configs/template_base_commented.json`; the summary keys `plots`, `report`
and `shiny` are rejected until a reporting module ships. PostDE needs
comparisons with replicates: with it enabled `EDGER.R` skips a comparison of
two groups with one sample each instead of testing it with a fixed BCV, and
`EDGER_no_rep.R` writes no PostDE input: with that script in `DE.TOOLS` and
`DE.POSTDE` enabled MONSDA stops at startup (`DE config invalid: ...`, also
an error of the validator), see `reference/workflows.md` ("DE without
replicates").

Key semantics (validated at startup, before any workflow is generated):

- One global block next to the DE tool options, applied to every contrast.
- `background` (optional, single block replacing per-method background keys):
  - `file`: one gene id per line, relative to the **run directory** (not the
    config file's directory); staged into the PostDE workdir as
    `background_file.<ext>`.
  - `expressed`: derive from the DE run — `metric` `tpm|cpm|expression`,
    `min` strict `>` cutoff, `min_samples` (default 1), `per_group`
    (default true). `expression` = the engine's own average-expression
    column: DESeq2 `baseMean`, edgeR `logCPM` — works with both tools but
    `min` is on the engine's scale (baseMean raw counts vs logCPM log2);
    no `min_samples`/`per_group`. `tpm` uses the full gene span from the
    GTF, so absolute cutoffs are approximate; `cpm` is the robust default.
    Counts have spike-ins removed and are raw (not normalized).
  - `combine`: `intersect`|`union` of `file` and `expressed`; the result is
    also intersected with the tested gene set.
  - `include_significant` (default true): significant genes below the
    cutoff are added back and a warning lists them.
- With a background set, **every** analysis (gprofiler, clusterProfiler/GSEA,
  GSVA, decoupleR, dream) runs on the full tested gene set AND on the
  background-restricted set: outputs land in `<entry>/full/` and
  `<entry>/background/` (plus `background_summary.json`), so results can be
  compared against the ground truth. Without a background, outputs land in
  `<entry>/` directly. Runtime roughly doubles with a background.
- Restricted gProfiler runs map `domain_scope` `annotated`→
  `custom_annotated` and `known`→`custom` automatically.

## Starting points in this repo

Valid JSON, safe to copy/parse directly:

- `configs/template_clean.json` — empty skeleton with every workflow step's
  key already scaffolded, the ChIP-seq keys of `MAPPING`, `PEAKS` and `DE`
  with their defaults included. The optional `SET` of `SETTINGS` is not in
  it: it has no empty value, add it only for analysis sets.
- `configs/tutorial_quick.json` — small worked example (FETCH+MAPPING on the
  bundled `tests/data` Ecoli set).
- `configs/tutorial_chipseq.json`, `configs/tutorial_chipseq_sets.json` —
  ChIP-seq from mapping to DE on peaks, without and with analysis sets: the
  closest start for ChIP-seq work.
- `configs/template_umicollapse.json` — UMI-aware dedup example.

- `configs/template_base_commented.json` — the input of the Configurator, with
  the explanations in `comment` keys (MONSDA leaves out a key `comment` at
  any level of a config): to read, not to copy.

**NOT valid JSON** — these have trailing `#comment` annotations and fail
`json.load`: `configs/template.json`, `configs/tutorial_toolmix.json`, `configs/tutorial_exhaustive.json`,
`configs/tutorial_postprocess.json`. MONSDA reads a file that is no valid JSON
as YAML, in which `# comments` (with a blank before the `#`) are allowed, and
`scripts/validate_config.py` does the same and says so in a note; it needs
PyYAML for that and stops with a message without it (the Python of the MONSDA
environment has it). Everything else that reads JSON fails on them, so strip the
comments before using one as a base. `configs/template.json` explains the keys
of every step, start from `configs/template_clean.json` instead.
