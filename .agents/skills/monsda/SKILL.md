---
name: monsda
description: Use MONSDA (Modular Organizer of Nextflow and Snakemake driven hts Data Analysis) to plan and run HTS/NGS pipelines — QC, trimming, mapping, dedup, counting, tracks, peak calling, DE/DEU/DAS/DTU, circRNA, fusion detection — from a single config.json that MONSDA turns into Snakemake or Nextflow workflows. Use whenever the user wants to analyze FASTQ/BAM sequencing data with this repo, needs a MONSDA config built or edited, needs an experimental design mapped to a condition-tree, or wants to generate/dry-run/execute the resulting workflows instead of doing it by hand.
---

# MONSDA

MONSDA is a config-driven wrapper: one JSON config describes samples, genomes
and tool choices; MONSDA compiles it into per-condition Snakemake or Nextflow
sub-workflows and can run them. Your job as the agent is to turn the user's
experiment description into a correct config, validate it cheaply before
spending compute, and only then run it — instead of the user hand-editing
JSON and guessing at tool names.

Read the reference files below on demand (do not load all of them up front):

- `reference/config-guide.md` — config.json anatomy, condition-tree, OPTIONS/TOOLS, samplesheet shortcut, and the `SAMPLES` naming rules for `single`/`paired`/`singlecell` data including Illumina BCL Convert names. Read before writing or editing any config.
- `reference/workflows.md` — available `WORKFLOWS` steps and the tools each one accepts, plus the `RAW/<condition-path>` raw signal layout for `BASECALL` (Guppy FAST5, Dorado POD5). Read when choosing which steps/tools to enable.
- `reference/cli.md` — `monsda` / `monsda_configure` CLI flags, the generate-then-dry-run validation recipe, cluster profiles. Read before invoking any command.

## Decision flow

1. **Clarify the experiment, not the tool syntax.** Ask the user (or infer from
   what they already said): experimental design/conditions, where the
   FASTQ/BAM files and genome/annotation live, sequencing type (single/paired/
   single-cell, stranded?), and which analysis steps they want
   (QC/TRIMMING/MAPPING/DEDUP/COUNTING/TRACKS/PEAKS/DE/DEU/DAS/DTU/CIRCS/
   FUSIONS). Don't ask about MONSDA internals they aren't expected to know.
   If a differential analysis (DE/DEU/DAS/DTU) is wanted, also ask how many
   replicates every group has, see "Replicates for DE" below.
2. **Map the design to a condition-tree** (`ID -> CONDITION -> SETTING`,
   see `reference/config-guide.md`). This fixes the expected input directory
   layout (`FASTQ/<ID>/<CONDITION>/...`) and the output tool-key directories.
3. **Build the config.** Prefer, in order:
   - If the user has (or can export) a sample table, use the built-in
     `--samplesheet file.csv` support (`configs/samplesheet_template.csv`
     shows the columns) instead of hand-writing the nested `SETTINGS` block.
   - Otherwise copy the closest starting point — `configs/template_clean.json`
     (empty skeleton), `configs/tutorial_quick.json` (small worked example)
     or, for ChIP-seq, `configs/tutorial_chipseq.json` /
     `configs/tutorial_chipseq_sets.json` — and edit it. Several other files under `configs/` (`template.json`,
     `tutorial_toolmix.json`, `tutorial_exhaustive.json`,
     `tutorial_postprocess.json`) carry trailing `#comments` for human
     documentation and are **not valid JSON**. MONSDA and the validator read
     such a file as YAML (but for `template.json`, which neither can read);
     other programs do not, so write new configs without comments — see
     `reference/config-guide.md` for the full list.
   - Keep `WORKFLOWS` as a single comma-separated string in the **order**
     steps should run, and give every listed step a corresponding top-level
     key (`QC`, `MAPPING`, ...), each with a `TOOLS` map and per-condition
     `OPTIONS` — MONSDA errors out otherwise.
   - Set `VERSION` to the exact installed MONSDA version the run will use
     (`python -c "import MONSDA; print(MONSDA.__version__)"` with the same
     interpreter/env as the run) — a mismatch aborts the run.
4. **Validate before executing anything expensive.** Run
   `scripts/validate_config.py <config.json>`, with `--nextflow` for a Nextflow
   run (does structural/JSON checks, cross-checks referenced sample/reference files and the ChIP-seq keys of
   `PEAKS`/`DE`) and then the
   generate-only + dry-run recipe in `reference/cli.md` (`monsda --save` then
   `snakemake -n` / nextflow equivalent on the generated sub-workflows). This
   catches missing files, bad tool names and condition-tree mistakes without
   running a single real job.
5. **Run it.** Only after a clean dry run, execute for real (local, or via a
   cluster profile — see `reference/cli.md`). Report the actual command used
   and where outputs land (tool-key directories under e.g. `MAPPING/<id>/
   <condition>/<combo>/`).

## Replicates for DE

DE needs replicates: at least two samples in every group that is compared
(`GROUPS` in `SETTINGS`; for DE on peaks the IP samples of a group, the
controls do not count). Know the number per group before building a config
with `DE`, and ask if the user did not say. Nothing stops for it: MONSDA only
logs a `WARNING` at startup (`DE: the group <group> (<sample>) has a single
sample ... DE without replicates is not recommended: the p-values and the FDR
of a comparison that is tested with a fixed BCV ... are not valid statistics
...`, also with `--save`; read it and tell the user) and
`scripts/validate_config.py` has no check, so a config
with one sample per group generates and dry-runs cleanly, runs every step
before DE and the counting, and only then the R script of the DE step stops
(DESeq2: `The design matrix has the same number of samples and coefficients to
fit`; edgeR: `No residual df: setting dispersion to NA`, then an error at the
BCV plot).

**A compared group has a single sample: stop and tell the user before you
build the config.** DE without replicates is not recommended. MONSDA has two
ways to get a result all the same: the fallback of `EDGER.R`, for a
comparison of two groups with one sample each, and `EDGER_no_rep.R`, for
every comparison of a run. Both are workarounds: the dispersion is assumed
and not estimated, their p-values and FDR are not valid statistics and serve
for ranking only. Use them only if the user confirms that they want such a
result. A comparison of one sample against a group with replicates is not
one of them: the standard scripts test it as usual and do not flag it (see
"Mixed" below), tell the user all the same.

- **Every compared group has two or more samples:** the standard scripts,
  `"deseq2": "Analysis/DE/DESEQ2.R"` and/or `"edger": "Analysis/DE/EDGER.R"`.
- **No group has replicates:** advise against DE and say why: no dispersion
  can be estimated, the p-values would rest on an assumed value. If the user
  confirms a pilot, use the script for this case and nothing else:
  `"TOOLS": {"edger": "Analysis/DE/EDGER_no_rep.R"}` (key stays `edger`; no
  `deseq2`, no `DE.POSTDE`: MONSDA stops at startup for this script with
  `DE.POSTDE` enabled) with the assumed BCV as DE option,
  `"OPTIONS": {"DE": "bcv=0.1"}` in every condition (default `0.2`). Agree on
  the BCV with the user, name it in the report, and present the result as a
  ranking of candidates for a follow-up, not as significant genes.
- **Mixed:** a comparison of two groups with one sample each, next to groups
  that have replicates, is tested by `EDGER.R` with a fixed BCV of 0.4, not
  with `controlgenes=`; `DESEQ2.R` has no fallback and stops at it, the DE
  step of `deseq2` then fails as a whole (its log says so before the error:
  `WARNING: DE WITHOUT REPLICATES, ... DESEQ2.R will STOP at <name>`). Tell
  the user which
  comparisons these are; without their confirmation leave them out of
  `COMPARABLE`, with it run `edger` only and without `DE.POSTDE`: with
  `DE.POSTDE` enabled `EDGER.R` skips such a comparison instead (no result
  tables, the Snakemake rule of the DE step then fails; the startup
  `WARNING` says so for such a config). A comparison of one
  sample against a group with replicates runs with the standard scripts, the
  dispersion then comes from that group alone: tell the user.
- **Reading such a result:** three signs. MONSDA's startup `WARNING` above
  names the groups with a single sample (from the config; none if
  `EDGER_no_rep.R` is the only script in `DE.TOOLS`), and a second startup
  `WARNING` names `EDGER_no_rep.R` whenever it is in `DE.TOOLS`, also with
  replicates in every group. The scripts print a
  block `WARNING: DE WITHOUT REPLICATES` in the log and write
  `Tables/DE_EDGER_<combo>_<comparison>_table_WARNING_no_replicates_pvalues_not_valid.txt`
  next to the tables of every comparison tested with a fixed BCV (not for
  one sample against a group with replicates, not for a comparison that was
  skipped, which has no tables). The summary report shows a framed warning
  box above the figures and tables of such a comparison, taken from that
  file. The tables carry no such note: check for the file, and pass the
  warning on whenever you report from these tables.
- DEU, DAS and DTU have no script and no fallback for data without
  replicates; the startup `WARNING` is logged for them as well and says so.

Details: `reference/workflows.md` (section "DE without replicates").

## ChIP-seq (IP and control samples)

When the user has ChIP-seq data (IP samples, input/control samples,
replicates), use `PEAKS` with `macs2` or `macs3`. Details and the full key
list: `reference/config-guide.md` (section "ChIP-seq keys") and
`reference/workflows.md` (section "ChIP-seq with MACS"); a complete config is
`configs/tutorial_chipseq.json`.

- List every IP **and** every input as a sample in `SETTINGS`. Give `GROUPS`
  the same label to the IP replicates (the label of the inputs is free, e.g.
  `WT_input`); `GROUPS` has one entry per sample, inputs included.
- Say which sample is the control of which IP with `PEAKS.COMPARABLE`
  (`"IP": "control"`). Every value of it is a control and is not called. A
  sample that is not a value is called as IP, so without `COMPARABLE` the
  inputs are called as IPs too.
- Switch on what is wanted: `FILTER` (tool option, `samtools view` arguments)
  and `BLACKLIST` (BED file, step or condition level) filter the reads before
  the call; the consensus peak set is always written (`CONSENSUS`
  `minreps=<n>`); `PEAKS.IDR: true` adds IDR between replicates;
  `PEAKS.CHIPQC: true` adds the ChIP QC and a MultiQC report. `IDR` and
  `CHIPQC` are read at the `PEAKS` top level only, the tool options in
  `PEAKS.<ID>.<CONDITION>.<tool>.OPTIONS` only. A key at another level stops
  MONSDA at startup with a message that names where it belongs
  (`PEAKS config invalid: ... would be ignored. ...`); the validator reports
  the same.
- Single-end data of a small genome: add `--nomodel --extsize <fragment size>`
  to `FINDPEAKS`, MACS often cannot build its model there and the call fails.
  Set `--numberOfSamples` in `FINGERPRINT` for a small genome (number times
  500 below the genome size).
- After the run read `PEAKS/<combo>/peak_summary.tsv`: control, fragments
  (`fragments_ip`, `fragments_control`: what MACS counts, reads for single-end
  and read pairs for paired-end samples) and number of peaks of every IP, and
  which IP was called without control or on fewer than 1000 fragments.
- Differential binding: `DE.COUNTON: "peaks"` (top level of `DE`, optional
  `DE.PEAKTOOL` if both MACS tools are listed). `PEAKS` has to come before
  `DE` in `WORKFLOWS`. It needs at least two IP samples per group, see
  "Replicates for DE" above.
- **Several experiments in one config** (several ChIP targets, shared inputs,
  two genomes): give each its own analysis set with `SET` in `SETTINGS`, at
  the level of an ID or of a condition. Each set gets its own consensus peaks,
  IDR, QC report, hub and DE on peaks, below `<tool>-<set>/`. Without sets all
  conditions with a `PEAKS` entry share one consensus set, and MONSDA stops if
  they differ in `REFERENCE`. Details and the rules for shared inputs:
  `reference/config-guide.md` (section "Analysis sets"); a complete config is
  `configs/tutorial_chipseq_sets.json`.
- **Engines:** all of this works with Snakemake and with `--nextflow`, with
  the same keys, checks and result files (see `reference/workflows.md`). The
  container images of the new ChIP environments are built with the next
  release, use conda until then.
- **Paired-end data:** the `sorted_unique` BAMs hold complete pairs only (a
  pair is unique if both mates are). `MAPPING.UNIQUEPAIRS: "off"` (step or
  condition level, values `"on"`/`"off"`) decides every mate on its own as up
  to 1.6.3. MACS reads every BAM type of a paired-end sample as `BAMPE`.
- `scripts/validate_config.py` checks these keys, for both engines (see
  `reference/config-guide.md` for what it leaves to `monsda --save`).

## Preprocessing

Pooled Illumina data (BCL run folder, FASTQ with index reads, or a facility
unaligned BAM) goes through the `DEMUX` step: list the samples in `SETTINGS` as
if already demultiplexed and describe pools, tools (`fqtk`, `multx`,
`bclconvert`, `bcl2fastq`), read structures and barcodes under `DEMUX` (see
`reference/workflows.md` and `configs/tutorial_demux.json`). `DEMUX` runs first
and cannot be combined with `FETCH`/`BASECALL`. Barcodes may also come from
`POOL`/`BARCODE` samplesheet columns.

UMIs that sit in a separate read instead of inline in R1/R2 have to be
prepended to the mate before MONSDA sees the data; `DEMUX` does not do this,
`addUMI.py` stays for separate UMI reads.

- From the repo root:
  `python scripts/Preprocessing/addUMI.py --umi-fastq sample_UMI.fastq.gz sample_R1.fastq.gz`
- Choose **one** mate according to the library chemistry. If the protocol
  calls for the UMI on R2, pass `sample_R2.fastq.gz` instead. Configure
  extraction for that same mate; the script does not infer the chemistry.
- The script prepends the full UMI sequence *and* its base qualities at the 5'
  end and keeps the original read header unchanged. UMI and read files must be
  in the same order with matching names (dnaio validates this and aborts on a
  mismatch); requires `dnaio >= 0.9`.
- `--umi-fastq` is not optional for real UMIs: without it the script generates
  random UMIs, which are synthetic and useless for deduplication.
- Output lands next to the input as `<name>_umi.fastq.gz`; raw files are never
  overwritten.
- Feed it to MONSDA as a separate run: stage the modified mate under
  `FASTQ/<ID>/<condition>/` with the expected name (`sample_R1.fastq.gz` or
  `sample_R2.fastq.gz`) and the untouched other mate under its original
  matched basename. Do not stage the UMI FASTQ as a mate.

Run `addUMI.py` before MONSDA; it is a helper script, not a step, so do not add it to `WORKFLOWS`. (Demultiplexing pooled data, by contrast, is the MONSDA step `DEMUX`: it runs in the first stage like `FETCH`/`BASECALL`, before samples are collected, and cannot be combined with them; see `reference/workflows.md`.) For the MONSDA
`DEDUP` step, select `umitools` (`umi_tools`) and set `OPTIONS.EXTRACT` to the
`umi_tools extract` barcode pattern for the mate and UMI length you prepended
(`--bc-pattern` with one `N` per UMI base for R1, `--bc-pattern2` for R2), then
map and dedup the BAM as usual. With `EXTRACT` empty MONSDA links the FASTQs
through unchanged.

## What this buys the user over doing it by hand

- No need to memorize the condition-tree <-> directory-layout mapping or the
  per-tool `OPTIONS` schema — you look it up in the reference files.
- `scripts/validate_config.py` catches config mistakes before a conda env
  solve or a multi-hour mapping job starts.
- You generate-and-dry-run (`--save` + `snakemake/nextflow -n`) before
  committing to a real run, which is the step people skip when working by
  hand and MONSDA doesn't enforce.

## Notes

- `monsda_configure` is an interactive terminal UI meant for humans; it is
  not practical to drive from an agent. Build/edit the JSON directly (or via
  `--samplesheet`) instead of trying to script the TUI.
- When testing changes to MONSDA itself, do not run pytest in the working tree.
  By default run `bash tests/run_installed_tests.sh [pytest args]` (or
  `make test-installed`): it builds the wheel, installs it into a conda env
  made from `envs/monsda_min.yaml`, and runs the whole suite against the
  installed package from a staged copy of `tests/`. Set `MONSDA_TEST_ENV` to
  reuse an existing env, `MONSDA_TEST_FRESH=1` to rebuild it. The Perl script
  tests need the modules of `envs/perl.yaml`: the runner creates that env once
  under the work dir and passes its perl as `MONSDA_TEST_PERL` (set it to use
  an existing one, `MONSDA_TEST_PERLENV=0` skips it and those tests skip). On a cluster
  submit it as a Slurm job with `--time`. Report which tests failed because of
  missing R packages (GSVA, decoupleR) separately from real failures.
- Test for real. A template or option change is only verified once the real
  tool has run through a workflow that MONSDA generated (`--save`, then run
  the Snakemake/Nextflow call from `JOBS/MONSDA.commands` with conda envs on
  real input data), and the outputs were checked (names, `gzip -t`, counts).
  Reading the generated shell, or typing the tool command by hand, does not
  count. When changing a tool option or version pin, run that tool in the pinned
  env to confirm the flag is accepted. Say explicitly what was not run.
- If you are working inside a MONSDA git checkout rather than an installed
  release, see this repo's `AGENTS.md` for the dev-only gotchas (symlinks
  under `MONSDA/MONSDA`, PATH for `snakemake`/`nextflow`, golden-file tests).
  None of that applies to an end user running an installed `monsda`.
