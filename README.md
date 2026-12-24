# MONSDA

[![Documentation Status](https://readthedocs.org/projects/monsda/badge/?version=latest)](https://monsda.readthedocs.io/en/latest/?badge=latest) [![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](http://bioconda.github.io/recipes/monsda/README.html) [![PyPI Latest Release](https://img.shields.io/pypi/v/MONSDA.svg)](https://pypi.org/project/MONSDA/) [![PRs](https://img.shields.io/badge/PRs-welcome-blue)](https://github.com/jfallmann/MONSDA/pulls) [![DOI](https://zenodo.org/badge/185782433.svg)](https://zenodo.org/badge/latestdoi/185782433)

Welcome to MONSDA, Modular Organizer of Nextflow and Snakemake driven hts Data Analysis

Automating HTS analysis from data download, preprocessing and mapping to
postprocessing/analysis and track generation centered on a single config file.
MONSDA can create ```Snakemake``` and ```Nextflow``` workflows based on user defined configuration.
These workflows can either be saved to disk for manual inspection and execution or automatically executed.

For details on ```Snakemake``` and ```Nextflow``` and their features please refer to the corresponding [Snakemake](https://Snakemake.readthedocs.io/en/stable/tutorial/tutorial.html)  or [Nextflow](https://www.Nextflow.io/docs/latest/index.html) documentation.

In general it is necessary to write a configuration file containing information on paths, files to process and settings beyond default for mapping tools and others.
The template on which analysis is based can be found in the ```config``` directory.

For MONSDA to be as FAIR as possible, one needs to use ```conda``` or the faster drop-in replacement ```mamba``` or ```conda-libmamba-solver``` which is a new (experimental) solver for the conda package manager and speeds up conda without the need to install mamba. For details on either please refer to the corresponding [conda](https://docs.conda.io/en/latest/) or [mamba](https://mamba.readthedocs.io/en/latest/) or [conda-libmamba-solver](https://github.com/conda-incubator/conda-libmamba-solver) manual.

This workflow collection makes heavy use of ```conda``` and especially the [bioconda](https://bioconda.github.io) channel.

## Install MONSDA via ```conda``` or ```pip```

To install via ```conda/mamba``` simply run

```
conda install -c bioconda -c conda-forge monsda
```

To install via ```pip``` you first need to create the ```MONSDA``` environment as found in the ```envs``` directory of this repository like so:

```
conda env create -n monsda -f MONSDA/envs/monsda.yaml
```

The ```envs``` directory holds all the environments needed to run the pipelines in the ```workflows``` directory, these will be installed automatically alongside ```MONSDA```.

For that activate the ```monsda``` environment and run ```pip```

```
conda activate monsda
pip install MONSDA
```

More information can be found in the official [documentation](https://monsda.readthedocs.io/en/latest/?badge=latest)


## How does it work

This repository hosts the executable ```MONSDA.py``` which acts a wrapper around ```Snakemake|Nextflow``` and the ```config.json``` file.
The ```config.json``` holds all the information that is needed to run the jobs and will be parsed by ```MONSDA.py``` and split into sub-configs that can later be found in the directory ```SubSnakes``` or ```SubFlows``` respectively.

To successfully run an analysis pipeline, a few steps have to be followed:
  * Directory structure: The structure for the directories is dictated by the condition-tree in the config file
  * Config file: This is the central part of the analysis. Depending on this file ```MONSDA.py``` will determine processing steps and generate according config and ```Snakemake|Nextflow``` workflow files to run each subworkflow until all processing steps are done.

## Run the pipeline

Run

```
monsda
```
to see the help and available options that will be passed through to ```Snakemake``` or ```Nextflow```.

and 

```
monsda_configure
```

To spin up the configurator that guides you through the creation of config.json files.

Once a config.json is available you can start a ```Snakemake``` run with

```
monsda -j ${THREADS} --configfile ${CONFIG}.json --directory ${PWD} --conda-frontend mamba --conda-prefix ${PATH_TO_conda_envs}
```
and add additional arguments for ```Snakemake``` as you see fit.


For a ```Nextflow``` run use
```
monsda --nextflow -j ${THREADS} --configfile ${CONFIG}.json --directory ${PWD}
```
and add additional arguments for ```Nextflow``` as you see fit.

### Rerunning on an existing analysis while skipping specific steps

When rerunning MONSDA on an already-existing analysis directory, keep the full,
original ```WORKFLOWS``` list in the config (e.g. keep ```QC```, ```TRIMMING```,
```MAPPING```, ```DEDUP``` listed alongside ```DE```/```DEU```/```DAS```/```DTU```)
even if you only care about one of the later steps. ```MONSDA``` derives the
```combo```/```scombo``` tool-chain names (used to locate existing output
directories, e.g. ```MAPPED/fastqc-bbduk-picard-bwa/...```) from which stages
are listed in ```WORKFLOWS```; dropping an earlier stage such as ```QC``` from
the list changes those names and makes ```Snakemake|Nextflow``` treat the
existing outputs as missing, forcing a full rerun from scratch.

To still skip execution of a specific rule (e.g. avoid rerunning ```multiqc```
against outputs generated by an older MONSDA version) without removing it from
```WORKFLOWS```, pass Snakemake's own ```--omit-from``` as an additional
argument:

```
monsda -j ${THREADS} --configfile ${CONFIG}.json --directory ${PWD} --omit-from multiqc
```

This prevents execution of the given rule (and anything downstream of it)
while leaving the rest of the DAG, and the already-up-to-date outputs it
depends on, untouched.

### Run on workload manager

####SLURM

You can either use the slurm profile adapted from [Snakemake-Profiles](https://github.com/Snakemake-Profiles/slurm) that can be found in the ```profile_Snakemake``` directory, or go through the process of manually creating one, either using the cookiecutter example in the ```Snakemake-Profiles``` repository or on your own. 
For ```Nextflow``` a minimalist's example profile can be found under ```profile_Nextflow```.

Then run
```
monsda -j ${THREADS} --configfile ${CONFIG}.json --directory ${PWD} --conda-frontend mamba --profile ${SLURMPROFILE} --conda-prefix ${PATH_TO_conda_envs}
```
or
```
export NXF_EXECUTOR=slurm; monsda --nextflow -j ${THREADS} --configfile ${CONFIG}.json --directory ${PWD}
```
respectively.


For other workload managers please refer to the documentation of ```Snakemake``` and ```Nextflow```.

## Configuration notes

The full description of the config file is part of the [documentation](https://monsda.readthedocs.io/en/latest/?badge=latest), the points below are the ones that are easy to miss.

### ```SEQUENCING``` per step and tool

```SEQUENCING``` (e.g. ```paired,rf```) is set under ```SETTINGS``` and can be overridden per workflow step. The lookup order is the same for every step and for both engines: a value in the block of the tool wins over the value of the condition, which wins over the value at step level, which wins over ```SETTINGS```.

Steps that work on the mapped reads (```PEAKS```, ```TRACKS```, ```COUNTING```, ```CIRCS```, ```FUSIONS```, ```DE```, ```DEU```, ```DAS```) fall back to the value resolved for ```MAPPING``` when they do not define their own. Mapping paired-end data as single-end therefore only needs ```SEQUENCING``` under ```MAPPING```. ```DTU``` quantifies from the trimmed FASTQ files and falls back to ```SETTINGS```.

### Peak calling with MACS (ChIP-seq and similar)

```PEAKS``` with ```macs2``` or ```macs3``` pairs IP samples with their controls via the ```COMPARABLE``` key, a dict of ```"IP sample": "control sample"```:

  * Samples that occur as a value are controls and are not called themselves, all other samples are called as IP.
  * IP samples without an entry are called without control. This runs, but the peaks lack background correction.
  * A bare control name resolves to the sample of that name in the condition of the IP first, then to the only sample of that name in another condition. Use the name qualified with the condition path (```ID/CONDITION/sample```) where this is ambiguous.
  * A control or key that matches no sample of the step stops MONSDA at startup (```PEAKS config invalid: ...```), and so do a sample as its own control and a cycle of controls. One control per IP is supported.
  * Adding ```--broad``` to the ```FINDPEAKS``` options switches the workflow to broad peaks (MACS ```broadPeak``` instead of ```narrowPeak``` output).
  * The MACS input format (```BAMPE``` or ```BAM```) follows the ```SEQUENCING``` resolved for ```PEAKS```, see above. Every BAM type of a paired-end sample is read as ```BAMPE```.
  * Single-end data of a small genome often gives MACS too few paired peaks to build its model. The call then fails and its log says so; set the fragment size with ```--nomodel --extsize <n>``` in ```FINDPEAKS```.
  * ```PEAKS/<combo>/peak_summary.tsv``` lists for every IP sample the control it was called with, the fragments of both and the number of peaks. The columns ```fragments_ip``` and ```fragments_control``` hold what MACS counts for the call: the reads of a single-end sample, the read pairs (MACS "total fragments") of a paired-end sample. An IP that was called without control because its control has no fragments, or on fewer than 1000 fragments, is named there, and MONSDA logs each such call as a ```WARNING``` after the PEAKS run and once more as the last lines of the run.
  * The bigWig tracks of all conditions go into one UCSC track hub per tool combination (```TRACKS/PEAKS/<combo>/hub.txt```, ```genomes.txt```, ```trackdb.txt```), named after the conditions of the run (e.g. ```Ecoli_KO-Ecoli_WT```).
  * A condition without an entry for ```macs2``` or ```macs3``` under ```PEAKS``` is skipped for that tool (decided per tool, logged at generation), an existing but empty entry runs the tool without options. Its samples can still be used as control of an IP of another condition. Other peak callers need an entry for each condition; a condition without any ```PEAKS``` entry is only skipped if all ```PEAKS``` tools are ```macs2```/```macs3```.

### ChIP-seq: read filter, consensus peaks, IDR, QC and DE on peaks

For ```macs2``` and ```macs3``` the ```PEAKS``` step can filter the reads before the call, builds a consensus peak set from the replicates and, on request, adds the IDR between replicates and a ChIP QC with its own MultiQC report. ```DE``` (DESeq2, edgeR) can count on the consensus peaks instead of on genes. Replicates are the IP samples with the same label in ```GROUPS``` of ```SETTINGS```. The keys:

  * ```FILTER``` (tool option, ```PEAKS.<condition>.<tool>.OPTIONS```): arguments of ```samtools view``` that select the reads peaks are called on, e.g. ```-q 30 -F 1804```.
  * ```BLACKLIST``` (top level of ```PEAKS``` or level of a condition, the deepest level wins, not inside the entry of a tool): BED file, alignments that overlap one of its regions are removed. Filtered BAMs are written to ```PEAKS/<combo>/FILTERED/```.
  * ```CONSENSUS``` (tool option): ```minreps=<number>```, default 2. A merged peak is kept if that many replicates of at least one group have it. The set is always written, to ```PEAKS/<combo>/CONSENSUS/consensus_<type>.bed.gz```, ```.saf```, ```.gtf.gz``` and ```.boolean.tsv.gz```.
  * ```IDR``` (```true``` at the top level of ```PEAKS```): runs ```idr``` for every pair of IP samples of one group, results in ```PEAKS/<combo>/IDR/```. The tool option of the same name holds further arguments for ```idr```.
  * ```CHIPQC``` (```true``` at the top level of ```PEAKS```): samtools statistics, preseq, strand cross-correlation (NSC/RSC), deepTools fingerprint, read count correlation and profile over genes, HOMER annotation and FRiP for the IP samples and their controls, written to ```QC/PEAKS/<combo>/``` and collected in ```QC/Multi/PEAKS/<combo>/multiqc_report.html```. The tool options ```PRESEQ```, ```CROSSCORR```, ```FINGERPRINT```, ```CORRELATION```, ```CORRPLOT```, ```PROFILE```, ```ANNOTATE``` and ```MULTI``` hold further arguments for the calls.
  * ```COUNTON``` (top level of ```DE```): ```"peaks"``` counts the reads of the filtered BAMs of the IP samples on the consensus peaks, ```"genes"``` is the default. ```PEAKTOOL``` (top level of ```DE```) names ```macs2``` or ```macs3``` if ```PEAKS``` runs both. ```PEAKS``` has to be listed before ```DE``` in ```WORKFLOWS```.

Wrong values and keys at a level where nothing would read them stop MONSDA at startup (```PEAKS config invalid: ...```, ```DE config invalid: ...```) and the message names the place the key belongs to: a tool option such as ```FILTER``` or ```CONSENSUS``` outside the ```OPTIONS``` of the tool, ```IDR``` or ```CHIPQC``` below the top level of ```PEAKS```, ```BLACKLIST``` inside the entry of a tool, ```COUNTON``` or ```PEAKTOOL``` below the top level of ```DE```. The same holds for arguments the rules set themselves (```-t```, ```-c```, ```-n```, ```--outdir```, ```-f``` in ```FINDPEAKS```; ```-c```, ```-o```, ```-U``` in ```FILTER```) and for a ```BLACKLIST``` file that does not exist when a run starts (a warning with ```--save```). ```EXCLUDE``` of a step takes a sample name (every condition with a sample of that name) or the name with its condition path (```ID/CONDITION/sample```). ```configs/tutorial_chipseq.json``` is a complete example, the documentation describes all outputs, the checks and how to read the QC.

This part works with Snakemake and with Nextflow (```--nextflow```), with the same keys, checks and result files. The container images for the new environments are built with the next release, until then it runs with conda.

### Analysis sets: several experiments in one config

A postprocessing step analyses all conditions with an entry for it together: one consensus peak set, one count table. For conditions that do not belong together, for example several ChIP targets or samples of two genomes, set ```SET``` in ```SETTINGS```, at the level of an ID or of a condition (it holds for everything below, the deepest level wins):

```
"SETTINGS": {
    "Ecoli": {
        "Fnr":   {"SET": "Ecoli-Fnr",  "SAMPLES": ["..."]},
        "ArcA":  {"SET": "Ecoli-ArcA", "SAMPLES": ["..."]},
        "input": {"SAMPLES": ["..."]}
    },
    "Bsub": {"SET": "Bsub-Fnr", "aerobic": {"SAMPLES": ["..."]}, "anaerobic": {"SAMPLES": ["..."]}}
}
```

  * A step then runs once per set and writes to ```<STEP>/<combination>/<tool>-<set>/```. Each set has its own consensus peaks, IDR, ChIP QC, MultiQC report, track hub and DE on its peaks.
  * A name is made of letters, digits and ```-```. Of the conditions with an entry for a step either all have a ```SET``` or none has.
  * A condition that only holds inputs needs no entry in ```PEAKS``` and no ```SET```; its samples can be the control of IPs of several sets. Every set filters its own copy, with the ```FILTER``` of its IPs or with the one of an entry of the inputs in ```PEAKS```, which still takes no ```SET```. With an entry in ```TRACKS``` the tracks of such a condition are built once and listed in the hub of every set that uses its inputs.
  * ```COMPARABLE``` of ```DE``` holds for every set, so each set needs the groups of every comparison.
  * ```PEAKS```, ```TRACKS``` and ```DE``` with ```"COUNTON": "peaks"``` are adapted to sets. The other postprocessing steps are generated once per set with a warning that this is not verified.
  * Also without ```SET``` MONSDA now stops at startup if the conditions that a postprocessing step analyses together differ in ```REFERENCE``` or ```ANNOTATION```. Such a run used the values of its first condition for all of them. A postprocessing run takes ```SEQUENCING``` once for all its conditions: conditions that differ are an error inside a set. Without ```SET``` single-end next to paired-end conditions are an error where the tool reads the read layout (such a run ended in the counting before), and conditions of another strandedness get a warning, the run uses one strandedness for all of them.
  * Results of a run without sets stay in ```<STEP>/<combination>/<tool>/``` when ```SET``` is added later and are not reused. Remove them or use a new run directory.

```configs/tutorial_chipseq_sets.json``` is a complete example with two targets that share their inputs and a second genome.

### Uniquely mapped reads

The ```sorted_unique``` BAM is selected per mapper, in the same way with Snakemake and with Nextflow: BWA by the tags ```XA:Z``` and ```SA:Z```, minimap2 by a mapping quality of at least 60, Bowtie2 (which has no tag for a unique alignment) as the aligned reads without a second best alignment (no ```XS:i``` tag), all other mappers by ```NH:i:1```.

For paired-end data a pair is unique only if both mates are: the unique BAM holds complete pairs only. ```"UNIQUEPAIRS": "off"``` in ```MAPPING```, at the level of the step or of a condition, decides every mate on its own, as MONSDA did up to 1.6.3. The values are ```"on"``` (default) and ```"off"```, anything else and the key inside a tool entry stop MONSDA at startup.

### Upgrading a run directory of MONSDA up to 1.6.3

  * Paired-end data: the unique BAMs hold complete pairs only (see above), and MACS reads every BAM type of a paired-end sample as ```BAMPE```, also the unique ones. Counts and peaks that are based on the unique BAMs change. ```"UNIQUEPAIRS": "off"``` keeps the old unique BAMs, not the old MACS input format.
  * In a directory an older version has run in, Snakemake runs the changed steps (unique BAMs, peak calling) and everything after them again, also for single-end data, where the results stay the same. Passing ```--rerun-triggers mtime``` at the end of the ```monsda``` call avoids that; old and new results are then mixed, and a change of the config that changes no file name (for example ```DE.COUNTON```) is not noticed.

## Agent skill (Claude Code plugin)

The repository is a Claude Code plugin marketplace with one plugin, the ```monsda``` skill, which helps an agent to turn an experiment description into a validated config and to generate, dry-run and run the workflows. Install it in Claude Code with

```
/plugin install monsda --marketplace jfallmann/MONSDA
```

The plugin is pinned to the latest MONSDA release, so the skill matches the released version. An installed copy is brought up to date with ```/plugin marketplace update monsda``` (third-party marketplaces do not update automatically unless that is switched on under ```/plugin```).

The skill itself lives under ```.agents/skills/monsda```.

## Testing

### Full test suite against the installed package

```
bash tests/run_installed_tests.sh [pytest args]     # or: make test-installed
```

builds a wheel from the checkout, installs it into a conda env created from ```envs/monsda_min.yaml``` and runs the tests from a staged copy outside the repository. The tests therefore see the packaged code and data files and the checkout stays free of caches and generated workflows. Tests that need tools which are not installed (e.g. ```samtools```, ```Rscript``` with the DE packages) are skipped.

This run includes the tests marked ```engine```, which start Nextflow for real and take most of the run time. A plain ```pytest``` and the CI leave them out, ```pytest --engine``` runs them as well and ```pytest -m engine``` only them.

### Quick local unit tests (same path as CI)

From the repository root run:

```
pytest -q tests/test_Utils.py
```

or use the helper script:

```
bash tests/cicd_test.sh
```

### Optional local integration smoke test

To also run the heavier pipeline smoke test from the helper script:

```
RUN_INTEGRATION_TESTS=1 bash tests/cicd_test.sh
```

## Troubleshooting

### `gzip`/`zcat: No such file or directory` for a `.gz` reference when running in a container (apptainer/singularity)

MONSDA links `.bgz` reference files (genome, GTF/GFF, decoy) into `GENOMES/`
with a `.gz` sibling symlink, so tools that expect the `.gz` extension keep
working (bgzip output is gzip compatible). This symlink chain typically looks
like:

```
GENOMES/hg38p14_softmasked.fa.gz -> hg38p14_softmasked.fa.bgz -> /path/to/original/hg38p14_softmasked.fa.bgz
```

The final target is an absolute path outside the run/project directory,
pointing at wherever the reference was originally located. When a rule runs
inside `apptainer`/`singularity`, only the run/project directory (and any
paths you explicitly bind) are visible inside the container. If the original
reference lives elsewhere on the host, resolving the symlink chain inside the
container fails with an error such as:

```
gzip: GENOMES/hg38p14_softmasked.fa.gz: No such file or directory
```

even though the file exists and is readable outside the container.

**Fix:** bind-mount the directory that holds the original reference file(s)
into the container, in addition to the run directory, e.g. via
`--singularity-args`/`--use-apptainer` bind options passed to snakemake, or
the equivalent nextflow container options, so the symlink target is reachable
from inside the container. For example, if your reference lives under
`/scratch/arctic/GENOMES/human`, add that path (or its parent) as an
additional bind path for the container run.

## Contribute
If you like this project, are missing features, want to contribute or
file bugs please leave an issue or contact me directly.

To contribute new tools feel free to adopt existing ones,
there should be a number of examples available that cover
implementation details for almost all sorts of tools. If you need to
add new python/groovy functions for processing of options or
parameters add them to the corresponding file in the ```MONSDA``` directory.
New environments go into the envs directory, new subworkflows into the
workflows directory. Do not forget to also extend the template.json
and add some documentation.

PRs always welcome.
