.. _tutorials:

TUTORIAL
========

Here we will show three **MONSDA** runs from simple to most-complex, explaining the configuration and how to run this in real life.

First please create a working directory and access it, then install **MONSDA** following :ref:`install` and activate the conda environment.

All examples are based on data from SRA_ , which you can either download beforehand or you use the "FETCH" workflow as demonstrated in the tutorial.

.. _SRA: https://www.ncbi.nlm.nih.gov/sra/SRX12601836[accn]

Genome and Annotation files need to be downloaded beforehand and can be found here: GENOME_, GFF_, GTF_

.. _GENOME: https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz
.. _GFF: https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.gff.gz
.. _GTF: https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.gtf.gz

Ideally you download those files into a sub-directory of your workspace named "GENOME/Ecoli" and rename them to something simpler, in the tutorial we will refer to "GCF_000005845.2_ASM584v2_genomic" as "ecoli". You also need to change the ".fna.gz" suffix of the genome file to ".fa.gz" and we should be ready to go.

All config files this tutorial is based on can be found in **envs/monsda/share/MONSDA/configs** of your local **conda** installation or the "configs" directory of the **MONSDA** repository.

A quick run
#############

This run is based on a simple mapping only use-case. We have a single paired-end FASTQ file and want to map that. In this case we have no information about strandedness and ignore this setting.

The corresponding config file looks as follows:

.. literalinclude:: ../../configs/tutorial_quick.json
    :language: json


This tells **MONSDA** version "1.1.1" to run the workflows "FETCH" and "MAPPING" on the sample "SRR16324019". 

"FETCH" will activate the environment "sra" and run the binary "fasterq-dump" with no extra options to fetch the sample from SRA.

To download faster from ENA/AWS mirrors, use ``"kingfisher": "kingfisher"`` under FETCH->TOOLS instead (and the matching key under the condition); the output file names are identical.

"MAPPING" will then run the executable "STAR" in environment "star" on the downloaded FASTQ file. First it will check for existence of the needed INDEX file, and as no INDEX file is defined in the config it will try to generate one. For that it will use the REFERENCE "GENOMES/Ecoli/ecoli.fa.gz" as well as the ANNOTATION GTF "GENOMES/Ecoli/ecoli.gtf.gz". GTF is always selected first and GFF is used as a fallback if no GTF is found. 
After successfully building the *STAR* index, **MONSDA** will start mapping with *STAR* in "paired" mode and applying a set of options as can be seen under the "MAP" key in section "MAPPING"->"SIMPLE"->"star"->"OPTIONS". We do not define a pre- or suffix for output files, so "EXTENSION" can be skipped or left blank.

Starting the run with 4 cores (defining more will be capped by the config file as MAXTHREADS is set to 4 but you are free to change that accordingly)

.. code-block:: bash

    monsda -j 4 -c ${CONDA_PREFIX}/share/MONSDA/configs/tutorial_quick.json --directory ${PWD}

Will start the run in the current directory and generate a "FASTQ" sub-directory containing the downloaded sample, a "GENOME/Ecoli/INDICES" directory containing the built index and a "MAPPING" directory containing the mapped files. Furthermore, **MONSDA** will create a "LOG" directory containing it's own log, as well as logs of all executed jobs and a "JOBS" directory containing the 'monsda.commands' file, which contains all command-line calls that **MONSDA** runs.
A successful run will show the message 'Workflow finished, no error' at the end.


A more complex toolmix run
###########################

This slightly more complex use case involves multiple input files, two conditions (WT/KO) and a more or less standard DE analysis workflow. We also include a "dummylevel" that is a placeholder for settings or other subdivisions of the WT level, to demonstrate that **MONSDA** can work on condition-trees of differing depth. 

Workflows include: 

    - FETCH: Download from SRA
    - QC: FASTQC and RustQC of input and output
    - TRIMMING: Adaptor removal with cutadapt/trimgalore
    - MAPPING: Read mapping with STAR, hisat2, bwa, segemehl3 and minimap2 
    - DEDUP: Read deduplication with umi_tools, fgumi and picard

The more complex config for this analysis follows

.. literalinclude:: ../../configs/tutorial_toolmix.json
    :language: json


Starting the run with 12 cores (defining more will be capped by the config file as MAXTHREADS is set to 12, again you can change that accordingly)

.. code-block:: bash

    monsda -j 12 -c ${CONDA_PREFIX}/share/MONSDA/configs/tutorial_toolmix.json --directory ${PWD}

Will start the run in the current directory and generate a "FASTQ" sub-directory containing the downloaded sample, a "GENOME/INDICES" directory containing the built index, a "QC" directory containing all *fastqc*/*rustqc* reports and *multiqc* output, a "TRIMMED_FASTQ" directory for *trimgalore* and *cutadapt* output, a "DEDUP" directory for *umi_tools*/*fgumi* (runs before trimming and after mapping) and *picard* (runs after mapping) output and a "MAPPING" directory containing the mapped files. Furthermore, a "DE" directory will be created which will hold output from counting with featurecounts and DE input and output from *EdgeR* and *DESeq2*. Again, **MONSDA** will create a "LOG" directory containing it's own log, as well as logs of all executed jobs and the "JOBS" directory with all command-line calls. 

A successful run will show the message 'Workflow finished, no error' at the end.

Run postprocessing
###################

This postprocessing use case involves multiple input files, two conditions (WT/KO) and almost all workflows available. We also include a "dummylevel" that is a placeholder for settings or other subdivisions of the WT level, to demonstrate that **MONSDA** can work on condition-trees of differing depth. 

Workflows include: 

    - FETCH: Download from SRA
    - QC: FASTQC and RustQC of input and output
    - TRIMMING: Adaptor removal with cutadapt/trimgalore
    - MAPPING: Read mapping with STAR, hisat2, bwa, segemehl3 and minimap2 
    - DEDUP: Read deduplication with umi_tools, fgumi and picard
    - DE: Differential Expression analysis with EdgeR and DESeq2
    - DEU: Differential Exon Usage analysis with EdgeR (DEXSeq skipped, runtime)
    - COUNTING: Read counting with FeatureCounts
    - TRACKS: Generation of tracks for UCSC or other genome browsers
    - PEAKS: Analysis of ChIP-Seq or CLIP-Seq or cyPhyRNA-Seq Peaks

The more complex config for this analysis follows

Note that "SETTINGS" now also contain "GROUPS" which hold identifiers for the DE stage and can be used to define "COMPARABLES" that tell **MONSDA** which samples should be treated as replicates and compared to which other samples. By default this will make an all-vs-all comparison, in our simple case ctrl-vs-ko. Keeping this "GROUPS" setting separated from the condition-tree makes it possible to mix samples for different conditions for all pre- and processing steps and separating them for postprocessing without further struggle. This means that in this simple case we could have mixed all samples under one condition as all other tool options stay the same and reference and annotation do not differ and would still be able to split by "GROUPS" for the DE step. However, sometimes we need to compare data that has to be processed differently, e.g. mixing paired and single-ended reads, so we can apply different settings as needed for all workflow steps by simply splitting our condition-tree accordingly.

Same as for the more complex run we can see that "SETTINGS" contains "GROUPS" which hold identifiers for the DE/DEU/DAS/DTU stages that will be used to define "COMPARABLES" that tell **MONSDA** which samples should be treated as replicates and compared to which other samples. By default this will make an all-vs-all comparison, in our case ctrl-vs-ko. Keeping this "GROUPS" setting separated from the condition-tree makes it possible to mix samples for different conditions for all pre- and processing steps and separating them for postprocessing without further struggle. This means that in this simple case we could have mixed all samples under one condition, as all other tool options stay the same and reference and annotation do not differ and would still be able to split by "GROUPS" for the DE/DEU/DAS steps. However, sometimes we need to compare data that has to be processed differently, e.g. mixing paired and single-ended reads, so we can apply different settings as needed for all workflow steps by simply splitting our condition-tree accordingly. Another addition to the "SETTINGS" key is the "IP" (ImmunoPrecipitation, aka enrichment) part. This is intended to be combined with the *PEAKS* workflow and tools that have certain preprocessing step requirements dependent on the way reads where enriched. For example our novel "scyphy" (Software for cyPhyRNA-Seq) workflow can work on 5-prime and 3-prime end enriched data, which can be indicated as "iCLIP" and "revCLIP" respectively. For this tutorial we will simulate standard "CLIP" and set the corresponding key.

Starting the run with 12 cores (defining more will be capped by the config file as MAXTHREADS is set to 12, you already know the drill, change accordingly)

.. code-block:: bash

    monsda -j 12 -c ${CONDA_PREFIX}/share/MONSDA/configs/tutorial_postprocess.json --directory ${PWD}

Will start the run in the current directory and generate a "FASTQ" sub-directory containing the downloaded sample, a "GENOME/Ecoli/INDICES" directory containing the built indices, including the one built for *salmon* later on, a "QC" directory containing all *FastQC*/*RustQC* reports and *MultiQC* output, a "TRIMMED_FASTQ" directory for *trimgalore* and *cutadapt* output, a "DEDUP" directory for *umi_tools*/*fgumi* (runs before trimming and after mapping) and *picard* (runs after mapping) output and a "MAPPING" directory containing the mapped files. Furthermore, "DE/DEU" directories will be created which will hold output from counting with FeatureCounts and DE/DEU input and output from *EdgeR* and *DESeq2* respectively. Again, **MONSDA** will create a "LOG" directory containing it's own log, as well as logs of all executed jobs and again a "JOBS" directory for command-line calls. 

A successful run will show the message 'Workflow finished, no error'. Be aware that this is indeed an exhaustive workflow and will require a decent amount of disk-space, memory and compute-time, depending on the hardware at your disposal.


Exhaustive run############

We implemented an exhaustive tutorial, but running analysis steps like DTU or DAS requires more complex datasets and thus more preparation.

This exhaustive use case involves multiple input files, two conditions (WT/KO) and almost all workflows available. We also include a "dummylevel" that is a placeholder for settings or other subdivisions of the WT level, to demonstrate that **MONSDA** can work on condition-trees of differing depth. 

Workflows include: 

    - FETCH: Download from SRA
    - QC: FASTQC and RustQC of input and output
    - TRIMMING: Adaptor removal with cutadapt/trimgalore
    - MAPPING: Read mapping with STAR, hisat2, bwa, segemehl3 and minimap2 
    - DEDUP: Read deduplication with umi_tools, fgumi and picard
    - DE: Differential Expression analysis with EdgeR and DESeq2
    - DEU: Differential Exon Usage analysis with EdgeR (DEXSeq skipped, runtime)
    - DAS: Differential Alternative Splicing analysis with EdgeR and DIEGO 
    - DTU: Differential Transcript Usage analysis with DRIMSeq 
    - COUNTING: Read counting with FeaturCounts
    - TRACKS: Generation of tracks for UCSC or other genome browsers
    - PEAKS: Analysis of ChIP-Seq or CLIP-Seq or cyPhyRNA-Seq Peaks

The more complex config for this analysis follows

You will see here that for DTU workflows we will need an additional FASTA and GTF file covering transcripts. As our sample data is from E.coli, transcripts and genes can be seen as synonymous, so we can easily create the needed files from our already downloaded files.

Creating a transcript gtf file from the downloaded gtf by subsetting for gene features:

.. code-block:: bash
    
    zcat ecoli.gtf.gz |head -n+3 > bla; zcat ecoli.gtf.gz|grep -P '\tgene\t|\tCDS\t' >> bla;cat bla|gzip > Ecoli_trans.gtf.gz;rm -f bla

We now fix the empty transcript-id tag by replacing it with the gene-id followed by "_1":abbr:

.. code-block:: bash
    
    zcat Ecoli_trans.gtf.gz |perl -F'\t' -wlane 'print $_;if($_ !~/^#/){$start=$F[3];$end=$F[4];$dist=int(($end-$start)/5); $start+=$dist;$end-=$dist;print join("\t",@F[0..1])."\ttranscript\t$start\t$end\t".join("\t",@F[5..$#F])}'|perl -wlane 'BEGIN{%ids}{if($_=~/^#/ or $F[2] eq "gene"){print}else{$n=$F[9];$ids{$n}++;$F[11]=substr($n,0,-2)."_".$ids{$n}."\";";print join("\t",@F[0..7],join(" ",@F[8..$#F]))}}'|sed -e 's/CDS/transcript/g' -e 's/gene_synonym/gene_name/g'|gzip > Ecoli_trans_fix.gtf.gz

From this gtf we can now create a FASTA file by writing a helper BED file and using *BEDtools* to extract sequences from our genome FASTA file in strand specific manner. You may have to install *BEDtools* first, best do so in a dedicated conda environment via

.. code-block:: bash

    conda create -n bedtools bedtools

We then only need to clean up the name tag as follows:

.. code-block:: bash
    
    zcat Ecoli_trans_fix.gtf.gz|grep -P '\ttranscript\t'|perl -wlane 'next if($_=~/^#/);($name=(split(/;/,$F[11]))[0])=~s/\"//g;print join("\t",$F[0],$F[3]-1,$F[4],$name,100,$F[6])' > Ecoli_trans.bed
    zcat ecoli.fa.gz > ecoli.fa
    conda activate bedtools
    bedtools getfasta -fi ecoli.fa -bed Ecoli_trans.bed -fo Ecoli_trans.fa -name -s
    conda deactivate
    perl -wlane 'if($_=~/^>/){$_=~s/\(|\+|\-|\)//g;}print' Ecoli_trans.fa |gzip > tmp.gz;cat tmp.gz ecoli.fa.gz > Ecoli_trans.fa.gz && rm -f tmp.gz
    zcat ecoli.fa.gz|grep -P '^>'|cut -d " " -f1 > salmon_decoy
    sed -i.bak -e 's/>//g' salmon_decoy

Should you encounter problems with you preinstalled versiond of grep, perl or sed, please try to also install them in a dedicated conda environment and activate/deactivate them accordingly.

With these "Ecoli_trans.fa.gz" and "Ecoli_trans_fix.gtf.gz" files and the corresponding salmon decoy file we can now also run the DTU workflow. The config file for the exhaustive run looks as follows:

.. literalinclude:: ../../configs/tutorial_exhaustive.json
    :language: json

Note that "SETTINGS" now contains "GROUPS" which hold identifiers for the DE/DEU/DAS/DTU stages that will be used to define "COMPARABLES" that tell **MONSDA** which samples should be treated as replicates and compared to which other samples. By default this will make an all-vs-all comparison, in our case ctrl-vs-ko. Keeping this "GROUPS" setting separated from the condition-tree makes it possible to mix samples for different conditions for all pre- and processing steps and separating them for postprocessing without further struggle. This means that in this simple case we could have mixed all samples under one condition, as all other tool options stay the same and reference and annotation do not differ and would still be able to split by "GROUPS" for the DE/DEU/DAS steps. However, sometimes we need to compare data that has to be processed differently, e.g. mixing paired and single-ended reads, so we can apply different settings as needed for all workflow steps by simply splitting our condition-tree accordingly. Another addition to the "SETTINGS" key is the "IP" part. This is intended to be combined with the *PEAKS* workflow and tools that have certain preprocessing step requirements. For example our novel "scyphy" (Software for cyPhyRNA-Seq) workflow can work on 5-prime and 3-prime end enriched data, which can be indicated as "iCLIP" and "revCLIP" respectively. For this tutorial we will simulate "iCLIP" and set the corresponding key.

Somewhat special is the DTU step. Here we use the pseudo-mapper *salmon* to quantify expression of transcripts. These transcripts are first defined in the preprocessing part of this tutorial chapter. As we can see the REFERENCE and ANNOTATION differ from what is listed in SETTINGS, so we make use of the ability of **MONSDA** to define those settings on a per-workflow basis. This will ALWAYS over-rule the settings made in SETTINGS. So we simply define the REFERENCE and ANNOTATION key for each tool within the regular tool setting part of the config and this will make sure that these files are used instead of the globally defined ones.

Starting the run with 12 cores (defining more will be capped by the config file as MAXTHREADS is set to 12, I don't have to tell you that you can change that accordingly)

.. code-block:: bash

    monsda -j 12 -c ${CONDA_PREFIX}/share/MONSDA/configs/tutorial_exhaustive.json --directory ${PWD}

Will start the run in the current directory and generate a "FASTQ" sub-directory containing the downloaded sample, a "GENOME/Ecoli/INDICES" directory containing the built indices, including the one built for salmon later on, a "QC" directory containing all FASTQC/RustQC reports and MULTIQC output, a "TRIMMED_FASTQ" directory for trimgalore and cutadapt output, a "DEDUP" directory for umi_tools/fgumi (runs before trimming and after mapping) and picard (runs after mapping) output and a "MAPPING" directory containing the mapped files. Furthermore, "DE/DEU/DAS/DTU" directories will be created which will hold output from counting with FeatureCounts (or salmon for DTU) and DE/DEU/DAS/DTU input and output from EDGER, DESeq2, Diego and DrimSeq respectively. Again, **MONSDA** will create a "LOG" directory containing it's own log, as well as logs of all executed jobs and again a "JOBS" directory for command-line calls. 

A successful run will show the message 'Workflow finished, no error'. Be aware that this is indeed an exhaustive workflow and will require a decent amount of disk-space, memory and compute-time, depending on the hardware at your disposal.

.. _tutorial-chipseq:

ChIP-seq with replicates and DE on peaks
########################################

This use case is a ChIP-seq experiment with two conditions (WT/KO), each with two IP replicates and two input controls. Peaks are called with MACS3, and the read counts in the consensus peaks are compared between the conditions. What the steps do in detail is described in :ref:`chipseq-peaks` and :ref:`de-on-peaks`, the keys in :ref:`config-chipseq`.

Workflows include:

    - MAPPING: Read mapping with bwa
    - DEDUP: Removal of duplicates with picard
    - PEAKS: Read filtering, peak calling with MACS3, consensus peaks, IDR between the replicates and ChIP QC
    - DE: Differential analysis of the read counts in the consensus peaks with DESeq2 and EdgeR

.. note::

    The keys used here are part of **MONSDA** versions later than 1.6.3, and the container images for the new tools are built with the next release, so run this tutorial with conda. It works with Snakemake and with Nextflow (``--nextflow``), see the note on the engines in :ref:`chipseq-peaks`.

The config contains no "FETCH" step and the sample names are placeholders, so place your own single-end FASTQ files as ``FASTQ/Ecoli/WT/WT_ip1.fastq.gz``, ``WT_ip2.fastq.gz``, ``WT_input1.fastq.gz`` and ``WT_input2.fastq.gz`` and likewise below ``FASTQ/Ecoli/KO``, or change "SAMPLES" (and "COMPARABLE" of "PEAKS") to the names of your files. Genome and annotation are the same as in the other tutorials.

"BLACKLIST" expects a BED file with regions to exclude from the analysis. For human, mouse and some other model organisms such lists are published, use the one of your assembly and make sure it uses the chromosome names of your reference. There is no such list for *E. coli*. To have a file that shows how the key works, we simply write the rRNA genes of the annotation to a BED file. If you do not need a blacklist, remove the key from the config.

.. code-block:: bash

    zcat GENOMES/Ecoli/ecoli.gtf.gz | awk -F'\t' -v OFS='\t' '$3 == "gene" && /gene_biotype "rRNA"/ {print $1, $4-1, $5}' > GENOMES/Ecoli/blacklist.bed

The config file for this run looks as follows:

.. literalinclude:: ../../configs/tutorial_chipseq.json
    :language: json

"SETTINGS" lists IPs and inputs as samples of their condition. "GROUPS" tells **MONSDA** which IPs are replicates of each other ("WT" and "KO"); the inputs get a label of their own, which is not used any further. In "PEAKS" the "COMPARABLE" key assigns its input to every IP. Samples that are listed there as a value are controls: they are filtered and are part of the QC, but no peaks are called for them and they are not counted in "DE".

In "PEAKS", "BLACKLIST", "IDR" and "CHIPQC" are set at the top level of the step. All other settings are options of the tool and are set for each condition:

    - FINDPEAKS: options of ``macs3 callpeak``. The genome size of *E. coli* is set with ``-g``. ``--nomodel --extsize 200`` sets the fragment size instead of letting MACS estimate it: on a genome this small MACS often finds too few paired peaks to build its model and stops. ``-p 1e-3`` is a relaxed threshold, which is what the IDR analysis expects, see below.
    - FILTER: options of ``samtools view`` that select the reads to keep, here a mapping quality of at least 30 and no unmapped, secondary, QC-failed or duplicate-flagged reads. Duplicates are removed by picard in the DEDUP step, not by this filter.
    - CONSENSUS: a consensus peak has to be found in at least 2 replicates of one group.
    - IDR, CORRPLOT, CROSSCORR, PRESEQ: further options for *idr*, *plotCorrelation*, *run_spp.R* and *preseq*, left empty here.
    - FINGERPRINT, PROFILE, CORRELATION: options for the deepTools calls. The values account for the small genome: *plotFingerprint* samples 9000 instead of 500000 bins, the read count correlation is calculated in bins of 500 nt instead of 10 kb and the profile shows 500 nt up- and downstream of the genes.
    - ANNOTATE: options of the *HOMER* script ``annotatePeaks.pl``.
    - MULTI: options of *MultiQC*, here a title for the report.

In "DE", ``"COUNTON": "peaks"`` switches from counting on genes to counting on the consensus peaks of the "PEAKS" step, and "PEAKTOOL" names the peak caller. With only one of *macs2*/*macs3* in the config, as here, "PEAKTOOL" can be left out. "COMPARABLE" defines one comparison of the groups "WT" and "KO".

"VERSION" has to be the version of your installation (``monsda --version``), so copy the config and change the key before starting the run with 8 cores

.. code-block:: bash

    cp ${CONDA_PREFIX}/share/MONSDA/configs/tutorial_chipseq.json tutorial_chipseq.json
    monsda -j 8 -c tutorial_chipseq.json --directory ${PWD}

This will generate the "GENOMES/Ecoli/INDICES" and "MAPPED" directories as in the other tutorials and a "PEAKS/bwa-picard/macs3" directory. It contains the filtered BAM files in "FILTERED", the peak files of every IP below "Ecoli/WT" and "Ecoli/KO", the consensus peak set in "CONSENSUS" and the *idr* results of the two replicate pairs in "IDR". "peak_summary.tsv" in the same directory lists for every IP the control it was called with, the fragments of both as MACS counts them (reads for single-end data, read pairs for paired-end data) and the number of peaks. The QC files are written to "QC/PEAKS/bwa-picard/macs3", the report to "QC/Multi/PEAKS/bwa-picard/macs3/multiqc_report.html" and the results of the differential analysis to "DE/bwa-picard/deseq2_DE" and "DE/bwa-picard/edger_DE". All files are listed in :ref:`chipseq-peaks`, which also explains how to read the QC values.

A few things to keep in mind when you adapt this config to your data:

    - A relaxed threshold in FINDPEAKS gives peak lists that contain noise. That is intended for *idr*, but the consensus set and with it the DE analysis are built from the same lists. The CONSENSUS filter removes peaks that are found in one replicate only; if you do not need IDR, use a more stringent threshold (e.g. ``-q 0.05``) instead.
    - "DE" needs at least two IP samples in every group. With one IP sample per group **MONSDA** warns at startup and still runs, and the DE scripts stop in R after "PEAKS" and the counting have run. DE without replicates is not recommended: the script for data without replicates is a workaround, its p-values and FDR are not valid statistics, see :ref:`de-without-replicates`.
    - For broad marks add ``--broad`` to FINDPEAKS. IDR is of limited use for broad peaks.
    - For paired-end data set "SEQUENCING" to "paired" and name the files ``<sample>_R1.fastq.gz`` and ``<sample>_R2.fastq.gz``. "PEAKS" and "DE" follow the layout of the samples, see :ref:`chipseq-peaks`. MACS then takes the fragments from the read pairs, remove ``--nomodel --extsize 200`` from FINDPEAKS.
    - If the config holds more than one experiment, for example several targets with shared inputs or samples of two genomes, give each experiment its own analysis set with the key "SET" in "SETTINGS". Every set gets its own consensus peaks, IDR, QC report and DE. ``configs/tutorial_chipseq_sets.json`` is a complete example, see :ref:`config-sets`.
    - Adapt ``-g`` in FINDPEAKS and the deepTools options to the size of your genome. For a large genome FINGERPRINT, PROFILE and CORRELATION can stay empty.
