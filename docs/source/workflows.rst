.. _WFoverview:


Available Workflows
===================

FETCH -> Download from SRA

BASECALL -> Call bases from FAST5 or POD5

DEMUX -> Demultiplex pooled Illumina data (BCL run folder, FASTQ or unaligned BAM)

QC -> Quality Control of FASTQ/BAM files

TRIMMING -> Trim adaptor remnants

MAPPING -> Map reads to reference

DEDUP -> Deduplicate reads

COUNTING -> Count or quantify reads

TRACKS -> Generates trackdb.txt and BIGWIG files

PEAKS -> Call peaks for ChIP, RIP, CLIP and other

DE -> Differential Expression Analysis

DEU -> Differential Exon Usage Analysis

DAS -> Differential Alternative Splicing Analysis

DTU -> Differential Transcript Usage Analysis

CIRCS -> Circular RNA identification

FUSIONS -> Fusion gene detection

DAP -> Differential abundance of proteins and phosphosites from quantified mass spectrometry tables


PREPROCESSING
=============

FETCH
#####

Downloads files from SRA/ENA. Both tools write ``FASTQ/<condition>/<sample>_R1.fastq.gz`` and ``_R2`` (paired) or ``<sample>.fastq.gz`` (single), so downstream steps do not depend on the choice. *kingfisher* tries ENA and AWS mirrors that ship FASTQ directly and only falls back to ``prefetch``, which was about 10 times faster than the ``sra`` route for a 7.2 million read pair run (run SRR390728, 1.5 vs 15.7 minutes, one test run, so treat it as indicative). Use ``DOWNLOAD`` under OPTIONS to pass extra ``kingfisher get`` flags, e.g. ``-m aws-http prefetch`` to choose the download methods (default ``-m ena-ftp aws-http prefetch``).

.. table:: 
  :widths: 10, 40, 10, 10, 10, 10, 10
  :class: tight-table

  +-----------------------+-----------------------------------------------------------------------------------+------------+--------------+--------------------------------------------------------------+-------------------+--------+
  | TOOL                  | DESCRIPTION                                                                       | ENV        | BIN          | LINK                                                         | INPUT             | OUTPUT |
  +=======================+===================================================================================+============+==============+==============================================================+===================+========+
  | SRAtools fasterq-dump | The fasterq-dump tool extracts data in FASTQ- or FASTA-format from SRA-accessions | sra        | fasterq-dump | `sra <https://github.com/ncbi/sra-tools>`_                   | SRA accession     | FASTQ  |
  +-----------------------+-----------------------------------------------------------------------------------+------------+--------------+--------------------------------------------------------------+-------------------+--------+
  | kingfisher            | Downloads FASTQ from ENA/AWS mirrors with fallback to NCBI prefetch               | kingfisher | kingfisher   | `kingfisher <https://github.com/wwood/kingfisher-download>`_ | SRA/ENA accession | FASTQ  |
  +-----------------------+-----------------------------------------------------------------------------------+------------+--------------+--------------------------------------------------------------+-------------------+--------+


BASECALL
########

Creates FASTQ files from ONT FAST5, Guppy needs to be installed locally

.. table:: 
  :widths: 10, 40, 10, 10, 10, 10, 10
  :class: tight-table

  +--------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+--------+--------------------+-----------------------------------------------------------------------+-------+--------+
  | TOOL   | DESCRIPTION                                                                                                                                                                                                                                                               | ENV    | BIN                | LINK                                                                  | INPUT | OUTPUT |
  +========+===========================================================================================================================================================================================================================================================================+========+====================+=======================================================================+=======+========+
  | Guppy  | Data processing toolkit that contains Oxford Nanopore’s basecalling algorithms, and several bioinformatic post-processing features, such as barcoding/demultiplexing, adapter trimming, and alignment. Needs to be installed locally as no **conda** version is available | guppy  | $PATH_TO_LOCAL_BIN | `guppy <https://nanoporetech.com/nanopore-sequencing-data-analysis>`_ | FAST5 | FASTQ  |
  +--------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+--------+--------------------+-----------------------------------------------------------------------+-------+--------+
  | Dorado | Dorado is a high-performance, easy-to-use, open source basecaller for Oxford Nanopore reads. Needs to be installed locally as no **conda** version is available                                                                                                           | dorado | $PATH_TO_LOCAL_BIN | `dorado <https://github.com/nanoporetech/dorado>`_                    | POD5  | FASTQ  |
  +--------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+--------+--------------------+-----------------------------------------------------------------------+-------+--------+
  

One basecalling job is generated per biological sample, and every raw signal file that
belongs to that sample is a tracked input. The selected caller decides the input format:
Guppy reads ``.fast5``, Dorado reads ``.pod5``. Files of the other format are ignored,
they are never mixed into a sample.

A sample named ``S1`` in condition ``Test`` owns its raw signal through exactly one of
three sources below ``RAW/Test``:

* the single file ``S1.fast5`` (``S1.pod5`` for Dorado)
* the directory ``S1/``, scanned recursively for files with the caller's extension
* the explicit list ``S1.fast5.list`` (``S1.pod5.list``), one path per line, relative to
  ``RAW/Test``, for loose files that live outside a per-sample directory

.. code-block:: text

    RAW/Test/S1.fast5                          # single file, Guppy
    RAW/Test/S10.pod5                          # single file, Dorado
    RAW/Test/S2/run_1.fast5                    # recursive directory, Guppy
    RAW/Test/S2/sub/run_1.fast5
    RAW/Test/S3.fast5.list                     # explicit list, Guppy
    RAW/Test/loose/loose_a.fast5
    RAW/Test/loose/loose_b.fast5

with ``S3.fast5.list`` holding

.. code-block:: text

    loose/loose_a.fast5
    loose/loose_b.fast5

Exactly one source per sample is allowed. MONSDA stops with an actionable error when a
sample has no source, when more than one source exists, when a listed path is absolute,
leaves the condition directory, is missing, is not a regular file, has the wrong
extension or is empty, when a list repeats an entry, and when one raw file would be
claimed by two samples. Matching is exact: ``S1`` never picks up ``S10.fast5`` or
``S1_extra.fast5``.

.. note::

    Configurations written for the previous prefix-glob behaviour keep working as long as
    each sample has a file named ``<id>.fast5``/``<id>.pod5`` directly below its condition
    directory. A sample whose raw files were only reachable through a name prefix, for
    example ``S1_run1.fast5`` next to a configured sample ``S1``, now has to be described
    by a per-sample directory or an explicit ``.list`` file.

DEMUX
#####

Demultiplexes pooled sequencing data into one FASTQ pair (or file) per sample. DEMUX runs as first stage, before any other step, and can not be combined with FETCH or BASECALL in the same config. Samples are listed in ``SETTINGS`` exactly as if they were already demultiplexed (condition tree, ``SAMPLES``, ``SEQUENCING``); the ``DEMUX`` section only says which pool of reads holds which sample and with which barcode. Downstream steps then find ``FASTQ/<condition>/<sample>_R1.fastq.gz`` and ``_R2`` (paired) or ``<sample>.fastq.gz`` (single) like for any other FASTQ source. A finished demultiplexing is not repeated: when all expected FASTQ files exist, MONSDA skips the step for both Snakemake and Nextflow, also when the raw pool (``INPUT``) has been archived or deleted in the meantime. The flip side: once a demux is finished, a changed barcode or pool only takes effect after the demultiplexed FASTQ files of the affected samples have been deleted.

.. note::

    DEMUX runs with conda only in this version (``--use-conda`` for Snakemake, ``-with-conda`` for Nextflow). Apptainer recipes for fqtk and fastq-multx are in ``containers/apptainer/``, but no images are built or published yet, and the user supplied bcl-convert and bcl2fastq binaries are not visible inside containers.

.. table:: 
  :widths: 10, 40, 10, 10, 10, 10, 10
  :class: tight-table

  +-------------+---------------------------------------------------------------------------------------------------------------------+------------+-------------+---------------------------------------------------------------------------------------------------------------+----------------+--------+
  | TOOL        | DESCRIPTION                                                                                                         | ENV        | BIN         | LINK                                                                                                          | INPUT          | OUTPUT |
  +=============+=====================================================================================================================+============+=============+===============================================================================================================+================+========+
  | fqtk        | Fast demultiplexer for FASTQ and unaligned BAM, any read structure (index reads, inline barcodes, UMIs)             | fqtk       | fqtk        | `fqtk <https://github.com/fulcrumgenomics/fqtk>`_                                                             | FASTQ/BAM      | FASTQ  |
  +-------------+---------------------------------------------------------------------------------------------------------------------+------------+-------------+---------------------------------------------------------------------------------------------------------------+----------------+--------+
  | fastq-multx | Demultiplexes FASTQ by whole index reads or a leading inline R1 barcode, with a two-pass rescue for inline barcodes | multx      | fastq-multx | `fastq-multx <https://github.com/brwnj/fastq-multx>`_                                                         | FASTQ/BAM      | FASTQ  |
  +-------------+---------------------------------------------------------------------------------------------------------------------+------------+-------------+---------------------------------------------------------------------------------------------------------------+----------------+--------+
  | bcl-convert | Illumina BCL to FASTQ conversion and demultiplexing, proprietary, binary supplied by the user                       | bclconvert | bcl-convert | `bcl-convert <https://support.illumina.com/sequencing/sequencing_software/bcl-convert.html>`_                 | BCL run folder | FASTQ  |
  +-------------+---------------------------------------------------------------------------------------------------------------------+------------+-------------+---------------------------------------------------------------------------------------------------------------+----------------+--------+
  | bcl2fastq   | Legacy Illumina BCL to FASTQ conversion and demultiplexing, proprietary, binary supplied by the user                | bcl2fastq  | bcl2fastq   | `bcl2fastq <https://support.illumina.com/sequencing/sequencing_software/bcl2fastq-conversion-software.html>`_ | BCL run folder | FASTQ  |
  +-------------+---------------------------------------------------------------------------------------------------------------------+------------+-------------+---------------------------------------------------------------------------------------------------------------+----------------+--------+

The tool is chosen per pool (``TOOL``, optional when ``TOOLS`` lists a single tool), so one config can demultiplex a run folder with bcl-convert and a FASTQ pool with fqtk. MONSDA generates one sub-workflow per tool.

.. code-block:: json

    "DEMUX": {
      "TOOLS": {"fqtk": "fqtk"},
      "POOLS": {
        "lane1": {
          "TOOL": "fqtk",
          "INPUT": ["RAW/lane1_R1.fastq.gz", "RAW/lane1_R2.fastq.gz", "RAW/lane1_I1.fastq.gz"],
          "READ_STRUCTURE": "+T +T 8B",
          "BARCODES": {"WT_1": "ACGTACGT", "WT_2": "TTGACCAA", "KO_1": "GGCATTCA"},
          "OPTIONS": {"MISMATCHES": "auto", "EXTRA": ""}
        }
      }
    }

See ``configs/tutorial_demux.json`` for a complete config.

Pool keys
---------

* ``TOOL``: one of ``fqtk``, ``multx``, ``bclconvert``, ``bcl2fastq`` (must be listed in ``TOOLS``).
* ``INPUT``: a list of FASTQ files (reads and index reads), a single unaligned ``.bam``, or an Illumina run folder directory (bcl-convert, bcl2fastq). The tools check the input type: BCL tools need a run folder, fqtk and multx need FASTQ or BAM.
* ``READ_STRUCTURE``: space separated, one entry per input FASTQ. For a run folder, one entry per read of ``RunInfo.xml`` in that order; it may then be left out and is derived from the barcode lengths.
* ``BARCODES``: ``{"sample": "barcode"}`` or the path of a TSV file with ``sample<TAB>barcode`` per line (a header starting with ``sample`` is skipped). Barcodes may also come from the samplesheet, see below.
* ``LANES``: run folder pools only, lane numbers separated by commas, empty for all lanes. On a FASTQ or BAM pool it is ignored with a warning.
* ``OPTIONS``: ``MISMATCHES`` (``"auto"`` or a non-negative integer, at most 2 for bcl-convert and bcl2fastq) and ``EXTRA`` (string appended to the tool call).

Pool names may only contain letters, digits, ``.``, ``_`` and ``-`` and must not start with ``.`` or ``-``. A sample belongs to exactly one pool. Samples of ``SETTINGS`` that are in no pool and have no FASTQ file yet are listed in a warning before the demux starts, usually they lack a barcode.

Sample names are resolved against ``SETTINGS``: a plain name works when it is unique across the condition tree, otherwise use the full ``condition/path/sample`` key. A name that is not found or ambiguous stops MONSDA with an error before any job runs, as does a pool whose pairedness does not match the ``SEQUENCING`` of the condition of its samples.

Read structures
---------------

The syntax is that of fqtk: a read structure is a series of ``<length><operation>`` pairs, the last length may be ``+`` for "the rest of the read". Operations are ``T`` template (the reads kept), ``B`` sample barcode, ``M`` molecular barcode (UMI), ``S`` skip and ``C`` cellular barcode. There is one read structure per input FASTQ, e.g. ``+T +T 8B`` for R1, R2 and an 8 nt index read, or ``8B+T`` for an inline barcode at the start of R1. One or two ``T`` reads decide single-end or paired-end output.

Barcodes
--------

The barcode of a sample is the list of its barcode segments in read order joined by ``-``, uppercase, e.g. ``ACGTACGT`` for a single index or ``ACGTACGT-TTGACCAA`` for i7-i5. fqtk gets the segments concatenated without separator. Lowercase letters and surrounding whitespace are normalised; a barcode with other letters than ``A``, ``C``, ``G``, ``T``, ``N`` or whose segment lengths do not match the ``B`` segments of ``READ_STRUCTURE`` stops MONSDA with an error naming the pool and the sample (and the expected lengths). Two samples of a pool may not share a barcode.

Enter i5 as the sequencer reads it, i.e. as it appears in the index read 2 FASTQ: fqtk and fastq-multx compare the barcode with the bases of the index read as they are, and bcl2fastq does the same with ``index2``. On instruments that read i5 in the reverse complement workflow this is the reverse complement of the forward strand sequence on the kit sheet. Depending on its version and the run, bcl-convert may handle the i5 orientation itself, check its documentation. If every sample of a pool comes out empty, try the reverse complement of i5.

Barcodes can also be given in the samplesheet (``--samplesheet``), see :ref:`config-samplesheet-demux`, and may be mixed with the config. A sample listed in both with different barcodes is an error.

Mismatches
----------

``MISMATCHES: "auto"`` (default) follows the rule of the VBCF facility pipeline: 0 mismatches if every barcode segment is shorter than 7 nt, 2 if every segment is longer than 10 nt, otherwise 1. An integer overrides it.

.. note::

    fastq-multx ``-m`` counts mismatches over the union of both index reads, a dual index is therefore stricter with multx than with bcl-convert, bcl2fastq and fqtk, which apply the allowed mismatches to each index separately.

Inputs
------

* **FASTQ**: all tools; list the read files and index files in the order of the read structures.
* **Unaligned BAM** (facility BAM): fqtk and multx convert it with ``samtools fastq`` inside the same job, the index read is taken from the ``BC`` tag. Reading the index from the BC tag is still to be confirmed on a real facility BAM.
* **Run folder**: bcl-convert and bcl2fastq read the BCL files directly. MONSDA writes the sample sheet for the pool (``SubSnakes/`` or ``SubFlows/``, ``PreDEMUX_<pool>_SampleSheet.csv``) and names the samples ``S1`` to ``Sn`` for the tool, so sample names never reach the tool. Barcodes inline in a non-index read are not supported yet for BCL tools. In a hand-written ``READ_STRUCTURE`` each index read holds at most one ``B`` segment and no ``T`` segment, and the first barcode segment has to be in the first index read (i7): the sheet takes the segments in order as ``Index`` and ``Index2``, a barcode in index read 2 only is rejected.
* multx accepts only whole index reads (``<n>B`` reads) or a leading inline barcode of R1 (``<n>B+T``); inline barcodes are demultiplexed in two passes, the second one retries the unmatched reads after trimming their first base, which rescues barcodes shifted by one base. Everything else needs fqtk.

Outputs
-------

Besides the sample FASTQ files, side outputs go to ``DEMUX/<pool>/`` (unmatched or undetermined reads, metrics, the barcode files fqtk and fastq-multx read) and logs to ``LOGS/DEMUX/<pool>/<tool>.log``. The BCL sample sheets are written next to the generated workflows, see Inputs. A single sample without reads gets an empty gzip FASTQ and a WARNING in the log naming the sample, so later steps find their input. A pool in which no sample gets reads fails, usually a sign for wrong barcodes (i5 orientation), a wrong BC tag or a wrong ``READ_STRUCTURE``.

Not yet supported
-----------------

Chaining several tools within one pool (e.g. BCL split by index, then inline split), AVITI and 10x data, UMI handling in read headers, MultiQC sections for fqtk and multx, and the Configurator. The old ``scripts/Preprocessing/multx_standalone.smk`` is left untouched.

QUALITY CONTROL I
##################

This workflow step can be run as preprocessing step if none of the processing workflows is defined in the config.json.

.. table:: 
  :widths: 10, 40, 10, 10, 10, 10, 10
  :class: tight-table

  +---------------------------+--------------------------------------------------------------------+--------+--------+------------------------------------------------------------------------+-----------+--------------+
  | TOOL                      | DESCRIPTION                                                        | ENV    | BIN    | LINK                                                                   | INPUT     | OUTPUT       |
  +===========================+====================================================================+========+========+========================================================================+===========+==============+
  | FASTQC (includes MULTIQC) | A quality control tool for high throughput sequence data.          | fastqc | fastqc | `fastqc <https://www.bioinformatics.babraham.ac.uk/projects/fastqc/>`_ | FASTQ/BAM | ZIP/HTML     |
  +---------------------------+--------------------------------------------------------------------+--------+--------+------------------------------------------------------------------------+-----------+--------------+
  | RustQC (includes MULTIQC) | High-performance RNA-seq QC suite with MultiQC-compatible outputs. | rustqc | rustqc | `rustqc <https://github.com/seqeralabs/RustQC>`_                       | BAM       | TEXT/TSV/LOG |
  +---------------------------+--------------------------------------------------------------------+--------+--------+------------------------------------------------------------------------+-----------+--------------+
  

PROCESSING
==========

QUALITY CONTROL II
###################

If any of the below listed processing steps is defined in the config.json, quality control will run for all generated output files if enabled. 

.. table:: 
  :widths: 10, 40, 10, 10, 10, 10, 10
  :class: tight-table

  +---------------------------+--------------------------------------------------------------------+--------+--------+------------------------------------------------------------------------+-----------+--------------+
  | TOOL                      | DESCRIPTION                                                        | ENV    | BIN    | LINK                                                                   | INPUT     | OUTPUT       |
  +===========================+====================================================================+========+========+========================================================================+===========+==============+
  | FASTQC (includes MULTIQC) | A quality control tool for high throughput sequence data.          | fastqc | fastqc | `fastqc <https://www.bioinformatics.babraham.ac.uk/projects/fastqc/>`_ | FASTQ/BAM | ZIP/HTML     |
  +---------------------------+--------------------------------------------------------------------+--------+--------+------------------------------------------------------------------------+-----------+--------------+
  | RustQC (includes MULTIQC) | High-performance RNA-seq QC suite with MultiQC-compatible outputs. | rustqc | rustqc | `rustqc <https://github.com/seqeralabs/RustQC>`_                       | BAM       | TEXT/TSV/LOG |
  +---------------------------+--------------------------------------------------------------------+--------+--------+------------------------------------------------------------------------+-----------+--------------+

RustQC runs on mapped BAM files and includes a strandedness guard: after the
RustQC command finishes, the inferred strand assignment from its
``infer_experiment`` report is compared against the ``SEQUENCING`` setting
(``paired,fr``, ``paired,rf`` or ``single,fr``/``single,rf``) configured for
the sample. A confident mismatch aborts the QC job with an error instead of
silently accepting a conflicting configuration. No extra config switch is
needed when RustQC is selected. ``fr`` means forward, ``rf`` means reverse,
and omitting either strand suffix means unstranded.

The check requires at least 50% of reads to have a strand assignment. Among
assigned reads, at least 80% forward or reverse support identifies that strand;
40--60% forward support identifies an unstranded library. Intermediate ratios
or insufficient assignments produce a warning (``NOT validated``), not a
mismatch. These are fraction-based heuristics, not a statistical confidence
test or a minimum-read-count check. Missing or malformed inference reports
fail the task rather than silently bypassing validation.

The verdict is written to ``strandedness_check.json`` inside the RustQC output
directory. On failure, Snakemake may remove failed outputs; the error remains
in ``LOGS/<combo>/<sample>/QC/rustqc/``. Nextflow retains the error and verdict
in the failed task's work directory. MONSDA exits nonzero and does not proceed
to subsequent analysis workflows. Already-running independent tasks may have
produced outputs before the QC failure is detected; this is not a pre-mapping
check. Verify the library protocol and annotation, correct ``SEQUENCING`` if
needed, and regenerate the workflows before resuming.


Trimming
########

Trims adaptor left-overs from fastq files

.. table:: 
  :widths: 10, 40, 10, 10, 10, 10, 10
  :class: tight-table

  +-------------+-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+------------+-------------+-------------------------------------------------------------------------------------------------------+-------+---------------+
  | TOOL        | DESCRIPTION                                                                                                                                                                                                             | ENV        | BIN         | LINK                                                                                                  | INPUT | OUTPUT        |
  +=============+=========================================================================================================================================================================================================================+============+=============+=======================================================================================================+=======+===============+
  | trim_galore | A wrapper tool around Cutadapt and FastQC to consistently apply quality and adapter trimming to FastQ files, with some extra functionality for MspI-digested RRBS-type (Reduced Representation Bisufite-Seq) libraries. | trimgalore | trim_galore | `trimgalore <https://www.bioinformatics.babraham.ac.uk/projects/trim_galore/>`_                       | FASTQ | TRIMMED_FASTQ |
  +-------------+-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+------------+-------------+-------------------------------------------------------------------------------------------------------+-------+---------------+
  | cutadapt    | Cutadapt finds and removes adapter sequences, primers, poly-A tails and other types of unwanted sequence from your high-throughput sequencing reads.                                                                    | cutadapt   | cutadapt    | `cutadapt <https://cutadapt.readthedocs.io/en/stable/>`_                                              | FASTQ | TRIMMED_FASTQ |
  +-------------+-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+------------+-------------+-------------------------------------------------------------------------------------------------------+-------+---------------+
  | bbduk       | “Duk” stands for Decontamination Using Kmers. BBDuk was developed to combine most common data-quality-related trimming, filtering, and masking operations into a single high-performance tool.                          | bbduk      | bbduk       | `bbduk <https://jgi.doe.gov/data-and-tools/software-tools/bbtools/bb-tools-user-guide/bbduk-guide/>`_ | FASTQ | TRIMMED_FASTQ |
  +-------------+-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+------------+-------------+-------------------------------------------------------------------------------------------------------+-------+---------------+
  | fastp       | A tool designed to provide fast all-in-one preprocessing for FastQ files. This tool is developed in C++ with multithreading supported to afford high performance.                                                       | fastp      | fastp       | `fastp <https://github.com/OpenGene/fastp>`_                                                          | FASTQ | TRIMMED_FASTQ |
  +-------------+-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+------------+-------------+-------------------------------------------------------------------------------------------------------+-------+---------------+


Mapping
#######

Maps sequences to reference genomes or transcriptomes

.. table:: 
  :widths: 10, 40, 10, 10, 10, 10, 10
  :class: tight-table

  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+
  | TOOL                  | DESCRIPTION                                                                                                                                                                                        | ENV                                   | BIN        | LINK                                                                         | INPUT               | OUTPUT     |
  +=======================+====================================================================================================================================================================================================+=======================================+============+==============================================================================+=====================+============+
  | HISAT2                | HISAT2 is a fast and sensitive alignment program                                                                                                                                                   | hisat2                                | hisat2     | `hisat2 <http://daehwankimlab.github.io/hisat2/manual/>`_                    | FASTQ/TRIMMED_FASTQ | SAM.gz/BAM |
  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+
  | STAR                  | Spliced Transcripts Alignment to a Reference                                                                                                                                                       | star                                  | STAR       | `star <https://github.com/alexdobin/STAR>`_                                  | FASTQ/TRIMMED_FASTQ | SAM.gz/BAM |
  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+
  | rustar                | Pure-Rust reimplementation of STAR, drop-in replacement with STAR-compatible CLI and index                                                                                                         | rustar                                | rustar     | `rustar-aligner <https://github.com/scverse/rustar-aligner>`_                | FASTQ/TRIMMED_FASTQ | SAM.gz/BAM |
  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+
  | STARsolo              | STARsolo: mapping, demultiplexing and quantification for single cell RNA-seq                                                                                                                       | star                                  | STAR       | `STARsolo <https://github.com/alexdobin/STAR/blob/master/docs/STARsolo.md>`_ | FASTQ/TRIMMED_FASTQ | SAM.gz/BAM |
  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+
  | Segemehl2|3           | Segemehl is a software to map short sequencer reads to reference genomes.                                                                                                                          | segemehl2/segemehl3                   | segemehl.x | `segemehl <https://www.bioinf.uni-leipzig.de/Software/segemehl/>`_           | FASTQ/TRIMMED_FASTQ | SAM.gz/BAM |
  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+
  | Segemehl2|3 bisulfite | Bisulfite mapping mode of segemehl, needs the protocol flag -F 1 (Lister, directional) or -F 2 (Cokus, non-directional) in INDEX and MAP                                                           | segemehl2bisulfite/segemehl3bisulfite | segemehl.x | `segemehl <https://www.bioinf.uni-leipzig.de/Software/segemehl/>`_           | FASTQ/TRIMMED_FASTQ | SAM.gz/BAM |
  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+
  | BWA                   | BWA is a software package for mapping low-divergent sequences against a large reference genome                                                                                                     | bwa                                   | bwa mem    | `bwa <http://bio-bwa.sourceforge.net/>`_                                     | FASTQ/TRIMMED_FASTQ | SAM.gz/BAM |
  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+
  | BWA2                  | BWA is a software package for mapping low-divergent sequences against a large reference genome                                                                                                     | bwa2                                  | bwa2-mem   | `bwa2 <https://github.com/bwa-mem2/bwa-mem2>`_                               | FASTQ/TRIMMED_FASTQ | SAM.gz/BAM |
  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+
  | Bowtie2               | Bowtie2 is a fast and memory-efficient tool for aligning short reads to reference sequences. No native stranded-protocol flag, so per-step SEQUENCING strandedness is not forwarded to it.         | bowtie2                               | bowtie2    | `bowtie2 <http://bowtie-bio.sourceforge.net/bowtie2/index.shtml>`_           | FASTQ/TRIMMED_FASTQ | SAM.gz/BAM |
  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+
  | BWA-Meth              | BWA-meth, Fast and accurante alignment of BS-Seq reads.                                                                                                                                            | bwameth                               | bwameth.py | `bwa-meth <https://github.com/brentp/bwa-meth>`_                             | FASTQ/TRIMMED_FASTQ | SAM.gz/BAM |
  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+
  | Minimap2              | Minimap2 is a versatile sequence alignment program that aligns DNA or mRNA sequences against a large reference database. Use ``-x map-ont``/``-x map-pb`` for long-read (Nanopore/PacBio) mapping. | minimap                               | minimap2   | `minimap <https://github.com/lh3/minimap2>`_                                 | FASTQ/TRIMMED_FASTQ | SAM.gz/BAM |
  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+
  | salmonalign           | Salmon selective-alignment used as a mapper (``salmon quant --writeMappings``). Reuses the salmon environment/container.                                                                           | salmonalign                           | salmon     | `salmon <https://salmon.readthedocs.io/en/latest/salmon.html>`_              | FASTQ/TRIMMED_FASTQ | SAM.gz/BAM |
  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+
  | rammap                | Rust-accelerated long-read (Nanopore/PacBio) mapper (cargo-built, not on bioconda).                                                                                                                | rammap                                | rammap     | `rammap <https://github.com/jwanglab/rammap>`_                               | FASTQ/TRIMMED_FASTQ | SAM.gz/BAM |
  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+
  | piscem                | Fast single-cell/bulk mapper producing a RAD file for downstream alevin-fry quantification (single-cell only).                                                                                     | piscem                                | piscem     | `piscem <https://github.com/COMBINE-lab/piscem>`_                            | FASTQ/TRIMMED_FASTQ | RAD        |
  +-----------------------+----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+---------------------------------------+------------+------------------------------------------------------------------------------+---------------------+------------+


DEDUP
#####

Deduplicate reads by UMI or based on mapping position and CIGAR string

.. table:: 
  :widths: 10, 40, 10, 10, 10, 10, 10
  :class: tight-table

  +---------------+----------------------------------------------------------------------------------------------------------------------------------------------------+-----------+------------+----------------------------------------------------------------------------------------------------+----------------------+------------+
  | TOOL          | DESCRIPTION                                                                                                                                        | ENV       | BIN        | LINK                                                                                               | INPUT                | OUTPUT     |
  +===============+====================================================================================================================================================+===========+============+====================================================================================================+======================+============+
  | UMI-tools     | UMI-tools contains tools for dealing with Unique Molecular Identifiers (UMIs)/Random Molecular Tags (RMTs) and single cell RNA-Seq cell barcodes.  | umitools  | umi_tools  | `umitools <https://umi-tools.readthedocs.io/en/latest/>`_                                          | FASTQ/TRIMMED_FASTQ  | FASTQ/BAM  |
  +---------------+----------------------------------------------------------------------------------------------------------------------------------------------------+-----------+------------+----------------------------------------------------------------------------------------------------+----------------------+------------+
  | fgumi         | High-performance tools for UMI-tagged sequencing data including UMI extraction and UMI-aware deduplication.                                        | fgumi     | fgumi      | `fgumi <https://github.com/fulcrumgenomics/fgumi>`_                                                | FASTQ/TRIMMED_FASTQ  | FASTQ/BAM  |
  +---------------+----------------------------------------------------------------------------------------------------------------------------------------------------+-----------+------------+----------------------------------------------------------------------------------------------------+----------------------+------------+
  | Picard tools  | A better duplication marking algorithm that handles all cases including clipped and gapped alignments.                                             | picard    | picard     | `picard <https://gatk.broadinstitute.org/hc/en-us/articles/360037052812-MarkDuplicates-Picard->`_  | BAM                  | BAM        |
  +---------------+----------------------------------------------------------------------------------------------------------------------------------------------------+-----------+------------+----------------------------------------------------------------------------------------------------+----------------------+------------+


POSTPROCESSING
==============

Read-Counting and Quantification
################################

Count (unique) mapped reads and how often they map to defined features

.. table:: 
  :widths: 10, 40, 10, 10, 10, 10, 10
  :class: tight-table

  +---------------+-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+------------+---------------+-----------------------------------------------------------------+-------------------------+--------+
  | TOOL          | DESCRIPTION                                                                                                                                                                                         | ENV        | BIN           | LINK                                                            | INPUT                   | OUTPUT |
  +===============+=====================================================================================================================================================================================================+============+===============+=================================================================+=========================+========+
  | FeatureCounts | A software program developed for counting reads to genomic features such as genes, exons, promoters and genomic bins                                                                                | countreads | featureCounts | `featurecounts <http://subread.sourceforge.net/>`_              | BAM/FASTQ               | TEXT   |
  +---------------+-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+------------+---------------+-----------------------------------------------------------------+-------------------------+--------+
  | Salmon        | Salmon is a tool for wicked-fast transcript quantification from RNA-seq data. Also supports quantification directly from an alignment BAM via the ``BAM`` option (``transcriptome`` or ``genome``). | salmon     | salmon        | `salmon <https://salmon.readthedocs.io/en/latest/salmon.html>`_ | FASTQ/TRIMMED_FASTQ/BAM | TEXT   |
  +---------------+-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+------------+---------------+-----------------------------------------------------------------+-------------------------+--------+
  | Kallisto      | Kallisto is a program for quantifying abundances of transcripts from bulk and single-cell RNA-Seq data, or more generally of target sequences using high-throughput sequencing reads.               | kallisto   | kallisto      | `kallisto <https://pachterlab.github.io/kallisto/manual>`_      | FASTQ/TRIMMED_FASTQ     | TEXT   |
  +---------------+-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+------------+---------------+-----------------------------------------------------------------+-------------------------+--------+
  | oarfish       | Long-read (Nanopore/PacBio) transcript quantification from a transcriptome-aligned BAM.                                                                                                             | oarfish    | oarfish       | `oarfish <https://github.com/COMBINE-lab/oarfish>`_             | BAM                     | TEXT   |
  +---------------+-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+------------+---------------+-----------------------------------------------------------------+-------------------------+--------+
  | alevin-fry    | Single-cell quantification consuming a piscem RAD file to produce a count matrix.                                                                                                                   | alevinfry  | alevin-fry    | `alevin-fry <https://github.com/COMBINE-lab/alevin-fry>`_       | RAD                     | MATRIX |
  +---------------+-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+------------+---------------+-----------------------------------------------------------------+-------------------------+--------+
  | simpleaf      | Self-contained single-cell quantification wrapper (index + map + quant) around salmon/alevin-fry.                                                                                                   | simpleaf   | simpleaf      | `simpleaf <https://github.com/COMBINE-lab/simpleaf>`_           | FASTQ/TRIMMED_FASTQ     | MATRIX |
  +---------------+-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+------------+---------------+-----------------------------------------------------------------+-------------------------+--------+


Differential Analyses
#####################

Includes DE, DEU, DAS and DTU

.. table:: 
  :class: tight-table

  +---------+-----------------------------------+----------------+---------------+--------------+-------------------------------+--------------+----------------------------------------------------+---------------------------------------+---------------------------------------+-----------------+-----------------------------------------------------------------+-----+
  | Tool    | Analysis                          | Filtering      | Normalization | Distribution | Testing                       | Significance | Results Table                                      | further                               | SigTables                             | Clustering      | further                                                         | Rmd |
  +=========+===================================+================+===============+==============+===============================+==============+====================================================+=======================================+=======================================+=================+=================================================================+=====+
  | edgeR   | Differential Gene Expression      | filterByExpr() | TMM           | NB           | Fisher’s exact test           | pValue, LFC  | results, sorted-results                            | normalized                            | Sig, SigUP, SigDOWN                   | MDS-plot        | BCV, QLDisp, MD(per comparison)                                 | ✓   |
  +---------+-----------------------------------+----------------+---------------+--------------+-------------------------------+--------------+----------------------------------------------------+---------------------------------------+---------------------------------------+-----------------+-----------------------------------------------------------------+-----+
  | edgeR   | Differential Exon Usage           | filterByExpr() | TMM           | NB           | Fisher’s exact test           | pValue, LFC  | results                                            | normalized                            |                                       | MDS-plot        | BCV, QLDisp, MD(per comparison)                                 | ✓   |
  +---------+-----------------------------------+----------------+---------------+--------------+-------------------------------+--------------+----------------------------------------------------+---------------------------------------+---------------------------------------+-----------------+-----------------------------------------------------------------+-----+
  | edgeR   | Differential Alternative Splicing | filterByExpr() | TMM           | NB           | Simes, gene-level, exon-level | pValue, LFC  | results(diffSpliceExonTest, Simes-Test, Gene-Test) |                                       | Sig, SigUP, SigDOWN                   | MDS-plot        | BCV, QLDisp, MD(per comparison), topSpliceSimes-plots(per Gene) | ✓   |
  +---------+-----------------------------------+----------------+---------------+--------------+-------------------------------+--------------+----------------------------------------------------+---------------------------------------+---------------------------------------+-----------------+-----------------------------------------------------------------+-----+
  | DESeq2  | Differential Gene Expression      | RowSums >= 10  | RLE           | NB           | Wald test                     | pValue, LFC  | results                                            | rld, vsd, results(per comparison)     | Sig, SigUP, SigDOWN                   | PCA             | Heatmaps, MA(per comparison), VST-and-log2                      | ✓   |
  +---------+-----------------------------------+----------------+---------------+--------------+-------------------------------+--------------+----------------------------------------------------+---------------------------------------+---------------------------------------+-----------------+-----------------------------------------------------------------+-----+
  | DEXSeq  | Differential Exon Usage           | RowSums >= 10  | RLE           | Cox-Reid     | likelihood ratio test         |              |                                                    |                                       |                                       |                 |                                                                 |     |
  +---------+-----------------------------------+----------------+---------------+--------------+-------------------------------+--------------+----------------------------------------------------+---------------------------------------+---------------------------------------+-----------------+-----------------------------------------------------------------+-----+
  | DEXSeq  | Differential Transcript Usage     | dmFilter()     | RLE           | Cox-Reid     | likelihood ratio test         | pValue       | results                                            |                                       |                                       |                 |                                                                 | ✓   |
  +---------+-----------------------------------+----------------+---------------+--------------+-------------------------------+--------------+----------------------------------------------------+---------------------------------------+---------------------------------------+-----------------+-----------------------------------------------------------------+-----+
  | DIEGO   | Differential Alternative Splicing |                |               |              | Mann-Whitney U test           | pValue       | results                                            |                                       | Sig                                   | Dendrogram-plot |                                                                 | ✓   |
  +---------+-----------------------------------+----------------+---------------+--------------+-------------------------------+--------------+----------------------------------------------------+---------------------------------------+---------------------------------------+-----------------+-----------------------------------------------------------------+-----+
  | DRIMSeq | Differential Transcript Usage     | dmFilter()     |               | DM           |                               | pValue, LFC  | results(transcript, genes)                         | Proportions-table, genewise precision | Sig, SigUP, SigDOWN (transcipt, gene) |                 | FeatPerGene, precision, Pvalues (per comparison)                | ✓   |
  +---------+-----------------------------------+----------------+---------------+--------------+-------------------------------+--------------+----------------------------------------------------+---------------------------------------+---------------------------------------+-----------------+-----------------------------------------------------------------+-----+
  | SPIT    | Differential Transcript Usage     | IF-dominance   |               | KDE          | Mann-Whitney U                | pValue, LFC  | results(transcript, genes, ifs)                    | IF-table                              | Sig, SigUP, SigDOWN (transcipt, gene) |                 | PValues, Wasserstein (per comparison)                           | ✓   |
  +---------+-----------------------------------+----------------+---------------+--------------+-------------------------------+--------------+----------------------------------------------------+---------------------------------------+---------------------------------------+-----------------+-----------------------------------------------------------------+-----+

.. note::

  For DTU analyses, transcripts can optionally be pre-grouped with `terminus <https://github.com/COMBINE-lab/terminus>`_ to collapse transcripts that cannot be confidently distinguished. This is disabled by default and enabled per DTU tool via the ``TERMINUS`` option.

  DTU can be run on long-read data by setting the ``COUNTTOOL`` option of a DTU tool to ``oarfish`` (default ``salmon``), which quantifies directly from the mapped genome BAM instead of a salmon index/FASTQ quantification step. ``TERMINUS`` pre-grouping is only available when ``COUNTTOOL`` is ``salmon``.

  DE (DESeq2/edgeR) can also be run on long-read data via ``COUNTTOOL: oarfish`` (default ``featureCounts``): oarfish quantifies transcripts from the mapped genome BAM and transcript counts are aggregated to gene level into a featureCounts-compatible table, so the downstream DE steps are unchanged. Tool options are read from the ``QUANT`` option key for whichever ``COUNTTOOL`` is selected; a legacy ``COUNT`` key is still accepted as a fallback and ``QUANT`` wins on conflict.

  DEU (DEXSeq/edgeR) and DAS (DIEGO/edgeR) accept the same ``COUNTTOOL`` option for consistency; currently only the default ``featureCounts`` is supported.

  The model formula used for each DE contrast can be set with the ``DE`` option ``design=<formula>``, for example ``design=batch+condition`` (the leading ``~`` is optional and may be omitted, which avoids quoting issues when the option string is passed on unquoted). It may reference ``condition``, ``type`` and ``batch``, the three columns MONSDA fills from ``GROUPS``, ``TYPES`` and ``BATCHES``. The formula must contain a ``condition`` main effect, since that is the term the pairwise contrast is read off, and it must keep the intercept: both engines take the contrast from the treatment-contrast coefficient (``condition_<A>_vs_<B>`` in DESeq2, ``condition<A>`` in edgeR), which does not exist in a ``~ 0 + condition`` parameterisation. Without the option MONSDA keeps deriving the design per contrast as before, adding ``type`` and ``batch`` only where they vary inside the two groups being compared. In either case the design is reduced to the terms that are estimable for the contrast at hand: a term with only one level left in the subset, a term confounded with the rest of the design, or a term that would consume the last residual degree of freedom is dropped and warned about, so one degenerate contrast does not abort the others. An interaction such as ``design=condition*batch`` is accepted but warned about, since both engines then report the condition effect at the reference level of the interacting variable rather than an effect averaged over it. The design is logged per contrast, and the ``_ruv`` branch adds its ``W_1..W_k`` on top of whichever design was used.

  DE (DESeq2/edgeR) can make use of spike-ins with the ``DE`` option ``controlgenes=<file>`` (one control gene ID per line). The control genes are never tested themselves, they are removed from the count matrix before fitting. Setting the option does not replace the standard analysis, it adds two further readings of the same contrast, because spike-in size factors and RUVg answer different questions and must not be stacked on top of each other. Each contrast is therefore reported three times, distinguished by a suffix on the output files:

  * no suffix -- the standard analysis, unchanged: DESeq2 median of ratios resp. edgeR TMM over the endogenous genes, design as configured, spike-ins not involved beyond being dropped. Fold changes are per library, i.e. relative to total RNA.
  * ``_norm`` -- the spike-ins set the scale. Size factors are the median of ratios over the control genes (identical to DESeq2's ``estimateSizeFactors(controlGenes=)``, installed as offsets on the edgeR side so both engines use the same scale), the design is left unchanged and no ``W`` covariates are added. This is the branch that reports absolute, per-cell fold changes and the only one that can see a global shift in RNA content.
  * ``_ruv`` -- RUVg as prescribed by the RUVSeq vignette. The factors of unwanted variation ``W_1..W_k`` estimated from the control genes enter the design, and normalization is the engine's own (median of ratios resp. TMM) over the endogenous genes; the spike-in size factors are deliberately *not* applied underneath. Fold changes are again per library, but with the unwanted variation the control genes expose removed. With ``ruvk=0`` this branch reproduces the standard branch exactly.

  ``k`` is chosen automatically (``ruvk=auto``, the default) by a permutation test on the control gene variance spectrum (parallel analysis, Buja & Eyuboglu 1992, the procedure ``sva::num.sv`` uses), capped so that at least one residual degree of freedom is left for dispersion estimation. Set ``ruvk=<integer>`` to pin it, or ``ruvk=0`` to switch the ``W`` covariates off. Asking for more factors than the data can estimate is an error, not a silent truncation. Every run writes the per-k diagnostics to ``Tables/DE_<tool>_<combo>_<contrast>_table_ruv_k_selection.tsv`` and ``Figures/DE_<tool>_<combo>_<contrast>_figure_RUV_k_selection.png``: variance explained per factor with its permutation p-value, the correlation of each factor with the spike-in size factors, its association with the condition under test, and what every additional factor does to the RLE spread, the within-group variance and the global log2 shift between the groups. Because the spike-in size factors and ``W`` are estimated from the same control genes they encode the same quantity whenever the spike-in was added per cell: a ``W`` strongly correlated with the size factors cancels the spike-in scale inside ``_ruv``, which is why the log warns about it and the ``global_log2_shift`` column quantifies it per k. The spike-anchored reading then lives in ``_norm`` and only there. A ``W`` that is associated with the condition under test is absorbing biology rather than nuisance and makes ``_ruv`` conservative; this is reported as well, never acted upon silently.

PostDE (GO/GSEA/GSVA/decoupleR/dream)
#####################################

PostDE runs enrichment and regulatory analysis on the results of a DE analysis (DESeq2/edgeR only; DEU/DTU/DAS are not supported). It is configured inline in the main config under ``DE.POSTDE``, see :ref:`config-file` for the schema, the background semantics and examples.

Outputs are written under ``POSTDE/<combo>/`` for each DE tool combo:

* ``manifest.json`` — machine-readable summary of all PostDE outputs.
* ``report_data.rds`` — the full R report data (config, bundle and outputs) for downstream reporting.
* one subdirectory per contrast with the per-contrast result TSVs (enrichment tables, GSVA scores/differential, decoupler activities/differential, dream results).

With a ``background`` configured, each contrast's results split into ``<contrast>/full/`` (all tested genes) and ``<contrast>/background/`` (restricted to the background), plus a ``background_summary.json``; every analysis is run on both gene sets so the restricted results can be compared against the ground truth. Without a background the TSVs land directly in the contrast directory.

GSEA consumes the **full ranked gene list** from the DE analysis — it is never restricted to the significant tables. ORA (gProfiler/clusterProfiler enricher) uses the significant genes defined by the PostDE ``padj``/``lfc`` cutoffs, which are independent of the ``DE.CUTOFFS``; the background (file and/or expression-derived) applies to ORA and is intersected with the tested genes.

GSVA runs per contrast on the cohort and design of that contrast, using the expression matrix captured by the DE analysis (optionally spike-in adjusted when the DE run used spike-in normalization). dream runs on the raw counts with the provided metadata/formula (no condition column in the metadata; the condition comes from the DE analysis). Online gProfiler runs require network consent (``allow_network=true``); the saved queries and provenance are stored alongside the results.

HTML reporting (``plots``/``report``/``shiny``) is not implemented yet — enabling those keys is rejected at validation time.


TRACKS
###############

This workflow generates trackdb.txt files and bigwig files which can be used to create UCSC track hubs. However, bigwigs can of course be used for other genome viewers as well.

.. table:: 
  :widths: 10, 40, 10, 10, 10, 10, 10
  :class: tight-table

  +-------+----------------------------------------------------------------------------------------------------------+------+------+------------------------------------------------------------------------------+--------+--------------+
  | TOOL  | DESCRIPTION                                                                                              | ENV  | BIN  | LINK                                                                         | INPUT  | OUTPUT       |
  +=======+==========================================================================================================+======+======+==============================================================================+========+==============+
  | UCSC  | Track hubs are web-accessible directories of genomic data that can be viewed on the UCSC Genome Browser  | ucsc | ucsc | `ucsc <https://genome.ucsc.edu/goldenPath/help/hgTrackHubHelp.html#Intro>`_  | BAM    | BIGWIG/HUBS  |
  +-------+----------------------------------------------------------------------------------------------------------+------+------+------------------------------------------------------------------------------+--------+--------------+


PEAKS
#####

Calls peaks from mapping data for ChIP, RIP, CLIP and other

.. table:: 
  :widths: 10, 40, 10, 10, 10, 10, 10
  :class: tight-table

  +----------+----------------------------------------------------------------------------------------------------------------------+----------+----------+--------------------------------------------------------------------+--------+------------------+
  | TOOL     | DESCRIPTION                                                                                                          | ENV      | BIN      | LINK                                                               | INPUT  | OUTPUT           |
  +==========+======================================================================================================================+==========+==========+====================================================================+========+==================+
  | Piranha  | Piranha is a peak-caller for CLIP- and RIP-Seq data.                                                                 | piranha  | piranha  | `piranha <http://smithlabresearch.org/software/piranha/>`_         | BAM    | BED/BEDG/BIGWIG  |
  +----------+----------------------------------------------------------------------------------------------------------------------+----------+----------+--------------------------------------------------------------------+--------+------------------+
  | MACS     | Model-based Analysis of ChIP-Seq (MACS), for identifying transcript factor binding sites.                            | macs     | macs     | `macs <https://github.com/macs3-project/MACS>`_                    | BAM    | BED/BEDG/BIGWIG  |
  +----------+----------------------------------------------------------------------------------------------------------------------+----------+----------+--------------------------------------------------------------------+--------+------------------+
  | SciPhy   | Software for cyPhyRNA-Seq Data analysis                                                                              | scyphy   | piranha  | `cyphyRNA-Seq <https://doi.org/10.1080/15476286.2021.1999105>`_    | BAM    | BED/BEDG/BIGWIG  |
  +----------+----------------------------------------------------------------------------------------------------------------------+----------+----------+--------------------------------------------------------------------+--------+------------------+
  | Peaks    | Slinding window peak finding tool for quick assessment of peaks. UNPUBLISHED, recommended for initial scanning only  | peaks    | peaks    | `ttp <https://www.embopress.org/doi/full/10.15252/msb.20156628>`_  | BAM    | BED/BEDG/BIGWIG  |
  +----------+----------------------------------------------------------------------------------------------------------------------+----------+----------+--------------------------------------------------------------------+--------+------------------+


CIRCS
###############

Find circular RNAs in mapping data, CIRI2 needs to be installed locally.

.. table:: 
  :widths: 10, 40, 10, 10, 10, 10, 10
  :class: tight-table

  +-------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+--------+--------------------+-----------------------------------------------------------------------+--------+------------------+
  | TOOL  | DESCRIPTION                                                                                                                                                                                             | ENV    | BIN                | LINK                                                                  | INPUT  | OUTPUT           |
  +=======+=========================================================================================================================================================================================================+========+====================+=======================================================================+========+==================+
  | CIRI2 | CIRI (circRNA identifier) is a novel chiastic clipping signal based algorithm,which can unbiasedly and accurately detect circRNAs from transcriptome data by employing multiple filtration strategies.  | ciri2  | $Path_to_CIRI2.pl  | `ciri2 <https://ciri-cookbook.readthedocs.io/en/latest/CIRI2.html>`_  | BAM    | BED/BEDG/BIGWIG  |
  +-------+---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------+--------+--------------------+-----------------------------------------------------------------------+--------+------------------+


FUSIONS
###############

Detect fusion genes with STAR-Fusion. FUSIONS requires STAR in the MAPPING step and, by
default, consumes the chimeric junctions produced by STAR. STAR does not emit chimeric output
unless configured to do so, therefore add the chimeric options to the STAR ``MAP`` options in
the MAPPING config, e.g. ``--chimSegmentMin 12 --chimOutType Junctions``. MONSDA then finds the
resulting ``MAPPED/<combo>/<sample>.Chimeric.out.junction`` files and only runs STAR-Fusion when
they exist. Set ``"FASTQ": "true"`` in the FUSIONS ``OPTIONS`` to run STAR-Fusion directly on the
trimmed FASTQ files instead of the chimeric junctions.

STAR-Fusion needs a CTAT genome resource library. Point ``INDEX`` to an existing
``genome_lib_dir``; if it does not exist, it is built from ``REFERENCE`` and ``ANNOTATION`` with
``prep_genome_lib.pl`` (extra build options can be passed via ``BUILD``). Building a CTAT library
is resource intensive, so the bundled cluster profile sets a long runtime for the
``generate_ctat_lib`` rule.

.. table:: 
  :widths: 10, 40, 10, 10, 10, 10, 10
  :class: tight-table

  +-------------+-----------------------------------------------------------------------------------------------------------------------------------------------------+------------+-------------+-----------------------------------------------------------------+-------------------------------+--------+
  | TOOL        | DESCRIPTION                                                                                                                                         | ENV        | BIN         | LINK                                                            | INPUT                         | OUTPUT |
  +=============+=====================================================================================================================================================+============+=============+=================================================================+===============================+========+
  | STAR-Fusion | STAR-Fusion identifies candidate fusion transcripts from the chimeric alignments produced by the STAR aligner using a CTAT genome resource library. | starfusion | STAR-Fusion | `starfusion <https://github.com/STAR-Fusion/STAR-Fusion/wiki>`_ | Chimeric.out.junction / FASTQ | TSV    |
  +-------------+-----------------------------------------------------------------------------------------------------------------------------------------------------+------------+-------------+-----------------------------------------------------------------+-------------------------------+--------+


DAP
###############

Differential abundance of proteins and PTM sites (v1: phosphosites) from **already quantified**
mass spectrometry tables, e.g. the protein and peptide exports a core facility delivers from
Proteome Discoverer. DAP never sees raw files: database search and quantification are done.
It is a table based step, it needs no FASTQ and can share a config with read data steps.

**Condition tree.** Proteomics gets its own SETTINGS leaf, a sibling of the RNA-seq leaf of the
same experiment, so both can have different numbers of replicates. A leaf is a *table leaf* if
the ``DAP`` section configures it; FASTQ based steps ignore table leaves and a table leaf must not
be configured for a FASTQ step. In a table leaf

* ``MASSSPEC`` names the quantification chemistry, the counterpart of ``SEQUENCING``
  (comma separated, first field the chemistry, default ``TMT``; v1 supports ``TMT`` only, further
  fields are reserved qualifiers, e.g. ``TMT,MS3``). ``SEQUENCING`` is an error here.
* ``SAMPLES`` are the channel ids as they occur in the intensity column names, e.g. ``128N`` for
  ``protAb.128N`` (unique within the leaf, multi-plex designs use e.g. ``F1.128N``).
* ``GROUPS`` is the condition (time point), ``BATCHES`` the plex, the replicate number is the
  order within a group. Use the same ``GROUPS`` labels as in the RNA-seq leaf.

.. code-block:: json

    "SETTINGS": {"Zebrafish": {
        "RNAseq":     {"SAMPLES": ["..."], "GROUPS": ["1_hpf", "..."], "SEQUENCING": "paired", "...": "..."},
        "Proteomics": {"MASSSPEC": "TMT",
                       "SAMPLES": ["126", "127N", "127C", "..."],
                       "GROUPS":  ["1_hpf", "1_hpf", "1_hpf", "..."],
                       "BATCHES": ["1", "1", "1", "..."]}}},
    "DAP": {
        "TOOLS": {"limma": "limma"},
        "COMPARABLE": {},
        "CUTOFFS": {"padj": 0.05, "lfc": 1},
        "Zebrafish": {"Proteomics": {"limma": {"OPTIONS": {
            "LEVELS": ["1_hpf", "3_hpf", "6_hpf", "24_hpf"],
            "TEST": "all", "CONTROL": null, "FDR": "BH",
            "FILTER": {"thr": 0, "fraction": 0.66},
            "IMPUTE": "MinProb",
            "ANNOTATION": "TABLES/protein_annotation.tsv",
            "ARMS": {
                "proteome": {"table": "TABLES/proteinResult.txt", "intensity_template": "protAb.{sample}",
                             "accession_col": "Master", "accession_split": ";", "gene_col": "Gene.Symbol",
                             "require_min": {"nPsms": 2}, "duplicate_policy": "flag"},
                "phospho":  {"table": "TABLES/peptideResult.txt", "intensity_template": "X{sample}.norm2",
                             "accession_col": "Master.Protein.Accessions", "peptide_id_col": "pepG",
                             "protein_correction": "none",
                             "sites": {"enabled": true, "fasta": "TABLES/searched_targets.fasta",
                                       "mod_name": "Phospho", "allow_il": true, "aggregation": "none"}}},
            "ENRICHMENT": {"enabled": true, "organism": "drerio", "allow_network": true},
            "CLUSTER": {"enabled": true, "arms": ["phospho"], "k": 6, "seed": 42},
            "KINASE": {"enabled": true, "network": "TABLES/kinase_substrate_sites.tsv", "methods": ["ulm"]}}}}}}

``configs/tutorial_dap.json`` is a complete example with an RNA-seq and a proteomics leaf.

**Arms.** Each entry of ``ARMS`` is one table: ``intensity_template`` expands ``{sample}`` to the
intensity column of every channel, ``accession_col`` (first token before ``accession_split`` is
used), optional ``contaminant_col``/``contaminant_value``, ``require_min`` (column -> minimum, e.g.
PSM count), ``duplicate_policy`` for several rows of one gene/site (``flag``, ``best``, ``mean``;
never summed). ``ANNOTATION`` is a TSV with ``accession`` plus e.g. ``gene_symbol`` and
``ensembl_gene``. A phospho arm enables ``sites``: PTM positions are mapped from peptide to protein
coordinates by locating each peptide in the searched (target) FASTA, using the ``Modifications``
column (``S3(Phospho)``) as the source of truth, I/L tolerant on request; features are named
``GENE_S123``. ``aggregation`` (``none``, ``mean``, ``best``) combines peptides on the same site.
``protein_correction: subtract`` (limma tool only) tests site minus parent protein abundance, so a
site change is not just a protein abundance change.

**Statistics**, the same in both tools (on identical input the limma tool gives DEP2's results):
log2, keep a feature if at least one group has at most ``thr`` missing values and the
valid fraction is at least ``fraction``, VSN, impute only if values are missing (``knn`` for
missing at random, ``MinProb``/``QRILC``/``MinDet``/``zero`` for left censored, ``none`` to keep
NA; the number of imputed values is reported), limma ``~0+condition`` (``+batch`` with several
plexes), moderated t, BH. ``TEST``: ``all`` pairwise contrasts in ``LEVELS`` order (named
``earlier_vs_later``, log2FC = earlier - later), ``control`` against ``CONTROL``, or ``manual``
via ``COMPARABLE`` (same format as DE; the limma tool also pools groups). A feature is significant
in a contrast with ``padj <= CUTOFFS.padj`` and ``|log2FC| >= CUTOFFS.lfc``, and overall if it is
significant in any contrast. The lfc cutoff is a filter on the result, not a test against it.

**Tools.**

.. table::
  :widths: 10, 50, 10, 30
  :class: tight-table

  +-------+--------------------------------------------------------------------------------------------+-----------+----------------------------------------------------+
  | TOOL  | DESCRIPTION                                                                                | ENV       | LINK                                               |
  +=======+============================================================================================+===========+====================================================+
  | limma | Bioconda only implementation of the DEP2 statistics (limma, vsn, MsCoreUtils, imputeLCMD), | limma_DAP | `limma <https://bioconductor.org/packages/limma>`_ |
  |       | plus site minus protein correction and pooled contrasts. Default.                          |           |                                                    |
  +-------+--------------------------------------------------------------------------------------------+-----------+----------------------------------------------------+
  | dep2  | DEP2 itself (``make_se``, ``filter_se``, ``normalize_vsn``, ``impute``, ``test_diff``,     | dep2_DAP  | `DEP2 <https://github.com/mildpiggy/DEP2>`_        |
  |       | ``add_rejections``, ``get_tc_cluster``). DEP2 is only on GitHub and is installed at a      |           |                                                    |
  |       | pinned commit after the conda env is created (Snakemake post-deploy hook, ``dap_install``  |           |                                                    |
  |       | rule/process, container build); needs network once.                                        |           |                                                    |
  +-------+--------------------------------------------------------------------------------------------+-----------+----------------------------------------------------+

**Downstream of the test**, each in its own job so a failure never discards the DA results (each
writes a ``status.txt``):

* ``ENRICHMENT``: GO over-representation with g:Profiler, significant genes against the detected
  genes of the arm as background, also per cluster. g:Profiler is a web service, without
  ``allow_network`` it is skipped.
* ``CLUSTER``: fuzzy c-means time course clustering (TCseq) of the significant features on the row
  centred group means, ``k`` clusters, fixed ``seed``; needs at least 3 groups.
* ``KINASE``: kinase activity per contrast with decoupleR (``methods``: ``ulm``, ``wsum``, ``mlm``,
  ``viper``, ``norm_wmean``) on the site level t statistics, for arms with sites. ``network`` is a
  TSV with ``source`` (kinase), ``target`` (site as ``GENE_S123``) and optional ``mor``, or
  ``omnipath`` (needs ``allow_network``). OmniPath is a human network; for other organisms supply a
  site level network for that organism.

**Outputs** under ``DAP/<tool>/<condition path>/`` (logs under ``LOGS/DAP/<tool>/...``):
``Tables/DAP_<arm>_results.tsv.gz`` (name, ID, accession, annotation, valid values per group,
imputed count, per contrast ``_log2FC``, ``_CI.L``, ``_CI.R``, ``_t``, ``_pvalue``, ``_padj``,
``_significant``, overall ``significant``, group means), ``Tables/DAP_<arm>_normalized.tsv.gz``
(the matrix that was tested), ``Tables/DAP_<arm>_duplicate_groups.tsv``, ``Sites/`` (site positions
and mapping report), ``Figures/DAP_<arm>_volcano.pdf`` (one page per contrast, the 10 most
significant features per direction labelled with their gene symbol), ``QC/`` (PDF plus MultiQC
custom content: intensity distributions, missing values, mean-sd, PCA, correlation, CV, row counts
per filter), ``MultiQC/multiqc_report.html``, ``Enrichment/``, ``Clusters/<arm>/``
(``DAP_<arm>_clusters.tsv`` with membership and cluster profiles, ``DAP_<arm>_cluster_genes.tsv``
listing ``gene``, ``gene_id``, ``cluster``, ``feature`` and ``membership`` to look up which gene
sits in which cluster, ``DAP_<arm>_cluster_heatmap.pdf`` with rows grouped and labelled by
cluster, ``DAP_<arm>_cluster_profiles.pdf`` and per cluster GO), ``Kinase/``, ``DAP_summary.tsv``
(significant, up and down per arm and contrast) and ``DAP_<arm>_objects.rds``.

Not yet supported: other input formats (MaxQuant, DIA-NN, FragPipe, Spectronaut), label free or
DIA data, SDRF sample sheets and IRS normalisation for multi-plex TMT with a pooled reference
channel.
