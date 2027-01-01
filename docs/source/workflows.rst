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
* ``OPTIONS``: ``MISMATCHES`` (``"auto"`` or a non-negative integer, at most 2 for bcl-convert and bcl2fastq), ``EXTRA`` (string appended to the tool call) and, for fqtk and multx, ``IGNORE_NAMES`` (``"True"`` leaves out the comparison of the read names, see `Check of the inputs`_).

Pool names may only contain letters, digits, ``.``, ``_`` and ``-`` and must not start with ``.`` or ``-``. A sample belongs to exactly one pool. Samples of ``SETTINGS`` that are in no pool and have no FASTQ file yet are listed in a warning before the demux starts, usually they lack a barcode.

Sample names are resolved against ``SETTINGS``: a plain name works when it is unique across the condition tree, otherwise use the full ``condition/path/sample`` key. A name that is not found or ambiguous stops MONSDA with an error before any job runs, as does a pool whose pairedness does not match the ``SEQUENCING`` of the condition of its samples.

Read structures
---------------

The syntax is that of fqtk: a read structure is a series of ``<length><operation>`` pairs, the last length may be ``+`` for "the rest of the read". Operations are ``T`` template (the reads kept), ``B`` sample barcode, ``M`` molecular barcode (UMI), ``S`` skip and ``C`` cellular barcode. There is one read structure per input FASTQ, e.g. ``+T +T 8B`` for R1, R2 and an 8 nt index read, or ``8B+T`` for an inline barcode at the start of R1. One or two ``T`` reads decide single-end or paired-end output.

Barcodes
--------

The barcode of a sample is the list of its barcode segments in read order joined by ``-``, uppercase, e.g. ``ACGTACGT`` for a single index or ``ACGTACGT-TTGACCAA`` for i7-i5. fqtk gets the segments concatenated without separator. Lowercase letters and surrounding whitespace are normalised; a barcode with other letters than ``A``, ``C``, ``G``, ``T``, ``N`` or whose segment lengths do not match the ``B`` segments of ``READ_STRUCTURE`` stops MONSDA with an error naming the pool and the sample (and the expected lengths). Two samples of a pool may not share a barcode. An ``N`` is any base for fqtk, but a mismatch for fastq-multx: with ``MISMATCHES: 0`` multx assigns no read to such a barcode.

Enter i5 as the sequencer reads it, i.e. as it appears in the index read 2 FASTQ: fqtk and fastq-multx compare the barcode with the bases of the index read as they are, and bcl2fastq does the same with ``index2``. On instruments that read i5 in the reverse complement workflow this is the reverse complement of the forward strand sequence on the kit sheet. Depending on its version and the run, bcl-convert may handle the i5 orientation itself, check its documentation. If every sample of a pool comes out empty, try the reverse complement of i5.

Barcodes can also be given in the samplesheet (``--samplesheet``), see :ref:`config-samplesheet-demux`, and may be mixed with the config. A sample listed in both with different barcodes is an error.

Mismatches
----------

``MISMATCHES: "auto"`` (default) follows the rule of the VBCF facility pipeline: 0 mismatches if every barcode segment is shorter than 7 nt, 2 if every segment is longer than 10 nt, otherwise 1. An integer overrides it.

.. note::

    fqtk and fastq-multx count the mismatches over all barcode segments together, bcl-convert and bcl2fastq apply the allowed mismatches to each index separately. A dual index is therefore stricter with fqtk and multx: with ``MISMATCHES: 1`` a read with one mismatch in i7 and one in i5 stays unmatched.

Inputs
------

* **FASTQ**: fqtk and multx; list the read files and index files in the order of the read structures.
* **FASTQ from SRA or ENA**: fqtk puts the barcode into the comment of the read name, which may have at most four fields separated by ``:``, as that of Illumina (``1:N:0:ACGT``). If the comment is the original read name, as in ``@SRR1.1 A01234:77:HXX:2:1101:1000:5000 length=80``, the pool fails with ``Comment in did not have 4 segments``. Set ``"EXTRA": "--header-format unmodified"`` for such a pool; fqtk then leaves out the UMI of an ``M`` segment too, unless ``--umi-in-name true`` is added. fastq-multx takes these files as they are.
* **Reads without bases**, as in trimmed files: fqtk stops with ``had too few bases to demux``. With ``"EXTRA": "--skip-reasons too-few-bases"`` it leaves these reads out, they are not in the unmatched files either. fastq-multx keeps them.
* **Unaligned BAM** (facility BAM): fqtk and multx convert it with ``samtools fastq`` inside the same job, the index read is taken from the ``BC`` tag. Reading the index from the BC tag is still to be confirmed on a real facility BAM.
* **Run folder**: bcl-convert and bcl2fastq read the BCL files directly. MONSDA writes the sample sheet for the pool (``SubSnakes/`` or ``SubFlows/``, ``PreDEMUX_<pool>_SampleSheet.csv``) and names the samples ``S1`` to ``Sn`` for the tool, so sample names never reach the tool. Barcodes inline in a non-index read are not supported yet for BCL tools. In a hand-written ``READ_STRUCTURE`` each index read holds at most one ``B`` segment and no ``T`` segment, and the first barcode segment has to be in the first index read (i7): the sheet takes the segments in order as ``Index`` and ``Index2``, a barcode in index read 2 only is rejected.
* multx accepts only whole index reads (``<n>B`` reads) or a leading inline barcode of R1 (``<n>B+T``); inline barcodes are demultiplexed in two passes, the second one retries the unmatched reads after trimming their first base, which rescues barcodes shifted by one base. R1 in the unmatched files is without this base. Everything else needs fqtk.

Check of the inputs
-------------------

With fqtk and multx, MONSDA checks the FASTQ files of a pool (also those made from a BAM) while the tool demultiplexes them. The job fails if

* a file is missing, empty, cut off or damaged (gzip or BAM),
* a record is malformed: it does not start with ``@``, has no ``+`` line, ends before its fourth line, or its sequence and quality differ in length,
* the files do not have the same number of reads, or not the same reads in the same order. The read names are compared, without the comment and the mate number (``/1`` or ``.1``) at their end.

The files that sequencers, bcl-convert, bcl2fastq, SRA and ENA give pass the comparison of the names. A pool fails although its files fit together if they were renamed or processed and have different names for the same read, for example ``read7_1`` and ``read7_2``, or a UMI in the names of R1 and R2 but not in that of the index read. Set ``"IGNORE_NAMES": "True"`` in the ``OPTIONS`` of such a pool. The records and the numbers of reads are still checked, but another order of the reads is not seen any more: the mates would be mixed up without an error.

The ``ERROR`` line in the output of Snakemake or Nextflow and in ``LOGS/DEMUX/<pool>/<tool>.log`` (with Nextflow in the work directory of the task) names the pool, the file and the record, and no FASTQ file of the pool is left. Both tools accept a part of these inputs without an error and then lose reads or pair the wrong mates. The check can not see changed bases in a file that is not compressed, or reads that are missing in all files alike. A file that is listed twice in ``INPUT``, also through a link, stops MONSDA at the start; a copy of R1 in the place of R2 passes, as it has the same names. The check reads every input a second time: on four busy cores a pool of 2 million read pairs took 16.4 instead of 12.7 seconds with multx and 10.2 instead of 6.5 with fqtk. fastq-multx also needs a line end after the last line of a file.

Outputs
-------

Besides the sample FASTQ files, side outputs go to ``DEMUX/<pool>/`` (the reads without a sample, metrics, the barcode files fqtk and fastq-multx read) and logs to ``LOGS/DEMUX/<pool>/<tool>.log``. The BCL sample sheets are written next to the generated workflows, see Inputs. A single sample without reads gets an empty gzip FASTQ and a WARNING in the log naming the sample, so later steps find their input. fqtk and multx leave the reads without a sample as ``unmatched_R1.fastq.gz`` and, paired-end, ``unmatched_R2.fastq.gz``, the BCL tools as ``Undetermined_S0_*.fastq.gz``; no later step reads them. A pool in which no sample gets reads fails, usually a sign for wrong barcodes (i5 orientation), a wrong BC tag or a wrong ``READ_STRUCTURE``.

Not yet supported
-----------------

Chaining several tools within one pool (e.g. BCL split by index, then inline split), AVITI and 10x data, UMI handling in read headers, MultiQC sections for fqtk and multx, and the Configurator.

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

RastQC (ENV and BIN ``rastqc``, includes MULTIQC) can take the place of FASTQC, its results have the
same names. Use one of the two in a config: a run with both stops, also if they belong to different
conditions.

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
  | BWA2                  | BWA is a software package for mapping low-divergent sequences against a large reference genome                                                                                                     | bwa2                                  | bwa-mem2   | `bwa2 <https://github.com/bwa-mem2/bwa-mem2>`_                               | FASTQ/TRIMMED_FASTQ | SAM.gz/BAM |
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

.. _mapping-unique:

Uniquely mapped reads
---------------------

Next to ``<sample>_mapped_sorted.bam`` the mapping step writes ``<sample>_mapped_sorted_unique.bam``
with the uniquely mapped reads. PEAKS, the differential analyses and other steps downstream of
MAPPING read it. Mappers mark a unique alignment in different ways, so the reads are selected per
mapper, by the name of the mapper's entry in ``MAPPING.TOOLS``. The selection is the same with
Snakemake and with Nextflow:

* BWA (any mapper with ``bwa`` in its name): alignments without an ``XA:Z`` and without an ``SA:Z`` tag.
* minimap2: alignments with a mapping quality of at least 60.
* Bowtie2: alignments of an aligned read (tag ``AS:i``) for which Bowtie2 found no second
  alignment (no tag ``XS:i``). Bowtie2 writes no ``NH`` tag.
* all other mappers: alignments with ``NH:i:1`` (or ``tp:A:P``).

Unique reads of paired-end data
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For paired-end data a pair is unique only if both mates are. An alignment that passes the selection
above is removed as well if its mate does not pass it (it maps to several places, is unmapped or
is not in the file). The unique BAM then holds complete pairs only, never a read without its mate.
A mate counts with its primary alignment. A secondary or supplementary alignment that passes the
selection stays in the unique BAM together with a complete pair and is removed when the primary
alignment of its read or of the mate did not pass.
Whether a condition is paired-end is the read layout MAPPING works with (``SEQUENCING`` in
``SETTINGS`` or in ``MAPPING``). Single-end data is not affected.

The key ``UNIQUEPAIRS`` of MAPPING switches this:

.. code-block:: json

    "MAPPING": {
        "TOOLS": {"bwa": "bwa mem"},
        "UNIQUEPAIRS": "on",
        "Ecoli": {
            "old_run": {
                "UNIQUEPAIRS": "off",
                "bwa": {"OPTIONS": {"INDEX": "", "MAP": "", "EXTENSION": ""}}
            },
            "new_run": {
                "bwa": {"OPTIONS": {"INDEX": "", "MAP": "", "EXTENSION": ""}}
            }
        }
    }

* ``"on"`` is the default, also without the key: complete pairs only.
* ``"off"``: every mate is decided on its own, as in MONSDA up to 1.6.3. A read can then stand in
  the unique BAM without its mate.
* The key is read at the level of the step (``MAPPING.UNIQUEPAIRS``) and at every level of the
  condition path (``MAPPING.<ID>.UNIQUEPAIRS``, ``MAPPING.<ID>.<condition>.UNIQUEPAIRS``), the
  deepest level wins.
* The values are the strings ``"on"`` and ``"off"`` in exactly this spelling. Anything else
  (``false``, ``"OFF"``, ``0``) stops MONSDA at startup, as does the key inside a tool entry or
  its ``OPTIONS``, where nothing would read it.

With ``"on"`` the step reads the alignments twice and sorts the read names in between. Its two
sorts use up to 1 GB of memory each and write their temporary files into a directory next to the
output file, which is removed when the step ends. With Snakemake that is below ``MAPPED/...``,
with Nextflow it is the work directory of the task (below ``NextFlowWork/`` in the working
directory of the run), because the output file is written there before it is published to
``MAPPED``. So the step takes longer than with ``"off"`` and needs free space there. The number
of alignments that were removed because of their mate is
the last line of the log of the step, ``paired-end: alignments of uniquely mapped reads removed
because the mate is not uniquely mapped (or the read itself is unmapped): <n>``. With Snakemake the
log is ``LOGS/<combo>/<condition>/<sample>/MAPPING/samtools/uniqsam.log``, with Nextflow it is the
file ``uniq.log`` of the task.

.. note::

    Up to 1.6.3 the unique BAM of paired-end data was written as with ``"off"``. A run directory
    of an older version therefore holds other unique BAMs than a new run writes, and everything
    that reads them (peaks, counts) changes with them. See :ref:`upgrade-notes`.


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

.. _dedup-umitools-seed:

.. note::

    ``umi_tools dedup`` keeps one read of every group of duplicates and picks it at random where
    several are equally good. Two runs on the same BAM therefore agree in the number of reads
    and differ in the reads themselves, so the results of the steps that read the deduplicated
    BAMs can differ slightly between two runs. For BAMs that are the same in every run, set a
    seed in the tool option ``DEDUP`` of ``umitools``, the arguments of ``umi_tools dedup``
    (``DEDUP.<condition>.umitools.OPTIONS.DEDUP``): ``"DEDUP": "--random-seed 1"``.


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

.. _de-without-replicates:

DE without replicates
---------------------

.. warning::

   DE without replicates is not recommended. The two ways MONSDA offers to get a result all the
   same, the fallback of ``EDGER.R`` for a single comparison and the script
   ``Analysis/DE/EDGER_no_rep.R``, are workarounds: the dispersion is assumed and not estimated,
   so their p-values and FDR are **not valid statistics**. They rank candidates for a follow-up
   and nothing more, a statement on significance needs replicates.

   MONSDA says so before anything runs: it logs a ``WARNING`` at startup for every compared group
   with a single sample, and one if ``EDGER_no_rep.R`` is named in ``TOOLS``. The two scripts say
   so where they are used: a block
   ``WARNING: DE WITHOUT REPLICATES`` in the log, an R warning, and a file
   ``DE_EDGER_<combo>_<comparison>_table_WARNING_no_replicates_pvalues_not_valid.txt``
   next to the result tables of every comparison that was tested this way, see **Where the
   warning shows** below. Tested this way are the comparisons of ``EDGER_no_rep.R`` and, with
   ``EDGER.R``, a comparison of two groups with one sample each. A comparison of one sample
   against a group with replicates is not: the standard scripts test it as usual, with the
   dispersion of the group that has replicates, and it gets no block and no file. Only the
   ``WARNING`` at startup names its group. ``DESEQ2.R`` has no such workaround: it stops at a
   comparison of two groups with one sample each, and a block ``WARNING: DE WITHOUT
   REPLICATES`` in its log says so before the error.

DE needs replicates: at least two samples in every group that is compared. DESeq2 and edgeR
estimate the dispersion, the variation between the samples of one group, from the replicates.
Without replicates there is nothing to estimate it from, and the standard scripts
(``Analysis/DE/DESEQ2.R`` and ``Analysis/DE/EDGER.R``) stop.

MONSDA does not stop for a group with a single sample, it warns. When it starts, also with
``--save``, a ``WARNING`` on the console and in ``LOGS/MONSDA.log`` names every group with a
single sample that takes part in a comparison, its sample and the comparisons, and says what the
scripts named in ``TOOLS`` will do: ``DE: the group <group> (<sample>) has a single sample and
takes part in the comparison <name>. ...``. For DE the record also says ``DE without replicates
is not recommended: the p-values and the FDR of a comparison that is tested with a fixed BCV
(fallback of EDGER.R, EDGER_no_rep.R) are not valid statistics``, and it ends with the title of
this section. It is one record per step, with analysis sets one per
step and set. The samples are those the step counts, without ``EXCLUDE`` and, for DE on consensus
peaks, without the controls of the peak calling. Every group of a comparison is looked at on its
own, also the groups of a side that names several of them, as a list or joined by ``+`` in one
name. For such a comparison the record of DE says as well that the DE scripts of MONSDA take one
group per side and stop for it (``Comparison '<name>' uses compound groups``). Without ``COMPARABLE`` all groups are compared with each other and every pair in both
directions (``A-vs-B`` and ``B-vs-A``): the record names such a pair once and says so.
There is no such warning if every compared group has two or more samples, and none if
``Analysis/DE/EDGER_no_rep.R`` is the only configured script.

That script has a ``WARNING`` of its own, logged at startup whenever it is named in ``TOOLS`` of
DE, also when every group has replicates: ``DE: DE.TOOLS has "edger":
"Analysis/DE/EDGER_no_rep.R". EDGER_no_rep.R is a workaround for data without replicates: it
tests every comparison with a fixed BCV (DE option bcv=, default 0.2) and estimates no
dispersion, also for groups that have replicates. ...``, followed by the same statement that the
p-values and the FDR are not valid statistics. With ``DE.POSTDE`` enabled the script stops MONSDA
instead, see **No replicates at all** below.

The run goes on after the warning. If no group has replicates, the steps before DE and the
counting of the DE step run, and only then the R script fails:

* DESeq2 stops with ``The design matrix has the same number of samples and coefficients to fit,
  so estimation of dispersion is not possible``. ``DESEQ2.R`` says it in the first lines of its
  log, in a block ``WARNING: DE WITHOUT REPLICATES, no group has replicates: DESEQ2.R cannot
  test and will STOP``.
* edgeR warns ``No residual df: setting dispersion to NA`` and stops at the BCV plot with
  ``'x' and 'y' lengths differ``.

With Snakemake the message is in the log of the rule, e.g.
``LOGS/<combo>/edger_DE/DE/edger/run_edger.log``, with Nextflow in the file ``log`` in the work
directory of the failed task, which Nextflow names in its error (for DE on consensus peaks
Nextflow prints the log with the error).

MONSDA offers two ways to get a result all the same. Both are workarounds that replace the
estimated dispersion by a fixed one, read **What a fixed BCV means** below before using them.

**A single comparison without replicates.** If other groups of the run have replicates, but the
two groups of one comparison have one sample each, ``EDGER.R`` does not stop (precisely: if the
design of the comparison leaves no residual degree of freedom). It tests this comparison with a
fixed BCV of 0.4 and the exact test of edgeR (``exactTest``) and says so in a block
``WARNING: DE WITHOUT REPLICATES, the p-values and the FDR of comparison <name> are NOT valid
statistics``. The BCV and QLDisp figures of the comparison are placeholders and
the column ``stat`` of its tables is ``NA``. All other comparisons of the run are tested as usual.
With ``controlgenes=`` there is no fallback, the script stops at this comparison.

``DESEQ2.R`` has no fallback: DESeq2 has no test for such a design, and the script assumes no
dispersion. It stops with the error of DESeq2 when it reaches the comparison. The comparisons
after it are not run, no session file is written, and the DE step of ``deseq2`` fails as a
whole. Snakemake removes the outputs of the failed rule, among them the result tables of the
comparisons that were tested before; what the rule does not declare stays in the output
directory (the ``results_noshrink``, ``rld`` and ``vsd`` tables of those comparisons, the CPM and
TPM tables) and is not a finished result. Nextflow publishes nothing of the failed task.
The log says so before it happens, in a block ``WARNING: DE WITHOUT REPLICATES, <n> of <m>
comparison(s) have no replicates: DESEQ2.R will STOP at <name>`` in its first lines and in a
block ``... comparison <name> has no replicates: DESEQ2.R STOPS here`` right before the error,
with the two groups, their samples, and the comparisons tested before and not run after it. R
prints the same as a warning with the error. No table with statistics that are not valid is
written, so there is no file next to the tables. To get the other comparisons from DESeq2,
leave the comparison out of ``COMPARABLE``.

With ``DE.POSTDE`` enabled there is no fallback either: PostDE does not take a comparison without
residual degrees of freedom. ``EDGER.R`` then skips the comparison and goes on with the others.
It writes no result tables and no marker file for it, and a block ``WARNING: DE WITHOUT
REPLICATES, <n> of <m> comparison(s) have no replicates and will be SKIPPED`` in the first lines
of the log and one in its last lines say so. With Snakemake the rule of the DE step then ends
with an error, since it waits for the result tables of every comparison: leave the comparison
out of ``COMPARABLE``, or disable ``DE.POSTDE`` for a run with the fallback. The ``WARNING`` at
startup says the same for such a config: ``Analysis/DE/EDGER.R skips such a comparison and
writes no result tables for it, since DE.POSTDE is enabled``.

A comparison in which only one of the two groups has a single sample is tested as usual by both
scripts: the dispersion is then estimated from the replicates of the other group.

**No replicates at all.** For data without replicates MONSDA ships a second edgeR script,
``Analysis/DE/EDGER_no_rep.R``. It is a workaround and not a test, its statistics are not valid,
see the warning above. Name it in ``TOOLS`` in place of ``EDGER.R``. The key stays
``edger``, so the environment and the workflow are those of edgeR. There is no such script for
DESeq2: leave ``deseq2`` out of ``TOOLS``.

.. code-block:: json

    "DE": {
        "TOOLS": {"edger": "Analysis/DE/EDGER_no_rep.R"},
        "COMPARABLE": {"WT-vs-KO": [["WT"], ["KO"]]},
        "Ecoli": {
            "WT": {
                "edger": {"OPTIONS": {"COUNTTOOL": "featureCounts", "QUANT": "-t gene -g gene_id", "DE": "bcv=0.1"}}
            },
            "KO": {
                "edger": {"OPTIONS": {"COUNTTOOL": "featureCounts", "QUANT": "-t gene -g gene_id", "DE": "bcv=0.1"}}
            }
        }
    }

The script estimates no dispersion. It reads the BCV (biological coefficient of variation, the
square root of the dispersion) from the ``DE`` option ``bcv=<number>``, default ``0.2``, and tests
every comparison of the run with it, also a comparison of groups that have replicates. The test is
the exact test of edgeR, with covariates in the design a GLM with the same fixed dispersion. Give
all conditions the same value. As typical values the script prints those of the edgeR user's
guide: 0.4 for human data, 0.1 for genetically identical model organisms and 0.01 for technical
replicates. ``design=`` and ``controlgenes=`` are read as well; with ``controlgenes=`` only the
``_norm`` reading is added, there is no ``_ruv``.

The result tables and the figures the workflow waits for have the file names of a run with
``EDGER.R``, so the tables of significant features and the summary are written as usual. The MDS,
BCV and QLDisp figures of the data set are empty placeholders. Those of the single comparisons and
the CPM and TPM tables of ``EDGER.R`` are not written. The script writes no input for PostDE, and
the DE step waits for that file when ``DE.POSTDE`` is enabled: it would end with an error after
the script has run. MONSDA therefore stops at startup, in a run and with ``--save``, with ``DE
config invalid: DE.POSTDE is enabled and DE.TOOLS has "edger": "Analysis/DE/EDGER_no_rep.R":
...``. Set ``DE.POSTDE.enabled`` to ``false`` with this script. It runs with Snakemake and with
Nextflow, and it is named in the same way for DE on consensus peaks (``"COUNTON": "peaks"``).

**What a fixed BCV means.** The dispersion is not measured, it is assumed. The fold changes are
those of the data, but the p-values follow from the assumed BCV: a smaller value gives more
significant features, a larger one fewer, and nothing in the data says which value is right.
These p-values and the FDR computed from them are not valid statistics, do not report them like
those of a design with replicates. A run without replicates is a
pilot at best: it ranks candidates for a follow-up, a statement on significance needs replicates.

**Where the warning shows.** Before anything runs, MONSDA logs the ``WARNING`` records of the
startup described above. They are read from the config: one names every compared group with a
single sample, also if its comparison is then tested as usual (one sample against a group with
replicates) or if the script stops, the other names ``EDGER_no_rep.R`` if it is in ``TOOLS``.
Which comparisons were tested with a fixed BCV is said by the scripts. The
fallback of ``EDGER.R`` and ``EDGER_no_rep.R`` say in three places that their statistics are not
valid:

* In the log of the DE rule and in the output of the script: a block between two lines of ``#``
  that starts with ``WARNING: DE WITHOUT REPLICATES``. With Snakemake the log is
  ``LOGS/<combo>/edger_DE/DE/edger/run_edger.log``. Nextflow publishes it at the same path when
  the task has ended without error; the log of a failed task stays in its work directory, see
  above. ``EDGER.R`` prints the block in the first lines of the log with
  the comparisons that will take the fallback, again where the result table of such a comparison
  is written, with its two groups, their samples and the fixed BCV, and as the last lines of the
  log, which list the comparisons that were tested with a fixed BCV. ``EDGER_no_rep.R`` prints it
  at its start and at its end, with the BCV it uses, and one line ``WARNING: comparison <name> is
  tested with a fixed BCV of ...`` for every comparison.
* As an R warning with the same statement. R prints the texts of its warnings only up to ten of
  them: if the comparisons of a run raise more, the log holds only their number (``There were
  <n> warnings (use warnings() to see them)``). The block in the last lines of the log does not
  depend on that.
* Next to the result tables, with both engines: one file
  ``Tables/DE_EDGER_<combo>_<comparison>_table_WARNING_no_replicates_pvalues_not_valid.txt`` for
  every comparison that was tested with a fixed BCV. It names the comparison, its samples and the
  BCV. A comparison that was tested with an estimated dispersion has no such file.

The file is written with the result table of the comparison. A comparison that was skipped (the
fallback of ``EDGER.R`` with ``DE.POSTDE``, or a comparison whose test ended with an error, which
the scripts log as ``Error while processing contrast <name>: ... Skipping this contrast``) has no
result tables and no such file. The block in the last lines of the log names as skipped the
comparisons that were to be tested with a fixed BCV: with ``EDGER.R`` those of the fallback, with
``EDGER_no_rep.R`` every comparison. A comparison with replicates whose test ended with an error
in ``EDGER.R`` is in no block, only the line ``Error while processing contrast`` names it.

The result tables themselves and the tables of the significant features filtered from them carry
no such note, they look like those of a test with replicates: look for the file before you read
a table.

The summary report marks such a comparison: its section starts with a framed box ``WARNING: DE
without replicates, the p-values and the FDR of this comparison are NOT valid statistics``, above
its figures and tables, with the statement of the scripts and the file (its path; with Nextflow
and DE on genes its name only, the file is in ``Tables/`` of the DE step). The report
takes this from the file alone, it finds it next to the result tables it shows. A comparison
without the file has no box. With Nextflow and DE on consensus peaks the report names the tables
where they are published and looks for the file there when its part of the report is written: the
box is missing if the file is not published by then, so check for the file itself if a comparison
of single samples has no box.

Nextflow does not remove the file of an earlier run when a rerun in the same directory tests the
comparison with replicates: remove the old results of the DE step before such a rerun. Otherwise
the old file stays next to the new tables and says something about them that is no longer true.
With DE on consensus peaks the report of the rerun still shows the box as well. With DE on genes
it shows no box, there the report reads the files of the run itself and is right.

``DESEQ2.R`` tests nothing with a fixed BCV, so it writes no such file. Its blocks ``WARNING: DE
WITHOUT REPLICATES`` say that it stops, see **A single comparison without replicates** above.

There is no such script and no such fallback for DEU, DAS and DTU. MONSDA warns at startup for a
compared group with a single sample in these steps as well and says so.

.. _de-on-peaks:

DE on consensus peaks
---------------------

With ``"COUNTON": "peaks"`` at the top level of ``DE`` the DE tools (DESeq2, edgeR) do not count
the reads on the genes of the annotation but on the consensus peaks of the PEAKS run of the same
config, see :ref:`chipseq-peaks`. The result is a differential analysis of the read counts in peaks
between the groups of the IP samples. ``"genes"`` is the default and the behaviour without the key.

.. code-block:: json

    "DE": {
        "TOOLS": {"deseq2": "Analysis/DE/DESEQ2.R", "edger": "Analysis/DE/EDGER.R"},
        "COUNTON": "peaks",
        "PEAKTOOL": "macs3",
        "COMPARABLE": {"WT-vs-KO": [["WT"], ["KO"]]},
        "EXCLUDE": [],
        "...": "..."
    }

``configs/tutorial_chipseq.json`` is a complete config with PEAKS and DE on peaks. DE on peaks
works with Snakemake and with Nextflow (``--nextflow``), the keys, the checks and the files are
the same.

**Requirements.**

* ``PEAKS`` is listed in ``WORKFLOWS`` before ``DE``, and ``PEAKS.TOOLS`` holds ``macs2`` or
  ``macs3``. Only these two write a consensus set. If both are listed, ``DE.PEAKTOOL`` names the
  one whose peaks are counted on; with one of them the key can be left out.
* ``COUNTON`` and ``PEAKTOOL`` are read at the top level of ``DE`` only. In the entry of a
  condition or among the ``OPTIONS`` of a tool they are an error, DE would count on genes there.
* ``COUNTTOOL`` of the DE tools is ``featureCounts`` (the default), and ``DE.POSTDE`` is not
  enabled: PostDE works on genes, consensus peaks have no gene IDs.

**What is counted.** For every DE sample featureCounts counts the reads of the filtered BAM of the
PEAKS run (``PEAKS/<combo>/FILTERED/<condition>/<sample>_mapped_<type>.bam``) that overlap a
consensus peak (``PEAKS/<combo>/CONSENSUS/consensus_<type>.saf``). ``<type>`` is
``sorted_unique``, with DEDUP in the workflow ``sorted_unique_dedup``, as in gene mode. These are
the reads that are left after ``FILTER`` and ``BLACKLIST``. The call is
``featureCounts <QUANT> -s 0 -F SAF``, with ``-p --countReadPairs`` for a paired-end sample, so
fragments are counted there. Single-end or paired-end is what the PEAKS run resolved for the
sample, not ``SEQUENCING`` of DE. Peaks have no strand: ``-s 0`` stands after the ``QUANT``
options, a strand option in ``QUANT`` has no effect. Options that refer to a GTF annotation
(``-t``, ``-g``) are not needed, ``QUANT`` can stay empty. DE reads the files of the PEAKS run as
they are and recomputes none of them.

**Samples.** The DE samples are the IP samples of the PEAKS run. The controls of the peak calling
are not counted, MONSDA logs ``Controls of the peak calling are no DE samples: ...``. A condition
that holds only controls, for example the inputs in a condition of their own, needs no entry in
``DE``. Every other sample of the DE step has to be a sample peaks were called for, only those
have a filtered BAM. A sample that is not (listed in ``PEAKS.EXCLUDE``, or of a condition without
an entry for the MACS tool) has to be listed in ``DE.EXCLUDE``. An entry of ``DE.EXCLUDE`` is
the name of a sample, which applies to every condition with a sample of that name, or the name
with its condition path (``Ecoli/KO/KO_ip2``), which names one sample. The error messages name
samples with their condition path, that form can be copied into the list. An entry that matches
no sample of ``SETTINGS`` excludes nothing, MONSDA warns at startup with
``DE.EXCLUDE: '<entry>' matches no sample of SETTINGS, nothing is excluded by it``.

**Comparisons.** Groups are the labels of ``GROUPS`` in ``SETTINGS``, as in gene mode, but only
the groups of the counted samples exist. With an empty ``COMPARABLE`` every group of the counted
samples is compared with every other one; the group labels of the controls take no part. A
comparison of ``COMPARABLE`` that names a group without a counted sample stops MONSDA at startup,
as does an empty ``COMPARABLE`` with fewer than two groups of counted samples.

**Replicates.** As on genes, DE needs at least two counted samples, here IP samples, in every
group that is compared. The controls of the peak calling are not counted and are no replicates of
the IP samples. MONSDA warns at startup for a compared group with a single IP sample and does not
stop: with one IP sample per group the standard scripts stop in R, after the PEAKS run and the
counting. DE without replicates is not recommended: :ref:`de-without-replicates` says what the
warning names, what the scripts do then, how ``Analysis/DE/EDGER_no_rep.R``, the workaround for
data without replicates, is selected, and why its p-values and FDR, like those of the fallback of
``EDGER.R``, are not valid statistics.

**Analysis sets.** With analysis sets (``SET`` in ``SETTINGS``, see :ref:`config-sets`) DE runs
once per set, on the consensus peaks and the filtered BAMs of the PEAKS run of the same set, and
writes to a directory of its own, e.g. ``DE/bwa-picard/deseq2_DE-<set>/``. ``COMPARABLE`` holds for every set: each set that runs DE
needs a counted sample for every group of every comparison.

**Results.** The outputs are those of a DE on genes, e.g. below ``DE/bwa-picard/deseq2_DE/``. The feature IDs of all
tables are the IDs of the consensus peaks (``consensus_000001`` and so on). Their coordinates are
in ``consensus_<type>.bed.gz``, and ``consensus_<type>.boolean.tsv.gz`` says which sample has a
peak there. Both tools normalize as for genes (DESeq2 median of ratios, edgeR TMM), which assumes
that most peaks do not change between the groups. If the binding changes globally, the fold
changes are relative to that shift.

**Few peaks.** A consensus set of a small genome or of a factor with few binding sites can hold
too few peaks for parts of the analysis. The DE run then goes on and says what it did instead:
if DESeq2 cannot fit the trend of the dispersions over the mean, it uses the dispersion estimates
of the single peaks and logs ``WARNING: DESeq2 could not fit the dispersion trend of ...``. A
figure that cannot be drawn (for example a heatmap of one peak) is written as a placeholder that
names the reason, with ``WARNING: <figure> could not be drawn (...), <file> is a placeholder`` in
the log.

**Empty inputs.** If the consensus set holds no peak, the counting step stops with
``ERROR: consensus peak set is empty, nothing to count`` and DE does not run. A DE sample whose
filtered BAM holds no reads stops the counting step with
``ERROR: no reads in <bam>, list the sample <ID>/<condition>/<sample> in DE.EXCLUDE``.

**Switching between genes and peaks.** The count tables of gene mode and of peak mode have the
same file names. If ``COUNTON`` is changed in a run directory that already holds DE results,
Snakemake notices the changed rule and counts again. With ``--rerun-triggers mtime`` (see
:ref:`upgrade-notes`) it does not: remove the DE results first, or use a new run directory.

**Startup checks.** These stop MONSDA before any job runs, each as
``DE config invalid: <message>``:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Cause
     - Message
   * - ``COUNTON`` is neither ``peaks`` nor ``genes``
     - ``DE.COUNTON has to be 'peaks' or 'genes' (default), got <value>``
   * - ``COUNTON`` or ``PEAKTOOL`` below the top level of ``DE``
     - ``<keys> would be ignored: COUNTON and PEAKTOOL are keys of the top level of DE
       (DE.COUNTON, DE.PEAKTOOL), DE would count on genes``
   * - ``PEAKS`` missing in ``WORKFLOWS``
     - ``DE.COUNTON is 'peaks' but PEAKS is not in WORKFLOWS, DE counts on the consensus peaks
       and in the filtered BAMs of the PEAKS run of this config``
   * - ``DE`` listed before ``PEAKS``
     - ``DE.COUNTON is 'peaks' but DE runs first, please list PEAKS before DE in WORKFLOWS, DE
       reads the files of the PEAKS run``
   * - ``DE.POSTDE`` enabled
     - ``DE.POSTDE is enabled and DE.COUNTON is 'peaks': POSTDE works on genes, consensus peaks
       have no gene IDs. Please set DE.POSTDE.enabled to false or remove DE.COUNTON.``
   * - ``PEAKTOOL`` is no MACS tool
     - ``DE.COUNTON is 'peaks' but DE.PEAKTOOL is <value>, the consensus peaks are only written
       by macs2, macs3``
   * - ``PEAKTOOL`` is not in ``PEAKS.TOOLS``
     - ``DE.COUNTON is 'peaks' but DE.PEAKTOOL <tool> is not a tool of the PEAKS step
       (PEAKS.TOOLS: <tools>)``
   * - no ``PEAKTOOL`` and both MACS tools in ``PEAKS.TOOLS``
     - ``DE.COUNTON is 'peaks' but PEAKS.TOOLS has several MACS tools (macs2, macs3), set
       DE.PEAKTOOL to one of them``
   * - no ``PEAKTOOL`` and no MACS tool in ``PEAKS.TOOLS``
     - ``DE.COUNTON is 'peaks' but PEAKS.TOOLS has no MACS tool (macs2, macs3), only these write
       the consensus peaks``
   * - another ``COUNTTOOL`` than featureCounts
     - ``DE.COUNTON is 'peaks' but COUNTTOOL of <tool> is <value>, consensus peaks are counted
       with featureCounts only``
   * - a condition without DE entry holds a sample that is no control
     - ``DE.COUNTON is 'peaks' but the condition <condition> has no entry in DE and its
       sample(s) <samples> are no controls of the peak calling, they would have to be counted.
       Please add a DE entry for the condition or list the samples in DE.EXCLUDE.``
   * - with analysis sets: a control of ``PEAKS.COMPARABLE`` does not resolve to one sample,
       e.g. inputs of the same name below two IDs that are named without their condition path
     - ``DE.COUNTON is 'peaks' but the controls of the peak calling of the analysis set '<set>'
       cannot be resolved, so the samples to count cannot be told from the controls: Control
       <name> of IP sample <sample> exists in several other conditions (<conditions>) but not in
       its own, please qualify it with its condition path in PEAKS COMPARABLE, e.g. <sample>``
   * - a comparison names a group without a counted sample. With analysis sets the message
       starts ``DE.COUNTON is 'peaks' but in the analysis set '<set>' the comparison ...`` and
       ends with ``DE.COMPARABLE holds for every analysis set: the groups of its comparisons have
       to exist in each set that runs DE. A set that is not to be compared needs no entry in DE``
     - ``DE.COUNTON is 'peaks' but the comparison <name> of DE.COMPARABLE names the group
       <group>, which has no counted sample: the controls of the peak calling and the samples in
       DE.EXCLUDE are not counted. Groups with counted samples: <groups>``
   * - empty ``COMPARABLE`` and fewer than two groups of counted samples
     - ``DE.COUNTON is 'peaks' but DE has no COMPARABLE and there is nothing to compare: the
       counted samples are all of the group <group> (the controls of the peak calling and the
       samples in DE.EXCLUDE are not counted). Please check GROUPS in SETTINGS or set
       DE.COMPARABLE.``
   * - a DE sample has no called peaks (checked once the FASTQ files are in place)
     - ``DE.COUNTON is 'peaks' but no peaks are called with <tool> for the DE sample(s)
       <samples> (listed in PEAKS.EXCLUDE, or the condition has no entry for <tool> in PEAKS),
       so there is no filtered BAM to count in. Please list them in DE.EXCLUDE or call peaks for
       them.``

Not in this table, since MONSDA does not stop for it: a compared group with a single IP sample is
a ``WARNING`` at startup, see **Replicates** above and :ref:`de-without-replicates`.

PostDE (GO/GSEA/GSVA/decoupleR/dream)
#####################################

PostDE runs enrichment and regulatory analysis on the results of a DE analysis (DESeq2/edgeR only; DEU/DTU/DAS are not supported). It is configured inline in the main config under ``DE.POSTDE``, see :ref:`config-file` for the schema, the background semantics and examples.

PostDE needs comparisons with replicates. With ``DE.POSTDE`` enabled ``EDGER.R`` does not test a comparison of two groups with one sample each with its fixed-BCV fallback, it skips it, and ``EDGER_no_rep.R`` writes no input for PostDE at all: MONSDA stops at startup if that script is in ``DE.TOOLS`` while ``DE.POSTDE`` is enabled, see :ref:`de-without-replicates`.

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

With analysis sets (``SET`` in ``SETTINGS``, see :ref:`config-sets`) TRACKS writes one hub per
set: the hub files are ``TRACKS/set-<set>_hub.txt``, ``TRACKS/set-<set>_genomes.txt`` and
``TRACKS/set-<set>_trackdb.txt``, and the hub is named after the set unless the tool options of
the hub set another name. A hub holds the tracks of the conditions of its set, so the tracks of
two genomes never share a hub. A condition without ``SET`` that only holds the inputs of the
peak calling may have an entry in ``TRACKS`` next to the sets: its tracks are built once and
listed in the hub of every set that uses one of them as a control, see :ref:`config-sets`.
A file ``<track>.bw.trackdone`` marks a track as listed in the hub of its run, for these shared
tracks it is ``<track>.bw.set-<set>.trackdone``, one per set.

Both engines write the same files, with and without sets: the tracks of a sample to
``TRACKS/<combination>/<condition>/``, its BED files to ``BED/<combination>/<condition>/`` and
the logs to ``LOGS/<combination>/<condition>/<sample>/TRACKS/ucsc/``. The options of the hub
call (``GenerateTrackDb.py``) are the tool options of the condition of the sample, key
``UCSC`` and without it key ``TRACKS``. The hub files hold the paths of the tracks and of the
genome directory relative to the run directory.

.. note::
    Nextflow runs of earlier versions published the tracks and BED files of all samples below
    ``TRACKS/<combination>/ucsc/<condition>/`` and ``BED/<combination>/ucsc/<condition>/``
    (``ucsc-<set>`` with sets) with the first condition of the run for every sample, so two
    conditions with a sample of the same name stopped the run. They published no log of the
    step, read the options of the hub call only under the key ``UCSC`` and wrote the absolute
    path of the genome directory to the hub files.
    Files of such a run stay where they are, a new run builds the tracks at the paths above.
    A Nextflow run of a set that finds the shared tracks of a condition without ``SET``
    published and not older than their BAM file lists them in its hub without building them
    again.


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

.. _chipseq-peaks:

ChIP-seq with MACS
------------------

For ``macs2`` and ``macs3`` the PEAKS step does more than call peaks. The reads can be filtered
before the call, a consensus peak set is built from the replicates, and two optional parts add
the IDR between replicates and a ChIP QC with its own MultiQC report. The consensus set can be
the feature set of a differential analysis, see :ref:`de-on-peaks`. Everything is configured in
the ``PEAKS`` section of the config, the keys and the levels they are read at are listed in
:ref:`config-chipseq`. ``configs/tutorial_chipseq.json`` is a complete example, the
:ref:`tutorial <tutorial-chipseq>` walks through it.

One PEAKS run covers all conditions that have an entry for the tool. Its jobs are, in this order:
filter the BAM of every IP and every control, call peaks on the filtered BAMs, add sequence and
tracks to the peaks as before, build the consensus set, write the summary of the peak calls and,
if switched on, run IDR and QC.

These are several jobs per sample and BAM type. Their rules ask for one thread each, so with
Snakemake as many of them run at once as ``-j`` allows (at most ``MAXTHREADS``), also in a run
that is started without an executor or profile. The four deepTools rules of the QC (signal
track, fingerprint, correlation, profile) are the exception: each asks for ``MAXTHREADS``
threads, as the rules of the mapping do, and such a rule runs alone in a run of that kind. See
:ref:`slurm` for how every rule becomes a job of its own.

A config can hold several experiments that must not share a consensus set, for example several
targets or two genomes. They are kept apart with analysis sets (``SET`` in ``SETTINGS``): PEAKS
then runs once per set, and every set gets its own consensus set, IDR, QC, MultiQC report and
track hub, below ``PEAKS/<combination>/<tool>-<set>/``. See :ref:`config-sets`. Where this
section says "the run", that is the run of one set, or the one run of a config without ``SET``.

.. note::

    **Engine status.** Everything in this section and in :ref:`de-on-peaks` works with Snakemake
    and with Nextflow (``--nextflow``): the keys, the startup checks, the result files and the
    log files are the same. Where this section says "rule", that is a process with Nextflow.

    The processes that sort and set no memory of their own (those of the peak callers and of
    ``TRACKS`` with ``ucsc``) give the sort the memory of the process if the Nextflow
    configuration of the run sets one (``process.memory``, as
    ``profile_nextflow/nextflow.config`` of the repository does), and 4 GB if it sets none, like
    the Snakemake rules without a memory resource. No Nextflow run needs a ``process.memory``.

    The other peak callers (``peaks``, ``piranha``, ``scyphy``) do not read the keys of this
    section with either engine. A warning names ``BLACKLIST``, ``IDR`` and ``CHIPQC`` if they are
    set and such a tool is listed in ``TOOLS``.

Further tools used by this part, each in its own conda environment:

.. list-table::
   :header-rows: 1
   :widths: 20 45 20 15

   * - TOOL
     - USED FOR
     - ENV
     - LINK
   * - samtools, BEDTools
     - read filter, blacklist, alignment statistics
     - bedtools, samtools
     - `samtools <http://www.htslib.org/>`_, `bedtools <https://bedtools.readthedocs.io/>`_
   * - idr
     - irreproducible discovery rate between two replicates
     - idr
     - `idr <https://github.com/nboley/idr>`_
   * - deepTools
     - signal tracks, fingerprint, read count correlation, profile over genes
     - deeptools
     - `deeptools <https://deeptools.readthedocs.io/>`_
   * - phantompeakqualtools
     - strand cross-correlation, NSC and RSC
     - phantompeakqualtools
     - `phantompeakqualtools <https://github.com/kundajelab/phantompeakqualtools>`_
   * - preseq
     - library complexity
     - preseq
     - `preseq <https://github.com/smithlabcode/preseq>`_
   * - HOMER
     - annotation of peaks
     - homer
     - `homer <http://homer.ucsd.edu/homer/>`_
   * - MultiQC
     - report of the ChIP QC
     - qc
     - `multiqc <https://multiqc.info/>`_

Samples, controls and replicates
--------------------------------

Which sample is an IP and which one a control is set with ``COMPARABLE``, see :ref:`config-file`.
What is a replicate of what is set with ``GROUPS`` in ``SETTINGS``.

* Every sample that is a value of ``COMPARABLE`` is a control. A control is filtered and is part
  of the QC. It is not called, and it is no part of the consensus set, of the IDR and of a DE on
  peaks.
* A bare control name is looked up in the condition of the IP first and only then in the other
  conditions, so every condition can hold its own ``input1``. A name with the condition path
  (``Ecoli/WT/WT_input1``) is taken as given.
* An IP without an entry in ``COMPARABLE`` is called without a control. That is allowed, but a
  forgotten entry looks the same, so MONSDA names these samples in one ``WARNING`` when it
  starts: ``PEAKS: <n> IP samples have no entry in PEAKS.COMPARABLE and are called WITHOUT
  control with <tool>: <samples>``. An input that is the control of no IP is called as IP and is
  in that list. If no sample has a control, the warning says that instead (``PEAKS: no sample has
  a control in PEAKS.COMPARABLE, all <n> samples of the conditions with an entry for <tool> are
  called WITHOUT control``). With Snakemake the log of the PEAKS run holds one more line for each
  of them, ``No control for sample <sample>, calling peaks without input control``, written when
  the peak calling of the sample is planned. In ``peak_summary.tsv`` such an IP has the status
  ``called without control: none assigned``, see `Summary of the peak calls`_.
* A control whose filtered BAM holds no reads is treated like a missing control: the IP is called
  without ``-c``, and the log of the rule and the output of the run get
  ``WARNING: control <bam> has no reads, calling <ip bam> WITHOUT control``. An IP without reads
  gives empty peak files and stops no rule, its log holds ``File <bam> empty``.
  For a paired-end sample (MACS format ``BAMPE``) "no reads" means no fragment that MACS counts,
  see `Summary of the peak calls`_: MACS ends with an error on such a file even if it holds
  alignments (second mates or improper pairs only), so it is handled like an empty one and the
  messages say ``has no fragments`` and ``File <bam> empty of fragments ...``.
* Which IP was called with which control, and which one without, is listed for the whole run in
  the summary of the peak calls, see `Summary of the peak calls`_.
* IP samples with the same label in ``GROUPS`` are replicates of each other, for the consensus
  set and for the IDR. The label is not qualified by the condition: samples of two conditions with
  the same label are one group. ``GROUPS`` is read by position, so the controls need an entry as
  well. Their label is not used by this step; a label of their own (``WT_input``) keeps them
  apart from the IPs.
* Where one file holds several samples (consensus table, fingerprint, QC tables, IDR file names,
  track hub) a sample is named by its label: the condition path and the sample name with every
  character other than letters, digits and ``_`` replaced by ``_``, e.g. ``Ecoli_WT_WT_ip1`` for
  ``Ecoli/WT/WT_ip1``. Two samples with the same label stop MONSDA at startup.
* ``PEAKS.EXCLUDE`` lists samples that are left out. An entry is a bare sample name, which applies
  to every condition with a sample of that name, or a name with the condition path
  (``Ecoli/WT/WT_ip2``), which names one sample. To take one IP out of a run, three places
  change: the sample goes into ``PEAKS.EXCLUDE``, its key is removed from ``PEAKS.COMPARABLE``
  (a key that matches no sample of the step stops MONSDA at startup, and an excluded sample is
  none), and its control goes into ``PEAKS.EXCLUDE`` as well, unless another IP uses it: a
  sample that is no value of ``COMPARABLE`` any more is called as an IP itself, and its
  "peaks" enter the consensus set. With DE on the consensus peaks both samples are listed in
  ``DE.EXCLUDE`` too, see `DE on consensus peaks`_.
* The samples of a condition without an entry for the tool are not called, but can be the control
  of an IP of another condition, see :ref:`config-file`.

Read filtering
--------------

Peaks are called on filtered BAMs,
``PEAKS/<combo>/FILTERED/<condition>/<sample>_mapped_<type>.bam`` with their index, one for every
IP and every control and for every BAM type (``sorted`` and ``sorted_unique``, with DEDUP in the
workflow also ``sorted_dedup`` and ``sorted_unique_dedup``). ``<combo>`` is the tool combination
of the run followed by the peak caller, e.g. ``bwa-picard/macs3``, with analysis sets followed by
the peak caller and the set, e.g. ``bwa-picard/macs3-Ecoli-Fnr``. Two keys say what is removed:

* ``FILTER`` is a tool option (``PEAKS.<condition>.<tool>.OPTIONS.FILTER``). It holds arguments
  of ``samtools view`` that select reads, e.g. ``-q 30 -F 1804``: a mapping quality of at least
  30, and no read that is unmapped, has an unmapped mate, is a secondary alignment, failed the
  quality check or is marked as duplicate. ``-F 1804`` keeps supplementary alignments (flag
  2048), ``-F 3852`` removes them as well; MACS leaves them out of the call either way, but
  the QC and a DE on peaks read the same filtered BAMs.
  Arguments that change what ``samtools view`` writes
  are no filter: ``-c`` (``--count``), ``-o`` (``--output``) and ``-U`` (``--unoutput``,
  ``--output-unselected``) stop MONSDA at startup, see `Startup checks of PEAKS`_. Whatever
  else leaves no valid BAM stops the rule with ``ERROR: no valid BAM after filtering <bam>,
  FILTER has to select reads and must not change what samtools view writes``.
* ``BLACKLIST`` is the path of one BED file, gzipped or not, with the regions to exclude. Every
  alignment that overlaps one of them is removed (``bedtools intersect -v``). The key stands at
  the top level of ``PEAKS`` (``PEAKS.BLACKLIST``, for all conditions) or at the level of a
  condition (``PEAKS.<condition>.BLACKLIST``; in a nested condition tree at any level of the
  path). The deepest level wins. It is not a tool option: inside the entry of a tool it is an
  error at startup. The file has to exist when the run starts, nothing writes it: a run stops
  at startup with ``PEAKS config invalid: PEAKS BLACKLIST file <path> (condition <condition>)
  does not exist ...``. With ``--save`` nothing runs, the same text is a ``WARNING`` then. A
  relative path is read below the working directory given with ``-d``, where both engines
  resolve it.

``FILTER`` anywhere else is an error at startup as well: at the top level of ``PEAKS``, at the
level of a condition, or directly in the entry of a tool outside of ``OPTIONS``
(``PEAKS.<condition>.<tool>.FILTER``). See `Startup checks of PEAKS`_.

Without both keys the filtered BAM is a link to the mapped BAM. Details:

* The chromosome names of the blacklist have to be those of the reference. If none of them is in
  the header of the BAM, the rule stops with
  ``ERROR: no blacklist chromosome found in BAM header``. A blacklist without a line stops it with
  ``ERROR: blacklist <file> holds no interval``. Names that are missing in the BAM while others
  match are listed in a ``WARNING`` line, nothing is removed for them. The line is written to
  the log of the rule and to its error stream, so it is in the output of the run as well. What
  bedtools reads as a header is no chromosome for this check: empty lines, lines that start
  with ``#``, ``>`` or ``!``, lines that start with ``track``, ``browser`` or ``visibility``,
  and a line of column names (``chrom`` followed by a blank or tab; upper or lower case).
  bedtools is given the blacklist without these lines, so a comment or track line at the end
  of the file and a line of blanks, on which bedtools 2.31.1 fails, do no harm.
* A filter that leaves no read gives a BAM that holds the header only. Later steps treat it like
  any BAM without reads.
* A control is filtered like the other samples of its condition if that condition is part of the
  run. A control from another condition (one without an entry for the tool, or one of another
  analysis set) is filtered for this run with the ``FILTER`` of its own entry for the tool if its
  condition has one, otherwise with the ``FILTER`` of its IP samples. If these IP samples have
  different filters, MONSDA stops at startup, see `Startup checks of PEAKS`_. Every run filters
  its own copy of such a control, below its own ``FILTERED`` directory.

  This does not depend on analysis sets. Also in a config without ``SET``, inputs in a
  condition without an entry for the tool are filtered with the ``FILTER`` of their IPs, so
  that IP and control are selected in the same way. For another filter, or none, give the
  condition of the inputs an entry for the tool: the ``FILTER`` of that entry is then the one
  of the inputs, and an entry without ``FILTER`` means no ``FILTER`` for them.
* Of a paired-end sample only whole pairs are kept, see `Paired-end data`_.

Peak calling
------------

``FINDPEAKS`` holds the arguments of ``callpeak`` as before, and ``--broad`` in it switches the
outputs from narrowPeak to broadPeak. MACS writes its files to
``PEAKS/<combo>/<condition>/`` with the prefix ``<sample>_peak_<type>``;
``<sample>_peak_<type>.bed.gz`` is a link to the gzipped narrowPeak or broadPeak file. The rule
removes the files MACS wrote for the sample in an earlier run first, so a new run after a change
of the config, for example from narrow to broad peaks, needs no cleaning by hand.

The rule gives ``callpeak`` the BAM of the sample, its control, the format and the name and
directory of the output. ``FINDPEAKS`` must not set them again: MACS takes the value it reads
last, another name or directory leaves the following rules without their files after the peaks
were called, and another format reads a paired-end sample as single reads. MONSDA therefore stops
at startup for ``-t`` (``--treatment``), ``-c`` (``--control``, the control is set with
``PEAKS.COMPARABLE``), ``-n`` (``--name``), ``--outdir`` and ``-f`` (``--format``, the format
follows ``SEQUENCING``) in ``FINDPEAKS``, also for a long flag that is abbreviated, see
`Startup checks of PEAKS`_.

For single-end data MACS estimates the fragment size from the data and needs enough paired peaks
for that. On a small genome or with few binding sites it cannot build this model. The rule then
fails, and its log ends with ``ERROR: <macs> could not build its model for <bam>, too few paired
peaks (see above). Set the fragment size with --nomodel --extsize <n> in the tool option
FINDPEAKS``. Do as the message says: ``"FINDPEAKS": "-g 4.6e6 --nomodel --extsize 200"`` calls
without the model, with the fragment size of the library as ``--extsize``. For paired-end data
MACS takes the fragments from the pairs (``-f BAMPE``, see `Paired-end data`_) and builds no
model; ``--nomodel`` and ``--extsize`` have no effect there.

Summary of the peak calls
-------------------------

Every run writes ``PEAKS/<combo>/peak_summary.tsv``, one line per IP sample and BAM type:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Column
     - Content
   * - ``sample``
     - the IP sample with its condition path
   * - ``bam_type``
     - BAM type of the call (``sorted``, ``sorted_unique`` ...)
   * - ``control``
     - the control of the sample, ``NA`` if none is assigned
   * - ``fragments_ip``, ``fragments_control``
     - what MACS counts in the filtered BAM of IP and control for this call. Single-end sample
       (MACS format ``BAM``): the reads, every alignment of the BAM. Paired-end sample (MACS
       format ``BAMPE``): the fragments, one per read pair, the number MACS prints as
       ``total fragments in treatment`` and ``in control``. ``NA`` for a control that is not
       assigned
   * - ``peaks``
     - number of peaks called
   * - ``status``
     - ``called with control``, ``called without control: none assigned``,
       ``WARNING: called without control: the control has no fragments`` or
       ``WARNING: not called: the IP has no fragments``. An IP with fewer than 1000 fragments
       has the status of its call as a ``WARNING`` that ends with
       ``the IP has fewer than 1000 fragments``, e.g.
       ``WARNING: called with control: the IP has fewer than 1000 fragments``

A fragment of a paired-end sample is the alignment of the first mate of a proper pair, without
secondary, supplementary and QC-failed alignments (``samtools view -c -f 3 -F 2956``). A read
without its mate and a pair that is not flagged as proper are no fragment for MACS and are not
counted. The peak call tests the BAMs with the same filter, so the status of the table is what
the peak caller was given. For a single-end sample every alignment record of the BAM is counted;
MACS itself leaves out unmapped reads and secondary, supplementary and QC-failed alignments, so
the two numbers differ if the filtered BAM still holds such records. A paired-end IP whose
control is single-end is read as ``BAM`` by MACS (see `Paired-end data`_), its alignment records
are counted.

MACS calls peaks on any number of fragments. An IP of a few hundred reads gave about one peak
per read and a FRiP of 1.0 in test runs, and such peaks enter the consensus set like all others.
Below 1000 fragments the call is therefore marked, the peak files are written as for every
sample: check the sample (failed library, wrong file, a ``FILTER`` that removes nearly all
reads) and take it out with ``PEAKS.EXCLUDE`` if it is not usable. The limit is fixed and far
below what a usable sample has, it is no measure of sequencing depth.

A call that silently lost its control is visible without opening a file. The rule that writes
the table prints the lines with a ``WARNING`` status, they are part of the output of the
sub-workflow. A run that MONSDA starts itself (no ``--save``) reads the table when the PEAKS run
of a tool has ended, with Snakemake and with Nextflow, and logs each of these lines as a
``WARNING`` of its own, on the console and in ``LOGS/MONSDA.log``::

    PEAKS: Ecoli/WT/WT_ip1 (sorted) was called WITHOUT control, its control Ecoli/WT/WT_in1 has no fragments
    PEAKS: Ecoli/WT/WT_ip2 (sorted) was not called, it has no fragments
    PEAKS: Ecoli/KO/KO_ip1 (sorted) was called on 315 fragments only, fewer than 1000
    PEAKS: 3 of 8 peak calls without their control, on few fragments or without fragments, see PEAKS/<combo>/peak_summary.tsv

The same lines are repeated as the last lines of MONSDA, after all other steps, below
``PEAKS: peak calls of this run were made without their control, on few fragments or not at all:``.
The table is read, not the output of the sub-workflow: it is the same file for both engines, and it also
holds the calls of a run in which the rule had nothing to do because the table was up to date.
A run without such a call adds no line. The calls of ``JOBS/MONSDA.commands`` started by hand
print the lines of the rule only.

These lines are the rows with a ``WARNING`` status. An IP that has no entry in
``PEAKS.COMPARABLE`` is not one of them: it was given what the config assigns, its row says
``called without control: none assigned``. MONSDA names these IPs in a ``WARNING`` when it
starts, see `Samples, controls and replicates`_. After the PEAKS step, look for that status in
the table to find an IP whose entry is missing, for example because of a forgotten line.

The log of the step is ``LOGS/<combo>/PEAKS/<tool>/peaksummary.log``. With ``CHIPQC`` the table
is the section "Peak calling" of the MultiQC report.

Consensus peaks
---------------

Every run with ``macs2`` or ``macs3`` writes one consensus peak set per BAM type, built from the
peaks of the IP samples of all conditions of the run. There is no switch for it. Conditions that
must not share a consensus set (other targets, another genome) belong into different analysis
sets, see :ref:`config-sets`.

* The peaks of all IP samples are merged, overlapping and directly adjacent peaks become one
  interval.
* An interval is kept if, in at least one group, ``min(minreps, size of the group)`` samples have
  a peak in it. A group with a single replicate therefore keeps all its peaks. IP samples without
  a group label form one group together.
* ``minreps`` is set with the tool option ``CONSENSUS``, written as ``"minreps=3"``. The default
  is 2. One set is built for all conditions: a condition without the option follows the others,
  different values in two conditions are an error at startup.

The files are written to ``PEAKS/<combo>/CONSENSUS/``:

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - File
     - Content
   * - ``consensus_<type>.bed.gz``
     - BED with 6 columns. The name is the peak ID (``consensus_000001`` and so on, in the order
       of chromosome and start), the score is the number of samples with a peak in the interval,
       the strand is ``.``
   * - ``consensus_<type>.saf``
     - the same intervals in the SAF format of featureCounts (1-based start, strand ``+``)
   * - ``consensus_<type>.gtf.gz``
     - one ``gene`` and one ``exon`` line per peak, ``gene_id`` and ``gene_name`` are the peak ID
   * - ``consensus_<type>.boolean.tsv.gz``
     - a header line, then one row per peak: ``peak_id`` and one column per IP sample (named by
       its label) with 1 if the sample has a peak in the interval and 0 if not

Every IP sample is part of the table, also one without peaks: the size of its group counts. If no
interval is kept, the files hold no peak (the SAF its header line only).

IDR between replicates
----------------------

``"IDR": true`` at the top level of ``PEAKS`` runs `idr <https://github.com/nboley/idr>`_ for
every pair of IP samples of one group, for every BAM type. A group of three replicates gives
three pairs. Controls and samples without a group label are in no pair. If no group has two IP
samples, a warning says so and the tables hold their header only.

The call is ``idr --samples <a> <b> --input-file-type <narrowPeak|broadPeak> --rank signal.value``
on the peak files of the two samples, with the tool option ``IDR`` as further arguments. The two
samples of a pair are compared in one call, so the option has to be the same for their conditions.

* ``PEAKS/<combo>/IDR/<group>/<a>_vs_<b>_<type>.idr.txt.gz`` is the result of idr for the pair,
  ``<a>`` and ``<b>`` are the labels of the samples. Next to it ``.idr.log`` holds the log idr
  writes. Look at its line ``Final parameter values``: the first value is the mean of the
  reproducible component the model fitted. A value near 0 means that idr found no such component,
  the fit is not usable and the numbers of the pair say nothing about the replicates.
* ``PEAKS/<combo>/IDR/idr_<type>_mqc.tsv`` is one table per BAM type with a row per pair: the
  number of peaks tested (the peaks of the result, these are the peaks the two replicates share)
  and the number of them with an IDR of at most 0.05 (column 5 of the result, the scaled IDR, is
  540 or more). With ``CHIPQC`` the table of the QC BAM type is part of the MultiQC report.

idr needs at least 20 peaks. A pair with a sample of fewer than 20 peaks, a pair with fewer than
20 peaks left after merging the two samples, and a pair of one sample with narrow and one with
broad peaks is skipped: a line in the log, an empty result and a row of zeros in the table.

IDR is a measure, it does not change the peak files or the consensus set. Only pairs of
replicates are compared, pooled samples and pseudo-replicates are not built. IDR is meant for
narrow peaks called with a relaxed threshold, for example ``-p 1e-3`` in ``FINDPEAKS``, so that
the peak lists hold noise the method can separate from signal. On peaks called with a stringent
threshold and on broad peaks the numbers are of limited use.

ChIP QC
-------

``"CHIPQC": true`` at the top level of ``PEAKS`` adds a QC of the IP samples and their controls
and one MultiQC report for the run. The QC reads the filtered BAMs of one BAM type, called
``<qctype>`` below: ``sorted_unique_dedup`` if DEDUP is part of the workflow, ``sorted_unique`` if
not. preseq is the exception: it estimates the complexity of a library from its duplicates and
always reads the ``sorted_unique`` BAM.

.. list-table::
   :header-rows: 1
   :widths: 25 40 20 15

   * - Part
     - Call
     - Tool option
     - One job per
   * - alignment statistics
     - ``samtools flagstat``, ``idxstats``, ``stats``
     -
     - sample
   * - library complexity
     - ``preseq lc_extrap``
     - ``PRESEQ``
     - sample
   * - strand cross-correlation
     - ``run_spp.R`` of phantompeakqualtools
     - ``CROSSCORR``
     - sample
   * - signal track
     - ``bamCoverage --normalizeUsing CPM``
     -
     - sample
   * - fingerprint
     - ``plotFingerprint``
     - ``FINGERPRINT``
     - run
   * - read count correlation
     - ``multiBamSummary bins``, then ``plotCorrelation`` (Spearman, heatmap with numbers)
     - ``CORRELATION`` for multiBamSummary, ``CORRPLOT`` for plotCorrelation
     - run
   * - profile over genes
     - ``computeMatrix scale-regions`` on the signal tracks, then ``plotProfile``
     - ``PROFILE`` for computeMatrix
     - run
   * - annotation of peaks
     - ``annotatePeaks.pl`` of HOMER
     - ``ANNOTATE``
     - IP sample, and consensus set of every BAM type
   * - tables
     - FRiP, number of peaks and peaks per annotation category of every IP sample
     -
     - run
   * - report
     - ``multiqc``
     - ``MULTI``
     - run

Every tool option is a string of further arguments for the call, e.g.
``"CORRELATION": "--binSize 500"`` or ``"CORRPLOT": "--corMethod pearson"`` (an argument given
there wins over the default of the rule). ``CROSSCORR`` and ``PRESEQ`` are read for the condition
of the sample and may differ between conditions. ``FINGERPRINT``, ``CORRELATION``, ``CORRPLOT``,
``PROFILE``, ``MULTI`` and ``ANNOTATE`` are used in calls that cover all conditions of the run: a
condition without the option follows the others, different values in two conditions of one run
are an error at startup.

On a small genome set ``--numberOfSamples`` in ``FINGERPRINT``: ``plotFingerprint`` samples
500000 bins of 500 nt by default, far more than a bacterial genome holds, which makes the step
slow and its plot large. Choose the number so that it times 500 stays below the size of the
genome, e.g. ``"FINGERPRINT": "--numberOfSamples 9000"`` for 4.6 Mb.

The profile and the annotation of peaks need the annotation of the run: ``ANNOTATION`` of
``PEAKS`` if it is set, the GTF of ``SETTINGS`` otherwise, its GFF if there is no GTF. Without an
annotation both are left out and the log says so. The profile is drawn over the ``gene`` lines of
the annotation. HOMER reads the file as GTF, a file ending in ``.gff`` or ``.gff3`` as GFF3.

FRiP is the number of reads of the ``<qctype>`` BAM of an IP sample that overlap its own peaks,
divided by all reads of that BAM.

The report is ``QC/Multi/PEAKS/<combo>/multiqc_report.html``, its data are in ``multiqc_data``
next to it. It holds the samtools, preseq, phantompeakqualtools and deepTools results, the summary
MACS writes for every IP sample, the tables above, the summary of the peak calls and, with
``IDR``, the IDR table of the QC BAM type. MultiQC reads the files of the samples of this run and
nothing else: results of an earlier run in the same directory, for example of a sample that is
excluded now, are not part of the report. Every section names a sample by its label
(``Ecoli_WT_WT_ip1``), so one sample is one row in all tables.

``MULTI`` holds further arguments of ``multiqc``, for example ``--title "ChIP QC"``. The file name
of the report is fixed, ``-n`` in ``MULTI`` has no effect. With analysis sets the name of the set
is added to the title (or becomes the title), so the reports of two sets can be told apart.

A BAM without reads and a sample without peaks give empty files and stop no rule. They are
missing in the plots and tables. The same holds for a library preseq or ``run_spp.R`` can read
but not evaluate (too few reads, no duplicates, no cross-correlation): the file of the sample is
empty and the log of the rule says why. Every other failure of the two tools stops the rule, in
particular an argument in ``PRESEQ`` or ``CROSSCORR`` that the tool does not know. The log then
ends with ``ERROR: preseq lc_extrap failed for <bam>, see its message above. Arguments of preseq
are set with the tool option PRESEQ, ...`` or the same for ``run_spp.R`` and ``CROSSCORR``.

Paired-end data
---------------

The read layout is resolved per sample, for its condition: ``SEQUENCING`` of ``PEAKS`` (tool
before condition before step level), then that of ``MAPPING``, then that of ``SETTINGS``. The
conditions of one run can differ in their layout.

* Filtering keeps whole pairs. ``FILTER`` and the blacklist remove single alignments, so every
  alignment whose mate alignment is no longer in the BAM is removed as well. This is decided per
  pair of alignments: a pair that maps to several loci keeps those loci where both alignments are
  left. The rule log gives the number of alignments removed for this reason.
* MACS reads every BAM type of a paired-end sample as ``BAMPE`` (``-f BAMPE``) and takes the
  fragments from the pairs. That includes the BAM types with uniquely mapped reads, which hold
  complete pairs only (see :ref:`mapping-unique`). With ``"UNIQUEPAIRS": "off"`` in ``MAPPING``
  a read can stand there without its mate; MACS still reads these BAMs as ``BAMPE`` and takes
  the fragment of such a pair from the first mate, if that is the one left. MACS reads
  IP and control in one format: a paired-end IP with a control that is not paired-end is read as
  ``BAM`` too, with the warning ``PEAKS: <sample> is paired-end, its control <control> is not,
  both are read as single reads (BAM)``.
* In the QC a paired-end sample gets ``preseq -P`` and ``bamCoverage --extendReads``.
  ``plotFingerprint`` reads all BAMs in one call and gets ``--extendReads`` only if every sample
  is paired-end.
* preseq merges the mates of a pair if they are at most 5000 nt apart. For a library with pairs
  further apart it stops and asks for a larger ``seg_len``, which can be set with
  ``"PRESEQ": "-seg_len <length>"``.
* A DE on peaks counts fragments for a paired-end sample.
* A control from a condition without an entry for the tool is read like the IP samples it belongs
  to. If these differ in their layout, MONSDA stops: one control cannot be single-end and
  paired-end.

Outputs of a ChIP-seq run
-------------------------

``<combo>`` is the tool combination with the peak caller (``bwa-picard/macs3``), with analysis
sets with the peak caller and the set (``bwa-picard/macs3-Ecoli-Fnr``). ``<type>`` is the BAM
type, ``<qctype>`` the BAM type of the QC, ``<label>`` the label of a sample.

.. list-table::
   :header-rows: 1
   :widths: 55 45

   * - Path
     - Content
   * - ``PEAKS/<combo>/FILTERED/<condition>/<sample>_mapped_<type>.bam``, ``.bam.bai``
     - filtered BAM of every IP and control
   * - ``PEAKS/<combo>/<condition>/<sample>_peak_<type>.bed.gz``
     - peaks of an IP sample (narrowPeak or broadPeak), next to it the files of MACS
       (``_peaks.xls``, for narrow peaks ``_summits.bed``)
   * - ``PEAKS/<combo>/<condition>/<sample>_peak_seq_<type>.bed.gz``
     - peaks with their sequence
   * - ``PEAKS/<combo>/<condition>/<sample>_peak_anno_<type>.bed.gz``
     - peaks with annotation, only with ``ANNOTATION`` set in ``PEAKS``
   * - ``PEAKS/<combo>/<condition>/<sample>_peak_<type>.fw.bedg.gz``, ``.re.bedg.gz``
     - peak scores as bedGraph
   * - ``TRACKS/PEAKS/<combo>/<condition>/<sample>_peak_<type>.fw.bw``, ``.re.bw``,
       ``TRACKS/PEAKS/<combo>/hub.txt``, ``genomes.txt``, ``trackdb.txt``
     - bigWig tracks of the peaks and the track hub of the run
   * - ``PEAKS/<combo>/peak_summary.tsv``
     - summary of the peak calls: control, fragments and number of peaks of every IP sample
   * - ``PEAKS/<combo>/CONSENSUS/consensus_<type>.bed.gz``, ``.saf``, ``.gtf.gz``,
       ``.boolean.tsv.gz``
     - consensus peak set
   * - ``PEAKS/<combo>/IDR/<group>/<label>_vs_<label>_<type>.idr.txt.gz``, ``.idr.log``
     - result and log of idr for a pair of replicates (``IDR``)
   * - ``PEAKS/<combo>/IDR/idr_<type>_mqc.tsv``
     - peaks tested and passing IDR 0.05 per pair (``IDR``)
   * - ``QC/PEAKS/<combo>/<condition>/<sample>_<qctype>.flagstat``, ``.idxstats``, ``.stats``
     - samtools statistics (``CHIPQC``, as all rows below)
   * - ``QC/PEAKS/<combo>/<condition>/<sample>.lc_extrap.txt``
     - complexity curve of preseq
   * - ``QC/PEAKS/<combo>/<condition>/<sample>_<qctype>.spp.out``, ``.spp.pdf``
     - cross-correlation: one line with NSC and RSC, and the plot
   * - ``QC/PEAKS/<combo>/<condition>/<sample>_<qctype>.bw``
     - signal track, CPM
   * - ``QC/PEAKS/<combo>/fingerprint_<qctype>.pdf``, ``.raw.txt``, ``.qcmetrics.txt``
     - fingerprint of all samples: plot, counts and metrics of deepTools
   * - ``QC/PEAKS/<combo>/correlation_<qctype>.pdf``, ``.tab``, ``.npz``
     - correlation of the read counts in bins: heatmap, matrix and counts
   * - ``QC/PEAKS/<combo>/profile_<qctype>.pdf``, ``.tab``, ``.mat.gz``
     - profile over genes, needs an annotation
   * - ``QC/PEAKS/<combo>/<condition>/<sample>_peak_<qctype>.annotatePeaks.txt``
     - HOMER annotation of the peaks of an IP sample, needs an annotation
   * - ``PEAKS/<combo>/CONSENSUS/consensus_<type>.annotatePeaks.txt``
     - HOMER annotation of the consensus set, needs an annotation
   * - ``QC/PEAKS/<combo>/frip_mqc.tsv``, ``peakcount_mqc.tsv``, ``peak_summary_mqc.tsv``,
       ``annotation_mqc.tsv``
     - tables for MultiQC, the last one needs an annotation
   * - ``QC/Multi/PEAKS/<combo>/multiqc_report.html``, ``multiqc_data/``
     - MultiQC report of the run and the data of MultiQC

Logs of a sample are in ``LOGS/<combo>/<condition>/<sample>/PEAKS/<tool>/``, logs of jobs that
cover the run in ``LOGS/<combo>/PEAKS/<tool>/``.

Startup checks of PEAKS
-----------------------

MONSDA checks the keys of this part when it starts, before any job runs, with Snakemake and with
Nextflow, and stops with ``PEAKS config invalid: <message>``:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Cause
     - Message
   * - ``IDR`` or ``CHIPQC`` is not true or false (``true``, ``yes``, ``on``, ``1`` and
       ``false``, ``no``, ``off``, ``0`` are read)
     - ``PEAKS IDR has to be true or false, got <type>: <value>. Arguments for idr are set with
       the tool option IDR``, for ``CHIPQC`` with a hint to its tool options
   * - a key at a level where nothing reads it: a tool option (``FILTER``, ``CONSENSUS``,
       ``FINGERPRINT``, ``CORRELATION``, ``CORRPLOT``, ``PROFILE``, ``MULTI``, ``CROSSCORR``,
       ``PRESEQ``, ``ANNOTATE``) at the top level of ``PEAKS``, at the level of a condition or
       directly in the entry of a tool; ``IDR`` or ``CHIPQC`` at the level of a condition or
       directly in the entry of a tool, ``CHIPQC`` also among its ``OPTIONS``; ``BLACKLIST``
       inside the entry of a tool or among its ``OPTIONS``
     - ``<keys> would be ignored.`` followed by where each of them belongs, e.g.
       ``PEAKS.Ecoli.WT.CONSENSUS would be ignored. CONSENSUS is a tool option
       (PEAKS.<condition>.<tool>.OPTIONS.CONSENSUS)``. For the switches the hint is ``IDR is the
       switch of the step (PEAKS.IDR, true or false) and the tool option with the arguments of
       idr (PEAKS.<condition>.<tool>.OPTIONS.IDR)`` and ``CHIPQC is the switch of the step
       (PEAKS.CHIPQC, true or false)``, for ``BLACKLIST`` it is ``BLACKLIST belongs to the level
       of a condition (PEAKS.<condition>.BLACKLIST) or of the step (PEAKS.BLACKLIST)``
   * - a key of ``COMPARABLE`` matches no sample of the step (a sample in ``PEAKS.EXCLUDE`` is
       none)
     - ``PEAKS COMPARABLE key <key> matches no sample. Searched the samples of the PEAKS step it
       applies to (samples listed in PEAKS EXCLUDE are not part of it): <samples>``
   * - a control of ``COMPARABLE`` matches no sample of the step
     - ``PEAKS COMPARABLE sets control <control> for sample <sample>, but no such sample was
       found. Searched the samples of the PEAKS step (samples listed in PEAKS EXCLUDE are not
       part of it): <samples>. Please check the config.``
   * - a bare control name fits samples of several other conditions and none of the condition of
       the IP
     - ``Control <control> of IP sample <sample> exists in several other conditions
       (<conditions>) but not in its own, please qualify it with its condition path in PEAKS
       COMPARABLE, e.g. <path>``
   * - a value of ``COMPARABLE`` is a list
     - ``PEAKS COMPARABLE for <sample> is a list (<value>), only a single control sample per IP
       sample is supported``
   * - a sample is its own control
     - ``PEAKS COMPARABLE names <sample> as its own control (<control>). A sample is not the
       control of itself: please name its input sample. A sample of the same name in another
       condition has to be named with its condition path.``
   * - the controls form a cycle (``"a": "b"`` and ``"b": "a"``)
     - ``PEAKS COMPARABLE holds a cycle of controls: <a> -> <b> -> <a> (sample -> its control).
       A control is not called as an IP, so peaks would be called for none of them: please check
       which of these samples is the input.``
   * - ``FINDPEAKS`` sets an argument of the rule: ``-t``, ``--treatment``, ``-c``,
       ``--control``, ``-n``, ``--name``, ``--outdir``, ``-f``, ``--format``
     - ``PEAKS FINDPEAKS of <tool> for the condition <condition> sets <flag>, which the rule of
       the peak calling sets itself: <what to use instead>. Please remove <flag> from
       FINDPEAKS.``
   * - ``FILTER`` is no string
     - ``PEAKS FILTER of <tool> for sample <sample> has to be a string of samtools view
       arguments, got <type>: <value>``
   * - ``FILTER`` holds ``-c``, ``--count``, ``-o``, ``--output``, ``-U``, ``--unoutput`` or
       ``--output-unselected``
     - ``PEAKS FILTER of <tool> for sample <sample> holds <flag>: FILTER selects reads with
       arguments of samtools view, the BAM is written by the filter rule. <flag> makes samtools
       view write something else (a count, another file, a second file with the reads that were
       not selected), please remove it.``
   * - ``BLACKLIST`` is no string
     - ``PEAKS BLACKLIST has to be the path of one BED file, got <type>: <value>``
   * - the ``BLACKLIST`` file does not exist (a run MONSDA starts; with ``--save`` a
       ``WARNING``)
     - ``PEAKS BLACKLIST file <path> (condition <condition>) does not exist. The filter of the
       PEAKS step reads the blacklist and nothing writes it: please put the file in place or
       correct the path (relative to the working directory).``
   * - ``CONSENSUS`` is not ``minreps=<number>`` with a number of at least 1
     - ``PEAKS CONSENSUS of <tool> for condition <condition> has to be a string of the form
       minreps=<number of replicates, at least 1>, e.g. minreps=2, got <type>: <value>``
   * - a control from a condition without an entry for the tool belongs to IP samples with
       different ``FILTER``
     - ``PEAKS: the control <control> has no entry for <tool> and takes the FILTER of its IP
       samples, which differ in <run> (<values>). One run filters one copy of a control:
       please give these conditions the same FILTER, give the condition of the control an entry
       for <tool> with its own FILTER (PEAKS.<condition>.<tool>.OPTIONS.FILTER; a condition that
       only holds controls needs no SET for it), or put the conditions into different analysis
       sets (SET in SETTINGS).``
   * - ``CONSENSUS`` differs between conditions
     - ``PEAKS CONSENSUS of <tool> differs between conditions (<values>), but one consensus peak
       set is built for all conditions of the run. Please set the same minreps for all of them``
   * - with ``CHIPQC``: ``FINGERPRINT``, ``CORRELATION``, ``CORRPLOT``, ``PROFILE``, ``MULTI`` or
       ``ANNOTATE`` differs between conditions
     - ``PEAKS <option> of <tool> differs between conditions (<values>), but it is used in one
       call for all conditions of the run. Please set the same option for all of them``
   * - with ``IDR``: the tool option ``IDR`` differs between the two samples of a pair
     - ``PEAKS IDR of <tool> differs between the samples <a> and <b> (<values>). They are of one
       group and compared in one idr call, please set the same option for their conditions``
   * - with ``CHIPQC``: a tool option of the QC (``PRESEQ``, ``CROSSCORR``, ``FINGERPRINT``,
       ``CORRELATION``, ``CORRPLOT``, ``PROFILE``, ``ANNOTATE``, ``MULTI``) is no string
     - ``PEAKS <option> of <tool> for sample <sample> has to be a string of arguments, got
       <type>: <value>``
   * - with ``IDR``: the tool option ``IDR`` of a sample of a pair is no string
     - ``PEAKS IDR of <tool> for sample <sample> has to be a string of idr arguments, got
       <type>: <value>``
   * - two samples get the same label
     - ``PEAKS: samples that differ only in characters other than letters, digits and underscores
       get the same label, please rename one of them: <samples>``
   * - with ``IDR``: two pairs get the same file name
     - ``PEAKS IDR: the pairs <pair> and <pair> get the same file name <name>, please rename a
       sample or a group``

With analysis sets the options are compared within one set, two sets can have different options.
The message about a QC option that differs then ends with ``... used in one call for all
conditions of the run of the analysis set '<set>'. Please set the same option for all of them``,
and the message about the ``FILTER`` of a control names the set. ``PROFILE`` and ``ANNOTATE`` are
only checked if the run has an annotation, without one nothing reads them. An option is checked
for the samples that use it: the tool option ``IDR`` of a condition is read once one of its IP
samples is part of a replicate pair.

The controls are resolved at startup with the samples ``SETTINGS`` lists, without a look at the
files: the samples of a run are those of ``SETTINGS`` that have FASTQ files, so a key or control
that matches none of the listed samples matches none of the run either. This also holds for a
run that still has to fetch, basecall or demultiplex its reads, and for ``--save``. A bare
control name that fits several other conditions stops MONSDA here even if only one of these
samples has FASTQ files: please qualify the name. What only the files can show is checked once
more before the first step that reads them, after FETCH, BASECALL and DEMUX: a control or key
that names a sample of ``SETTINGS`` without FASTQ files. The message is the one of the table,
followed by ``This is the result with the samples found in FASTQ: a sample that SETTINGS lists
and that has no FASTQ file is not part of the run.`` See :ref:`config-file` for ``COMPARABLE``.

Two keys are read at fewer levels than their place in the config suggests. ``ANNOTATION`` and
``REFERENCE`` of ``PEAKS`` are read in the entry of a condition and in that of its tool,
``ANNOTATION`` also at the level of the step. At a level in between, e.g. the ID above two
conditions, only ``BLACKLIST`` is read. MONSDA does not stop for such a key, or for a
``REFERENCE`` at the level of the step, but names it in a ``WARNING`` at startup
(``PEAKS.<ID>.ANNOTATION is not read: ...``), the run takes the value of one of the other places
or of ``SETTINGS``.

How to read the QC
------------------

The values below describe enrichment and reproducibility. None of them decides on its own whether
an experiment worked: compare the samples of one experiment with each other and with their
controls, and read the values together. Thresholds are only named where they are the published
ones of the ENCODE consortium (Landt et al. 2012,
`doi:10.1101/gr.136184.111 <https://doi.org/10.1101/gr.136184.111>`_). These were set for
transcription factor ChIP-seq, mostly in human and mouse, and are a guide for other organisms and
targets, not a rule.

**NSC and RSC** (``<sample>_<qctype>.spp.out``, section phantompeakqualtools of the report). The
cross-correlation between the reads of the two strands has a peak at the fragment length if the
reads cluster around binding sites, and a second, "phantom" peak at the read length. The file has
one line with 11 columns: file, number of reads, estimated fragment length, its correlation,
phantom peak, its correlation, strand shift with the lowest correlation, that correlation, NSC,
RSC and a quality tag. NSC is the correlation at the fragment length divided by the lowest
correlation, it starts at 1 for no enrichment. RSC is the fragment length correlation relative to
the phantom peak, both after subtracting the lowest correlation. The ENCODE guidelines take an NSC
below 1.05 and an RSC below 0.8 as a sign of a low signal to noise ratio. The quality tag is
derived from RSC by the tool (-2 very low to 2 very high). Inputs are expected to have low
values. Targets with few binding sites and broad marks give low values in good experiments too.
Check that the estimated fragment length fits the library.

**FRiP** (``frip_mqc.tsv``, section FRiP). The fraction of reads in peaks of an IP sample. The
ENCODE guidelines expect at least 1 % for peaks called with MACS at its default settings. FRiP
grows with the number and the width of the peaks, so it depends on the threshold of the call: with
a relaxed threshold such as ``-p 1e-3`` it is higher than the value ENCODE refers to. Compare
samples that were called with the same options, and read FRiP together with the number of peaks
(``peakcount_mqc.tsv``).

**Fingerprint** (``fingerprint_<qctype>.pdf``, section deepTools). The genome is sampled in bins,
the bins are sorted by their read count, and the plot shows the cumulative fraction of reads over
the fraction of bins. Reads spread evenly over the genome give the diagonal, an input is expected
close to it. In an IP with enrichment a small part of the bins holds a large part of the reads:
the curve stays low and rises steeply at the right end. The further the IP is from its input, the
stronger and the more focal the enrichment; broad or weak enrichment separates less. A curve that
starts to the right of the origin means bins without reads, that is low coverage.
``fingerprint_<qctype>.qcmetrics.txt`` holds the numbers deepTools derives from the curves.

**Correlation heatmap** (``correlation_<qctype>.pdf`` and ``.tab``, section deepTools). The
Spearman correlation of the read counts in bins along the genome (10 kb by default, ``--binSize``
in ``CORRELATION``) between all IP samples and controls. Replicates of one IP are expected to be
closer to each other than to the inputs and to group together. An IP that groups with the inputs
has little enrichment or is mislabelled. Most bins hold background, so in deep libraries all
values are high and differences are small; the values also depend on the bin size. The heatmap
shows which samples are similar, not how good they are.

**IDR** (``idr_<type>_mqc.tsv``, section IDR between replicates). Per pair of replicates the
number of shared peaks and how many of them have an IDR of at most 0.05, that is, are ranked
consistently in both replicates. 0.05 is the threshold the ENCODE pipeline for transcription
factor ChIP-seq applies; ENCODE applies it to peaks called with a relaxed threshold and also
compares pooled data and pseudo-replicates, which MONSDA does not. A pair with far fewer passing
peaks than the other pairs of the experiment points to a replicate that differs. Low numbers for
all pairs can also come from the call: few peaks, a stringent threshold or broad peaks, see
`IDR between replicates`_.

**Complexity** (``<sample>.lc_extrap.txt``, section Preseq). The expected number of distinct reads
over the number of sequenced reads. A curve that flattens early belongs to a library in which
further sequencing mostly yields duplicates.

Known limits
------------

* HOMER reads the ``exon`` lines of a GTF. In an annotation that describes its protein coding
  genes with ``CDS`` lines only, as RefSeq does for bacterial genomes, it finds few genes and most
  peaks come out as ``Intergenic``. The tool option ``ANNOTATE`` cannot change that.
* ``plotFingerprint`` is slow on a small genome with its default number of bins, see `ChIP QC`_
  for ``--numberOfSamples``.
* preseq cannot extrapolate a very shallow library or one without duplicates. The rule then
  writes an empty file and a line in its log (``peakqc_preseq.log``), and the sample has no curve
  in the report. The same holds for ``run_spp.R`` on reads without a cross-correlation
  (``peakqc_crosscorr.log``).
* MACS cannot build its model for single-end data with few paired peaks, see `Peak calling`_.
* The container images for the new environments (``deeptools``, ``homer``, ``idr``,
  ``phantompeakqualtools``, ``preseq``) and the image of ``bedtools`` with samtools are built with
  the next release. Until then this part runs with conda only.

.. _upgrade-notes:

Run directories of MONSDA up to 1.6.3
-------------------------------------

Two things changed for paired-end data after version 1.6.3. Single-end data is not affected.

* The BAM of uniquely mapped reads holds complete pairs only, see :ref:`mapping-unique`. Up to
  1.6.3 every mate was decided on its own. Everything that reads the unique BAMs (PEAKS, the
  counts of the differential analyses and other steps after MAPPING) gets fewer alignments than
  before.
  ``"UNIQUEPAIRS": "off"`` in ``MAPPING`` keeps the old selection.
* MACS reads every BAM type of a paired-end sample as ``BAMPE``. Up to 1.6.3 the BAM types with
  uniquely mapped reads were read as ``BAM``, as single reads. The peaks of these BAM types
  change, also with ``"UNIQUEPAIRS": "off"``.

Snakemake compares the rules of a workflow with those that wrote the files of a run directory.
In a directory that an older version of MONSDA has run in, it therefore runs the steps that
changed again (the unique BAMs, the peak calling) and with them everything that reads their
results, also for single-end data, where the results stay the same. That is the safe way and the
default. To continue an old run without this, pass ``--rerun-triggers mtime`` at the end of the
``monsda`` call; Snakemake then only looks at missing files and at the time stamps of files.
The results of the old version stay as they are then: paired-end
results of the two versions are mixed in one directory, and a change of the config that changes
no file name, for example a switch of ``DE.COUNTON``, is not noticed either.

Results of a config without analysis sets stay where they are when ``SET`` is added later, see
:ref:`config-sets`.

For a config that was written for 1.6.3 and gets the keys of this section:

* ``FILTER`` also filters the controls. The control of an IP is filtered with the ``FILTER`` of
  that IP, with and without ``SET`` and also if the inputs are in a condition of their own,
  unless the condition of the inputs has an entry for the peak caller in ``PEAKS``: then the
  ``FILTER`` of that entry is used for them. See `Read filtering`_.
* ``-F 1804`` in ``FILTER``, as in the examples, keeps supplementary alignments; ``-F 3852``
  removes them as well.
* An IP without an entry in ``PEAKS.COMPARABLE`` is called without control and stops no run.
  MONSDA names it in a ``WARNING`` at startup, and its row in ``peak_summary.tsv`` says
  ``called without control: none assigned``, see `Samples, controls and replicates`_ and
  `Summary of the peak calls`_.
* With ``umitools`` in DEDUP, two runs give BAMs with the same number of reads and other reads
  unless a seed is set, see the :ref:`note on umi_tools dedup <dedup-umitools-seed>`.
* With Snakemake, a run without an executor or profile runs one rule that asks for
  ``MAXTHREADS`` threads at a time, see :ref:`slurm`.

.. _upgrade-notes-next:

Changes that are not part of a release yet
------------------------------------------

What a user sees of the changes that came after those of the section above, one list per area.
The section gets its version with the release these changes are part of.

.. Every change that a user sees adds its line to the list of its area. The areas, in this
   order: quality control, counting and differential analyses, tracks and peaks, DEMUX,
   startup checks, Nextflow paths. The list of an area is added with its first entry.

Quality control:

* Snakemake, QC with TRIMMING, DEDUP or both and without MAPPING runs, and writes its report to
  ``QC/Multi/<combination>/<condition>/multiqc_report.html``. Until now it stopped before its first
  job (``The name multiqc is already used by another rule`` or ``Rule qc_trimmed is not defined in
  this workflow``).
* Snakemake, QC with ``fastqc`` and ``rustqc`` together: FastQC runs as well. In v1.4.0 to v1.6.3 a
  run with MAPPING had no FastQC job, its ``QC`` directory has no ``*_fastqc.zip`` and its report
  only RustQC. A new run in the same directory adds them. With Nextflow FastQC had its jobs.
* Nextflow, QC with TRIMMING and without MAPPING or DEDUP runs. In v1.5.0 to v1.6.3 it stopped in
  MultiQC, ``LOGS/<combination>/<condition>`` did not exist.
* Nextflow, QC with ``rastqc`` runs. Since v1.5.0, its first version, every workflow with it ended
  with ``Unexpected character: '$'``.
* Nextflow, QC with ``umitools``, ``umicollapse`` or ``fgumi`` in DEDUP: the FASTQ files with the
  extracted UMIs have a QC of their own (``*_dedup_fastqc.zip``), as with Snakemake.
* Nextflow, QC with ``rustqc`` runs. In v1.5.0 to v1.6.3 it looked for the annotation below the run
  directory, although it was given as absolute path, and stopped with ``No such file or directory``.
* QC with TRIMMING: the MultiQC report has the FastQC results of the raw and of the trimmed reads, in
  rows of their own (``<sample>_R1`` and ``<sample>_R1_trimmed``). Since v1.5.0 both had one name, and
  the report showed only one of the two. The FastQC files were not affected, a new report is enough.
* QC with TRIMMING by ``trimgalore``: the MultiQC report has a section ``Trim Galore`` with all samples.
  In v1.5.1 to v1.6.3, which run Trim Galore 2, its results were missing. With Nextflow the results of
  ``cutadapt`` are in the report as well, as with Snakemake.
* ``rustqc`` as the only QC tool of a run with TRIMMING or DEDUP and without MAPPING is left out with a
  warning, TRIMMING and the UMI extraction of DEDUP run. Until now both engines stopped with an error.
  DEDUP with ``picard`` needs MAPPING.
* A run with QC as its only step has the same MultiQC report with both engines: limited to the tools
  of the run, sample names without the file ending, and ``versions.txt`` next to it. Nextflow reads
  the option ``MULTI`` of ``rastqc``, and the paths of Snakemake have no ``///`` any more.

Counting and differential analyses:

* Nextflow counts every feature of ``COUNTING.FEATURES``. Until now every call of the counting
  workflow, one per feature, counted the last feature of the list: only
  ``COUNTS/Featurecounts_<last feature>s`` was written and the other features had no count
  tables. Snakemake was not affected. A new run of COUNTING in an existing run directory adds the
  directories of the other features, the tables of the last feature stay as they are.
* Nextflow generates a COUNTING tool that follows ``countreads`` in ``TOOLS`` for every
  combination of tools. Until now such a tool was generated twice for one combination and never
  for another, or, with one combination and several features, MONSDA logged an ``IndexError``
  and ran no COUNTING at all.
* Snakemake, DEU and DAS in a run with DEDUP: the count files are written to
  ``DEU/<combination>/<tool>_DEU/Featurecounts`` and
  ``DAS/<combination>/<tool>_DAS/Featurecounts``, as without DEDUP and as with Nextflow. Until
  now they were written to ``DE/<combination>/<tool>_DEU/Featurecounts`` and
  ``DE/<combination>/<tool>_DAS/Featurecounts``. In a run directory of an older version the
  files are missing at the new place: Snakemake counts once more and runs the DEU or DAS
  analysis again. The old count files below ``DE/`` are not read any more and can be deleted.
* Snakemake, DAS with DIEGO in a run with DEDUP: ``<combination>_samplemap.txt`` and
  ``<combination>_groupings.txt`` in ``DAS/<combination>/diego_DAS/Tables`` hold the names of
  the samples, the same names as without DEDUP. Until now the grouping file held the text
  ``None`` and the names of the sample map ended with
  ``_mapped_sorted_unique_dedup.counts.gz``. No step reads the content of the two files, the
  results of DIEGO did not depend on them. A count file that belongs to no sample of its
  condition, or a sample without an entry in ``GROUPS``, ends the DAS workflow of DIEGO before
  its first job, also in a dry run: Snakemake reports an ``InputFunctionException`` in rule
  ``create_samplemaps`` with a message that names the sample and its condition.
* DAS with ``diego`` runs to its end, with both engines. In v1.5.0 to v1.6.3 its clustering stopped with
  ``module 'numpy' has no attribute 'float'`` and the run ended with an error, with Snakemake a
  ``MissingOutputException`` in rule ``run_diego``.
* Snakemake, COUNTING with ``kallisto`` in a run without TRIMMING builds its job list and writes
  ``<sample>_counts.gz``, as with TRIMMING. Until now it asked for ``<sample>_counts.sf.gz``,
  which no rule writes, and ended with an ``InputFunctionException`` before its first job.
* COUNTING with ``kallisto`` passes the strandedness of ``SEQUENCING`` in ``SETTINGS`` as
  ``--fr-stranded`` or ``--rf-stranded`` for paired-end and single-end reads, with Snakemake and
  with Nextflow. Until now some stranded libraries were counted as unstranded, and the run ended
  without an error. **Run the counting with** ``kallisto`` **again for:**

  * ``rf`` libraries counted with Snakemake, paired-end and single-end. MONSDA wrote
    ``-rf-stranded``, kallisto printed ``invalid option`` into its log and went on without it.
  * ``fr`` and ``rf`` libraries of single-end reads counted with Nextflow. MONSDA passed the
    library types of salmon (``-l SF``, ``-l SR``), for kallisto ``-l`` is the fragment length.

  Single-end reads still need the mean and the standard deviation of the fragment length, ``-l``
  and ``-s`` in the option ``QUANT``.

* A condition without an entry in the section of a postprocessing step is left out of the step,
  with a warning, and the step runs for the other conditions, with Snakemake and with Nextflow.
  Until now this was so for PEAKS with ``macs2`` or ``macs3`` only, no workflow was
  generated for any other step. A comparison of DE, DEU, DAS or DTU that loses a group this
  way stops MONSDA at startup, see :ref:`config-startup-checks`.
* Nextflow, summary report: ``REPORTS/SUMMARY/SUMMARY.html`` is written after every run of DE, DEU,
  DAS or DTU, and it shows its figures. Until now the run ended without an error and without a
  report if there was no figure or no ``.tsv.gz`` table. A report that was written named its figures
  without their directory and came without its style sheets and scripts (``SUMMARY_files``): a browser
  shows it without figures and tabs.

Tracks and peaks:

* ``unstranded`` as the strand in ``SEQUENCING`` of a step, for example
  ``"paired,unstranded"`` in ``TRACKS``, means no strand, as in ``SETTINGS``. This holds at
  the level of the step, of a condition and of a tool, and for the value the steps after
  MAPPING take from ``MAPPING``. Until now a Snakemake run of TRACKS with such a value ended
  with a ``MissingInputException`` for the BED files.
* PEAKS with ``piranha`` and ``peaks`` finds peaks again. Until now some runs ended without an
  error and with empty peak files. **Run PEAKS again if the files** ``*_peak_*.bed.gz`` **of all
  samples are empty**, after:

  * ``piranha`` in v1.5.1 to v1.6.3, with Snakemake and with Nextflow. Its environment held a
    version of ``bamtools`` that piranha can not run with.
  * ``piranha`` or ``peaks`` in v1.3.0 to v1.6.3 with Nextflow. The sort calls failed, so the
    peak caller got no data.

* Nextflow, PEAKS with ``piranha``: the tracks of the peaks hold the height of a peak, as with
  Snakemake, and not 1 for every peak.
* Snakemake, PEAKS with ``piranha`` or ``scyphy`` runs with an ``ANNOTATION`` in ``PEAKS``.
  Until now it stopped with ``'OutputFiles' object has no attribute 'tre'``.

DEMUX:

* fqtk and fastq-multx: a pool fails if one of its input files is missing, cut off or damaged, has
  a malformed record, or does not have the same reads in the same order as the others. The
  ``ERROR`` line names the pool, the file and the record. A pool whose files have different names
  for the same read needs ``"IGNORE_NAMES": "True"`` in its ``OPTIONS``. Until now a damaged pool
  could end without an error and with a part of its reads (fastq-multx: a barcode file that is cut
  off or shorter than the others; both tools: a malformed record in a pool with one input file) or
  with wrong mates (both tools: another order of the reads). Its FASTQ files count as finished and
  are not made again. An older run of fastq-multx can be checked with its log: the ``total`` in
  ``LOGS/DEMUX/<pool>/multx.log`` (with an inline barcode the first one) has to be the number of
  reads in R1. For fqtk this is the sum of ``templates`` in ``DEMUX/<pool>/demux-metrics.txt``.
  These numbers do not show another order of the reads, nor an unaligned BAM that is cut off:
  check such a BAM with ``samtools quickcheck -u``.
* fastq-multx with an inline barcode: unmatched reads with 0 or 1 base in R1, as in trimmed files,
  stay in the second pass. Until now they were lost, and in a paired-end pool all reads the second
  pass took after the first of them had wrong mates, in the files of the samples too. In the log of
  an older run the second ``total`` has to be the ``unmatched`` of the first table. The files
  ``fastp_pass2.json`` and ``fastp_pass2.html`` are not written any more.
* fqtk and fastq-multx: a pool fails with an ``ERROR`` line if its unaligned BAM is cut off or
  damaged. Until now ``samtools fastq`` wrote the reads up to a cut without an error, sometimes did
  not end, or failed without a message in the output of Nextflow.
* fqtk: the unmatched reads of a pool are in ``DEMUX/<pool>/unmatched_R1.fastq.gz`` and, paired-end,
  ``unmatched_R2.fastq.gz``, as with fastq-multx. Until now the files had the names
  ``unmatched.R1.fq.gz`` and ``unmatched.R2.fq.gz``, those of a finished pool keep them.

Startup checks (see :ref:`config-startup-checks`):

* A config without ``SETTINGS`` stops MONSDA with a message that names ``--samplesheet`` as the
  other way to give them. Until now it ended in a ``KeyError``.
* A name in ``WORKFLOWS`` that is no step, a typo or ``UCSC`` for ``TRACKS``, stops MONSDA. Until
  now it was left out of the run without a message.
* A step in ``WORKFLOWS`` without its section in the config, and a postprocessing step whose
  section names no condition, stop MONSDA. Until now this was a traceback or an error after the
  preprocessing, and Snakemake left ``QC`` out without a message if only postprocessing steps
  followed.
* The mapping section of ``configs/template_umicollapse.json`` is named ``MAPPING``, as the step.
  It was named ``MAP``, which is no step, and MONSDA could not generate a workflow from it: a
  config made from this template needs the same change.
* A tool without a template for the chosen engine, usually a typo in ``TOOLS``, stops MONSDA with
  the tools the step can use. Until now the generation ended with a traceback.
* ``POSTDE`` at the top level of the config stops MONSDA and points to ``DE.POSTDE``. Until now
  the block was ignored and PostDE did not run.
* A condition without an entry in ``QC``, ``TRIMMING``, ``MAPPING`` or ``DEDUP`` stops a run if a
  later step reads files of it that are not there, with ``--save`` it is a ``WARNING``. Until now
  the post-processing waited for files no step writes, or was not generated for any condition.
* DEMUX: the same file twice in ``INPUT`` of a pool stops MONSDA with an error. Until now a pool with
  R1 in the place of R2 gave samples in which both mates are the same read.
* ``DEMUX`` in ``WORKFLOWS`` without an entry in ``DEMUX.POOLS``, as in
  ``configs/template_clean.json``, stops MONSDA with an error that says what is missing. The same
  holds for a pool without ``BARCODES``. Until now MONSDA logged that all outputs of DEMUX are
  already available and ran no demultiplexing.
* Lane files next to an existing ``<sample>_R1.fastq.gz`` or ``<sample>.fastq.gz`` that are not part
  of it, a lane that came later for example, are named in a ``WARNING``: MONSDA reads only the
  existing file. Until now an ``INFO`` line, ``Found split files for <sample> R1, but target already
  exists``, came for every paired-end or single-cell sample, with and without lane files.
* Snakemake skips ``FETCH``, as Nextflow does, if the FASTQ files of all samples are there, and says
  so (``All SAMPLES already available, skipping FETCH process``). Until now it wrote and started a
  FETCH workflow that had nothing to do. With both engines a paired-end or single-cell sample is
  there if both files are and none of them is empty: until now Nextflow skipped the download if one of
  them was missing. Snakemake keeps an empty file, delete it to download it again.

* The options for conda and containers are recognised, see :ref:`run-conda-container`. Nextflow:
  ``-with-conda`` is not added a second time, Nextflow refused such a run with ``Can only
  specify option -with-conda once``; with ``-with-apptainer`` or ``-with-singularity``
  MONSDA adds no ``-with-conda`` and calls its scripts inside the container, as before with
  ``-profile apptainer``, also if it is one of several profiles. Snakemake: ``--sdm
  apptainer`` and ``--software-deployment-method apptainer`` do what ``--use-apptainer`` does.

.. Nextflow paths:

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
