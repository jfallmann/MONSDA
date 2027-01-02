#!/usr/bin/env python3

import argparse
import glob
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import traceback as tb

from snakemake.common.configfile import load_configfile

# from snakemake.utils import min_version

scriptname = os.path.basename(__file__).replace("Run", "").replace(".py", "")

from MONSDA.Logger import makelogdir, setup_logger

from . import _version

__version__ = _version.get_versions()["version"]

# Logging
import datetime

makelogdir("LOGS")
if not os.path.isfile(os.path.abspath("LOGS" + os.sep + scriptname + ".log")):
    open("LOGS/" + scriptname + ".log", "w").close()
else:
    ts = str(
        datetime.datetime.fromtimestamp(
            os.path.getmtime(os.path.abspath("LOGS" + os.sep + scriptname + ".log"))
        ).strftime("%Y%m%d_%H_%M_%S")
    )
    shutil.copy2(
        "LOGS" + os.sep + scriptname + ".log",
        "LOGS" + os.sep + scriptname + "_" + ts + ".log",
    )
    # keep tool versions of the archived run with the same timestamp as its log
    if os.path.isfile(os.path.abspath("LOGS" + os.sep + "versions.txt")):
        shutil.copy2(
            "LOGS" + os.sep + "versions.txt",
            "LOGS" + os.sep + "versions_" + ts + ".txt",
        )

log = setup_logger(
    name=scriptname.lower(),
    log_file="LOGS" + os.sep + scriptname + ".log",
    logformat="%(asctime)s %(levelname)-8s %(name)-12s %(message)s",
    datefmt="%m-%d %H:%M",
)
log = setup_logger(
    name=scriptname.lower(),
    log_file="stderr",
    logformat="%(asctime)s %(levelname)-8s %(message)s",
    datefmt="%m-%d %H:%M",
)

import MONSDA.Demux as mdx
import MONSDA.Params as mp
import MONSDA.Utils as mu
import MONSDA.Versions as mv
import MONSDA.Workflows as mw
from MONSDA.extras.DAP import DAPConfigError, dap_jobs
from MONSDA.extras.PostDE import load_postde_config
from MONSDA.Resolve import check_runs


# CODE
def parseargs():
    parser = argparse.ArgumentParser(
        description="Modular Organizer of Nextflow and Snakemake driven hts Data Analysis"
    )
    parser.add_argument(
        "-c",
        "--config",
        "--configfile",
        type=str,
        nargs="+",
        action="append",
        help="Configuration json to read and optional config for nextflow",
    )
    parser.add_argument(
        "-d", "--directory", type=str, default="", help="Working Directory"
    )
    parser.add_argument(
        "-u",
        "--use-conda",
        action="store_true",
        default=True,
        help="Should conda be used, default True",
    )
    parser.add_argument(
        "-l",
        "--unlock",
        action="store_true",
        help="If Snakemake directory is locked you can unlock before processing",
    )
    parser.add_argument(
        "-j",
        "--procs",
        type=int,
        default=1,
        help="Number of parallel processes to start MONSDA with, capped by MAXTHREADS in config!",
    )
    parser.add_argument(
        "--save",
        action="store_true",
        help="Do not actually run jobs, create corresponding text file containing CLI-calls and arguments for manual running instead",
    )
    parser.add_argument(
        "-s",
        "--skeleton",
        action="store_true",
        help="Just create the minimal directory hierarchy as needed",
    )
    parser.add_argument(
        "--snakemake",
        action="store_true",
        default=True,
        help="Wrap around Snakemake, default",
    )
    parser.add_argument(
        "--nextflow", action="store_true", default=False, help="Wrap around Nextflow"
    )
    parser.add_argument(
        "--clean",
        action="store_true",
        help="Cleanup workdir (Nextflow), append -n to see list of files to clean or -f to actually remove those files",
    )
    parser.add_argument(
        "--loglevel",
        type=str,
        default="INFO",
        choices=["WARNING", "ERROR", "INFO", "DEBUG"],
        help="Set log level",
    )
    parser.add_argument(
        "--version",
        action="store_true",
        help="Print version and exit",
    )
    parser.add_argument(
        "--samplesheet",
        type=str,
        default=None,
        metavar="FILE",
        help="CSV or TSV samplesheet to populate the SETTINGS section. "
             "Used when the config JSON lacks a SETTINGS block. "
             "On the first run an augmented config (<config>_with_settings.json) is written for reuse.",
    )
    parser.add_argument(
        "--shell-executable",
        type=str,
        default="/bin/bash",
        metavar="PATH",
        help="Shell snakemake uses to run rule commands (default: /bin/bash, which exists on hosts and in containers). "
             "Overlong commands are run as '<shell> script.sh' inside the container, so a host-only bash from PATH "
             "(e.g. EESSI under /cvmfs) fails there. Use 'default' to keep snakemake's own choice.",
    )
    parser.add_argument(
        "--oras-registry",
        type=str,
        default="ghcr.io",
        metavar="HOST",
        help="Container registry hostname for ORAS image pulls (default: ghcr.io).",
    )
    parser.add_argument(
        "--oras-namespace",
        type=str,
        default="jfallmann/monsda",
        metavar="NAMESPACE",
        help="Container namespace/repository for ORAS image pulls "
             "(default: jfallmann/monsda). Use e.g. myuser/myrepo for a custom registry.",
    )

    if len(sys.argv) == 1:
        parser.print_help(sys.stderr)
        sys.exit(1)

    return parser.parse_known_args()


# the scripts of MONSDA inside its container images
CONTAINER_BINS = "/opt/MONSDA/scripts"


# options of Snakemake and Nextflow with which no job of a step runs
_NO_JOB_OPTIONS = {"-n", "-np", "--dry-run", "--dryrun", "--conda-create-envs-only", "-preview"}


def _engine_options(optionalargs) -> dict:
    """{option: its values} of what is handed on to the engine, as '-option value' or '-option=value'"""
    ret, option = dict(), None
    for arg in [str(x) for x in optionalargs or []]:
        if arg.startswith("-"):
            option, given, value = arg.partition("=")
            ret.setdefault(option, list()).extend([value] if given else [])
        elif option:
            ret[option].append(arg)
    return ret


def _runs_in_container(options) -> bool:
    """True if the jobs run in an apptainer/singularity container: BINS is the path in there

    options from _engine_options, of Snakemake or of Nextflow. A profile counts by its name, as
    the apptainer one of profile_nextflow; what another profile or nextflow.config enables is not seen.
    """
    profiles = {y for x in options.get("-profile", []) for y in x.split(",")}
    methods = ("--sdm", "--software-deployment-method", "--deployment-method", "--deployment")
    given = {"--use-apptainer", "--use-singularity", "-with-apptainer", "-with-singularity"}
    return bool(
        given & set(options)
        or profiles & {"apptainer", "singularity"}
        or any("apptainer" in options.get(x, []) for x in methods)
    )


def _snakemake_job_command(smko, confo, threads, workdir, rest, pull_apptainer_only, extra_opts=""):
    """Build the shell command for one generated (sub-)Snakefile.

    If pull_apptainer_only is set, route through MONSDA.extras.PullContainers instead
    of snakemake directly, so only the referenced containers get pulled
    without snakemake also trying (and failing) to create conda envs inside
    them, see --apptainer-create-envs-only.
    """
    if pull_apptainer_only:
        return f"python3 -m MONSDA.extras.PullContainers -j {threads} -s {smko} --configfile {confo} --directory {workdir} {rest}"
    return f"snakemake -j {threads} -s {smko} --configfile {confo} --directory {workdir} --printshellcmds --show-failed-logs{extra_opts} {rest}"


def _fastq_steps(preprocess, subworkflows, postprocess) -> list:
    """Configured steps that work on FASTQ derived data (all but TABLE_STEPS)."""
    return [
        x
        for x in (preprocess or []) + (subworkflows or []) + (postprocess or [])
        if x not in mp.TABLE_STEPS
    ]


def _fastq_available() -> bool:
    """Return True if at least one FASTQ file is present in the working directory.

    FETCH, BASECALL and DEMUX write the FASTQ files, before those steps have
    run (e.g. with --save) there are none.
    """
    for root, _dirs, files in os.walk("FASTQ", followlinks=True):
        if any(name.endswith(".fastq.gz") for name in files):
            return True
    return False


def _runs_no_step(save, optionalargs) -> bool:
    """True with --save and if the engine is told to run no job (dry run, environments only)"""
    return bool(save) or not _NO_JOB_OPTIONS.isdisjoint(_engine_options(optionalargs))


def _reads_to_come(config, save) -> bool:
    """True with --save if FETCH, BASECALL or DEMUX has files left to write: FASTQ says nothing yet."""
    return bool(save) and bool(mw.pending_samples(config))


def _check_samples_without_reads(config, save=None) -> None:
    """Stop before the steps run if a sample of SETTINGS has no FASTQ file, with --save a warning.

    The steps take the samples that have files, one without would be missing in all results.
    Called once FETCH, BASECALL and DEMUX have run, before lanes are merged and the samples are
    collected. save is also true for a dry run (_runs_no_step).
    """
    if not _fastq_available() or _reads_to_come(config, save):
        return
    missing = mp.samples_without_reads(config)
    if not missing:
        return
    text = (
        "Config invalid: SAMPLES in SETTINGS lists samples without a file in FASTQ: "
        + ", ".join(f"{x} (read by {', '.join(steps)})" for x, steps in missing.items())
        + ". The files of a sample are FASTQ/<condition>/<sample>.fastq.gz, for paired-end and"
        + " single-cell data <sample>_R1.fastq.gz and <sample>_R2.fastq.gz. Check the names and"
        + " the files, or take the samples out of SAMPLES and their entries out of GROUPS."
    )
    if not save:
        log.error(f"{scriptname}: {text}")
        sys.exit(text)
    log.warning(f"{scriptname}: {text} A run stops here, the workflows of this call do not contain the samples.")


def _check_de_peak_samples(config, postprocess) -> None:
    """DE on consensus peaks: stop before any step runs if a DE sample has no called peaks.

    DE is generated last, after the steps before it have run. Without FASTQ files
    (FETCH, BASECALL or DEMUX not run yet, e.g. with --save) there is nothing to
    check here, the DE step checks its samples when it is generated.
    """
    if "DE" not in (postprocess or []) or not _fastq_available():
        return
    try:
        mp.check_de_peak_samples(config)
    except mu.ConfigError as err:
        sys.exit("DE config invalid: " + str(err))


def _check_peak_samples(config, postprocess, save=None) -> None:
    """PEAKS: stop before any step runs if a control does not resolve with the files in place.

    The check at startup resolved the controls with the samples SETTINGS lists. A PEAKS
    run works on the samples that have FASTQ files, and a control without them stops its
    sub-workflow, after the mapping. Called once FETCH, BASECALL and DEMUX have run. With
    --save they have not: if one of them has files left to write, the files in place say
    nothing yet and the check is left to the PEAKS step.
    """
    if "PEAKS" not in (postprocess or []) or not _fastq_available():
        return
    if _reads_to_come(config, save):
        return
    try:
        mp.check_peak_samples(config)
    except mu.ConfigError as err:
        sys.exit("PEAKS config invalid: " + str(err))


# peak calls of this run that were made without their control, on few fragments or not
# at all, with the table that says so: repeated in one block when MONSDA ends
# (_peak_warning_block)
_PEAK_WARNINGS = list()

PEAK_SUMMARY_COLUMNS = (
    "sample", "bam_type", "control", "fragments_ip", "fragments_control", "peaks", "status"
)


def _peak_summary_table(job) -> str | None:
    """Summary table of the peak calls that a PEAKS job of a MACS tool writes, None for other jobs.

    job is what make_post (Snakemake file, sub-config) or nf_make_post (Nextflow file,
    sub-config, tool parameters, parameters) returned for the run. The directory is the
    one the run itself is given: SCOMBO of the Nextflow call, combo of the generated
    Snakemake file. ``PEAKS/<combo>/peak_summary.tsv`` is written by the rule PeakSummary
    of both engines.
    """
    try:
        with open(job[1]) as fh:
            tool = str(json.load(fh).get("PEAKSENV"))
        if tool.split("_")[0] not in mp.DE_PEAK_TOOLS:
            return None
        if len(job) > 2:
            combo = job[3].get("SCOMBO")
        else:
            with open(job[0]) as fh:
                found = re.findall(r"^combo = '([^']+)'$", fh.read(), re.M)
            combo = found[-1] if found else None
    except (OSError, ValueError, AttributeError, IndexError, TypeError):
        return None
    if not combo or str(combo) == "None":
        return None
    return os.path.join("PEAKS", str(combo), "peak_summary.tsv")


def _peak_call_warnings(table: str) -> list | None:
    """One line for each peak call of a summary table that needs a look.

    The rows whose status starts with WARNING (scripts/Analysis/PeakSummary.py): an IP
    whose control has no fragments is called without control, an IP without fragments is
    not called, an IP with fewer fragments than the limit of that script is called on
    them (the limit is read from the status, it is set in the script only). The lines
    are those the script prints when its rule runs, without the leading "WARNING: " (they
    are logged as warnings). The last line counts them and names the table.

    Returns
    -------
    list or None
        the lines, empty if every peak call got what the config assigns. None if there is
        no table (e.g. a dry run) or it is not a summary table
    """
    try:
        with open(table, encoding="utf-8") as fh:
            lines = [x.rstrip("\n") for x in fh if x.strip()]
    except (OSError, UnicodeDecodeError):
        return None
    if not lines or tuple(lines[0].split("\t")) != PEAK_SUMMARY_COLUMNS:
        return None
    rows = [dict(zip(PEAK_SUMMARY_COLUMNS, x.split("\t"))) for x in lines[1:]]
    ret = list()
    for row in rows:
        status = row.get("status") or ""
        if not status.startswith("WARNING"):
            continue
        status = status[len("WARNING"):].lstrip(": ")
        who = f"PEAKS: {row['sample']} ({row.get('bam_type')})"
        few = re.search(r"(?:: | and )the IP has (fewer than \d+) fragments$", status)
        if few:
            status = status[: few.start()]
            few = f"was called on {row.get('fragments_ip')} fragments only, {few.group(1)}"
        if status == "called without control: the control has no fragments":
            ret.append(
                f"{who} was called WITHOUT control, its control {row.get('control')} has no fragments"
                + (f" and it {few}" if few else "")
            )
        elif status == "not called: the IP has no fragments":
            ret.append(f"{who} was not called, it has no fragments")
        elif few:
            ret.append(f"{who} {few}")
        else:
            ret.append(f"{who}: {status}")
    if ret:
        ret.append(
            f"PEAKS: {len(ret)} of {len(rows)} peak calls without their control, on few "
            f"fragments or without fragments, see {table}"
        )
    return ret


def _report_peak_calls(job, logid) -> None:
    """After a PEAKS run of a MACS tool: a WARNING record for every peak call that needs a look.

    The rule PeakSummary prints these lines, but MONSDA logs the output of a sub-workflow
    as one INFO record when it has ended (runjob), where they are a few lines among
    thousands. The table of the run is read instead of that output: it is the same file
    for both engines, while the console text differs between them, and it also says so
    when the rule did not run again because its table was up to date.
    """
    table = _peak_summary_table(job)
    if table is None:
        return
    lines = _peak_call_warnings(table)
    if lines is None:
        log.debug(logid + f"no summary of the peak calls at {table}")
        return
    for line in lines:
        log.warning(logid + line)
    _PEAK_WARNINGS.extend(lines)


def _peak_warning_block(logid) -> None:
    """The warnings of the peak calls of the whole run once more, as the last lines of MONSDA."""
    if not _PEAK_WARNINGS:
        return
    log.warning(
        logid
        + "PEAKS: peak calls of this run were made without their control, on few fragments or not at all:"
    )
    for line in _PEAK_WARNINGS:
        log.warning(logid + line)


def _fetch_first_stage(config, logid) -> list | None:
    """Samples the FETCH stage will download, or None if their FASTQ files are all there.

    A Snakemake run that was killed leaves half written files, its markers are the only sign
    of that: their names are the paths in base64, and RkFTVFEv is FASTQ/. A name that is too
    long for a file is split into directories with an @. Snakemake then stops at the FETCH
    workflow and names the files.
    """
    incomplete = any(glob.glob(".snakemake/incomplete/" + x) for x in ("RkFTVFEv*", "@RkFTVFEv*/*"))
    if mp.check_samples(config) and not incomplete:
        log.info(logid + "All SAMPLES already available, skipping FETCH process")
        return None
    return mp.download_samples(config)


def _demux_first_stage(config, logid) -> list | None:
    """Samples the DEMUX stage will write, or None if the demux is already finished.

    A finished demux is recognised from its outputs alone, the raw pool may have been
    archived. Otherwise every pool is validated in full (INPUT included) before any
    job is written, and SETTINGS samples without a pool and without FASTQ are logged.
    """
    if mdx.demux_done(config):
        log.info(logid + "All DEMUX outputs already available, skipping DEMUX process")
        return None
    mdx.demux_manifest(config)
    missing = mdx.unpooled_missing_samples(config)
    if missing:
        log.warning(
            logid
            + "Samples in SETTINGS that are in no DEMUX pool and have no FASTQ file: "
            + ", ".join(missing)
            + " (missing barcode?)"
        )
    return mdx.demux_samples(config)


def run_snakemake(
    configfile,
    workdir,
    useconda,
    procs,
    skeleton,
    loglevel,
    save=None,
    unlock=None,
    optionalargs=None,
):
    try:
        logid = scriptname + ".run_snakemake: "
        config = mu.link_bgz_to_gz(mu.without_comments(load_configfile(configfile)))
        subdir = "SubSnakes"
        mp.create_skeleton(subdir, skeleton)

        argslist = list()
        container = _runs_in_container(_engine_options(optionalargs))
        if container and "--conda-create-envs-only" in optionalargs:
            log.error(
                logid
                + "--conda-create-envs-only cannot be combined with --use-apptainer/--use-singularity. "
                + "Snakemake's conda_create_envs() always implies the conda deployment method, so this combination "
                + "makes it try to create the per-job conda environments inside the container by running "
                + "'conda info --json' through singularity/apptainer exec, which fails with 'conda: not found' if "
                + "conda is not reachable on PATH inside that container (a known upstream snakemake limitation, see "
                + "e.g. snakemake/snakemake#3088 and #3202). Drop --use-apptainer/--use-singularity to pre-create the "
                + "conda environments on the host instead, or use --apptainer-create-envs-only instead of "
                + "--conda-create-envs-only to pre-pull all referenced containers without touching conda."
            )
            sys.exit(1)
        pull_apptainer_only = bool(
            optionalargs and "--apptainer-create-envs-only" in optionalargs
        )
        if pull_apptainer_only:
            if not container:
                log.error(
                    logid
                    + "--apptainer-create-envs-only requires --use-apptainer or --use-singularity to also be set."
                )
                sys.exit(1)
            optionalargs = [
                x for x in optionalargs if x != "--apptainer-create-envs-only"
            ]
        no_step = pull_apptainer_only or _runs_no_step(save, optionalargs)
        if container:
            config["BINS"] = CONTAINER_BINS
        elif useconda:
            argslist.append("--conda-frontend conda --software-deployment-method conda")
        else:
            log.warning(
                logid
                + "You are not making use of conda or singularity/apptainer, be aware that this will most likely not work for the workflows provided here! To change append the --use-conda option to your commandline call or enable singularity/apptainer. You can also speed up conda with the --conda-frontend mamba argument and preinstall all conda environments appending the --software-deployment-method conda and the --create-envs-only arguments and share conda environment locations across runs with the --conda-prefix argument."
            )
        if optionalargs and len(optionalargs) > 0:
            log.debug(logid + "OPTIONALARGS: " + str(optionalargs))
            argslist.extend(optionalargs)
            if "--profile" in optionalargs and "MONSDA/slurm" in optionalargs:
                mu.makeoutdir("LOGS/SLURM")

        threads = (
            min(int(config["MAXTHREADS"]), procs) if "MAXTHREADS" in config else procs
        )
        config["MAXTHREADS"] = threads

        if not any(
            x in (optionalargs or [])
            for x in ["--profile", "--workflow-profile", "--executor", "-e", "--slurm", "--cluster"]
        ):
            log.warning(
                logid
                + f"Most rules request MAXTHREADS ({threads}) threads and -j is capped at the same value, so locally only one job runs at a time. Lowering MAXTHREADS only shrinks each job. For parallel jobs use a cluster executor (--executor slurm or --profile), see the 'Run on Slurm' docs."
            )

        if unlock:
            try:
                pythonversion = (
                    f"python{str(sys.version_info.major)}.{str(sys.version_info.minor)}"
                )
                installpath = os.path.dirname(__file__).replace(
                    os.sep.join(["lib", pythonversion, "site-packages", "MONSDA"]),
                    "share",
                )
            except Exception:
                installpath = os.getcwd()

            workflowpath = os.path.join(installpath, "MONSDA", "workflows")
            log.info(logid + "Unlocking directory")
            snk = os.path.abspath(os.path.join(workflowpath, "unlock.smk"))
            jobtorun = (
                f"snakemake --unlock -j {threads} -s {snk} --configfile {configfile}"
            )

            log.info(logid + "UNLOCKING " + str(jobtorun))
            job = runjob(jobtorun)
            log.debug(logid + "JOB CODE " + str(job))

        # Get processes to work on
        preprocess, subworkflows, postprocess = mw.get_processes(config)
        conditions = mp.get_conditions(config)

        # Export versions of all tools configured to run for provenance and MultiQC
        mv.write_versions(
            config,
            (preprocess or []) + (subworkflows or []) + (postprocess or []),
            mw.envpath,
            __version__,
            configfile,
        )

        """
        START TO PREPROCESS
        IF WE NEED TO DOWNLOAD FILES WE DO THIS NOW
        """
        SAMPLES = None
        if preprocess:
            for proc in [
                x for x in preprocess if config.get(x) and x in ["FETCH", "BASECALL", "DEMUX"]
            ]:
                log.info(logid + "Preprocess " + str(proc))
                if proc not in config:
                    log.error(
                        logid
                        + "No configuration with key "
                        + proc
                        + " for file download found. Nothing to do!"
                    )
                mu.makeoutdir("FASTQ")
                mu.makeoutdir("TMP")

                if proc == "FETCH":
                    preprocess.remove(proc)
                    SAMPLES = _fetch_first_stage(config, logid)
                elif proc == "BASECALL":
                    SAMPLES = mp.basecall_samples(config)
                    preprocess.remove(proc)
                elif proc == "DEMUX":
                    preprocess.remove(proc)
                    SAMPLES = _demux_first_stage(config, logid)
                else:
                    continue  # We only want download/basecall/demux here
                if SAMPLES is None:
                    continue

                log.debug(logid + "PRESAMPLES: " + str(SAMPLES))
                combinations = (
                    mw.get_combo(preprocess, config, conditions)
                    if subworkflows
                    else None
                )

                subwork = proc

                if proc == "DEMUX":
                    jobs = mw.make_demux(config, subdir, loglevel)
                else:
                    jobs = mw.make_pre(
                        subwork,
                        config,
                        SAMPLES,
                        conditions,
                        subdir,
                        loglevel,
                        "Pre",
                        combinations=combinations,
                    )

                jobstorun = list()
                for job in jobs:
                    smko, confo = job
                    rest = " ".join(argslist)
                    jobstorun.append(
                        _snakemake_job_command(smko, confo, threads, workdir, rest, pull_apptainer_only, extra_opts=" -p")
                    )

                for job in jobstorun:
                    with open("JOBS" + os.sep + scriptname + ".commands", "a") as j:
                        j.write(job + os.linesep)
                    if not save:
                        log.info(logid + "RUNNING " + str(job))
                        jid = runjob(job)
                        log.debug(logid + "JOB CODE " + str(jid))

        """
        ONCE FILES ARE DOWNLOADED WE CAN START OTHER PREPROCESSING STEPS
        """
        mu.makeoutdir("TMP")
        if _fastq_steps(preprocess, subworkflows, postprocess):
            _check_samples_without_reads(config, no_step)
            merged_lane_fastqs = mp.prepare_lane_split_fastqs(config)
            if merged_lane_fastqs:
                log.info(
                    logid
                    + f"Prepared {merged_lane_fastqs} lane-merged FASTQ files before sample collection"
                )
            config["SAMPLES_PENDING"] = mw.pending_samples(config)
            SAMPLES = mp.get_samples(config)
        else:
            log.info(logid + "Only table based steps configured, no FASTQ samples needed")
            SAMPLES = []
        log.info(logid + "SAMPLES: " + str(SAMPLES))
        _check_peak_samples(config, postprocess, no_step)
        _check_de_peak_samples(config, postprocess)

        if preprocess:
            log.info(logid + "STARTING PREPROCESSING")
            if "QC" in preprocess and "QC" in config:
                mu.makeoutdir("QC")

                for subwork in preprocess:
                    combinations = (
                        mw.get_combo(subworkflows, config, conditions)
                        if subworkflows
                        else None
                    )
                    jobs = mw.make_pre(
                        subwork,
                        config,
                        SAMPLES,
                        conditions,
                        subdir,
                        loglevel,
                        "Pre",
                        combinations=combinations,
                    )

                    jobstorun = list()

                    for job in jobs:
                        smko, confo = job
                        rest = " ".join(argslist)

                        jobstorun.append(
                            _snakemake_job_command(smko, confo, threads, workdir, rest, pull_apptainer_only)
                        )

                    for job in jobstorun:
                        with open("JOBS" + os.sep + scriptname + ".commands", "a") as j:
                            j.write(job + os.linesep)
                        if not save:
                            log.info(logid + "RUNNING " + str(job))
                            jid = runjob(job)
                            log.debug(logid + "JOB CODE " + str(jid))

        else:
            log.warning(
                logid + "No preprocessing workflows defined! Continuing with workflows!"
            )

        """
        END OF PREPROCESSING, START OF PROCESSING
        """
        mu.makeoutdir("TMP")
        if subworkflows:
            combinations = (
                mw.get_combo(subworkflows, config, conditions) if subworkflows else None
            )
            jobs = mw.make_sub(
                subworkflows,
                config,
                SAMPLES,
                conditions,
                subdir,
                loglevel,
                combinations=combinations,
            )

            jobstorun = list()

            for job in jobs:
                smko, confo = job
                rest = " ".join(argslist)

                jobstorun.append(
                    _snakemake_job_command(smko, confo, threads, workdir, rest, pull_apptainer_only)
                )

            for job in jobstorun:
                with open("JOBS" + os.sep + scriptname + ".commands", "a") as j:
                    j.write(job + os.linesep)
                    if not save:
                        log.info(logid + "RUNNING " + str(job))
                        jid = runjob(job)
                        log.debug(logid + "JOB CODE " + str(jid))

        else:
            log.warning(
                logid
                + "No Workflows defined! Nothing to do, continuing with postprocessing!"
            )

        """
        END OF PROCESSING, START OF POSTPROCESSING
        """
        mu.makeoutdir("TMP")
        if postprocess:
            for subwork in postprocess:
                if subwork in mp.TABLE_STEPS:
                    log.info(logid + f"POSTPROCESSING {subwork} from quantified tables")
                    jobs = mw.make_dap(config, subdir, loglevel)
                    if jobs is None:
                        sys.exit(f"Generating the {subwork} workflows failed, see LOGS/MONSDA.log")
                else:
                    SAMPLES = mp.get_samples_postprocess(config, subwork)
                    log.info(logid + f"POSTPROCESSING {subwork} with SAMPLES: {SAMPLES}")
                    combinations = (
                        mw.get_combo(subworkflows, config, conditions)
                        if subworkflows
                        else None
                    )

                    jobs = mw.make_post(
                        subwork,
                        config,
                        SAMPLES,
                        conditions,
                        subdir,
                        loglevel,
                        combinations=combinations,
                    )
                jobstorun = list()

                for job in jobs:
                    smko, confo = job
                    rest = " ".join(argslist)
                    jobstorun.append(
                        _snakemake_job_command(smko, confo, threads, workdir, rest, pull_apptainer_only)
                    )

                for made, job in zip(jobs, jobstorun):
                    with open("JOBS" + os.sep + scriptname + ".commands", "a") as j:
                        j.write(job + os.linesep)
                        if not save:
                            log.info(logid + "RUNNING " + str(job))
                            jid = runjob(job)
                            log.debug(logid + "JOB CODE " + str(jid))
                            if subwork == "PEAKS" and not pull_apptainer_only:
                                _report_peak_calls(made, logid)

            if any([x in postprocess for x in ["DE", "DEU", "DAS", "DTU"]]):
                # SUMMARY RUN
                combinations = (
                    mw.get_combo(subworkflows, config, conditions)
                    if subworkflows
                    else None
                )
                jobs = mw.make_summary(
                    config, subdir, loglevel, combinations=combinations
                )
                jobstorun = list()

                for job in jobs:
                    smko, confo = job
                    rest = " ".join(argslist)
                    jobstorun.append(
                        _snakemake_job_command(smko, confo, threads, workdir, rest, pull_apptainer_only)
                    )

                for job in jobstorun:
                    with open("JOBS" + os.sep + scriptname + ".commands", "a") as j:
                        j.write(job + os.linesep)
                        if not save:
                            log.info(logid + "RUNNING " + str(job))
                            jid = runjob(job)
                            log.debug(logid + "JOB CODE " + str(jid))

        else:
            log.warning(logid + "No postprocessing steps defined! Nothing to do!")

        if save:
            log.info(
                f"{logid} All CLI calls have been saved to monsda.commands in directory JOBS"
            )

    except Exception:
        exc_type, exc_value, exc_tb = sys.exc_info()
        tbe = tb.TracebackException(
            exc_type,
            exc_value,
            exc_tb,
        )
        log.error("".join(tbe.format()))
        sys.exit(1)


# an argument of a process can have 128 KB on Linux. runjob hands a whole call to sh as one,
# and the start script of Nextflow exports it with a few words of its own
ARG_LIMIT = 120 * 1024


def _nextflow_call(job, workdir, argslist):
    """the command line that runs a generated Nextflow workflow

    The parameters are part of it. With very many samples it gets longer than an
    argument can be: the long values are then written to <workflow>_params.json
    next to the workflow, where the call reads them.
    """
    nfo, _, tp, params = job
    pars = " ".join("--{!s} {!s}".format(key, val) for (key, val) in params.items())
    run = f"nextflow -log {workdir}/run.log run {nfo} -w {workdir} {' '.join(argslist)}"
    call = f"{run} {pars} {tp}"
    if len(call.encode()) < ARG_LIMIT:
        return call
    words = shlex.split(f"{pars} {tp}")
    values = [i for i, x in enumerate(words) if len(x) > 1000]
    path = os.path.splitext(nfo)[0] + "_params.json"
    with open(path, "w") as out:
        json.dump({words[i - 1][2:]: words[i] for i in values}, out, indent=4)
    short = [x for i, x in enumerate(words) if i not in values and i + 1 not in values]
    return f"{run} -params-file {path} {shlex.join(short)}"


def run_nextflow(
    configfile,
    workdir,
    useconda,
    procs,
    skeleton,
    loglevel,
    save=None,
    clean=None,
    optionalargs=None,
):
    try:
        logid = scriptname + ".run_nextflow: "
        argslist = list()
        config = mu.link_bgz_to_gz(mu.without_comments(load_configfile(configfile)))
        options = _engine_options(optionalargs)
        no_step = _runs_no_step(save, optionalargs)
        if _runs_in_container(options):
            config["BINS"] = CONTAINER_BINS
        elif useconda and not any(x in options for x in ("-with-conda", "-without-conda")):
            argslist.append("-with-conda")
        elif "-with-conda" not in options:
            log.warning(
                logid
                + "You are not making use of conda or singularity/apptainer, be aware that this will most likely not work for the workflows provided here! To change append the -with-conda option to your commandline call or enable singularity/apptainer in your nextflow.config, an example config file is shipped with MONSDA/profile_nextflow. You can also speed up conda with mamba (experimental) and store conda environment locations across runs with the conda.cachedir parameter."
            )
        if optionalargs and len(optionalargs) > 0:
            log.debug(logid + "OPTIONALARGS: " + str(optionalargs))
            argslist.extend(optionalargs)
        if "-resume" in options:
            # the workflows are written again all the same: Nextflow finds out itself
            # what is done, and a changed config must not run an old workflow
            log.info(logid + "Resuming workflow")

        if clean:
            log.info(logid + "Cleaning working directory")
            a = " ".join(argslist)
            jobtorun = f"nextflow clean {a}"
            log.info(logid + "CLEANUP " + str(jobtorun))
            job = runjob(jobtorun)
            log.debug(logid + "JOB CODE " + str(job))
            sys.exit()

        workdir = os.path.abspath(str.join(os.sep, [workdir, "NextFlowWork"]))
        subdir = "SubFlows"
        mp.create_skeleton(subdir, skeleton)

        if not os.path.exists(
            os.path.abspath(subdir + os.sep + "bin")
        ) and CONTAINER_BINS not in config.get("BINS", ""):
            os.symlink(
                os.path.abspath(config.get("BINS", "")),
                os.path.abspath(subdir + os.sep + "bin"),
            )

        threads = (
            min(int(config["MAXTHREADS"]), procs) if "MAXTHREADS" in config else procs
        )
        config["MAXTHREADS"] = threads

        # Get processes to work on
        preprocess, subworkflows, postprocess = mw.nf_get_processes(config)
        conditions = mp.get_conditions(config)

        # Export versions of all tools configured to run for provenance and MultiQC
        mv.write_versions(
            config,
            (preprocess or []) + (subworkflows or []) + (postprocess or []),
            mw.envpath,
            __version__,
            configfile,
        )

        """
        START TO PROCESS
        IF WE NEED TO DOWNLOAD FILES WE DO THIS NOW
        """
        SAMPLES = None
        if preprocess:
            for proc in [
                x for x in preprocess if config.get(x) and x in ["FETCH", "BASECALL", "DEMUX"]
            ]:
                log.info(logid + "Preprocess " + str(proc))
                if proc not in config:
                    log.error(
                        logid
                        + "No configuration with key "
                        + proc
                        + " for file download found. Nothing to do!"
                    )
                mu.makeoutdir("FASTQ")
                mu.makeoutdir("TMP")

                if proc == "FETCH":
                    preprocess.remove(proc)
                    SAMPLES = _fetch_first_stage(config, logid)
                elif proc == "BASECALL":
                    SAMPLES = mp.basecall_samples(config)
                    preprocess.remove(proc)
                elif proc == "DEMUX":
                    preprocess.remove(proc)
                    SAMPLES = _demux_first_stage(config, logid)
                else:
                    continue
                if SAMPLES is None:
                    continue

                log.debug(logid + "PRESAMPLES: " + str(SAMPLES))
                combinations = (
                    mw.get_combo(preprocess, config, conditions)
                    if subworkflows
                    else None
                )

                subwork = proc

                if proc == "DEMUX":
                    jobs = mw.nf_make_demux(config, subdir, loglevel)
                else:
                    jobs = mw.nf_make_pre(
                        subwork,
                        config,
                        SAMPLES,
                        conditions,
                        subdir,
                        loglevel,
                        "Pre",
                        combinations=combinations,
                    )

                jobstorun = list()
                for job in jobs:
                    jobstorun.append(_nextflow_call(job, workdir, argslist))

                for job in jobstorun:
                    with open("JOBS" + os.sep + scriptname + ".commands", "a") as j:
                        j.write(job + os.linesep)
                    if not save:
                        log.info(logid + "RUNNING " + str(job))
                        jid = runjob(job)
                        log.debug(logid + "JOB CODE " + str(jid))

        """
        ONCE FILES ARE DOWNLOAD WE CAN START OTHER PREPROCESSING STEPS
        """
        mu.makeoutdir("TMP")
        if _fastq_steps(preprocess, subworkflows, postprocess):
            _check_samples_without_reads(config, no_step)
            merged_lane_fastqs = mp.prepare_lane_split_fastqs(config)
            if merged_lane_fastqs:
                log.info(
                    logid
                    + f"Prepared {merged_lane_fastqs} lane-merged FASTQ files before sample collection"
                )
            config["SAMPLES_PENDING"] = mw.pending_samples(config)
            SAMPLES = mp.get_samples(config)
        else:
            log.info(logid + "Only table based steps configured, no FASTQ samples needed")
            SAMPLES = []
        log.info(logid + "SAMPLES: " + str(SAMPLES))
        _check_peak_samples(config, postprocess, no_step)
        _check_de_peak_samples(config, postprocess)
        conditions = mp.get_conditions(config)
        log.info(logid + "CONDITIONS: " + str(conditions))

        if preprocess:
            log.info(logid + "STARTING PREPROCESSING")
            if "QC" in preprocess and "QC" in config:
                mu.makeoutdir("QC")

            for subwork in preprocess:
                combinations = (
                    mw.get_combo(subworkflows, config, conditions)
                    if subworkflows
                    else None
                )
                jobs = mw.nf_make_pre(
                    subwork,
                    config,
                    SAMPLES,
                    conditions,
                    subdir,
                    loglevel,
                    combinations=combinations,
                )

                jobstorun = list()

                for job in jobs:
                    jobstorun.append(_nextflow_call(job, workdir, argslist))
                    log.debug(f"{logid} JOBS: {jobstorun}")

                for job in jobstorun:
                    with open("JOBS" + os.sep + scriptname + ".commands", "a") as j:
                        j.write(job + os.linesep)
                    if not save:
                        log.info(logid + "RUNNING " + str(job))
                        jid = runjob(job)
                        log.debug(logid + "JOB CODE " + str(jid))

        else:
            log.warning(
                logid + "No preprocessing workflows defined! Continuing with workflows!"
            )

        """
        END OF PREPROCESSING, START OF PROCESSING
        """
        mu.makeoutdir("TMP")
        if subworkflows:
            combinations = (
                mw.get_combo(subworkflows, config, conditions) if subworkflows else None
            )
            jobs = mw.nf_make_sub(
                subworkflows,
                config,
                SAMPLES,
                conditions,
                subdir,
                loglevel,
                combinations=combinations,
            )

            jobstorun = list()

            for job in jobs:
                jobstorun.append(_nextflow_call(job, workdir, argslist))

            log.debug(f"{logid} JOBS: {jobstorun}")
            for job in jobstorun:
                with open("JOBS" + os.sep + scriptname + ".commands", "a") as j:
                    j.write(job + os.linesep)
                    if not save:
                        log.info(logid + "RUNNING " + str(job))
                        jid = runjob(job)
                        log.debug(logid + "JOB CODE " + str(jid))

        else:
            log.warning(
                logid
                + "No Workflows defined! Nothing to do, continuing with postprocessing!"
            )

        """
        END OF PROCESSING, START OF POSTPROCESSING
        """
        mu.makeoutdir("TMP")
        if postprocess:
            for subwork in postprocess:
                if subwork in mp.TABLE_STEPS:
                    log.info(logid + f"POSTPROCESSING {subwork} from quantified tables")
                    jobs = mw.nf_make_dap(config, subdir, loglevel)
                    if jobs is None:
                        sys.exit(f"Generating the {subwork} workflows failed, see LOGS/MONSDA.log")
                else:
                    SAMPLES = mp.get_samples_postprocess(config, subwork)
                    log.info(logid + "POSTPROCESSING SAMPLES: " + str(SAMPLES))
                    combinations = (
                        mw.get_combo(subworkflows, config, conditions)
                        if subworkflows
                        else None
                    )
                    log.debug(logid + "POSTPROCESSING WITH COMBOS: " + str(combinations))

                    jobs = mw.nf_make_post(
                        subwork,
                        config,
                        SAMPLES,
                        conditions,
                        subdir,
                        loglevel,
                        combinations=combinations,
                    )
                jobstorun = list()

                for job in jobs:
                    jobstorun.append(_nextflow_call(job, workdir, argslist))

                for made, job in zip(jobs, jobstorun):
                    with open("JOBS" + os.sep + scriptname + ".commands", "a") as j:
                        j.write(job + os.linesep)
                        if not save:
                            log.info(logid + "RUNNING " + str(job))
                            jid = runjob(job)
                            log.debug(logid + "JOB CODE " + str(jid))
                            if subwork == "PEAKS":
                                _report_peak_calls(made, logid)

            if any([x in postprocess for x in ["DE", "DEU", "DAS", "DTU"]]):
                # SUMMARY RUN
                combinations = (
                    mw.get_combo(subworkflows, config, conditions)
                    if subworkflows
                    else None
                )
                jobs = mw.nf_make_summary(
                    config, subdir, loglevel, combinations=combinations
                )
                jobstorun = list()

                for job in jobs:
                    jobstorun.append(_nextflow_call(job, workdir, argslist))

                for job in jobstorun:
                    with open("JOBS" + os.sep + scriptname + ".commands", "a") as j:
                        j.write(job + os.linesep)
                        if not save:
                            log.info(logid + "RUNNING " + str(job))
                            jid = runjob(job)
                            log.debug(logid + "JOB CODE " + str(jid))

        else:
            log.warning(logid + "No postprocessing steps defined! Nothing to do!")

        if save:
            log.info(
                f"{logid} All CLI calls have been saved to monsda.commands in directory JOBS"
            )

    except Exception:
        exc_type, exc_value, exc_tb = sys.exc_info()
        tbe = tb.TracebackException(
            exc_type,
            exc_value,
            exc_tb,
        )
        log.error("".join(tbe.format()))
        sys.exit(1)


def runjob(jobtorun):
    try:
        logid = scriptname + ".runjob: "
        # return subprocess.run(jobtorun, shell=True, universal_newlines=True, capture_output=True)  # python >= 3.7
        job = subprocess.Popen(
            jobtorun,
            shell=True,
            universal_newlines=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            bufsize=1,
            close_fds=True,
        )

        while True:
            output, outerr = job.communicate()
            output = str.join("", output).rstrip()
            outerr = str.join("", outerr).rstrip()
            if output == "" and outerr == "" and job.poll() is not None:
                break
            if output and output != "":
                if (
                    any(x in output for x in ["ERROR", "Error", "error", "Exception"])
                    and "Workflow finished" not in output
                    or "Workflow finished" in outerr
                ):
                    if outerr:
                        log.error(
                            logid + "STOPPING: " + str(output) + "\n" + str(outerr)
                        )
                    else:
                        log.error(logid + "STOPPING: " + str(output))
                    log.info("PLEASE CHECK LOG AT LOGS/MONSDA.log")
                    job.kill()
                    sys.exit(1)
                else:
                    log.info(logid + str(output))
            if outerr and outerr != "":
                if (
                    "Workflow finished" not in outerr
                    and "Nothing to be done" not in outerr
                    and "Workflow finished" not in output
                    and any(
                        x in outerr for x in ["ERROR", "Error", "error", "Exception"]
                    )
                ):
                    log.error(logid + "STOPPING: " + str(outerr))
                    log.info("PLEASE CHECK LOG AT LOGS/MONSDA.log")
                    job.kill()
                    sys.exit(1)
                else:
                    log.info(logid + str(outerr))
            if job.poll() is not None:
                break

        if job.returncode == 0:
            output, outerr = job.communicate()
            output = str.join("", output).rstrip()
            if output and output != "":
                log.info(logid + "JOB FINISHED: " + output)
            return job.poll()
        else:
            output, outerr = job.communicate()
            output = str.join("", output).rstrip()
            outerr = str.join("", outerr).rstrip()
            if outerr and outerr != "" or output and output != "":
                log.error(logid + "ERROR: " + outerr + output)
                log.info("PLEASE CHECK LOG AT LOGS/MONSDA.log")
            job.kill()
            sys.exit("ERROR SIGNAL: " + str(job.returncode))

    except Exception:
        exc_type, exc_value, exc_tb = sys.exc_info()
        tbe = tb.TracebackException(
            exc_type,
            exc_value,
            exc_tb,
        )
        log.error("".join(tbe.format()))
        sys.exit(1)


def main():
    logid = scriptname + ".main: "
    try:
        args = parseargs()
        knownargs = args[0]
        os.environ["MONSDA_SHELL_EXECUTABLE"] = knownargs.shell_executable
        optionalargs = args[1:]

        if knownargs.version:
            sys.exit("MONSDA version " + __version__)

        log.setLevel(knownargs.loglevel)

        if knownargs.config is None:
            if knownargs.configfile is None:
                sys.exit("No configuration file given, please provide one!")
            else:
                knownargs.config = list()
                knownargs.config.extend(knownargs.configfile)

        knownargs.configfile = str(knownargs.config[0].pop())

        if len(knownargs.config) > 1:
            for i in range(1, len(knownargs.config)):
                optionalargs[0].extend(list(["-c", str(knownargs.config[i].pop())]))

        # --- samplesheet injection (before any other config use) ---
        if knownargs.samplesheet:
            knownargs.configfile = mp.inject_samplesheet_settings(
                knownargs.configfile,
                os.path.abspath(knownargs.samplesheet),
            )

        # --- set ORAS registry for container image pulls ---
        mw.set_oras_registry(knownargs.oras_registry)
        mw.set_oras_namespace(knownargs.oras_namespace)

        log.debug(
            f"{logid} ARGS: {args} {type(args)} KNOWNARGS: {knownargs} {type(knownargs)} OPTIONALARGS: {optionalargs} {type(optionalargs)}"
        )

        log.info(
            logid
            + "MONSDA-CLI: "
            + sys.argv[0]
            + " "
            + "{}".format(" ".join([shlex.quote(s) for s in sys.argv[1:]]))
        )

        config = mu.without_comments(load_configfile(knownargs.configfile))
        required_version = config.get("VERSION")
        if not required_version:
            sys.exit(
                "Can not check version needed, please add VERSION key to config file"
            )

        if mw.monsda_check_version(__version__, required_version) is not True:
            log.error(
                "Version required in config file "
                + str(required_version)
                + " does not match installed version "
                + str(__version__)
                + " Please install correct version before continuing!"
            )
            sys.exit(
                "Version required in config file "
                + str(required_version)
                + " does not match installed version "
                + str(__version__)
                + " Please install correct version before continuing!"
            )
        else:
            log.info("Running MONSDA version " + __version__ + " as configured")

        # first of all that there are SETTINGS, the checks below read them, and that
        # WORKFLOWS lists steps only, another name would be left out of the run
        try:
            mp.check_settings(config)
            mp.check_workflow_steps(config)
        except mu.ConfigError as err:
            sys.exit("Config invalid: " + str(err))

        option_problems = mu.check_tool_options(config)
        if option_problems:
            for problem in option_problems:
                log.error(problem)
            sys.exit(
                "Mandatory tool options missing:\n  "
                + "\n  ".join(option_problems)
            )

        # a binary name in TOOLS that is known to be wrong (mp.WRONG_BINARIES), the
        # run would stop with "command not found" in the first rule that calls it
        try:
            mp.check_tool_binaries(config)
        except mu.ConfigError as err:
            sys.exit("TOOLS config invalid: " + str(err))

        # DEMUX without a pool has no outputs to wait for and would count as finished
        try:
            mdx.check_pools(config)
        except mu.ConfigError as err:
            sys.exit("DEMUX config invalid: " + str(err))

        # UNIQUEPAIRS of MAPPING, read when the MAPPING sub-workflow is generated
        try:
            mp.check_mapping_options(config)
        except mu.ConfigError as err:
            sys.exit("MAPPING config invalid: " + str(err))

        try:
            load_postde_config(config)
        except ValueError as err:
            log.error("DE.POSTDE config invalid: " + str(err))
            sys.exit("DE.POSTDE config invalid: " + str(err))

        # Analysis sets (SET in SETTINGS) and the genome the conditions of one run of a
        # post-processing step have to share, also without any SET. Before the
        # checks of DE and PEAKS, which group their conditions by set. For both
        # engines, their generators group with the same helper (mp.analysis_sets).
        try:
            mp.check_analysis_sets(config)
        except mu.ConfigError as err:
            sys.exit("SETTINGS invalid: " + str(err))

        # control assignment, filter, consensus, IDR and QC keys of PEAKS, read by
        # the templates of the MACS tools only when the PEAKS sub-workflow starts.
        # Before the checks of DE: DE on consensus peaks resolves the controls of
        # the peak calling too, a wrong PEAKS.COMPARABLE is a mistake in PEAKS
        try:
            mp.check_peak_options(config)
            # a BLACKLIST file that does not exist stops a run; with --save
            # nothing runs and the file can still be put in place: a warning.
            # Both engines resolve the path below the directory given with -d
            mp.check_peak_files(config, run=not knownargs.save, workdir=knownargs.directory)
        except mu.ConfigError as err:
            sys.exit("PEAKS config invalid: " + str(err))

        # DE on consensus peaks ("COUNTON": "peaks") needs the PEAKS run of this config
        try:
            mp.check_de_counton(config)
            # DE.EXCLUDE: an entry that names no sample is a warning, a
            # comparison left without samples stops the run here, for both engines
            mp.check_de_exclude(config)
            # the script for data without replicates in DE.TOOLS is a warning,
            # with DE.POSTDE enabled it stops the run: it writes no PostDE input
            mp.check_de_no_rep_script(config)
        except mu.ConfigError as err:
            sys.exit("DE config invalid: " + str(err))

        # DE, DEU, DAS, DTU: a comparison of a group that only conditions without an
        # entry in the step have. A tool in TOOLS (or POSTENV) without a template for
        # the chosen engine, the generator would stop at the missing file
        try:
            mp.check_compared_groups(config)
            mw.check_tool_templates(config, nextflow=bool(knownargs.nextflow))
            # what the tools take once for all conditions of a run, per engine. After the
            # checks of PEAKS and DE: it resolves the controls of the peak calling
            check_runs(config, "nf" if knownargs.nextflow else "smk")
        except mu.ConfigError as err:
            sys.exit("Config invalid: " + str(err))

        # DE, DEU, DAS, DTU: a compared group with a single sample is a warning
        # that says what the scripts do without replicates, never an error
        mp.check_de_replicates(config)

        # a REFERENCE or ANNOTATION file that a configured step reads and that does
        # not exist stops a run; with --save nothing runs and the file can still be
        # put in place: a warning. After the checks of the keys, which it relies on
        try:
            mp.check_reference_files(
                config,
                run=not knownargs.save,
                workdir=knownargs.directory,
                nextflow=bool(knownargs.nextflow),
            )
            # the same for the files of a condition without an entry in a
            # pre-processing step, which is then generated for the others only
            mw.check_preprocessing_entries(
                config,
                run=not knownargs.save,
                workdir=knownargs.directory,
                nextflow=bool(knownargs.nextflow),
            )
        except mu.ConfigError as err:
            sys.exit("Config invalid: " + str(err))

        if any(
            x.strip() in mp.TABLE_STEPS for x in str(config.get("WORKFLOWS", "")).split(",")
        ):
            try:
                dap_jobs(config)
            except DAPConfigError as err:
                log.error(str(err))
                sys.exit(str(err))

        MIN_PYTHON = (3, 11)
        if sys.version_info < MIN_PYTHON:
            log.error("This script requires Python version >= 3.7")
            sys.exit("This script requires Python version >= 3.7")
        log.info(
            logid + "Running " + scriptname + " on " + str(knownargs.procs) + " cores"
        )
        log.debug(logid + str(log.handlers))

        commandfile = "JOBS" + os.sep + scriptname + ".commands"
        if os.path.exists(commandfile):
            ts = "_" + str(
                datetime.datetime.fromtimestamp(
                    os.path.getmtime(os.path.abspath(commandfile))
                ).strftime("%Y%m%d_%H_%M_%S")
            )
            shutil.copy2(
                commandfile,
                commandfile + ts,
            )

        # the peak calls without control once more when MONSDA ends, also if a
        # step after PEAKS stopped the run
        try:
            if not knownargs.nextflow:
                mw.sm_check_version("8.10.0")
                run_snakemake(
                    knownargs.configfile,
                    knownargs.directory,
                    knownargs.use_conda,
                    knownargs.procs,
                    knownargs.skeleton,
                    knownargs.loglevel,
                    knownargs.save,
                    knownargs.unlock,
                    optionalargs[0],
                )

            else:
                nf_min_version = "23.10.1"
                nf_ver = mw.nf_check_version(nf_min_version)
                if nf_ver:
                    run_nextflow(
                        knownargs.configfile,
                        knownargs.directory,
                        knownargs.use_conda,
                        knownargs.procs,
                        knownargs.skeleton,
                        knownargs.loglevel,
                        knownargs.save,
                        knownargs.clean,
                        optionalargs[0],
                    )
                else:
                    log.error(
                        logid
                        + "Minimal version of nextflow required is "
                        + str(nf_min_version)
                        + " and we only found "
                        + str(nf_ver)
                        + "! Please install or use envs/MONSDA.yaml to create conda environment accordingly"
                    )
        finally:
            _peak_warning_block(logid)
    except Exception:
        exc_type, exc_value, exc_tb = sys.exc_info()
        tbe = tb.TracebackException(
            exc_type,
            exc_value,
            exc_tb,
        )
        log.error(logid + "".join(tbe.format()))


####################
####    MAIN    ####
####################


if __name__ == "__main__":
    logid = scriptname + ".main: "
    try:
        main()

    except Exception:
        exc_type, exc_value, exc_tb = sys.exc_info()
        tbe = tb.TracebackException(
            exc_type,
            exc_value,
            exc_tb,
        )
        log.error(logid + "".join(tbe.format()))

# MONSDA.py ends here
