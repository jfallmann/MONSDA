import glob
import os
import sys
import inspect
import snakemake
import json
import shutil
import logging
import tempfile
import traceback as tb
from collections import defaultdict
from itertools import combinations
import re
cmd_subfolder = [os.path.join(os.path.dirname(os.path.realpath(os.path.abspath(inspect.getfile( inspect.currentframe() )) )),"../MONSDA/MONSDA"), os.path.join(os.path.dirname(os.path.realpath(os.path.abspath(inspect.getfile( inspect.currentframe() )) )),"MONSDA/MONSDA"), os.path.join(os.path.dirname(os.path.realpath(os.path.abspath(inspect.getfile( inspect.currentframe() )) )),"../MONSDA"), os.path.join(os.path.dirname(os.path.realpath(os.path.abspath(inspect.getfile( inspect.currentframe() )) )),"MONSDA")]
for x in cmd_subfolder:
    if x not in sys.path:
        sys.path.insert(0, x)
from MONSDA.Logger import makelogdir, setup_logger
from MONSDA.Params import checkpaired, checkstranded, check_IP, sampleslong, basecall_samples, download_samples, env_bin_from_config, tool_params, samplecond, conditiononly, comparable_as_string, get_cutoff_as_string, get_reps, get_reps_file, get_diego_samples, get_diego_groups, get_pairing, set_pairing, get_samples_postprocess, fixRunParameters, resolve_sequencing, step_sequencing, carried_mapping_sequencing, sample_from_wildcard
from MONSDA.Utils import get_dict_hash, sub_dict, makeoutdir, keysets_from_dict, dict_inst
from MONSDA.Demux import demux_samples
loglevel='INFO'
try:
    scriptname = os.path.basename(inspect.stack()[-1].filename).replace('.py','')
    if any(x in scriptname for x in ['MONSDA','Configurator']):
        log = logging.getLogger(scriptname)
    else:
        log = logging.getLogger('snakemake')
        for handler in log.handlers[:]:
            handler.close()
            log.removeHandler(handler)
    handler = logging.FileHandler('LOGS/MONSDA.log', mode='a')
    handler.setFormatter(logging.Formatter(fmt='%(asctime)s %(levelname)-8s %(name)-12s %(message)s', datefmt='%m-%d %H:%M'))
    log.addHandler(handler)
    handler = logging.StreamHandler()
    handler.setFormatter(logging.Formatter(fmt='%(asctime)s %(levelname)-8s %(name)-12s %(message)s', datefmt='%m-%d %H:%M'))
    log.addHandler(handler)
    lvl = loglevel
    log.setLevel(lvl)
except Exception as err:
    log = setup_logger(name='MONSDA.header', log_file='LOGS/MONSDA.log', logformat='%(asctime)s %(levelname)-8s %(name)-12s %(message)s', datefmt='%m-%d %H:%M', level=loglevel, filemode='a')
    #log = setup_logger(name=scriptname, log_file='stderr', logformat='%(asctime)s %(levelname)-8s %(message)s', datefmt='%m-%d %H:%M', level=loglevel)
    exc_type, exc_value, exc_tb = sys.exc_info()
    tbe = tb.TracebackException(
        exc_type, exc_value, exc_tb,
    )
    log.error(''.join(tbe.format()))
logid = 'header.smk: '
# Shell used by snakemake for rule commands. Commands that exceed the OS argument limit are written to a
# script.sh and run as '<shell> script.sh', inside containers on HPC nodes the host bash found via PATH
# (e.g. EESSI under /cvmfs) does not exist, so default to /bin/bash which exists in both.
# Override with MONSDA --shell-executable <path|default>, 'default' keeps what snakemake picked.
try:
    from snakemake.shell import shell as _smkshell
    _shexe = os.environ.get('MONSDA_SHELL_EXECUTABLE', '/bin/bash')
    if _shexe and _shexe.lower() != 'default':
        _smkshell.executable(_shexe)
except Exception as err:
    print('header.smk: could not set shell executable: '+str(err), file=sys.stderr)
#Make sure we have a TMP directory
makeoutdir("TMP")
# Parse SUBCONFIG
try:
    installpath = os.path.dirname(__file__).replace(
        os.sep.join(["lib", "python3.9", "site-packages", "MONSDA"]), "share"
    )
except:
    installpath = os.path.cwd()
BINS = config.get("BINS")
MAXTHREAD = int(config["MAXTHREADS"])
# set maximum available memory for sorting
def get_sortmem(w, resources):
    # Otherwise, try mem of form 8G / 8GB, again skipping `<TBD>`
    if hasattr(resources, "mem"):
        mem_val = str(resources.mem)
        if mem_val != "<TBD>":
            mem_str = re.sub(r"GB?$", "", mem_val, flags=re.IGNORECASE).strip()
            return max(int(mem_str) -2, 4)  # reserve 2GB for other processes, min 4GB
    # Convert mem_mb if present and not `<TBD>`
    if hasattr(resources, "mem_mb"):
        mem_val = str(resources.mem_mb)
        if mem_val != "<TBD>":
            mem_mb = int(mem_val)
            # round up to full GB
            return max(int((mem_mb + 1023) / 1024) - 2, 4)  # reserve 2GB for other processes, min 4GB
    # Fallback if everything is `<TBD>` or missing
    # pick something conservative but nonzero
    return 4  # 4 GB
if config.get("DEMUX", False):
    SAMPLES = [os.path.join(x) for x in demux_samples(config)]
elif not config.get('FETCH', False) and not config.get("BASECALL", False):
    SAMPLES = [os.path.join(x) for x in sampleslong(config)]  
elif not config.get("BASECALL", False):
    SAMPLES = [os.path.join(x) for x in download_samples(config)] 
else:
    SAMPLES = [os.path.join(x) for x in basecall_samples(config)]
if len(SAMPLES) < 1:
    log.error(logid+'No samples found, please check config file')
    sys.exit(logid+'ERROR: No samples found, please check config file')
SETUP = keysets_from_dict(config['SETTINGS'], 'SAMPLES')[0]
SETS = os.sep.join(SETUP)
SETTINGS = sub_dict(config['SETTINGS'], SETUP)
# Parse SETTINGS
SEQUENCING = SETTINGS.get('SEQUENCING')
REFERENCE = SETTINGS.get('REFERENCE')
REFDIR = str(os.path.dirname(REFERENCE)) if REFERENCE else ""
INDEX = SETTINGS.get('INDEX')
INDEX2 = SETTINGS.get('INDEX2')
PREFIX = SETTINGS.get('PREFIX')
ANNO = SETTINGS.get('ANNOTATION') or {}
DECOY = SETTINGS.get("DECOY")
IP = SETTINGS.get('IP')
rundedup = True if (config.get('RUNDEDUP')) == 'enabled' else False
prededup = True if (config.get('PREDEDUP')) == 'enabled' else False
ANNOTATION = False  # by default no annotation is set for every workflow step
if rundedup:
    if prededup:
        log.info(logid+'(PRE)DEDUPLICATION ENABLED')
    else:
        log.info(logid+'DEDUPLICATION ENABLED')
log.info(logid+'Working on SAMPLES: '+str(SAMPLES))
paired = checkpaired([SAMPLES[0]], config)
if paired == 'paired':
    log.info('RUNNING SNAKEMAKE IN PAIRED READ MODE')
elif paired == 'singlecell':
    log.info('RUNNING SNAKEMAKE IN Singlecell MODE')
stranded = checkstranded([SAMPLES[0]], config)
if stranded != '':
    log.info('RUNNING SNAKEMAKE WITH STRANDEDNESS '+str(stranded))
def raw_fastq_input(wildcards, read=None):
    sample = getattr(wildcards, 'file', None) or getattr(wildcards, 'rawfile')
    rawfile = sample_from_wildcard(sample, SAMPLES)
    read = read or getattr(wildcards, 'read', None)
    suffix = f"_{read}" if read else ("_R1" if paired in ['paired', 'singlecell'] else "")
    return f"FASTQ/{rawfile}{suffix}.fastq.gz"
def dedup_fastq_input(wildcards, read=None):
    read = read or getattr(wildcards, 'read', None)
    suffix = f"_{read}" if read else ("_R1" if DEDUP_PAIRED == 'paired' else "")
    return f"DEDUP_FASTQ/{wildcards.combo}/{wildcards.file}{suffix}_dedup.fastq.gz"
def trimmed_fastq_input(wildcards, read=None):
    read = read or getattr(wildcards, 'read', None)
    suffix = f"_{read}" if read else ("_R1" if TRIMMING_PAIRED == 'paired' else "")
    return f"TRIMMED_FASTQ/{wildcards.combo}/{wildcards.file}{suffix}_trimmed.fastq.gz"
# Per-step pairedness/strandedness, default to the global values above and
# overridden below wherever a workflow step defines its own SEQUENCING key.
QC_PAIRED, QC_STRANDED = paired, stranded
TRIMMING_PAIRED, TRIMMING_STRANDED = paired, stranded
DEDUP_PAIRED, DEDUP_STRANDED = paired, stranded
MAPPING_PAIRED, MAPPING_STRANDED = paired, stranded
PEAKS_PAIRED, PEAKS_STRANDED = paired, stranded
TRACKS_PAIRED, TRACKS_STRANDED = paired, stranded
COUNTING_PAIRED, COUNTING_STRANDED = paired, stranded
CIRCS_PAIRED, CIRCS_STRANDED = paired, stranded
FUSIONS_PAIRED, FUSIONS_STRANDED = paired, stranded
DE_PAIRED, DE_STRANDED = paired, stranded
DEU_PAIRED, DEU_STRANDED = paired, stranded
DAS_PAIRED, DAS_STRANDED = paired, stranded
DTU_PAIRED, DTU_STRANDED = paired, stranded
for step in ['QC', 'TRIMMING', 'DEDUP']:
    if step not in config:
        continue
    if step == 'QC':
        stepenv = config.get('POSTQCENV') or config.get('PREQCENV')
    else:
        _, stepenv = env_bin_from_config(config, step)
    if not stepenv:
        continue
    stepenv = stepenv.split('_')[0]
    step_seq = step_sequencing(config, step, SETUP, stepenv)
    globals()[step+'_PAIRED'], globals()[step+'_STRANDED'] = resolve_sequencing(
        step_seq, paired, stranded
    )
# Post sub-configs have no MAPPING section, create_subworkflow carries its SEQUENCING
_carried_mseq = carried_mapping_sequencing(config, SETUP)
if _carried_mseq:
    MAPPING_PAIRED, MAPPING_STRANDED = resolve_sequencing(_carried_mseq, paired, stranded)
# MAPPING Variables
if 'MAPPING' in config:
    MAPPERBIN, MAPPERENV = env_bin_from_config(config, 'MAPPING')
    MAPCONF = sub_dict(config['MAPPING'], SETUP)
    MAPPERENV = MAPPERENV.split('_')[0]
    log.debug(logid+'MAPPINGCONFIG: '+str(SETUP)+'\t'+str(MAPCONF))
    REF = MAPCONF[MAPPERENV].get("REFERENCE", MAPCONF.get("REFERENCE", config['MAPPING'].get("REFERENCE")))
    MANNO = MAPCONF[MAPPERENV].get("ANNOTATION", MAPCONF.get("ANNOTATION", config['MAPPING'].get("ANNOTATION")))
    MDECOY = MAPCONF[MAPPERENV].get("DECOY", MAPCONF.get("DECOY", config['MAPPING'].get("DECOY")))
    MSEQ = step_sequencing(config, 'MAPPING', SETUP, MAPPERENV)
    MAPPING_PAIRED, MAPPING_STRANDED = resolve_sequencing(MSEQ, MAPPING_PAIRED, MAPPING_STRANDED)
    if REF:
        REFERENCE = REF
        REFDIR = str(os.path.dirname(REFERENCE))
    if MANNO and MANNO != '':
        ANNOTATION = MANNO
    else:
        ANNOTATION = ANNO.get('GTF') if 'GTF' in ANNO and ANNO.get('GTF') != '' else ANNO.get('GFF')  # by default GTF format will be used
    if MDECOY and not dict_inst(MDECOY):
            DECOY = os.path.abspath(MDECOY)
    elif dict_inst(DECOY) and DECOY.get(MAPPERENV):
            DECOY = os.path.abspath(DECOY.get(MAPPERENV))
    else:
        DECOY = None
    IDX = MAPCONF.get('INDEX', MAPCONF[MAPPERENV].get('INDEX'))
    if IDX:
        INDEX = IDX
    if not INDEX:
        INDEX = str.join(os.sep, [REFDIR, 'INDICES', MAPPERENV])+'.idx'
    keydict = sub_dict(tool_params(SAMPLES[0], None, config, 'MAPPING', MAPPERENV)['OPTIONS'], ['INDEX'])
    keydict["REF"] = REFERENCE
    keydict["DECOY"] = DECOY
    keydict["ENV"] = MAPPERENV
    unik = get_dict_hash(keydict)
    UIDX = expand("{refd}/INDICES/{mape}/{unikey}.idx", refd=REFDIR, mape=MAPPERENV, unikey=unik)
    INDICES = INDEX.split(',') if INDEX else list(UIDX)
    INDEX = str(os.path.abspath(INDICES[0])) if str(os.path.abspath(INDICES[0])) not in UIDX else str(os.path.abspath(INDICES[0]))+'_idx'
    IDX2 = MAPCONF.get('INDEX2', MAPCONF[MAPPERENV].get('INDEX2'))
    if IDX2:
        INDEX2 = IDX2
    if not INDEX2 and ('segemehl' in MAPPERENV and 'bisulfite' in MAPPERENV):
        if len(INDICES) > 1:
            UIDX2 = expand("{refd}/INDICES/{mape}/{unikey}.idx2", refd=REFDIR, mape=MAPPERENV, unikey=unik)
            INDEX2 = str(os.path.abspath(INDICES[1])) if str(os.path.abspath(INDICES[1])) not in UIDX2 else str(os.path.abspath(INDICES[1]))+'_idx2'
        else:
            INDEX2 = str.join(os.sep, [REFDIR, 'INDICES', MAPPERENV])+'.idx2'
    else:
        INDEX2 = None
        UIDX2 = None
    MAPOPT = MAPCONF.get(MAPPERENV).get('OPTIONS')
    PRE = MAPCONF.get('PREFIX', MAPCONF.get('EXTENSION', MAPOPT.get('PREFIX', MAPOPT.get('EXTENSION'))))
    if PRE and PRE is not None:
        PREFIX = PRE
    if not PREFIX or PREFIX is None:
        PREFIX = MAPPERENV
# Peak Calling Variables
if 'PEAKS' in config:
    PEAKCONF = sub_dict(config['PEAKS'], SETUP)
    PEAKBIN, PEAKENV = env_bin_from_config(config, 'PEAKS')
    REF = PEAKCONF.get('REFERENCE', PEAKCONF[PEAKENV].get('REFERENCE', config['PEAKS'].get('REFERENCE')))
    ANNOPEAK = PEAKCONF.get('ANNOTATION', PEAKCONF[PEAKENV].get('ANNOTATION', config['PEAKS'].get('ANNOTATION')))
    PSEQ = step_sequencing(config, 'PEAKS', SETUP, PEAKENV)
    # downstream steps consume the MAPPING output, so default to its pairedness
    PEAKS_PAIRED, PEAKS_STRANDED = resolve_sequencing(PSEQ, MAPPING_PAIRED, MAPPING_STRANDED)
    if REF:
        REFERENCE = REF
        REFDIR = str(os.path.dirname(REFERENCE))
    if ANNOPEAK and ANNOPEAK != '':
        ANNOTATION = ANNOPEAK
    else:
        ANNOTATION = ANNO.get('GTF') if 'GTF' in ANNO and ANNO.get('GTF') != '' else ANNO.get('GFF')  # by default GTF format will be used
    if not IP:
        IP = check_IP(SAMPLES, config)
    log.info(logid+'Running Peak finding for '+IP+' protocol')
# TRACKS/COUNTING Variables
for x in ['TRACKS', 'COUNTING']:
    if x in config:
        XBIN, XENV = env_bin_from_config(config, x)
        XCONF = sub_dict(config[x], SETUP)
        XENV = XENV.split('_')[0]
        log.debug(logid+'XCONFIG: '+str(SETUP)+'\t'+str(XCONF))
        REF = XCONF[XENV].get('REFERENCE', XCONF.get('REFERENCE', config[x].get('REFERENCE')))
        XANNO = XCONF[XENV].get('ANNOTATION', XCONF.get('ANNOTATION', config[x].get('ANNOTATION')))
        XDECOY = XCONF[XENV].get("DECOY", XCONF.get("DECOY", config[x].get("DECOY")))
        XSEQ = step_sequencing(config, x, SETUP, XENV)
        # TRACKS/COUNTING consume the MAPPING output, so default to its pairedness
        globals()[x+'_PAIRED'], globals()[x+'_STRANDED'] = resolve_sequencing(XSEQ, MAPPING_PAIRED, MAPPING_STRANDED)
        if XANNO and XANNO != '':
            ANNOTATION = XANNO
        else:
            ANNOTATION = ANNO.get('GTF') if 'GTF' in ANNO and ANNO.get('GTF') != '' else ANNO.get('GFF')  # by default GTF format will be used
        if XDECOY and not dict_inst(XDECOY):
            DECOY = XDECOY
        elif dict_inst(DECOY) and DECOY.get(XENV):
            DECOY = DECOY.get(XENV)
        else:
            DECOY = None
        if REF:
            REFERENCE = REF
            REFDIR = str(os.path.dirname(REFERENCE))
        if XENV in ["salmon", "kallisto"]:
            IDX = XCONF.get('INDEX')
            if IDX:
                INDEX = IDX
            if not INDEX:
                INDEX = str.join(os.sep, [REFDIR, 'INDICES', XENV])+'.idx'
                keydict = sub_dict(tool_params(SAMPLES[0], None, config, x, XENV)['OPTIONS'], ['INDEX'])
                keydict["REF"] = REFERENCE
                keydict["DECOY"] = DECOY
                keydict["ENV"] = XENV
                unik = get_dict_hash(keydict)
                UIDX = expand("{refd}/INDICES/{xe}/{unikey}.idx", refd=REFDIR, xe=XENV, unikey=unik)
            INDICES = INDEX.split(',') if INDEX else list(UIDX)
            INDEX = str(os.path.abspath(INDICES[0])) if str(os.path.abspath(INDICES[0])) not in UIDX else str(os.path.abspath(INDICES[0]))+'_idx'
# DE/DEU/DAS/DTU Variables
for x in ['DE', 'DEU', 'DAS', 'DTU']:
    if x in config:
        XCONF = sub_dict(config[x], SETUP)
        XBIN, XENV = env_bin_from_config(config, x)
        XENV = XENV.split('_')[0]
        log.debug(logid+'XCONFIG: '+str(SETUP)+'\t'+str(XCONF))
        REF = XCONF[XENV].get("REFERENCE", XCONF.get("REFERENCE", config[x].get("REFERENCE")))
        XANNO = XCONF[XENV].get("ANNOTATION", XCONF.get("ANNOTATION", config[x].get("ANNOTATION")))
        XDECOY = XCONF[XENV].get("DECOY", XCONF.get("DECOY", config[x].get("DECOY")))
        XSEQ = step_sequencing(config, x, SETUP, XENV)
        if x == 'DTU':
            # DTU's default salmon path quantifies directly from TRIMMED_FASTQ,
            # independent of the MAPPING step, so fall back to the global layout
            globals()[x+'_PAIRED'], globals()[x+'_STRANDED'] = resolve_sequencing(XSEQ, paired, stranded)
        else:
            globals()[x+'_PAIRED'], globals()[x+'_STRANDED'] = resolve_sequencing(XSEQ, MAPPING_PAIRED, MAPPING_STRANDED)
        if XANNO and XANNO != '':
            ANNOTATION = XANNO            
        else:
            ANNOTATION = ANNO.get('GTF') if 'GTF' in ANNO and ANNO.get('GTF') != '' else ANNO.get('GFF')  # by default GTF format will be used
        if XDECOY and not dict_inst(XDECOY):
            DECOY = XDECOY
        elif dict_inst(DECOY) and DECOY.get(XENV):
            DECOY = DECOY.get(XENV)
        else:
            DECOY = None
        if REF:
            REFERENCE = REF
            REFDIR = str(os.path.dirname(REFERENCE))
        if x == 'DTU':
            COUNTTOOL = tool_params(SAMPLES[0], None, config, x, XENV)['OPTIONS'].get('COUNTTOOL', 'salmon')
            if COUNTTOOL == 'salmon':
                IDX = XCONF.get('INDEX')
                if IDX:
                    INDEX = IDX
                if not INDEX:
                    INDEX = str.join(os.sep, [REFDIR, 'INDICES', XENV])+'.idx'
                    keydict = sub_dict(tool_params(SAMPLES[0], None, config, x, XENV)['OPTIONS'], ['INDEX'])
                    keydict["REF"] = REFERENCE
                    keydict["DECOY"] = DECOY
                    keydict["ENV"] = XENV
                    unik = get_dict_hash(keydict)
                    UIDX = expand("{refd}/INDICES/{xe}/{unikey}.idx", refd=REFDIR, xe=COUNTTOOL, unikey=unik)
                INDICES = INDEX.split(',') if INDEX else list(UIDX)
                INDEX = str(os.path.abspath(INDICES[0])) if str(os.path.abspath(INDICES[0])) not in UIDX else str(os.path.abspath(INDICES[0]))+'_idx'
            else:
                # Long-read quantifiers (e.g. oarfish) quantify directly from
                # the genome-mapped BAM, no transcript index is built.
                INDEX = None
                UIDX = None
# CIRCS Variables
if 'CIRCS' in config:
    CIRCCONF = sub_dict(config['CIRCS'], SETUP)
    XBIN, XENV = env_bin_from_config(config, 'CIRCS')
    log.debug(logid+'CIRCCONFIG: '+str(SETUP)+'\t'+str(CIRCCONF))
    REF = CIRCCONF.get('REFERENCE', CIRCCONF[XENV].get('REFERENCE', config['CIRCS'].get('REFERENCE')))
    XANNO = CIRCCONF.get('ANNOTATION', CIRCCONF[XENV].get('ANNOTATION', config['CIRCS'].get('ANNOTATION')))
    CSEQ = step_sequencing(config, 'CIRCS', SETUP, XENV)
    CIRCS_PAIRED, CIRCS_STRANDED = resolve_sequencing(CSEQ, MAPPING_PAIRED, MAPPING_STRANDED)
    if REF:
        REFERENCE = REF
        REFDIR = str(os.path.dirname(REFERENCE))
    CANNO = CIRCCONF.get('ANNOTATION')
    if CANNO and CANNO != '':
        ANNOTATION = CANNO
    else:
        ANNOTATION = ANNO.get('GTF') if 'GTF' in ANNO and ANNO.get('GTF') != '' else ANNO.get('GFF')  # by default GTF format will be used
# FUSIONS Variables
if 'FUSIONS' in config:
    FUSCONF = sub_dict(config['FUSIONS'], SETUP)
    XBIN, XENV = env_bin_from_config(config, 'FUSIONS')
    log.debug(logid+'FUSCONFIG: '+str(SETUP)+'\t'+str(FUSCONF))
    REF = FUSCONF.get('REFERENCE', FUSCONF[XENV].get('REFERENCE', config['FUSIONS'].get('REFERENCE')))
    XANNO = FUSCONF.get('ANNOTATION', FUSCONF[XENV].get('ANNOTATION', config['FUSIONS'].get('ANNOTATION')))
    FSEQ = step_sequencing(config, 'FUSIONS', SETUP, XENV)
    FUSIONS_PAIRED, FUSIONS_STRANDED = resolve_sequencing(FSEQ, MAPPING_PAIRED, MAPPING_STRANDED)
    if REF:
        REFERENCE = REF
        REFDIR = str(os.path.dirname(REFERENCE))
    FANNO = FUSCONF.get('ANNOTATION')
    if FANNO and FANNO != '':
        ANNOTATION = FANNO
    else:
        ANNOTATION = ANNO.get('GTF') if 'GTF' in ANNO and ANNO.get('GTF') != '' else ANNO.get('GFF')  # by default GTF format will be used
if ANNOTATION and isinstance(ANNOTATION, str):
    # Resolve once to an absolute path so every rule's shell command can read
    # it reliably regardless of its own working directory (e.g. containers).
    ANNOTATION = os.path.abspath(ANNOTATION)
combo = ''
if ANNOTATION:
    log.info(logid+f'Using COMBO: {combo}, REF: {REFERENCE}, ANNO: {ANNOTATION}, DECOY: {DECOY}, INDEX: {INDEX}, INDEX2: {INDEX2}, PREFIX: {PREFIX}, IP: {IP}, SETUP: {SETUP}, SEQUENCING: {SEQUENCING}, STRANDED: {stranded}, PAIRED: {paired}, RUNDEDUP: {rundedup}, PREDEDUP: {prededup}, SAMPLES: {SAMPLES}, BINS: {BINS}, MAXTHREAD: {MAXTHREAD}')
####HEADER ENDS HERE####

combo = 'fastqc-trimgalore-picard-bwa'

wildcard_constraints:
    combo = combo,
    rawfile = '|'.join(list(SAMPLES)),
    file = '|'.join(list(samplecond(SAMPLES, config))),
    read = "R1|R2"


rule themall:
	input:	expand("MAPPED/{combo}/{file}_mapped_{type}_dedup.bam", combo=combo, file=samplecond(SAMPLES, config), type=["sorted", "sorted_unique"]),
		expand("QC/Multi/{combo}/{condition}/multiqc_report.html", condition=str.join(os.sep, conditiononly(SAMPLES[0], config)), combo=combo)

QCBIN, QCENV = env_bin_from_config(config, 'PREQC')
if QC_PAIRED == 'paired':
    log.info('Running paired mode QC')
    rule qc_raw:
        input:  r1 = lambda wildcards: raw_fastq_input(wildcards)
        output: o1 = report("QC/{combo}/{rawfile}_{read}_fastqc.zip")
        log:    "LOGS/{combo}/{rawfile}/QC/fastqc/fastqc_{read}_raw.log"
        conda: "<REPO>/envs/"+QCENV+".yaml"
        container: "oras://ghcr.io/jfallmann/monsda:"+QCENV+""+"-VERSION"
        threads: MAXTHREAD
        priority: 10
        params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('QC', "")
        shell: "OUT=$(dirname {output.o1});fastqc --quiet --outdir $OUT -t {threads} {params.qpara} -f fastq {input.r1} 2> {log}"
    rule qc_dedup:
        input:  r1 = lambda wildcards: dedup_fastq_input(wildcards)
        output: o1 = report("QC/{combo}/{file}_{read}_dedup_fastqc.zip", category="QC")
        log:    "LOGS/{combo}/{file}/QC/fastqc/{read}_fastqc_dedup.log"
        conda: "<REPO>/envs/"+QCENV+".yaml"
        container: "oras://ghcr.io/jfallmann/monsda:"+QCENV+""+"-VERSION"
        threads: MAXTHREAD
        priority: 10
        params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('QC', "")
        shell: "OUT=$(dirname {output.o1});fastqc --quiet --outdir $OUT -t {threads} {params.qpara} -f fastq {input.r1} 2> {log}"
    rule qc_trimmed:
        input:  r1 = lambda wildcards: trimmed_fastq_input(wildcards)
        output: o1 = report("QC/{combo}/{file}_{read}_trimmed_fastqc.zip", category="QC")
        log:    "LOGS/{combo}/{file}/QC/fastqc/{read}_fastqc_trimmed.log"
        conda: "<REPO>/envs/"+QCENV+".yaml"
        container: "oras://ghcr.io/jfallmann/monsda:"+QCENV+""+"-VERSION"
        threads: MAXTHREAD
        priority: 10
        params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('QC', "")
        shell: "OUT=$(dirname {output.o1});fastqc --quiet --outdir $OUT -t {threads} {params.qpara} -f fastq {input.r1} 2> {log}"
else:
    rule qc_raw:
        input:  r1 = lambda wildcards: raw_fastq_input(wildcards)
        output: o1 = report("QC/{combo}/{rawfile}_fastqc.zip", category="QC")
        log:    "LOGS/{combo}/{rawfile}/QC/fastqc/fastqc_raw.log"
        conda: "<REPO>/envs/"+QCENV+".yaml"
        container: "oras://ghcr.io/jfallmann/monsda:"+QCENV+""+"-VERSION"
        threads: MAXTHREAD
        priority: 10
        params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('QC', "")
        shell: "OUT=$(dirname {output.o1});fastqc --quiet --outdir $OUT -t {threads} {params.qpara} -f fastq {input.r1} 2> {log}"
    rule qc_dedup:
        input:  r1 = lambda wildcards: dedup_fastq_input(wildcards)
        output: o1 = report("QC/{combo}/{file}_dedup_fastqc.zip", category="QC")
        log:    "LOGS/{combo}/{file}/QC/fastqc/fastqc_dedup.log"
        conda: "<REPO>/envs/"+QCENV+".yaml"
        container: "oras://ghcr.io/jfallmann/monsda:"+QCENV+""+"-VERSION"
        threads: MAXTHREAD
        priority: 10
        params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('QC', "")
        shell: "OUT=$(dirname {output.o1});fastqc --quiet --outdir $OUT -t {threads} {params.qpara} -f fastq {input.r1} 2> {log}"
    rule qc_trimmed:
        input:  r1 = lambda wildcards: trimmed_fastq_input(wildcards)
        output: o1 = report("QC/{combo}/{file}_trimmed_fastqc.zip", category="QC")
        log:    "LOGS/{combo}/{file}/QC/fastqc/fastqc_trimmed.log"
        conda: "<REPO>/envs/"+QCENV+".yaml"
        container: "oras://ghcr.io/jfallmann/monsda:"+QCENV+""+"-VERSION"
        threads: MAXTHREAD
        priority: 10
        params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('QC', "")
        shell: "OUT=$(dirname {output.o1});fastqc --quiet --outdir $OUT -t {threads} {params.qpara} -f fastq {input.r1} 2> {log}"
rule qc_mapped:
    input:   r1 = "MAPPED/{combo}/{file}_mapped_sorted.bam"
    output:  o1 = report("QC/{combo}/{file}_mapped_sorted_fastqc.zip", category="QC")
    log:     "LOGS/{combo}/{file}/QC/fastqc/fastqc_mapped.log"
    conda: "<REPO>/envs/"+QCENV+".yaml"
    container: "oras://ghcr.io/jfallmann/monsda:"+QCENV+""+"-VERSION"
    threads: MAXTHREAD
    params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('QC', "")
    shell: "OUT=$(dirname {output.o1});fastqc --quiet --outdir $OUT -t {threads} {params.qpara} -f bam {input.r1} 2> {log}"
rule qc_uniquemapped:
    input:  r1 = "MAPPED/{combo}/{file}_mapped_sorted_unique.bam",
            r2 = "MAPPED/{combo}/{file}_mapped_sorted_unique.bam.bai"
    output: o1 = report("QC/{combo}/{file}_mapped_sorted_unique_fastqc.zip", category="QC")
    log:    "LOGS/{combo}/{file}/QC/fastqc/fastqc_uniquemapped.log"
    conda: "<REPO>/envs/"+QCENV+".yaml"
    container: "oras://ghcr.io/jfallmann/monsda:"+QCENV+""+"-VERSION"
    threads: MAXTHREAD
    params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('QC', "")
    shell: "OUT=$(dirname {output.o1});fastqc --quiet --outdir $OUT -t {threads} {params.qpara} -f bam {input.r1} 2> {log}"
rule qc_dedupmapped:
    input:  r1 = "MAPPED/{combo}/{file}_mapped_sorted_dedup.bam",
            r2 = "MAPPED/{combo}/{file}_mapped_sorted_dedup.bam.bai"
    output: o1 = report("QC/{combo}/{file}_mapped_sorted_dedup_fastqc.zip", category="QC")
    log:    "LOGS/{combo}/{file}/QC/fastqc/fastqc_dedupmapped.log"
    conda: "<REPO>/envs/"+QCENV+".yaml"
    container: "oras://ghcr.io/jfallmann/monsda:"+QCENV+""+"-VERSION"
    threads: MAXTHREAD
    params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('QC', "")
    shell: "OUT=$(dirname {output.o1});fastqc --quiet --outdir $OUT -t {threads} {params.qpara} -f bam {input.r1} 2> {log}"
rule qc_uniquededup:
    input:  r1 = "MAPPED/{combo}/{file}_mapped_sorted_unique_dedup.bam",
            r2 = "MAPPED/{combo}/{file}_mapped_sorted_unique_dedup.bam.bai"
    output: o1 = report("QC/{combo}/{file}_mapped_sorted_unique_dedup_fastqc.zip", category="QC")
    log:    "LOGS/{combo}/{file}/QC/fastqc/fastqc_uniquededup.log"
    conda: "<REPO>/envs/"+QCENV+".yaml"
    container: "oras://ghcr.io/jfallmann/monsda:"+QCENV+""+"-VERSION"
    threads: MAXTHREAD
    params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('QC', "")
    shell: "OUT=$(dirname {output.o1});fastqc --quiet --outdir $OUT -t {threads} {params.qpara} -f bam {input.r1} 2> {log}"


TRIMBIN, TRIMENV = env_bin_from_config(config,'TRIMMING')
#outdir = 'TRIMMED_FASTQ'
#wildcard_constraints:
#    file = '|'.join(list(samplecond(SAMPLES, config))),
#    read = "R1|R2"
#    outdir = outdir
#rule trimthemall:
#    input: expand("{outdir}{file}_{read}_trimmed.fastq.gz", outdir=outdir, file=samplecond(SAMPLES, config), read=["R1","R2"]) if paired == \'paired\' else expand("{outdir}{file}_trimmed.fastq.gz", outdir=outdir, file=samplecond(SAMPLES, config))
if TRIMMING_PAIRED == 'paired':
    rule trimgalore_trim:
        input:  r1 = lambda wildcards: raw_fastq_input(wildcards, 'R1') if not prededup else dedup_fastq_input(wildcards, 'R1'),
                r2 = lambda wildcards: raw_fastq_input(wildcards, 'R2') if not prededup else dedup_fastq_input(wildcards, 'R2')
        output: o1 = "TRIMMED_FASTQ/{combo}/{file}_R1_val_1.fq.gz" if not prededup else "TRIMMED_FASTQ/{combo}/{file}_R1_dedup_val_1.fq.gz",
                o2 = "TRIMMED_FASTQ/{combo}/{file}_R2_val_2.fq.gz" if not prededup else "TRIMMED_FASTQ/{combo}/{file}_R2_dedup_val_2.fq.gz"
        log:   "LOGS/{combo}/{file}/TRIMMING/trimgalore/trim.log"
        conda: "<REPO>/envs/"+TRIMENV+".yaml"
        container: "oras://ghcr.io/jfallmann/monsda:"+TRIMENV+""+"-VERSION"
        threads: min(int(MAXTHREAD/2),4) if min(int(MAXTHREAD/2),4) >= 1 else (4 if int(MAXTHREAD) >= 4 else 1)
        params: odir=lambda wildcards, output:os.path.dirname(output.o1),
                tpara = lambda wildcards: tool_params(wildcards.file, None, config, "TRIMMING", TRIMENV)['OPTIONS'].get('TRIM', ""),
                trim=TRIMBIN
        shell:  "{params.trim} --cores {threads} --paired --gzip {params.tpara} -o {params.odir} {input.r1} {input.r2} &> {log}"
    rule trimgalore_rename:
        input:  o1 = rules.trimgalore_trim.output.o1,
                o2 = rules.trimgalore_trim.output.o2
        output: r1 = "TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz",
                r2 = "TRIMMED_FASTQ/{combo}/{file}_R2_trimmed.fastq.gz"
        conda: "<REPO>/envs/"+TRIMENV+".yaml"
        container: "oras://ghcr.io/jfallmann/monsda:"+TRIMENV+""+"-VERSION"
        threads: 1
        shell:  "mv {input.o1} {output.r1} && mv {input.o2} {output.r2}"
else:
    rule trimgalore_trim:
        input:  r1 = lambda wildcards: raw_fastq_input(wildcards) if not prededup else dedup_fastq_input(wildcards)
        output: o1 = "TRIMMED_FASTQ/{combo}/{file}_trimmed.fq.gz" if not prededup else "TRIMMED_FASTQ/{combo}/{file}_dedup_trimmed.fq.gz"
        log:    "LOGS/{combo}/{file}/TRIMMING/trimgalore/trim.log"
        conda: "<REPO>/envs/"+TRIMENV+".yaml"
        container: "oras://ghcr.io/jfallmann/monsda:"+TRIMENV+""+"-VERSION"
        threads: min(int(MAXTHREAD/2),4) if min(int(MAXTHREAD/2),4) >= 1 else (4 if int(MAXTHREAD) >= 4 else 1)
        params: odir = lambda wildcards, output: os.path.dirname(output.o1),
                tpara = lambda wildcards: tool_params(wildcards.file, None, config, "TRIMMING", TRIMENV)['OPTIONS'].get('TRIM', ""),
                trim=TRIMBIN
        shell:  "{params.trim} --cores {threads} --gzip {params.tpara} -o {params.odir} {input.r1} &> {log}"
    rule trimgalore_rename:
        input:  o1 = rules.trimgalore_trim.output.o1
        output: r1 = "TRIMMED_FASTQ/{combo}/{file}_trimmed.fastq.gz"
        conda: "<REPO>/envs/"+TRIMENV+".yaml"
        container: "oras://ghcr.io/jfallmann/monsda:"+TRIMENV+""+"-VERSION"
        threads: 1
        shell:  "mv {input.o1} {output.r1}"


DEDUPBIN, DEDUPENV = env_bin_from_config(config, 'DEDUP')
rule dedupbam:
    input:  bam = "MAPPED/{combo}/{file}_mapped_{type}.bam"
    output: bam = report("MAPPED/{combo}/{file}_mapped_{type}_dedup.bam", category="DEDUP"),
            bai = report("MAPPED/{combo}/{file}_mapped_{type}_dedup.bam.bai", category="DEDUP"),
            met = report("MAPPED/{combo}/{file}_mapped_{type}_dedup_metrics.txt", category="DEDUP"),
            td = temp(directory("TMP/UMIDD/{combo}/{file}_{type}"))
    log:    "LOGS/{combo}/{file}/DEDUP/picard/dedupbam_{type}.log"
    conda: "<REPO>/envs/"+DEDUPENV+".yaml"
    container: "oras://ghcr.io/jfallmann/monsda:"+DEDUPENV+""+"-VERSION"
    threads: 1
    priority: 0               # This should be done after all mapping is done
    params: jpara = lambda wildcards: tool_params(wildcards.file, None, config, "DEDUP", DEDUPENV)['OPTIONS'].get('JAVA', ""),
            dpara = lambda wildcards: tool_params(wildcards.file, None, config, "DEDUP", DEDUPENV)['OPTIONS'].get('DEDUP', ""),
            dedup = DEDUPBIN
    shell: "mkdir -p {output.td}; SM=$(basename {wildcards.file}); RG={output.td}/${{SM}}_rg.bam; : > {log}; if samtools view -H {input.bam} | grep '^@RG' >/dev/null; then ln -sf $(realpath {input.bam}) $RG; else {params.dedup} {params.jpara} AddOrReplaceReadGroups --INPUT {input.bam} --OUTPUT $RG --RGID $SM --RGLB MONSDA --RGPL UNKNOWN --RGPU $SM --RGSM $SM >> {log} 2>&1; fi && {params.dedup} {params.jpara} MarkDuplicates --REMOVE_DUPLICATES true --ASSUME_SORT_ORDER coordinate --TMP_DIR {output.td} --INPUT $RG --OUTPUT {output.bam} --METRICS_FILE {output.met} {params.dpara} 2>> {log} && rm -f $RG && samtools index {output.bam} 2>> {log} && cp -f {output.met} $(dirname {log})/"

MAPPERBIN, MAPPERENV = env_bin_from_config(config,'MAPPING')
keydict = sub_dict(tool_params(SAMPLES[0], None, config, "MAPPING", MAPPERENV)["OPTIONS"],["INDEX"],)
keydict["REF"] = REFERENCE
keydict["DECOY"] = DECOY
keydict["ENV"] = MAPPERENV
unik = get_dict_hash(keydict)
rule generate_index:
    input:  ref = REFERENCE
    output: idx = directory(INDEX),
            uidx = expand("{refd}/INDICES/{mape}_{unikey}/{pref}", refd=REFDIR, mape=MAPPERENV, unikey=unik, pref=PREFIX)
    log:    expand("LOGS/{sets}/MAPPING/{mape}/idx.log", sets=SETS, mape=MAPPERENV)
    conda: "<REPO>/envs/"+MAPPERENV+".yaml"
    container: "oras://ghcr.io/jfallmann/monsda:"+MAPPERENV+""+"-VERSION"
    threads: 1
    params: indexer = MAPPERBIN.split(' ')[0],
            ipara = lambda wildcards, input: tool_params(SAMPLES[0], None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('INDEX', ""),
            linkidx = lambda wildcards, output: str(os.path.abspath(str.join(os.sep, str(output.uidx[0]).split(os.sep)[:-1]))) if PREFIX != '' else str(os.path.abspath(str(output.uidx[0]))),
            tolink = lambda wildcards, output: str(os.path.abspath(str.join(os.sep, str(output.idx).split(os.sep)[:-1])))
    shell:  "if [[ -f \"{output.uidx}\\/*\" ]]; then ln -fs {params.linkidx} {output.idx} && touch {output.uidx} && echo \"Found bwa index, continue with mapping\" ; else {params.indexer} index -p {output.uidx} {params.ipara} {input.ref} 2> {log} && ln -fs {params.linkidx} {output.idx} && touch {output.uidx};fi"
bwaalg = MAPPERBIN.split(' ')[1]
if bwaalg == 'mem':
    if MAPPING_PAIRED == 'paired':
        rule mapping:
            input:  r1 = "TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz",
                    r2 = "TRIMMED_FASTQ/{combo}/{file}_R2_trimmed.fastq.gz",
                    index = rules.generate_index.output.uidx,
                    ref = REFERENCE
            output: mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
                    unmapped1 = "UNMAPPED/{combo}/{file}_R1_unmapped.fastq.gz",
                    unmapped2 = "UNMAPPED/{combo}/{file}_R2_unmapped.fastq.gz"
            log:    "LOGS/{combo}/{file}/MAPPING/bwa/mapping.log"
            conda: "<REPO>/envs/"+MAPPERENV+".yaml"
            container: "oras://ghcr.io/jfallmann/monsda:"+MAPPERENV+""+"-VERSION"
            threads: MAXTHREAD
            params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get("MAP", ""),
                    mapp = MAPPERBIN
                    #idx = lambda wildcards, input: str.join(os.sep,[str(input.index), PREFIX]) if PREFIX != '' else input.index
            shell: "{params.mapp} {params.mpara} -t {threads} {input.index} {input.r1} {input.r2}  2> {log}| tee >(samtools view -h -F 4 |gzip > {output.mapped}) >(samtools view -h -f 4 |samtools collate -u -O -|samtools fastq -n -c 6 -1 {output.unmapped1} -2 {output.unmapped2} ) 2>> {log} >/dev/null && touch {output.unmapped1} {output.unmapped2}"
    else:
        rule mapping:
            input:  query = ("TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz" if (MAPPING_PAIRED != 'paired' and paired == 'paired') else "TRIMMED_FASTQ/{combo}/{file}_trimmed.fastq.gz"),
                    uidx = rules.generate_index.output.uidx[0],
                    ref = REFERENCE
            output: mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
                    unmapped = "UNMAPPED/{combo}/{file}_unmapped.fastq.gz"
            log:    "LOGS/{combo}/{file}/MAPPING/bwa/mapping.log"
            conda: "<REPO>/envs/"+MAPPERENV+".yaml"
            container: "oras://ghcr.io/jfallmann/monsda:"+MAPPERENV+""+"-VERSION"
            threads: MAXTHREAD
            params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', ""),
                    mapp = MAPPERBIN
                    #idx = lambda wildcards, input: str.join(os.sep,[str(input.index), PREFIX]) if PREFIX != '' else input.index
            shell:  "{params.mapp} {params.mpara} -t {threads} {input.uidx} {input.query} 2> {log}| tee >(samtools view -h -F 4 |gzip > {output.mapped}) >(samtools view -h -f 4 |samtools fastq -n - | pigz > {output.unmapped}) 2>> {log} >/dev/null && touch {output.unmapped}"
elif bwaalg == 'aln': # not supported as stand alone as we need mappign files to continue the workflow
    if MAPPING_PAIRED == 'paired': # handled like sampe
        rule mapping:
            input:  r1 = "TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz",
                    r2 = "TRIMMED_FASTQ/{combo}/{file}_R2_trimmed.fastq.gz",
                    ref = REFERENCE
            output: sai1 = report("MAPPED/{combo}/{file}_mapped.R1.sai", category="MAPPING"),
                    sai2 = report("MAPPED/{combo}/{file}_mapped.R2.sai", category="MAPPING"),
                    mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
                    unmapped1 = "UNMAPPED/{combo}/{file}_R1_unmapped.fastq.gz",
                    unmapped2 = "UNMAPPED/{combo}/{file}_R2_unmapped.fastq.gz"
            log:    "LOGS/{combo}/{file}/MAPPING/bwa/mapping.log"
            conda: "<REPO>/envs/"+MAPPERENV+".yaml"
            container: "oras://ghcr.io/jfallmann/monsda:"+MAPPERENV+""+"-VERSION"
            threads: MAXTHREAD
            params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', ""),
                    mapp = MAPPERBIN,
                    mapp1 = MAPPERBIN.split(' ')[0]
            shell:  "{params.mapp} {params.mpara} {input.ref} {input.sai1} {input.sai2} {input.r1} {input.r2} 2> {log}| tee >(samtools view -h -F 4 |gzip > {output.mapped}) >(samtools view -h -f 4 |samtools collate -u -O -|samtools fastq -n -c 6 -1 {output.unmapped1} -2 {output.unmapped2} ) 2>> {log} >/dev/null && touch {output.unmapped1} {output.unmapped2}"
### FOR LATER IF WE EVER NEED aln MODE
#        rule mapping:
#            input:  r1 = "TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz",
#                    r2 = "TRIMMED_FASTQ/{combo}/{file}_R2_trimmed.fastq.gz",
#                    #index = lambda wildcards: expand(rules.generate_index.output.idx, ref=REFERENCE, dir=source_from_sample(wildcards.file, config), gen=genome(wildcards.file, config), name=namefromfile(wildcards.file, config), mape=MAPPERENV, extension=check_tool_params(wildcards.file, None, config, 'MAPPING', 2)),
#                    ref = lambda wildcards: expand(rules.generate_index.input.fa, ref=REFERENCE, dir = source_from_sample(wildcards.file, config), gen =genome(wildcards.file, config), name=namefromfile(wildcards.file, config))
#            output: sai1 = report("MAPPED/{combo}/{file}_mapped.R1.sai", category="MAPPING"),
#                    sai2 = report("MAPPED/{combo}/{file}_mapped.R2.sai", category="MAPPING"),
#                    mapped = "UNMAPPED/{combo}/{file}_mapped.sam",
#                    unmapped = "UNMAPPED/{combo}/{file}_unmapped.fastq.gz"
#            log:    "LOGS/{combo}/{file}/MAPPING/bwa/mapping.log"
#            conda: "<REPO>/envs/"+MAPPERENV+".yaml"
#            threads: MAXTHREAD
#            params: mpara = lambda wildcards: ' '.join("{!s} {!s}".format(key, val) for (key, val) in tool_params(wildcards.file, None, config, 'MAPPING')['OPTIONS'][1].items()),
#                    mapp=MAPPERBIN
#            shell:  "{params.mapp} {params.mpara} -t {threads} {input.ref} {input.r1} > {output.sai1} 2>> {log} && {params.mapp} {params.mpara} -t {threads} {input.ref} {input.r2} > {output.sai2} 2>> {log} && touch {output.unmapped} && touch {output.mapped}"
    else: #handled like samse
        rule mapping:
            input:  query = ("TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz" if (MAPPING_PAIRED != 'paired' and paired == 'paired') else "TRIMMED_FASTQ/{combo}/{file}_trimmed.fastq.gz"),
                    ref = REFERENCE
            output: sai = report("MAPPED/{combo}/{file}_mapped.sai", category="MAPPING"),
                    mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
                    unmapped = "UNMAPPED/{combo}/{file}_unmapped.fastq.gz"
            log:    "LOGS/{combo}/{file}/MAPPING/bwa/mapping.log"
            conda: "<REPO>/envs/"+MAPPERENV+".yaml"
            container: "oras://ghcr.io/jfallmann/monsda:"+MAPPERENV+""+"-VERSION"
            threads: MAXTHREAD
            params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', ""),
                    mapp = MAPPERBIN,
                    mapp1 = MAPPERBIN.split(' ')[0]
            shell:  "{params.mapp1} aln {params.mpara} -t {threads} {input.ref} {input.query} > {output.sai} && {params.mapp} {params.mpara} {input.ref} {output.sai} {input.query} 2> {log} | tee >(samtools view -h -F 4 |gzip > {output.mapped}) >(samtools view -h -f 4 |samtools fastq -n - | pigz > {output.unmapped}) 2>> {log} >/dev/null && touch {output.unmapped}"
### FOR LATER IF WE EVER NEED aln MODE
#        rule mapping:
#            input:  query = ("TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz" if (MAPPING_PAIRED != 'paired' and paired == 'paired') else "TRIMMED_FASTQ/{combo}/{file}_trimmed.fastq.gz"),
#                    #index = lambda wildcards: expand(rules.generate_index.output.idx, ref=REFERENCE, dir=source_from_sample(wildcards.file, config), gen=genome(wildcards.file, config), name=namefromfile(wildcards.file, config), mape=MAPPERENV, extension=check_tool_params(wildcards.file, None, config, 'MAPPING', 2)),
#                    ref = lambda wildcards: expand(rules.generate_index.input.fa, ref=REFERENCE, dir = source_from_sample(wildcards.file, config), gen =genome(wildcards.file, config), name=namefromfile(wildcards.file, config))
#            output: sai = report("MAPPED/{combo}/{file}_mapped.sai", category="MAPPING"),
#                    mapped = "UNMAPPED/{combo}/{file}_mapped.sam",
#                    unmapped = "UNMAPPED/{combo}/{file}_unmapped.fastq.gz"
#            log:    "LOGS/{combo}/{file}/MAPPING/bwa/mapping.log"
#            conda: "<REPO>/envs/"+MAPPERENV+".yaml"
#            threads: MAXTHREAD
#            params: mpara = lambda wildcards: ' '.join("{!s} {!s}".format(key, val) for (key, val) in tool_params(wildcards.file, None, config, 'MAPPING')['OPTIONS'][1].items()),
#                    mapp=MAPPERBIN
#            shell:  "{params.mapp} {params.mpara} -t {threads} {input.ref} {input.query} > {output.sai} 2>> {log} && touch {output.unmapped} && touch {output.mapped}"
elif bwaalg == 'samse':
    rule mapping:
        input:  query = ("TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz" if (MAPPING_PAIRED != 'paired' and paired == 'paired') else "TRIMMED_FASTQ/{combo}/{file}_trimmed.fastq.gz"),
                ref = REFERENCE
        output: sai = report("MAPPED/{combo}/{file}_mapped.sai", category="MAPPING"),
                mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
                unmapped = "UNMAPPED/{combo}/{file}_unmapped.fastq.gz"
        log:    "LOGS/{combo}/{file}/MAPPING/bwa/mapping.log"
        conda: "<REPO>/envs/"+MAPPERENV+".yaml"
        container: "oras://ghcr.io/jfallmann/monsda:"+MAPPERENV+""+"-VERSION"
        threads: MAXTHREAD
        params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', ""),
                mapp = MAPPERBIN,
                mapp1 = MAPPERBIN.split(' ')[0]
        shell:  "{params.mapp1} aln {params.mpara} -t {threads} {input.ref} {input.query} > {output.sai} && {params.mapp} {params.mpara} {input.ref} {output.sai} {input.query} 2> {log}| tee >(samtools view -h -F 4 |gzip > {output.mapped}) >(samtools view -h -f 4 |samtools fastq -n - | pigz > {output.unmapped}) 2>> {log} >/dev/null && touch {output.unmapped}"
elif bwaalg == 'sampe':
    rule mapping:
        input:  r1 = "TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz",
                r2 = "TRIMMED_FASTQ/{combo}/{file}_R2_trimmed.fastq.gz",
                ref = REFERENCE
        output: sai1 = report("MAPPED/{combo}/{file}_mapped.R1.sai", category="MAPPING"),
                sai2 = report("MAPPED/{combo}/{file}_mapped.R2.sai", category="MAPPING"),
                mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
                unmapped1 = "UNMAPPED/{combo}/{file}_R1_unmapped.fastq.gz",
                unmapped2 = "UNMAPPED/{combo}/{file}_R2_unmapped.fastq.gz"
        log:    "LOGS/{combo}/{file}/MAPPING/bwa/mapping.log"
        conda: "<REPO>/envs/"+MAPPERENV+".yaml"
        container: "oras://ghcr.io/jfallmann/monsda:"+MAPPERENV+""+"-VERSION"
        threads: MAXTHREAD
        params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', ""),
                mapp = MAPPERBIN,
                mapp1 = MAPPERBIN.split(' ')[0]
        shell:  "{params.mapp} {params.mpara} {input.ref} {input.sai1} {input.sai2} {input.r1} {input.r2} 2> {log}| tee >(samtools view -h -F 4 |gzip > {output.mapped}) >(samtools view -h -f 4 |samtools collate -u -O -|samtools fastq -n -c 6 -1 {output.unmapped1} -2 {output.unmapped2} ) 2>> {log} >/dev/null && touch {output.unmapped1} {output.unmapped2}"
elif bwaalg == 'bwasw':
    if MAPPING_PAIRED == 'paired':
        rule mapping:
            input:  r1 = "TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz",
                    r2 = "TRIMMED_FASTQ/{combo}/{file}_R2_trimmed.fastq.gz",
                    ref = REFERENCE
            output: mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
                    unmapped1 = "UNMAPPED/{combo}/{file}_R1_unmapped.fastq.gz",
                    unmapped2 = "UNMAPPED/{combo}/{file}_R2_unmapped.fastq.gz"
            log:    "LOGS/{combo}/{file}/MAPPING/bwa/mapping.log"
            conda: "<REPO>/envs/"+MAPPERENV+".yaml"
            container: "oras://ghcr.io/jfallmann/monsda:"+MAPPERENV+""+"-VERSION"
            threads: MAXTHREAD
            params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', ""),
                    mapp = MAPPERBIN
            shell: "{params.mapp} {params.mpara} -t {threads} {input.ref} {input.r1} {input.r2} 2> {log}| tee >(samtools view -h -F 4 |gzip > {output.mapped}) >(samtools view -h -f 4 |samtools collate -u -O -|samtools fastq -n -c 6 -1 {output.unmapped1} -2 {output.unmapped2} - ) 2>> {log} >/dev/null && touch {output.unmapped1} {output.unmapped2}"
    else:
        rule mapping:
            input:  query = ("TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz" if (MAPPING_PAIRED != 'paired' and paired == 'paired') else "TRIMMED_FASTQ/{combo}/{file}_trimmed.fastq.gz"),
                    ref = REFERENCE
            output: mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
                    unmapped = "UNMAPPED/{combo}/{file}_unmapped.fastq.gz"
            log:    "LOGS/{combo}/{file}/MAPPING/bwa/mapping.log"
            conda: "<REPO>/envs/"+MAPPERENV+".yaml"
            container: "oras://ghcr.io/jfallmann/monsda:"+MAPPERENV+""+"-VERSION"
            threads: MAXTHREAD
            params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', ""),
                    mapp = MAPPERBIN
            shell:  "{params.mapp} {params.mpara} -t {threads} {input.ref} {input.query} 2> {log}| tee >(samtools view -h -F 4 |gzip > {output.mapped}) >(samtools view -h -f 4 |samtools fastq -n - | pigz > {output.unmapped}) 2>> {log} >/dev/null && touch {output.unmapped}"


from MONSDA.Params import mapping_uniquepairs
# Unique reads of paired-end data: a pair is unique only when both mates are, the unique BAM
# holds complete pairs only. "UNIQUEPAIRS": "off" in MAPPING decides every mate on its own, as
# up to 1.6.3. Single-end data is always decided read by read. The mapper is named, the script
# does not have to guess it from the path.
UNIQUEMODE = 'pairs' if MAPPING_PAIRED == 'paired' and mapping_uniquepairs(config, SETUP) == 'on' else 'reads'
rule sortsam:
    input:  mapps = rules.mapping.output.mapped
    output: sortedsam = report("MAPPED/{combo}/{file}_mapped_sorted.sam.gz", category="SORTING"),
            tmphead = temp("MAPPED/{combo}/{file}_mapped_header.gz"),
            tmpfile = temp("TMP/{combo}/{file}")
    log:    "LOGS/{combo}/{file}/MAPPING/samtools/sortsam.log"
    conda: "<REPO>/envs/samtools.yaml"
    container: "oras://ghcr.io/jfallmann/monsda:samtools"+"-VERSION"
    threads: MAXTHREAD
    priority: 100
    params: linkto = lambda wildcards, output: os.path.basename(output.sortedsam),
            sortmem = get_sortmem
    shell: "set +o pipefail; export LC_ALL=C; samtools view -H {input.mapps}|grep '^@HD' |pigz -p 1 -f > {output.tmphead} 2> {log}; samtools view -H {input.mapps}|grep '^@SQ'|sort -t$'\t' -k1,1 -k2,2V |pigz -p 1 -f >> {output.tmphead} 2>> {log}; samtools view -H {input.mapps}|grep '^@RG'|pigz -p 1 -f >> {output.tmphead} 2>> {log}; samtools view -H {input.mapps}|grep -P '^@PG'|pigz -p {threads} -f >> {output.tmphead} 2>> {log}; samtools view -h {input.mapps} | grep -v \"^@\"|sort --parallel={threads} -S {params.sortmem}G -T TMP -t$'\t' -k3,3V -k4,4n - |pigz -p {threads} -f > {output.tmpfile} 2>> {log}; cat {output.tmphead} {output.tmpfile} > {output.sortedsam} 2>> {log}"
rule sam2bam:
    input:  sortedsam = rules.sortsam.output.sortedsam
    output: bam = report("MAPPED/{combo}/{file}_mapped_sorted.bam", category="2BAM"),
            bamindex = "MAPPED/{combo}/{file}_mapped_sorted.bam.bai"
    log:    "LOGS/{combo}/{file}/MAPPING/samtools/sam2bam.log"
    conda: "<REPO>/envs/samtools.yaml"
    container: "oras://ghcr.io/jfallmann/monsda:samtools"+"-VERSION"
    threads: MAXTHREAD
    params: bins = BINS
    shell: "zcat {input.sortedsam} | samtools view -bS - > {output.bam} && samtools index {output.bam} 2> {log}"
rule uniqsam:
    input:  sortedsam = rules.sortsam.output.sortedsam,
            bam = rules.sam2bam.output
    output: uniqsam = report("MAPPED/{combo}/{file}_mapped_sorted_unique.sam.gz", category="UNIQUE")
    log: "LOGS/{combo}/{file}/MAPPING/samtools/uniqsam.log"
    conda: "<REPO>/envs/samtools.yaml"
    container: "oras://ghcr.io/jfallmann/monsda:samtools"+"-VERSION"
    threads: MAXTHREAD
    params: bins=BINS,
            mapper = MAPPERENV,
            uniquemode = UNIQUEMODE
    shell:  "{params.bins}/Shells/UniqueSam_woPicard.sh {input.sortedsam} {output.uniqsam} {threads} {params.mapper} {params.uniquemode} 2> {log}"
rule sam2bamuniq:
    input: uniqsam = rules.uniqsam.output,
           bam = rules.sam2bam.output
    output:  uniqbam = report("MAPPED/{combo}/{file}_mapped_sorted_unique.bam", category="2BAM"),
             uniqbamindex = "MAPPED/{combo}/{file}_mapped_sorted_unique.bam.bai"
    log:     "LOGS/{combo}/{file}/MAPPING/samtools/sam2bamuniq.log"
    conda: "<REPO>/envs/samtools.yaml"
    container: "oras://ghcr.io/jfallmann/monsda:samtools"+"-VERSION"
    threads: MAXTHREAD
    priority: 50
    params: bins = BINS
    shell: "zcat {input.uniqsam} | samtools view -bS - > {output.uniqbam} && samtools index {output.uniqbam} 2> {log}"


# Mappers that do not emit SAM (e.g. piscem writing RAD) have no sam2bam step,
# so neither the BAMs nor any QC running on them are part of the workflow.
_hasbam = rules.has('sam2bam')
_mapbams = (
    expand(rules.sam2bam.output.bam, file=samplecond(SAMPLES, config), combo=combo)
    + expand(rules.sam2bamuniq.output.uniqbam, file=samplecond(SAMPLES, config), combo=combo)
) if _hasbam else []
def _bamqc(rulename, **kwargs):
    """QC targets of a BAM consuming rule, empty for non-SAM mappers."""
    if not _hasbam or not rules.has(rulename):
        return []
    return expand(getattr(rules, rulename).output.o1, file=samplecond(SAMPLES, config), combo=combo, **kwargs)
_dedupbams = (
    expand(rules.dedupbam.output.bam, file=samplecond(SAMPLES, config), combo=combo, type=["sorted", "sorted_unique"])
) if _hasbam and rules.has('dedupbam') else []
if rundedup:
    if QC_PAIRED == 'paired':
        if prededup:
            rule multiqc:
                input:  expand(rules.qc_raw.output.o1, rawfile=list(SAMPLES), read=['R1','R2'], combo=combo),
                        expand(rules.qc_trimmed.output.o1, file=samplecond(SAMPLES, config), read=['R1','R2'], combo=combo),
                        expand(rules.qc_dedup.output.o1, file=samplecond(SAMPLES, config), read=['R1','R2'], combo=combo),
                        _bamqc('qc_mapped'),
                        _bamqc('qc_uniquemapped'),
                        _bamqc('qc_dedupmapped'),
                        _bamqc('qc_uniquededup'),
                        _mapbams,
                        _dedupbams,
                        versions = "LOGS/versions.txt"
                output: html = report("QC/Multi/{combo}/{condition}/multiqc_report.html", category="QC")
                log:    "LOGS/{combo}/MULTIQC/multiqc/{condition}_multiqc.log"
                conda: "<REPO>/envs/qc.yaml"
                container: "oras://ghcr.io/jfallmann/monsda:qc"+"-VERSION"
                threads: 1
                params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('MULTI', "")
                shell:  "OUT=$(dirname {output.html}); mkdir -p $OUT; SCAN=LOGS/{wildcards.combo}/{wildcards.condition}; for d in QC/{wildcards.combo}/{wildcards.condition} QC/$(echo {wildcards.combo}|sed 's/rustqc/fastqc/g')/{wildcards.condition}; do case \" $SCAN \" in *\" $d \"*) continue;; esac; if [ -d \"$d\" ]; then SCAN=\"$SCAN $d\"; fi; done; MODS=$(grep -v '^#' {input.versions}|cut -f3|tr ',' '\\n'|grep -vx '-'|sort -u|sed 's/^/-m /'|tr '\\n' ' ');export LC_ALL=C.UTF-8; multiqc -f {params.qpara} $MODS -n multiqc_report.html --cl-config \"data_dir_name: multiqc_data\" -k json -z -o $OUT $SCAN 2>> {log}; cp -f {input.versions} $OUT/"
        else:
            rule multiqc:
                input:  expand(rules.qc_raw.output.o1, rawfile=list(SAMPLES), read=['R1','R2'], combo=combo),
                        expand(rules.qc_trimmed.output.o1, file=samplecond(SAMPLES, config), read=['R1','R2'], combo=combo),                    
                        _bamqc('qc_mapped'),
                        _bamqc('qc_uniquemapped'),
                        _bamqc('qc_dedupmapped'),
                        _bamqc('qc_uniquededup'),
                        _mapbams,
                        _dedupbams,
                        versions = "LOGS/versions.txt"
                output: html = report("QC/Multi/{combo}/{condition}/multiqc_report.html", category="QC")
                log:    "LOGS/{combo}/MULTIQC/multiqc/{condition}_multiqc.log"
                conda: "<REPO>/envs/qc.yaml"
                container: "oras://ghcr.io/jfallmann/monsda:qc"+"-VERSION"
                threads: 1
                params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('MULTI', "")
                shell:  "OUT=$(dirname {output.html}); mkdir -p $OUT; SCAN=LOGS/{wildcards.combo}/{wildcards.condition}; for d in QC/{wildcards.combo}/{wildcards.condition} QC/$(echo {wildcards.combo}|sed 's/rustqc/fastqc/g')/{wildcards.condition}; do case \" $SCAN \" in *\" $d \"*) continue;; esac; if [ -d \"$d\" ]; then SCAN=\"$SCAN $d\"; fi; done; MODS=$(grep -v '^#' {input.versions}|cut -f3|tr ',' '\\n'|grep -vx '-'|sort -u|sed 's/^/-m /'|tr '\\n' ' ');export LC_ALL=C.UTF-8; multiqc -f {params.qpara} $MODS -n multiqc_report.html --cl-config \"data_dir_name: multiqc_data\" -k json -z -o $OUT $SCAN 2>> {log}; cp -f {input.versions} $OUT/"
    else:
        if prededup:
            rule multiqc:
                input:  expand(rules.qc_raw.output.o1, rawfile=list(SAMPLES), combo=combo),
                        expand(rules.qc_trimmed.output.o1, file=samplecond(SAMPLES, config), combo=combo),
                        expand(rules.qc_dedup.output.o1, file=samplecond(SAMPLES, config), combo=combo),
                        _bamqc('qc_mapped'),
                        _bamqc('qc_uniquemapped'),
                        _bamqc('qc_dedupmapped'),
                        _bamqc('qc_uniquededup'),
                        _mapbams,
                        _dedupbams,
                        versions = "LOGS/versions.txt"
                output: html = report("QC/Multi/{combo}/{condition}/multiqc_report.html", category="QC")
                log:    "LOGS/{combo}/MULTIQC/multiqc/{condition}_multiqc.log"
                conda: "<REPO>/envs/qc.yaml"
                container: "oras://ghcr.io/jfallmann/monsda:qc"+"-VERSION"
                threads: 1
                params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('MULTI', "")
                shell:  "OUT=$(dirname {output.html}); mkdir -p $OUT; SCAN=LOGS/{wildcards.combo}/{wildcards.condition}; for d in QC/{wildcards.combo}/{wildcards.condition} QC/$(echo {wildcards.combo}|sed 's/rustqc/fastqc/g')/{wildcards.condition}; do case \" $SCAN \" in *\" $d \"*) continue;; esac; if [ -d \"$d\" ]; then SCAN=\"$SCAN $d\"; fi; done; MODS=$(grep -v '^#' {input.versions}|cut -f3|tr ',' '\\n'|grep -vx '-'|sort -u|sed 's/^/-m /'|tr '\\n' ' ');export LC_ALL=C.UTF-8; multiqc -f {params.qpara} $MODS -n multiqc_report.html --cl-config \"data_dir_name: multiqc_data\" -k json -z -o $OUT $SCAN 2>> {log}; cp -f {input.versions} $OUT/"
        else:
            rule multiqc:
                input:  expand(rules.qc_raw.output.o1, rawfile=list(SAMPLES), combo=combo),
                        expand(rules.qc_trimmed.output.o1, file=samplecond(SAMPLES, config), combo=combo),                 
                        _bamqc('qc_mapped'),
                        _bamqc('qc_uniquemapped'),
                        _bamqc('qc_dedupmapped'),
                        _bamqc('qc_uniquededup'),
                        _mapbams,
                        _dedupbams,
                        versions = "LOGS/versions.txt"
                output: html = report("QC/Multi/{combo}/{condition}/multiqc_report.html", category="QC")
                log:    "LOGS/{combo}/MULTIQC/multiqc/{condition}_multiqc.log"
                conda: "<REPO>/envs/qc.yaml"
                container: "oras://ghcr.io/jfallmann/monsda:qc"+"-VERSION"
                threads: 1
                params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('MULTI', "")
                shell:  "OUT=$(dirname {output.html}); mkdir -p $OUT; SCAN=LOGS/{wildcards.combo}/{wildcards.condition}; for d in QC/{wildcards.combo}/{wildcards.condition} QC/$(echo {wildcards.combo}|sed 's/rustqc/fastqc/g')/{wildcards.condition}; do case \" $SCAN \" in *\" $d \"*) continue;; esac; if [ -d \"$d\" ]; then SCAN=\"$SCAN $d\"; fi; done; MODS=$(grep -v '^#' {input.versions}|cut -f3|tr ',' '\\n'|grep -vx '-'|sort -u|sed 's/^/-m /'|tr '\\n' ' ');export LC_ALL=C.UTF-8; multiqc -f {params.qpara} $MODS -n multiqc_report.html --cl-config \"data_dir_name: multiqc_data\" -k json -z -o $OUT $SCAN 2>> {log}; cp -f {input.versions} $OUT/"
else:
    if QC_PAIRED == 'paired':
        rule multiqc:
            input:  expand(rules.qc_raw.output.o1, rawfile=list(SAMPLES), read=['R1','R2'], combo=combo),
                    expand(rules.qc_trimmed.output.o1, file=samplecond(SAMPLES, config), read=['R1','R2'], combo=combo),
                    _bamqc('qc_mapped'),
                    _bamqc('qc_uniquemapped'),
                    _mapbams,
                    versions = "LOGS/versions.txt"
            output: html = report("QC/Multi/{combo}/{condition}/multiqc_report.html", category="QC")
            log:    "LOGS/{combo}/MULTIQC/multiqc/{condition}_multiqc.log"
            conda: "<REPO>/envs/qc.yaml"
            container: "oras://ghcr.io/jfallmann/monsda:qc"+"-VERSION"
            threads: 1
            params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('MULTI', "")
            shell:  "OUT=$(dirname {output.html}); mkdir -p $OUT; SCAN=LOGS/{wildcards.combo}/{wildcards.condition}; for d in QC/{wildcards.combo}/{wildcards.condition} QC/$(echo {wildcards.combo}|sed 's/rustqc/fastqc/g')/{wildcards.condition}; do case \" $SCAN \" in *\" $d \"*) continue;; esac; if [ -d \"$d\" ]; then SCAN=\"$SCAN $d\"; fi; done; MODS=$(grep -v '^#' {input.versions}|cut -f3|tr ',' '\\n'|grep -vx '-'|sort -u|sed 's/^/-m /'|tr '\\n' ' ');export LC_ALL=C.UTF-8; multiqc -f {params.qpara} $MODS -n multiqc_report.html --cl-config \"data_dir_name: multiqc_data\" -k json -z -o $OUT $SCAN 2>> {log}; cp -f {input.versions} $OUT/"
    else:
        rule multiqc:
            input:  expand(rules.qc_raw.output.o1, rawfile=list(SAMPLES), combo=combo),
                    expand(rules.qc_trimmed.output.o1, file=samplecond(SAMPLES, config), combo=combo),
                    _bamqc('qc_mapped'),
                    _bamqc('qc_uniquemapped'),
                    _mapbams,
                    versions = "LOGS/versions.txt"
            output: html = report("QC/Multi/{combo}/{condition}/multiqc_report.html", category="QC")
            log:    "LOGS/{combo}/MULTIQC/multiqc/{condition}_multiqc.log"
            conda: "<REPO>/envs/qc.yaml"
            container: "oras://ghcr.io/jfallmann/monsda:qc"+"-VERSION"
            threads: 1
            params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('MULTI', "")
            shell:  "OUT=$(dirname {output.html}); mkdir -p $OUT; SCAN=LOGS/{wildcards.combo}/{wildcards.condition}; for d in QC/{wildcards.combo}/{wildcards.condition} QC/$(echo {wildcards.combo}|sed 's/rustqc/fastqc/g')/{wildcards.condition}; do case \" $SCAN \" in *\" $d \"*) continue;; esac; if [ -d \"$d\" ]; then SCAN=\"$SCAN $d\"; fi; done; MODS=$(grep -v '^#' {input.versions}|cut -f3|tr ',' '\\n'|grep -vx '-'|sort -u|sed 's/^/-m /'|tr '\\n' ' ');export LC_ALL=C.UTF-8; multiqc -f {params.qpara} $MODS -n multiqc_report.html --cl-config \"data_dir_name: multiqc_data\" -k json -z -o $OUT $SCAN 2>> {log}; cp -f {input.versions} $OUT/"


## Queue-agnostic fallback resources for all rules.
## These defaults apply when a rule has no explicit resource set.
## They keep local/non-Slurm runs from lacking baseline resource values.
_fallback_rule_resources = {
	"mem_mb": 20000,
	"runtime": 480,
	"nodes": 1,
}
_user_rule_defaults = config.get("DEFAULT_RULE_RESOURCES", {})
if isinstance(_user_rule_defaults, dict):
	_fallback_rule_resources.update(_user_rule_defaults)
def _has_resource(rule_obj, resource_name):
	try:
		return resource_name in rule_obj.resources.keys()
	except Exception:
		return hasattr(rule_obj.resources, resource_name)
def _set_resource(rule_obj, resource_name, value):
	try:
		rule_obj.resources[resource_name] = value
	except Exception:
		setattr(rule_obj.resources, resource_name, value)
for _rule in workflow.rules:
	for _res_name, _res_value in _fallback_rule_resources.items():
		if not _has_resource(_rule, _res_name):
			_set_resource(_rule, _res_name, _res_value)
onsuccess:
    print("Workflow finished, no error")
onerror:
	print("ERROR: "+str(log))


