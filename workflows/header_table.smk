## Header for table based steps (e.g. DAP). Same setup as header.smk, but
## without any FASTQ sample parsing: these steps read quantified tables.
import glob
import os
import sys
import inspect
import json
import logging
import traceback as tb

cmd_subfolder = [os.path.join(os.path.dirname(os.path.realpath(os.path.abspath(inspect.getfile( inspect.currentframe() )) )),"../MONSDA/MONSDA"), os.path.join(os.path.dirname(os.path.realpath(os.path.abspath(inspect.getfile( inspect.currentframe() )) )),"MONSDA/MONSDA"), os.path.join(os.path.dirname(os.path.realpath(os.path.abspath(inspect.getfile( inspect.currentframe() )) )),"../MONSDA"), os.path.join(os.path.dirname(os.path.realpath(os.path.abspath(inspect.getfile( inspect.currentframe() )) )),"MONSDA")]
for x in cmd_subfolder:
    if x not in sys.path:
        sys.path.insert(0, x)

from MONSDA.Logger import makelogdir, setup_logger
from MONSDA.Utils import makeoutdir

loglevel="INFO"

try:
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
    log.setLevel(loglevel)
except Exception as err:
    log = setup_logger(name='MONSDA.header_table', log_file='LOGS/MONSDA.log', logformat='%(asctime)s %(levelname)-8s %(name)-12s %(message)s', datefmt='%m-%d %H:%M', level=loglevel, filemode='a')
    log.error(''.join(tb.format_exception(*sys.exc_info())))

logid = 'header_table.smk: '

## see header.smk: inside containers only /bin/bash is guaranteed to exist
try:
    from snakemake.shell import shell as _smkshell
    _shexe = os.environ.get('MONSDA_SHELL_EXECUTABLE', '/bin/bash')
    if _shexe and _shexe.lower() != 'default':
        _smkshell.executable(_shexe)
except Exception as err:
    print('header_table.smk: could not set shell executable: '+str(err), file=sys.stderr)

makeoutdir("TMP")

BINS = config.get("BINS")
MAXTHREAD = int(config["MAXTHREADS"])
