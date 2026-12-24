#! /usr/bin/env python3

import argparse
import inspect
import logging
import os
import sys
import traceback as tb
from collections import defaultdict

cmd_subfolder = os.path.join(
    os.path.dirname(
        os.path.realpath(os.path.abspath(inspect.getfile(inspect.currentframe())))
    ),
    "../lib",
)
if cmd_subfolder not in sys.path:
    sys.path.insert(0, cmd_subfolder)

from Logger import *

try:
    scriptname = os.path.basename(inspect.stack()[-1].filename).replace(".py", "")
    log = logging.getLogger(scriptname)

    lvl = log.level if log.level else "INFO"
    for handler in log.handlers[:]:
        handler.close()
        log.removeHandler(handler)

    try:
        handler = logging.FileHandler("LOGS/MONSDA.log", mode="a")
        handler.setFormatter(
            logging.Formatter(
                fmt="%(asctime)s %(levelname)-8s %(name)-12s %(message)s",
                datefmt="%m-%d %H:%M",
            )
        )
        log.addHandler(handler)
    except:  # This is not working for nextflow so we just log to a dummy log file and nextflow takes care of the rest
        handler = logging.FileHandler("log", mode="a")
        handler.setFormatter(
            logging.Formatter(
                fmt="%(asctime)s %(levelname)-8s %(name)-12s %(message)s",
                datefmt="%m-%d %H:%M",
            )
        )
        log.addHandler(handler)

    handler = logging.StreamHandler()
    handler.setFormatter(
        logging.Formatter(
            fmt="%(asctime)s %(levelname)-8s %(name)-12s %(message)s",
            datefmt="%m-%d %H:%M",
        )
    )
    log.addHandler(handler)
    log.setLevel(lvl)

except Exception:
    exc_type, exc_value, exc_tb = sys.exc_info()
    tbe = tb.TracebackException(
        exc_type,
        exc_value,
        exc_tb,
    )
    print("".join(tbe.format()), file=sys.stderr)


def parseargs():
    parser = argparse.ArgumentParser(
        description="Create Rmd snippets for Summary from downstream analyses results"
    )
    parser.add_argument(
        "--files",
        dest="files",
        required=True,
        type=str,
        nargs="*",
        help="Names of input files",
    )
    parser.add_argument(
        "--output", dest="output", required=True, type=str, help="output Rmd File"
    )
    parser.add_argument(
        "--env", dest="env", required=True, type=str, help="used conda environment"
    )
    parser.add_argument("--loglevel", default="INFO", help="Log verbosity")

    if len(sys.argv) == 1:
        parser.print_help(sys.stderr)
        sys.exit(1)

    return parser.parse_args()


# Class
class NestedDefaultDict(defaultdict):
    def __init__(self, *args, **kwargs):
        super(NestedDefaultDict, self).__init__(NestedDefaultDict, *args, **kwargs)


def makeoutdir(outdir):
    if not os.path.isabs(outdir):
        outdir = os.path.abspath(outdir)
    if not os.path.exists(outdir):
        os.makedirs(outdir)
    return outdir


def pretty(d, indent=0):
    for key, value in d.items():
        log.debug("\t" * indent + str(key))
        if isinstance(value, dict):
            pretty(value, indent + 1)
        else:
            log.debug("\t" * (indent + 1) + str(value))


# Analyses
compile = {
    "DE": "Differential Gene Expression",
    "DEU": "Differential Exon Usage",
    "DAS": "Differential Alternative Splicing",
    "DTU": "Differential Transcript Usage",
}


def check_workflow(files):
    logid = scriptname + ".check_workflow: "
    files = [os.path.basename(file) for file in files]
    works = set()
    for file in files:
        log.debug(logid + str(file))
        w = file.split("_")[0].replace("[", "").replace("]", "")
        if w not in ["Sig", "SigDOWN", "SigUP"]:
            works.add(w)
    log.debug(logid + str(works))
    if len(works) > 1:
        log.error(
            logid
            + "several Workflows found: > "
            + str(works)
            + " < check for wrong file naming."
        )
        sys.exit(1)
    try:
        compile[list(works)[0]]
    except:
        log.error(logid + "workflow > " + str(works) + " < not found")
        sys.exit(1)
    log.debug(logid + "workflow found: " + str(works))
    return list(works)[0]


def create_file_tree(files):
    logid = scriptname + ".create_file_tree: "
    tree = NestedDefaultDict()
    files = [
        file
        for file in files
        if not any(x in file for x in ["noshrink", "AllConditions", "DataSet"])
        and any(x in file for x in ["results", "figure_"])
    ]
    # The tables of the significant features carry the name of the full table
    # behind a prefix. The full table is the one to show, then the table of all
    # significant features; whichever file comes last must not decide.
    held = dict()
    for file in files:
        setting = os.path.basename(file).split(".", 1)[0]
        rank = 0
        for prefix, level in (("SigUP_", 2), ("SigDOWN_", 2), ("Sig_", 1)):
            if setting.startswith(prefix):
                rank = level
        setting = (
            setting.replace("Sig_", "").replace("SigUP_", "").replace("SigDOWN_", "")
        )
        if "SESSION" in file:
            WF, TOOL, COMBI, NAME = setting.split("_")
            tree[WF][TOOL][COMBI]["DataSet"][NAME] = file
            continue
        parts = setting.split("_")
        # WF_TOOL_COMBI_<COMPARISON>_<table|figure>_<NAME>; the comparison
        # may itself contain underscores (e.g. KO_vs_WT)
        kind = [i for i, x in enumerate(parts) if i >= 4 and x in ("table", "figure")]
        if len(parts) < 6 or not kind:
            log.debug(logid + "SKIPPING FILE: " + str(file))
            continue
        i = kind[0]
        WF, TOOL, COMBI = parts[:3]
        COMP, RES, NAME = "_".join(parts[3:i]), parts[i], "_".join(parts[i + 1 :])
        if not NAME or "_" in NAME:  # derived/auxiliary files (e.g. *_norm) are skipped
            log.debug(logid + "SKIPPING FILE: " + str(file))
            continue
        key = (WF, TOOL, COMBI, COMP, RES, NAME)
        if held.get(key, rank) < rank:
            log.debug(logid + "NOT REPLACING THE TABLE SHOWN WITH: " + str(file))
            continue
        held[key] = rank
        tree[WF][TOOL][COMBI][COMP][RES][NAME] = file
    log.debug(logid + "FILE-TREE: " + str(pretty(tree)))
    return tree


# DE without replicates: the file EDGER.R and EDGER_no_rep.R write next to the
# result tables of a comparison that was tested with a fixed BCV. Its name is
# that of the tables, with this ending behind "_table_" (_lib.R,
# fixed_bcv_marker_path).
FIXED_BCV_MARKER = "WARNING_no_replicates_pvalues_not_valid.txt"

# the statement of the scripts on such a test (_lib.R, FIXED_BCV_STATEMENT)
FIXED_BCV_STATEMENT = (
    "The dispersion is assumed and not estimated from the data, so the p-values "
    "and the FDR are not valid statistics: they depend on the BCV that was chosen. "
    "Use them for ranking and exploration only, a real test needs replicates."
)


def find_fixed_bcv_markers(files):
    """The marker files of the comparisons that were tested with a fixed BCV, by
    (workflow, tool, combination, comparison) as in the file tree.

    A marker counts if it is one of the files (the Nextflow process of DE on
    genes hands it on with the tables) or if it lies next to a table that is
    one of them: the rule of Snakemake does not declare it, the script writes
    it into the directory of its tables. Nextflow with DE on consensus peaks
    names the tables where they are published, the marker is found there once
    it is published.
    """
    logid = scriptname + ".find_fixed_bcv_markers: "
    markers = dict()
    for file in files:
        head, found, _ = os.path.basename(file).partition("_table_")
        if not found:
            continue
        for prefix in ("SigUP_", "SigDOWN_", "Sig_"):
            if head.startswith(prefix):
                head = head[len(prefix) :]
        marker = os.path.join(
            os.path.dirname(file), head + "_table_" + FIXED_BCV_MARKER
        )
        parts = head.split("_")
        if len(parts) < 4 or not (marker == file or os.path.isfile(marker)):
            continue
        key = (parts[0], parts[1], parts[2], "_".join(parts[3:]))
        if key not in markers:
            log.debug(logid + "FIXED BCV: " + str(marker))
            markers[key] = marker
    return markers


def fixed_bcv_note(marker):
    """What the summary shows above the figures and tables of a comparison
    that was tested with a fixed BCV. A box of its own, so that nobody reads
    the tables below it as those of a test with replicates."""
    return (
        '<div style="border: 2px solid #b22222; background-color: #fdf0ef; '
        'padding: 0.5em 1em; margin: 1em 0;">\n\n'
        "**WARNING: DE without replicates, the p-values and the FDR of this "
        "comparison are NOT valid statistics.**\n\n"
        "This comparison was tested with a fixed BCV. "
        + FIXED_BCV_STATEMENT
        + " This holds for the tables and the volcano plot shown here and for "
        "the tables of the significant features. The comparison, its samples "
        "and the BCV are named in the file\n\n"
        f"```\n{marker}\n```\n\n"
        "</div>\n\n"
    )


def integrate_table(file):
    chunk = f"""
```{{r, table:{file}, include = TRUE, echo = FALSE, message = TRUE, warning = FALSE}}
library(DT)
#table <- read.table(gzfile(paste(params$root,'{file}',sep='/')), header = TRUE)
table <- read.table(gzfile('{file}'), header = TRUE)
DT::datatable(table)
```

"""
    return chunk


def integrate_figures(files, islist=False):
    listlines = list()
    img = list()
    listlines.append(
        f"```{{r, echo=FALSE, out.width='{100/len(files)}%', out.height='{100/len(files)}%',fig.cap='',fig.show='hold',fig.align='center'}}"
    )
    counter = 1
    for file in files:
        f = file.replace("\n", "")
        if islist == True:
            listlines.append(f"fig.{counter} <- paste(params$root,'{f}', sep='/')")
        else:
            listlines.append(f"fig.{counter} <- '{f}'")
        img.append(f"path.expand(fig.{counter})")
        counter += 1
    listlines.append(f"knitr::include_graphics(c({','.join(img)}), rel_path=FALSE)")
    listlines.append("```\n\n")
    listlines.append("\n***\n")
    return "\n".join(listlines)


def integrate_list(file):
    listlines = list()
    elements = NestedDefaultDict()
    with open(file, "r") as listfile:
        for line in listfile:
            if "geneID" in line:
                continue
            id = line.split("\t")[0]
            name = line.split("\t")[1]
            file = line.split("\t")[2]
            elements[id][name][file]
    for id in elements.keys():
        listlines.append(f"**{id} : {list(elements[id].keys())[0]}** \n")
        for name in elements[id].keys():
            listlines.append(integrate_figures(list(elements[id][name]), islist=True))
    return "\n".join(listlines)


def create_Rmd(files, output, env):
    logid = scriptname + ".create_Rmd: "
    outdir = os.path.dirname(output)
    makeoutdir(outdir)
    log.debug(f"{logid} FILES: {files}")
    workflow = check_workflow(files)
    tree = create_file_tree(files)
    markers = find_fixed_bcv_markers(files)
    lines = list()

    # Add title
    lines.append(f"# {compile[workflow]} {{.tabset}} \n\n")

    # The snippet of an analysis set is <env>-<set>.Rmd (its results lie below
    # <tool>-<set>): the set is named next to the tool, so that the summary has one
    # tab per set. The result files themselves do not carry the set.
    snippet = os.path.basename(output)
    snippet = snippet[:-4] if snippet.endswith(".Rmd") else snippet
    aset = snippet[len(env) + 1 :] if snippet.startswith(env + "-") else ""

    # Create file structure
    for tool in tree[workflow].keys():
        lines.append(f"## {tool}{' ' + aset if aset else ''}  {{.tabset}} \n\n")

        for combi in tree[workflow][tool].keys():
            lines.append(f"### {combi}  {{.tabset}} \n\n")

            for comparison in tree[workflow][tool][combi].keys():
                lines.append(f"#### {comparison}  {{.tabset}} \n\n")

                # tested with a fixed BCV: said before anything of it is shown
                marker = markers.get((workflow, tool, combi, comparison))
                if marker:
                    lines.append(fixed_bcv_note(marker))

                if "figure" in tree[workflow][tool][combi][comparison].keys():
                    lines.append("##### FIGURES  {.tabset} \n\n")
                    lines.append("###### OVERVIEW \n\n")
                    for name in tree[workflow][tool][combi][comparison][
                        "figure"
                    ].keys():
                        lines.append("\n<br />\n")
                        lines.append(f"\n**{name}** \n")
                        lines.append(
                            f"\n```\n{tree[workflow][tool][combi][comparison]['figure'][name]}\n```\n"
                        )
                        lines.append(
                            integrate_figures(
                                [
                                    tree[workflow][tool][combi][comparison]["figure"][
                                        name
                                    ]
                                ]
                            )
                        )

                if "list" in tree[workflow][tool][combi][comparison].keys():
                    for name in tree[workflow][tool][combi][comparison]["list"].keys():
                        lines.append(f"\n##### {name} \n")
                        lines.append("\n<br />\n")
                        lines.append(
                            integrate_list(
                                tree[workflow][tool][combi][comparison]["list"][name]
                            )
                        )

                if "table" in tree[workflow][tool][combi][comparison].keys():
                    lines.append("##### TABLES  \n")
                    for name in tree[workflow][tool][combi][comparison]["table"].keys():
                        lines.append("\n<br />\n")
                        lines.append(f"\n**{name}**  \n")
                        # lines.append(integrate_table(tree[workflow][tool][combi][comparison]["table"][name]["tsv.gz"]))
                        lines.append(
                            f"\n```\n{tree[workflow][tool][combi][comparison]['table'][name]}\n```\n"
                        )

                if "SESSION" in tree[workflow][tool][combi][comparison].keys():
                    lines.append("##### R-SESSION  {.tabset} \n\n")
                    lines.append("\n<br />\n")
                    lines.append(
                        f"To access the {tool} R-session, follow these steps\n\n"
                    )
                    lines.append(
                        "1) Create the corresponding conda environment and activate it:  \n"
                    )
                    lines.append(f"```\nconda env create -f {env}.yaml\n```  \n")
                    lines.append("2) Start R and load the workspace:  \n")
                    lines.append(
                        f"```\nload('{tree[workflow][tool][combi][comparison]['SESSION']}')\n```\n"
                    )

    log.debug(logid + "lines: " + str(lines))

    if os.path.exists(output):
        os.rename(output, output + ".bak")
    with open(output, "a") as writefile:
        for line in lines:
            writefile.write(line)
        writefile.write("\n\n")


####################
####    MAIN    ####
####################

if __name__ == "__main__":
    logid = scriptname + ".main: "
    try:
        args = parseargs()
        if args.loglevel:
            log.setLevel(args.loglevel)

        log.debug(logid + str(log.handlers))

        create_Rmd(args.files, args.output, args.env)

    except Exception:
        exc_type, exc_value, exc_tb = sys.exc_info()
        tbe = tb.TracebackException(
            exc_type,
            exc_value,
            exc_tb,
        )
        log.error(logid + "".join(tbe.format()))


# RmdCreator.py ends here
