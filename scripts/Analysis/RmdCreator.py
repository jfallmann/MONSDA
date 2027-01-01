#! /usr/bin/env python3

import argparse
import inspect
import json
import logging
import os
import re
import sys
import traceback as tb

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
        "--dir",
        required=True,
        type=str,
        help="Directory of the analysis below the run directory, e.g. DE/<combo>: the snippet names the files there, in Figures and Tables",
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


# Analyses
STEPS = {
    "DE": "Differential Gene Expression",
    "DEU": "Differential Exon Usage",
    "DAS": "Differential Alternative Splicing",
    "DTU": "Differential Transcript Usage",
}

# <step>_<tool>_<combination>_<group>_<kind>_<name>.<ending>, with a prefix for the tables of
# the significant features. The group is DataSet (all samples), a comparison,
# <comparison>_DataSet (the samples of a comparison) or <comparison>_<feature>.
RESULT = re.compile(
    r"(?:(?P<sig>Sig|SigUP|SigDOWN)_)?(?P<step>DE|DEU|DAS|DTU)_(?P<tool>[^_]+)_(?P<combi>[^_]*)"
    r"_(?P<group>.+)_(?P<kind>table|figure|list)_(?P<name>[^.]+)\..+"
)
# The names of the figures of single features. Their group (<comparison>_<feature>) can be the
# name of another comparison (KO-vs-WT_2), so they are only taken from the list of their own.
FEATURE_FIGURE = re.compile("transcripts|(plotProportions|lineplot|ribbonplot)(_.*)?")
SESSION = re.compile(r"(?P<step>DE|DEU|DAS|DTU)_(?P<tool>[^_]+)_(?P<combi>[^_]*)_SESSION\.gz")

# what a Sig table is, in the order in which they follow the full table
SIGNIFICANT = {
    "Sig": " (significant)",
    "SigUP": " (significant, up)",
    "SigDOWN": " (significant, down)",
}

# features of a list whose figures are shown, those of the others are named: a list has up to
# 100 features per comparison, and the figures are part of the report
FEATURES_SHOWN = 10

# DE without replicates: the file EDGER.R and EDGER_no_rep.R write next to the
# result tables of a comparison that was tested with a fixed BCV. Its name is
# that of the tables, with this ending behind "_table_" (_lib.R,
# fixed_bcv_marker_path).
FIXED_BCV_MARKER = "WARNING_no_replicates_pvalues_not_valid"

# the statement of the scripts on such a test (_lib.R, FIXED_BCV_STATEMENT)
FIXED_BCV_STATEMENT = (
    "The dispersion is assumed and not estimated from the data, so the p-values "
    "and the FDR are not valid statistics: they depend on the BCV that was chosen. "
    "Use them for ranking and exploration only, a real test needs replicates."
)


def literal(text):
    """Text for a heading or a title that markdown shows as it is: what has a meaning there is an
    HTML entity. A single dot or dash and an underscore inside a word have none."""
    special = r"[^\w\s.,:+-]|[.-]{2,}|(?<![^\W_])_|_(?![^\W_])"
    return re.sub(special, lambda x: "".join(f"&#{ord(c)};" for c in x[0]), text)


def comparison_of(result):
    """The tab of a result: its comparison, DataSet for a result on all samples."""
    return re.sub("_DataSet$", "", result["group"])


def collect_results(files):
    """The results of an analysis, file name -> parts of the name (RESULT), and its session.

    The files of the analysis that lie next to those given belong to it as well: a rule of
    Snakemake names only a part of what the script writes. They count if they are results of
    a comparison that is given, the directory can hold those of an earlier config.
    """
    logid = scriptname + ".collect_results: "
    results, sessions = dict(), dict()
    for file in files:
        name = os.path.basename(file)
        found, session = RESULT.fullmatch(name), SESSION.fullmatch(name)
        if found:
            results[name] = dict(found.groupdict(), path=file)
        elif session:
            sessions[name] = session.groupdict()
        else:
            log.warning(f"{logid}no result of an analysis: {file}")
    given = {(x["step"], x["tool"], x["combi"], comparison_of(x)) for x in results.values()}
    for directory in {os.path.dirname(file) or "." for file in files}:
        for name in os.listdir(directory) if os.path.isdir(directory) else []:
            found = RESULT.fullmatch(name)
            if not found or name in results:
                continue
            if (found["step"], found["tool"], found["combi"], comparison_of(found)) in given:
                results[name] = dict(found.groupdict(), path=os.path.join(directory, name))
    log.debug(f"{logid}{sorted(results)} {sorted(sessions)}")
    return results, sessions


def read_list(file):
    """The features of a list with their figures: title -> file names. The script writes the
    columns ID, name and figure, or an empty file without a significant feature."""
    features = dict()
    with open(file, "r") as listfile:
        for line in listfile.read().splitlines()[1:]:
            ident, name, figure = line.split("\t")[:3]
            features.setdefault(f"{literal(ident)} : {literal(name)}", []).append(os.path.basename(figure))
    return features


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
        "</div>\n"
    )


def named(title, paths, note=""):
    """A result by its title and the paths of its files."""
    return f"\n**{title}**{note}\n\n" + "```\n" + "\n".join(paths) + "\n```\n"


def shown(path):
    """The chunk that shows a figure, show_figure is in the header of the report. The summary
    workflows of both engines read the path from this line: the figures are their input."""
    height = ", out.height='600px'" if path.endswith(".pdf") else ""
    return (
        f"\n```{{r, echo=FALSE, out.width='100%'{height}, fig.align='center'}}\n"
        f"show_figure({json.dumps(path, ensure_ascii=False)})\n"
        "```\n\n***\n"
    )


def figure_section(results, published):
    """Figures of a comparison or of the data set, and a tab per list of features"""
    lists = {x["name"]: (file, read_list(x["path"])) for file, x in sorted(results.items()) if x["kind"] == "list"}
    figures = dict()
    for file, result in sorted(results.items(), key=lambda x: (x[1]["name"].lower(), x[0])):
        if result["kind"] == "figure":
            figures.setdefault((result["name"], file.rsplit(".", 1)[0]), []).append(published(file))
    lines = list()
    if figures:
        lines.append("\n###### OVERVIEW\n")
    for (name, _stem), paths in figures.items():
        # one figure in two formats: a browser shows the PNG like the other figures
        png = [x for x in paths if x.endswith(".png")]
        lines += [named(name, paths), shown((png or paths)[0])]
    for name, (file, features) in lists.items():
        lines += [f"\n###### {name}\n", named("list of the features", [published(file)])]
        if not features:
            lines.append("\nThere is no figure of a single feature.\n")
        elif len(features) > FEATURES_SHOWN:
            lines.append(f"\nThe first {FEATURES_SHOWN} of {len(features)} features are shown, the others are named.\n")
        for i, (title, files) in enumerate(features.items()):
            lines.append(named(title, [published(x) for x in files]))
            if i < FEATURES_SHOWN:
                lines += [shown(published(x)) for x in files]
    return ["\n##### FIGURES {.tabset}\n"] + lines if lines else []


def table_section(results, published):
    """Tables of a comparison or of the data set, the full results first. A table of the
    significant features has the name of the full table, the prefix says what it is."""
    order = ["", *SIGNIFICANT]
    tables = [(x["name"], x["sig"] or "", file) for file, x in results.items() if x["kind"] == "table"]
    tables.sort(key=lambda x: (not x[0].startswith("results"), x[0].lower(), order.index(x[1]), x[2]))
    lines = [named(f"{sig} {name}".strip(), [published(file)], SIGNIFICANT.get(sig, "")) for name, sig, file in tables]
    return ["\n##### TABLES\n"] + lines if lines else []


def session_section(tool, file, env):
    """How to open the session the script saved"""
    if tool == "SPIT":
        return f"\nThe tables of all comparisons as Python objects, in the run directory:\n\n```\nimport gzip, pickle\npickle.load(gzip.open('{file}'))\n```\n"
    return (
        f"\nTo access the {tool} R-session, follow these steps\n\n"
        "1) Create the conda environment of the analysis and activate it:\n\n"
        f"```\nconda env create -n {env} -f {env}.yaml\nconda activate {env}\n```\n\n"
        "2) Start R in the run directory and load the workspace:\n\n"
        f"```\nload('{file}')\n```\n"
    )


def create_Rmd(files, directory, output, env):
    logid = scriptname + ".create_Rmd: "
    results, sessions = collect_results(files)
    steps = {x["step"] for x in [*results.values(), *sessions.values()]}
    if len(steps) != 1:
        sys.exit(f"{logid}the files are not the results of one analysis, steps found: {sorted(steps)}")
    step = steps.pop()

    def published(file):
        kind = results[file]["kind"] if file in results else "figure"
        return os.path.join(directory, "Tables" if kind == "table" else "Figures", file)

    # The snippet of an analysis set is <env>-<set>.Rmd (its results lie below
    # <tool>-<set>): the set is named next to the tool, so that the summary has one
    # tab per set. The result files themselves do not carry the set.
    snippet = os.path.basename(directory)
    aset = snippet[len(env) + 1 :] if snippet.startswith(env + "-") else ""

    lines = [f"# {STEPS[step]} {{.tabset}}\n"]
    analyses = {(x["tool"], x["combi"]) for x in [*results.values(), *sessions.values()]}
    for tool, combi in sorted(analyses):
        # DTU quantifies the reads itself, without MAPPING the combination is empty
        lines.append(f"\n## {tool}{' ' + aset if aset else ''} {{.tabset}}\n\n### {combi or 'no MAPPING'} {{.tabset}}\n")
        own = {file: x for file, x in results.items() if (x["tool"], x["combi"]) == (tool, combi)}
        tabs = dict()
        for file, x in own.items():
            if not (x["kind"] == "figure" and FEATURE_FIGURE.fullmatch(x["name"])):
                tabs.setdefault(comparison_of(x), dict())[file] = x
        for comparison, part in sorted(tabs.items(), key=lambda x: (x[0] == "DataSet", x[0])):
            lines.append(f"\n#### {literal(comparison)} {{.tabset}}\n")
            # tested with a fixed BCV: said before anything of it is shown
            for marker in [x for x in part if part[x]["name"] == FIXED_BCV_MARKER]:
                lines.append("\n" + fixed_bcv_note(published(marker)))
                del part[marker]
            lines += figure_section(part, published) + table_section(part, published)
        for file, x in sessions.items():
            if (x["tool"], x["combi"]) == (tool, combi):
                lines += ["\n#### SESSION\n", session_section(tool, os.path.join(directory, file), env)]

    os.makedirs(os.path.dirname(os.path.abspath(output)), exist_ok=True)
    with open(output, "w") as writefile:
        writefile.write("".join(lines) + "\n")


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

        create_Rmd(args.files, args.dir, args.output, args.env)

    except Exception:
        exc_type, exc_value, exc_tb = sys.exc_info()
        tbe = tb.TracebackException(
            exc_type,
            exc_value,
            exc_tb,
        )
        log.error(logid + "".join(tbe.format()))
        sys.exit(1)


# RmdCreator.py ends here
