#! /usr/bin/env python3
"""Puts the snippets of the analyses (RmdCreator.py) behind the header of the summary report.

The summary workflow calls it when it runs, with the snippets that are there at that moment. A
snippet starts with the heading of its step ("# ..."). The snippets of one step stand below one
such heading, sorted by the name of the snippet (tool and analysis set), for the same name in the
order given (the combinations): the tabs are the same for every run of a config.
"""

import argparse
import os
import sys

HEADER = os.path.join(os.path.dirname(os.path.realpath(__file__)), "SUMMARY", "header_summary.Rmd")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--snippets", nargs="*", required=True, help="Rmd snippets of the analyses")
    parser.add_argument("--output", required=True, help="Rmd file of the report")
    args = parser.parse_args()
    if not args.snippets:
        print("WARNING: no analysis has written a snippet, the summary report is empty", file=sys.stderr)

    steps = dict()
    for snippet in sorted(args.snippets, key=os.path.basename):
        print(f"snippet: {snippet}", file=sys.stderr)
        with open(snippet) as lines:
            heading, body = lines.read().split("\n", 1)
        if not heading.startswith("# "):
            sys.exit(f"ERROR: {snippet} does not start with the heading of its step")
        steps.setdefault(heading, []).append(body)
    with open(HEADER) as header, open(args.output, "w") as report:
        report.write(header.read())
        for heading, bodies in steps.items():
            report.write("\n\n" + "\n".join([heading, *bodies]) + "\n")


if __name__ == "__main__":
    main()
