#! /usr/bin/env python3
"""Puts the snippets of the analyses (RmdCreator.py) behind the header of the summary report.

The summary workflow calls it when it runs, with the snippets that are there at that moment. A
snippet starts with the headings of its step ("# ...") and its tool ("## ..."). Each of them is in
the report once, with the combinations of the tool below it. The order is that of the names of the
snippets (tool and analysis set), then that in which they are given (the combinations): the tabs
are the same for every run of a config.
"""

import argparse
import os
import re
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
            found = re.fullmatch(r"(# .+)\n+(## .+)\n((?s:.*))", lines.read())
        if not found:
            sys.exit(f"ERROR: {snippet} does not start with the headings of its step and its tool")
        step, tool, body = found.groups()
        steps.setdefault(step, dict()).setdefault(tool, []).append(body)
    with open(HEADER) as header, open(args.output, "w") as report:
        report.write(header.read())
        for step, tools in steps.items():
            report.write(f"\n\n{step}\n")
            for tool, bodies in tools.items():
                report.write("\n" + "\n".join([tool, *bodies]))


if __name__ == "__main__":
    main()
