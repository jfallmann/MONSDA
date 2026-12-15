#!/usr/bin/env python3
"""dap_summary.py - one table over all arms of a DAP run: features tested,
significant, up and down per contrast. "ANY" counts a feature once if any
contrast passed, the per contrast rows are the ones to read biologically.

    dap_summary.py --outdir DAP/limma/ID/COND --arms proteome,phospho --out DAP_summary.tsv
"""

import argparse
import csv
import gzip
import os
import sys

csv.field_size_limit(sys.maxsize)


def _true(x):
    return str(x).strip().upper() == "TRUE"


def summarise(path, arm):
    with gzip.open(path, "rt", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    cols = rows[0].keys() if rows else []
    contrasts = [c[: -len("_significant")] for c in cols if c.endswith("_significant")]
    out = [[arm, "ANY", len(rows), sum(_true(r["significant"]) for r in rows), "", ""]]
    for cn in contrasts:
        sig = [r for r in rows if _true(r[cn + "_significant"])]

        def lfc(r):
            try:
                return float(r[cn + "_log2FC"])
            except (TypeError, ValueError):
                return 0.0

        out.append(
            [arm, cn, len(rows), len(sig), sum(lfc(r) > 0 for r in sig), sum(lfc(r) < 0 for r in sig)]
        )
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--arms", required=True, help="comma separated")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    lines = []
    for arm in [a for a in args.arms.split(",") if a]:
        path = os.path.join(args.outdir, "Tables", f"DAP_{arm}_results.tsv.gz")
        lines.extend(summarise(path, arm))
    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["arm", "contrast", "n_features", "n_significant", "n_up", "n_down"])
        w.writerows(lines)
    for line in lines:
        if line[1] == "ANY":
            print(f"{line[0]}: {line[3]} of {line[2]} significant in any contrast", file=sys.stderr)


if __name__ == "__main__":
    main()
