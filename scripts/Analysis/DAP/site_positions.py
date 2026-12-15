#!/usr/bin/env python3
"""
site_positions.py - map PTM sites from peptide coordinates to protein
coordinates by locating each peptide in the searched (target) FASTA.

Why this exists
---------------
Proteome Discoverer peptide exports carry no "start in protein" column, their
positional fields (Modifications, ptmRS.Best.Site.Probabilities) are peptide
relative. So a site cannot be named in protein coordinates and two peptides
covering the same residue cannot be recognised as the same site. This script
recovers the offset by finding the peptide in the protein sequence of the
database that was searched.

Source of truth for sites is the Modifications column, e.g.
"N-Term(TMTpro); S3(Phospho); K7(TMTpro)", not lower case letters in a
peptide stub, which can silently miss sites.

Stdlib only. Output: one row per (peptide, accession, site).

Usage (MONSDA DAP, everything taken from the staged config of one arm):
  site_positions.py --config config.json --arm phospho --out sites.tsv --report report.txt

Stand-alone:
  site_positions.py --fasta targets.fasta --peptides peptideResult.txt --out sites.tsv \
      [--annotation annotation.tsv] [--mod-name Phospho] [--allow-il] [--report report.txt]
"""

import argparse
import collections
import csv
import gzip
import json
import re
import sys

csv.field_size_limit(sys.maxsize)


def _open(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace", newline="")
    return open(path, "r", encoding="utf-8", errors="replace", newline="")


def read_fasta(path):
    seqs, acc, buf = {}, None, []
    with _open(path) as fh:
        for line in fh:
            line = line.rstrip("\n\r")
            if line.startswith(">"):
                if acc is not None:
                    seqs[acc] = "".join(buf).upper()
                acc = line[1:].split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if acc is not None:
        seqs[acc] = "".join(buf).upper()
    return seqs


def find_all(hay, needle):
    out, i = [], hay.find(needle)
    while i != -1:
        out.append(i)
        i = hay.find(needle, i + 1)
    return out


def parse_args(argv=None):
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--config", help="staged MONSDA DAP config.json")
    ap.add_argument("--arm", help="arm of --config to process")
    ap.add_argument("--fasta", help="target (decoy-free) FASTA that was searched")
    ap.add_argument("--peptides", help="peptide result TSV")
    ap.add_argument("--out", required=True)
    ap.add_argument("--annotation", help="optional accession->gene table (adds gene-level site ids)")
    ap.add_argument("--report", help="write a summary here as well as to stderr")
    ap.add_argument("--mod-name", default=None, help="modification as spelled in the Modifications column (default: Phospho)")
    ap.add_argument("--allow-il", action="store_true", default=None, help="retry unmatched peptides with I and L treated as equivalent")
    ap.add_argument("--accession-col", default=None)
    ap.add_argument("--seq-col", default=None)
    ap.add_argument("--mod-col", default=None)
    ap.add_argument("--ptmrs-col", default=None)
    ap.add_argument("--id-col", default=None)
    args = ap.parse_args(argv)

    defaults = {
        "mod_name": "Phospho",
        "allow_il": False,
        "accession_col": "Master.Protein.Accessions",
        "seq_col": "Annotated.Sequence",
        "mod_col": "Modifications",
        "ptmrs_col": "ptmRS.Best.Site.Probabilities",
        "id_col": "pepG",
    }
    if args.config:
        if not args.arm:
            ap.error("--config needs --arm")
        with open(args.config) as fh:
            conf = json.load(fh)
        arm = conf["arms"][args.arm]
        sites = arm["sites"]
        fromconf = {
            "fasta": sites["fasta"],
            "peptides": arm["table"],
            "annotation": conf.get("annotation"),
            "mod_name": sites.get("mod_name"),
            "allow_il": sites.get("allow_il"),
            "accession_col": sites.get("accession_col") or arm.get("accession_col"),
            "seq_col": sites.get("seq_col"),
            "mod_col": sites.get("mod_col"),
            "ptmrs_col": sites.get("ptmrs_col"),
            "id_col": arm.get("peptide_id_col"),
        }
        for k, v in fromconf.items():
            if getattr(args, k) is None and v is not None:
                setattr(args, k, v)
    for k, v in defaults.items():
        if getattr(args, k) is None:
            setattr(args, k, v)
    if not args.fasta or not args.peptides:
        ap.error("--fasta and --peptides (or --config/--arm) are required")
    return args


def main(argv=None):
    args = parse_args(argv)

    log = []

    def say(msg):
        log.append(msg)
        print(msg, file=sys.stderr)

    seqs = read_fasta(args.fasta)
    say(f"FASTA: {len(seqs)} sequences from {args.fasta}")

    ann = {}
    if args.annotation:
        with _open(args.annotation) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                ann[r["accession"]] = r
        say(f"annotation: {len(ann)} accessions")

    mod_re = re.compile(r"\b([A-Z])(\d+)\(" + re.escape(args.mod_name) + r"\)")
    ptmrs_re = re.compile(r"\b([A-Z])(\d+)\(" + re.escape(args.mod_name) + r"\):\s*([0-9.]+)")
    flank_re = re.compile(r"^\[[^\]]*\]\.|\.\[[^\]]*\]$")

    il = str.maketrans({"I": "L"})
    seqs_il = None

    rows_out = []
    stat = collections.Counter()
    unmatched_examples = []

    with _open(args.peptides) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for col in (args.accession_col, args.seq_col, args.mod_col, args.id_col):
            if col not in reader.fieldnames:
                sys.exit(f"ERROR: column '{col}' not in {args.peptides}")
        for r in reader:
            stat["peptide_rows"] += 1
            mods = r.get(args.mod_col) or ""
            sites = mod_re.findall(mods)
            if not sites:
                stat["rows_without_the_modification"] += 1
                continue
            stat["rows_with_the_modification"] += 1

            probs = {(a, int(p)): v for a, p, v in ptmrs_re.findall(r.get(args.ptmrs_col) or "")}
            # PD may annotate flanking residues, "[K].sGTPEK.[A]": drop them
            pep = flank_re.sub("", (r.get(args.seq_col) or "").strip())
            pep = re.sub(r"[^A-Za-z]", "", pep).upper()
            if not pep:
                stat["rows_with_empty_sequence"] += 1
                continue

            accs = [a.strip() for a in (r.get(args.accession_col) or "").split(";") if a.strip()]
            if not accs:
                stat["rows_without_accession"] += 1
                continue

            for acc in accs:
                stat["peptide_accession_pairs"] += 1
                prot = seqs.get(acc)
                if prot is None:
                    stat["accession_not_in_fasta"] += 1
                    if len(unmatched_examples) < 5:
                        unmatched_examples.append(f"accession not in FASTA: {acc}")
                    continue
                starts = find_all(prot, pep)
                mode = "exact"
                if not starts and args.allow_il:
                    if seqs_il is None:
                        seqs_il = {k: v.translate(il) for k, v in seqs.items()}
                    starts = find_all(seqs_il[acc], pep.translate(il))
                    mode = "I/L-equivalent"
                if not starts:
                    stat["peptide_not_found_in_protein"] += 1
                    if len(unmatched_examples) < 5:
                        unmatched_examples.append(f"peptide not found: {pep[:28]} in {acc}")
                    continue
                if len(starts) > 1:
                    stat["peptide_occurs_more_than_once"] += 1
                start0 = starts[0]  # 0-based
                pep_start = start0 + 1  # 1-based

                for aa, pos in sites:
                    pos = int(pos)
                    if pos < 1 or pos > len(pep):
                        stat["site_offset_outside_peptide"] += 1
                        continue
                    prot_pos = start0 + pos  # 1-based protein coordinate
                    obs = prot[prot_pos - 1]
                    ok = (obs == aa) or (
                        mode == "I/L-equivalent" and obs.translate(il) == aa.translate(il)
                    )
                    if not ok:
                        stat["residue_mismatch"] += 1
                    stat["sites_written"] += 1
                    a = ann.get(acc, {})
                    gene = a.get("gene_symbol") or ""
                    ens = a.get("ensembl_gene") or ""
                    gene_site = f"{gene}_{aa}{prot_pos}" if gene else ""
                    rows_out.append(
                        dict(
                            peptide_id=r.get(args.id_col, ""),
                            accession=acc,
                            peptide_seq=pep,
                            pep_start=pep_start,
                            pep_end=start0 + len(pep),
                            protein_length=len(prot),
                            n_peptide_occurrences=len(starts),
                            match_mode=mode,
                            site_aa=aa,
                            pos_in_peptide=pos,
                            pos_in_protein=prot_pos,
                            residue_check="ok" if ok else f"expected {aa} got {obs}",
                            localisation_prob=probs.get((aa, pos), ""),
                            site_id=f"{acc}_{aa}{prot_pos}",
                            gene_symbol=gene,
                            ensembl_gene=ens,
                            gene_site_id=gene_site,
                        )
                    )

    if not rows_out:
        sys.exit("ERROR: no sites written - check the modification name and the column names")

    with open(args.out, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows_out[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows_out)

    say(f"\nwrote {len(rows_out)} site rows to {args.out}")
    for k in (
        "peptide_rows",
        "rows_with_the_modification",
        "rows_without_the_modification",
        "peptide_accession_pairs",
        "accession_not_in_fasta",
        "peptide_not_found_in_protein",
        "peptide_occurs_more_than_once",
        "residue_mismatch",
        "site_offset_outside_peptide",
        "sites_written",
    ):
        if stat[k]:
            say(f"  {k:34s} {stat[k]}")
    uniq_sites = len({r["site_id"] for r in rows_out})
    uniq_gene = len({r["gene_site_id"] for r in rows_out if r["gene_site_id"]})
    say(f"  {'distinct site_id':34s} {uniq_sites}")
    if uniq_gene:
        say(f"  {'distinct gene_site_id':34s} {uniq_gene}")
    collapse = len(rows_out) - uniq_sites
    say(
        f"  {'rows sharing a site_id':34s} {collapse}"
        "   <- different peptides covering the same residue"
    )
    for e in unmatched_examples:
        say(f"  example: {e}")
    if args.report:
        with open(args.report, "w") as fh:
            fh.write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()
