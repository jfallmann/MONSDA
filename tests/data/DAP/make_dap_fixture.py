#!/usr/bin/env python3
"""Synthetic Proteome Discoverer / TMT-like tables for the MONSDA DAP tests.

Usage: make_dap_fixture.py [outdir] [n_proteins]   (default: this directory, 64)

Writes targets.fasta, proteinResult.txt (protein abundances "protAb.<channel>"),
peptideResult.txt (phosphopeptides "X<channel>.norm2", Annotated.Sequence half
of it with PD flanking residues "[K].sGTPEK.[A]", Modifications, ptmRS),
annotation.tsv (accession, gene_symbol, ensembl_gene), kinase_network.tsv
(source, target = GENE_<aa><pos>, mor) and truth.tsv (simulated profile per
feature: flat, up, down, transient). 12 channels: 4 time points x 3 replicates.
Deterministic (fixed seed), stdlib only.
"""
import math
import os
import random
import sys

out = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
os.makedirs(out, exist_ok=True)
rng = random.Random(7)
AA = "ACDEFGHIKLMNPQRSTVWY"
CH = ["126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N", "131C", "132N"]
GROUPS = ["1_hpf"] * 3 + ["3_hpf"] * 3 + ["6_hpf"] * 3 + ["24_hpf"] * 3
LEVELS = ["1_hpf", "3_hpf", "6_hpf", "24_hpf"]
NPROT = int(sys.argv[2]) if len(sys.argv) > 2 else 64

prots = {}
for i in range(NPROT):
    acc = f"ZP{i:05d}"
    prots[acc] = "M" + "".join(rng.choice(AA) for _ in range(299))
with open(os.path.join(out, "targets.fasta"), "w") as fh:
    for acc, s in prots.items():
        fh.write(f">{acc} synthetic protein {acc}\n")
        for k in range(0, len(s), 60):
            fh.write(s[k:k + 60] + "\n")

genes = {acc: f"gene{i}" for i, acc in enumerate(prots)}
with open(os.path.join(out, "annotation.tsv"), "w") as fh:
    fh.write("accession\tgene_symbol\tensembl_gene\n")
    for i, acc in enumerate(prots):
        fh.write(f"{acc}\t{genes[acc]}\tENSDARG{i:011d}\n")


def profile(kind, amp):
    if kind == "flat":
        return [0, 0, 0, 0]
    if kind == "up":
        return [0, amp / 3, 2 * amp / 3, amp]
    if kind == "down":
        return [0, -amp / 3, -2 * amp / 3, -amp]
    return [0, amp, amp, 0]  # transient


def intensities(base, prof, sd=0.25, mnar=True):
    vals = []
    for g in GROUPS:
        v = base + prof[LEVELS.index(g)] + rng.gauss(0, sd)
        if mnar and v < 12.5 and rng.random() < 0.7:
            vals.append("")
        else:
            vals.append(f"{2 ** v:.2f}")
    return vals


truth = []
with open(os.path.join(out, "proteinResult.txt"), "w") as fh:
    fh.write("\t".join(["Master", "Gene.Symbol", "nPsms", "nPeps", "Contaminant"] + [f"protAb.{c}" for c in CH]) + "\n")
    for i, acc in enumerate(prots):
        kind = ["flat", "flat", "up", "down", "transient"][i % 5]
        prof = profile(kind, rng.uniform(1.5, 3))
        base = rng.uniform(11.5, 20)
        npsm = rng.randint(1, 40)
        cont = "True" if i in (5, 6) else "False"
        acc_field = acc if i % 7 else f"{acc}; ZP{(i + 1) % NPROT:05d}"
        fh.write("\t".join([acc_field, genes[acc], str(npsm), str(max(1, npsm // 3)), cont] + intensities(base, prof)) + "\n")
        truth.append(("proteome", acc, kind))

net = {}
with open(os.path.join(out, "peptideResult.txt"), "w") as fh:
    fh.write("\t".join(["pepG", "Master.Protein.Accessions", "nPhos", "Annotated.Sequence", "Modifications",
                        "ptmRS.Best.Site.Probabilities"] + [f"X{c}.norm2" for c in CH]) + "\n")
    n = 0
    for i, acc in enumerate(prots):
        seq = prots[acc]
        for rep in range(2):
            n += 1
            start = rng.randint(1, len(seq) - 20)
            length = rng.randint(8, 14)
            pep = seq[start:start + length]
            sty = [k for k, a in enumerate(pep) if a in "STY"]
            if not sty:
                pep = pep[:3] + "S" + pep[4:]
                seq = seq[:start] + pep + seq[start + length:]
                prots[acc] = seq
                sty = [3]
            k = sty[0]
            site = f"{pep[k]}{k + 1}"
            pos = start + k + 1
            mods = f"N-Term(TMTpro); {site}(Phospho)"
            if pep[-1] == "K":
                mods += f"; K{length}(TMTpro)"
            ann = pep[:k].upper() + pep[k].lower() + pep[k + 1:].upper()
            if n % 2:
                left = seq[start - 1] if start > 0 else "-"
                right = seq[start + length] if start + length < len(seq) else "-"
                ann = f"[{left}].{ann}.[{right}]"
            kind = ["flat", "up", "down", "transient", "flat"][(i + rep) % 5]
            prof = profile(kind, rng.uniform(1.5, 3))
            base = rng.uniform(11.5, 18)
            fh.write("\t".join([f"pepG{n:05d}", acc, "1", ann, mods, f"{site}(Phospho): {rng.uniform(75, 100):.2f}"]
                               + intensities(base, prof)) + "\n")
            truth.append(("phospho", f"pepG{n:05d}", kind))
            kin = {"up": "kinA", "down": "kinB", "transient": "kinC"}.get(kind, "kinD")
            net.setdefault(kin, []).append(f"{genes[acc]}_{pep[k]}{pos}")

# rewrite FASTA, sequences may have been edited to carry an S
with open(os.path.join(out, "targets.fasta"), "w") as fh:
    for acc, s in prots.items():
        fh.write(f">{acc} synthetic protein {acc}\n")
        for k in range(0, len(s), 60):
            fh.write(s[k:k + 60] + "\n")

with open(os.path.join(out, "kinase_network.tsv"), "w") as fh:
    fh.write("source\ttarget\tmor\n")
    for kin, targets in net.items():
        for t in targets:
            fh.write(f"{kin}\t{t}\t1\n")

with open(os.path.join(out, "truth.tsv"), "w") as fh:
    fh.write("arm\tid\tkind\n")
    for row in truth:
        fh.write("\t".join(row) + "\n")
print(f"wrote synthetic data to {out}: {len(prots)} proteins, {n} phosphopeptides")
