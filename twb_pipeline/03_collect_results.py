#!/usr/bin/env python3
"""Merge SpecImmune HLA/KIR results across samples.
Usage: python3 03_collect_results.py <results_dir> [out_prefix]
Writes  <prefix>.HLA.long.tsv / .wide.tsv, <prefix>.KIR.*, <prefix>.CYP.tsv, and <prefix>.status.tsv
"""
import sys, glob, os, csv
from collections import defaultdict

res = sys.argv[1]
prefix = sys.argv[2] if len(sys.argv) > 2 else os.path.join(res, "summary")
status = []

for gene_class in ("HLA", "KIR"):
    files = sorted(glob.glob(f"{res}/{gene_class}/*/*.{gene_class}.final.type.result.formatted.txt"))
    long_rows, wide = [], defaultdict(dict)
    for f in files:
        sample = os.path.basename(f).split(f".{gene_class}.")[0]
        for line in open(f):
            if not line.strip() or line.startswith("#") or line.lower().startswith("locus") or line.lower().startswith("gene"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 3:
                continue
            gene, hap, gt = c[0], c[1], c[2]
            reads = c[4] if len(c) > 4 else ""
            long_rows.append([sample, gene, hap, gt, reads])
            wide[sample][f"{gene}_{hap}"] = gt
    if not long_rows:
        continue
    with open(f"{prefix}.{gene_class}.long.tsv", "w", newline="") as o:
        w = csv.writer(o, delimiter="\t")
        w.writerow(["sample", "gene", "haplotype", "allele", "read_num"])
        w.writerows(long_rows)
    cols = sorted({k for d in wide.values() for k in d})
    with open(f"{prefix}.{gene_class}.wide.tsv", "w", newline="") as o:
        w = csv.writer(o, delimiter="\t")
        w.writerow(["sample"] + cols)
        for s in sorted(wide):
            w.writerow([s] + [wide[s].get(k, "") for k in cols])
    print(f"{gene_class}: {len(wide)} samples -> {prefix}.{gene_class}.wide.tsv")

# CYP2D6 summary lines ('#' lines in merge result)
cyp = sorted(glob.glob(f"{res}/CYP/*/*.CYP.merge.type.result.txt"))
if cyp:
    with open(f"{prefix}.CYP.tsv", "w") as o:
        for f in cyp:
            s = os.path.basename(f).split(".CYP.")[0]
            for line in open(f):
                o.write(f"{s}\t{line}")
    print(f"CYP: {len(cyp)} samples -> {prefix}.CYP.tsv")

# completion status per sample x class
for d in sorted(glob.glob(f"{res}/*/*/")):
    gc, s = d.rstrip("/").split("/")[-2:]
    hit = glob.glob(f"{d}/{s}.*result*.txt")
    status.append([s, gc, "done" if hit else "MISSING"])
with open(f"{prefix}.status.tsv", "w") as o:
    o.write("sample\tclass\tstatus\n")
    for r in status:
        o.write("\t".join(r) + "\n")
print(f"status -> {prefix}.status.tsv ({sum(r[2]=='MISSING' for r in status)} missing)")
