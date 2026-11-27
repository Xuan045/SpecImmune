#!/usr/bin/env python3
"""Merge SpecImmune HLA/KIR results across samples.
Usage: python3 03_collect_results.py <results_dir> [out_prefix]
Writes  <prefix>.HLA.long.tsv / .wide.tsv / .flags.tsv, <prefix>.KIR.*, <prefix>.CYP.tsv, and <prefix>.status.tsv

Support flag per gene x haplotype, from the N fraction of SpecImmune's assembled haplotype
(<sample>/Sequences/<class>.allele.<hap>.<gene>.fasta). SpecImmune still prints its step-1 guess
when that sequence is (almost) all N, i.e. no reads support the gene on that haplotype
(common for KIR presence/absence and copy-number variation):
  NO_SUPPORT   N >= 90%, or a genotype but no assembled sequence -> wide table shows NO_SUPPORT
  LOW_SUPPORT  50% <= N < 90%                                    -> genotype kept, listed in flags
  OK           otherwise (genes typed NA are left as they are)
"""
import sys, glob, os, csv
from collections import defaultdict

NO_SUPPORT_N, LOW_SUPPORT_N = 0.90, 0.50

res = sys.argv[1]
prefix = sys.argv[2] if len(sys.argv) > 2 else os.path.join(res, "summary")
status = []


def n_fraction(fasta):
    """Return (length, N fraction) of an assembled haplotype, or (0, None) if missing/empty."""
    if not os.path.exists(fasta):
        return 0, None
    seq = "".join(l.strip() for l in open(fasta) if not l.startswith(">"))
    if not seq:
        return 0, None
    return len(seq), (seq.count("N") + seq.count("n")) / len(seq)


def support_flag(gt, n_frac):
    if gt in ("", "NA", "-"):
        return "NA"
    if n_frac is None or n_frac >= NO_SUPPORT_N:
        return "NO_SUPPORT"
    return "LOW_SUPPORT" if n_frac >= LOW_SUPPORT_N else "OK"

for gene_class in ("HLA", "KIR"):
    files = sorted(glob.glob(f"{res}/{gene_class}/*/*.{gene_class}.final.type.result.formatted.txt"))
    long_rows, wide, flags = [], defaultdict(dict), []
    for f in files:
        sample = os.path.basename(f).split(f".{gene_class}.")[0]
        seq_dir = os.path.join(os.path.dirname(f), "Sequences")
        for line in open(f):
            if not line.strip() or line.startswith("#") or line.lower().startswith("locus") or line.lower().startswith("gene"):
                continue
            c = line.rstrip("\n").split("\t")
            if len(c) < 3:
                continue
            gene, hap, gt = c[0], c[1], c[2]
            reads = c[4] if len(c) > 4 else ""
            seq_len, n_frac = n_fraction(f"{seq_dir}/{gene_class}.allele.{hap}.{gene}.fasta")
            flag = support_flag(gt, n_frac)
            n_txt = "" if n_frac is None else f"{n_frac:.3f}"
            long_rows.append([sample, gene, hap, gt, reads, seq_len, n_txt, flag])
            wide[sample][f"{gene}_{hap}"] = "NO_SUPPORT" if flag == "NO_SUPPORT" else gt
            if flag in ("NO_SUPPORT", "LOW_SUPPORT"):
                flags.append([sample, gene, hap, flag, n_txt, seq_len, gt])
    if not long_rows:
        continue
    with open(f"{prefix}.{gene_class}.long.tsv", "w", newline="") as o:
        w = csv.writer(o, delimiter="\t")
        w.writerow(["sample", "gene", "haplotype", "allele", "read_num", "seq_len", "n_frac", "support"])
        w.writerows(long_rows)
    with open(f"{prefix}.{gene_class}.flags.tsv", "w", newline="") as o:
        w = csv.writer(o, delimiter="\t")
        w.writerow(["sample", "gene", "haplotype", "support", "n_frac", "seq_len", "specimmune_allele"])
        w.writerows(flags)
    cols = sorted({k for d in wide.values() for k in d})
    with open(f"{prefix}.{gene_class}.wide.tsv", "w", newline="") as o:
        w = csv.writer(o, delimiter="\t")
        w.writerow(["sample"] + cols)
        for s in sorted(wide):
            w.writerow([s] + [wide[s].get(k, "") for k in cols])
    n_no = sum(r[3] == "NO_SUPPORT" for r in flags)
    print(f"{gene_class}: {len(wide)} samples -> {prefix}.{gene_class}.wide.tsv "
          f"({n_no} NO_SUPPORT, {len(flags) - n_no} LOW_SUPPORT -> {prefix}.{gene_class}.flags.tsv)")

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
# final outputs (same DONE files as 01_run_specimmune.sbatch); SpecImmune can exit 0 without them
DONE = {"HLA": "HLA.final.type.result.formatted.txt", "KIR": "KIR.final.type.result.formatted.txt",
        "CYP": "CYP.merge.type.result.txt", "IG_TR": "IG_TR_typing_result.txt"}
for d in sorted(glob.glob(f"{res}/*/*/")):
    gc, s = d.rstrip("/").split("/")[-2:]
    if gc not in DONE:
        continue
    hit = glob.glob(f"{d}/{s}.{DONE[gc]}")
    status.append([s, gc, "done" if hit else "MISSING"])
with open(f"{prefix}.status.tsv", "w") as o:
    o.write("sample\tclass\tstatus\n")
    for r in status:
        o.write("\t".join(r) + "\n")
print(f"status -> {prefix}.status.tsv ({sum(r[2]=='MISSING' for r in status)} missing)")
