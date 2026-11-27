#!/usr/bin/env python3
"""Compare SpecImmune long-read (LR) HLA/KIR calls with short-read (SR) calls
(DRAGEN HLA + GENY KIR, as written by the kir_hla_matcher summarize_results.py).

Usage:
  python3 04_compare_sr.py <id_map.csv> <sr_results_dir> <lr_summary_prefix> <out_dir> [raw]
    id_map.csv        columns WGS_ID, LRS_ID
    sr_results_dir    has hla_alleles_long.tsv, kir_hla_summary.tsv
    lr_summary_prefix e.g. results/summary  (-> summary.HLA.long.tsv, summary.KIR.long.tsv)

Rules
- LR haplotypes flagged NO_SUPPORT or typed NA are not used ("raw": NO_SUPPORT calls are used too,
  i.e. SpecImmune's step-1 guess even when the assembled haplotype is all N).
- LR calls with several tied candidates (a;b;c) match if any candidate matches.
- SR HLA: one reported allele = homozygous (repeated), as in summarize_results.py.
- Allele concordance per sample x gene = max one-to-one matches between LR haplotypes and
  SR alleles / min(#LR, #SR), at each resolution:
    HLA fields 1..4;  KIR digits 3 (protein), 5 (coding), 7 (full)
- KIR presence: LR present = >=1 usable haplotype; SR present = GENY CN > 0.
"""
import csv, os, re, sys
from collections import defaultdict
from itertools import permutations

idmap_f, sr_dir, lr_prefix, out = sys.argv[1:5]
RAW = len(sys.argv) > 5 and sys.argv[5] == "raw"
SKIP = ("NA",) if RAW else ("NA", "NO_SUPPORT")
os.makedirs(out, exist_ok=True)

lr2sr = {}
for r in csv.DictReader(open(idmap_f)):
    lr2sr[r["LRS_ID"].strip()] = r["WGS_ID"].strip()


def read_tsv(f):
    return list(csv.DictReader(open(f), delimiter="\t"))


def best_match(lr, sr, key):
    """lr: list of candidate-lists, sr: list of alleles. Max one-to-one matches."""
    if not lr or not sr:
        return 0, 0
    a, b = (lr, sr) if len(lr) <= len(sr) else (sr, lr)
    best = 0
    for perm in permutations(range(len(b)), len(a)):
        m = 0
        for i, j in zip(range(len(a)), perm):
            x, y = (a[i], b[j]) if a is lr else (b[j], a[i])
            if key(y) in {key(c) for c in x}:
                m += 1
        best = max(best, m)
    return best, len(a)


# ---------------- HLA ----------------
def hla_key(n):
    def k(allele):
        name, _, f = allele.replace("HLA-", "").partition("*")
        fields = [re.sub(r"[A-Z]$", "", x) for x in f.split(":")]
        return name + "*" + ":".join(fields[:n])
    return k


sr_hla = defaultdict(list)
for r in read_tsv(f"{sr_dir}/hla_alleles_long.tsv"):
    sr_hla[(r["sample"], r["gene"])].append(r["allele"])

lr_hla = defaultdict(list)
for r in read_tsv(f"{lr_prefix}.HLA.long.tsv"):
    if r["sample"] not in lr2sr or r["support"] in SKIP:
        continue
    lr_hla[(r["sample"], r["gene"].replace("HLA-", ""))].append(r["allele"].split(";"))

lr_samples = {r["sample"] for r in read_tsv(f"{lr_prefix}.HLA.long.tsv")}
sr_samples = {s for s, _ in sr_hla}
pairs = sorted((l, s) for l, s in lr2sr.items() if l in lr_samples and s in sr_samples)
genes = sorted({g for _, g in sr_hla} & {g for _, g in lr_hla})

detail = []
for lr_id, sr_id in pairs:
    for g in genes:
        sr = sr_hla.get((sr_id, g), [])
        if len(sr) == 1:
            sr = sr * 2
        lr = lr_hla.get((lr_id, g), [])
        row = {"LRS_ID": lr_id, "WGS_ID": sr_id, "gene": g,
               "LR": " | ".join(";".join(c) for c in lr) or "-",
               "SR": " | ".join(sr) or "-",
               "LR_ambiguous": int(any(len(c) > 1 for c in lr))}
        for n in (1, 2, 3, 4):
            m, d = best_match(lr, sr, hla_key(n))
            row[f"match_f{n}"], row["compared"] = m, d
        detail.append(row)

with open(f"{out}/HLA.detail.tsv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(detail[0]), delimiter="\t")
    w.writeheader(); w.writerows(detail)

CLASSICAL = ["A", "B", "C", "DRB1", "DQA1", "DQB1", "DPA1", "DPB1"]
summ = []
for g in sorted(genes, key=lambda x: (x not in CLASSICAL, CLASSICAL.index(x) if x in CLASSICAL else 0, x)):
    rows = [r for r in detail if r["gene"] == g]
    d = sum(r["compared"] for r in rows)
    s = {"gene": g, "classical": int(g in CLASSICAL),
         "samples_compared": sum(r["compared"] > 0 for r in rows),
         "alleles_compared": d,
         "LR_missing": sum(r["LR"] == "-" and r["SR"] != "-" for r in rows),
         "SR_missing": sum(r["SR"] == "-" and r["LR"] != "-" for r in rows)}
    for n in (1, 2, 3, 4):
        s[f"conc_f{n}"] = f"{sum(r[f'match_f{n}'] for r in rows) / d:.3f}" if d else "NA"
    summ.append(s)
with open(f"{out}/HLA.summary.tsv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(summ[0]), delimiter="\t")
    w.writeheader(); w.writerows(summ)

# ---------------- KIR ----------------
def kir_key(n):
    return lambda a: a.replace("KIRKIR", "KIR").split("*")[0] + "*" + a.split("*")[-1][:n]


sr_kir = {}
for r in read_tsv(f"{sr_dir}/kir_hla_summary.tsv"):
    for c in r:
        if c.startswith("KIR") and c.endswith("_CN"):
            g = c[:-3]
            al = r.get(f"{g}_alleles", "-")
            al = [] if al in ("-", "", "NA") else [f"{g}*{x}" for x in al.split("+")]
            sr_kir[(r["sample"], g)] = (int(float(r[c])), al)

lr_kir_rows = read_tsv(f"{lr_prefix}.KIR.long.tsv")
lr_kir_samples = {r["sample"] for r in lr_kir_rows}
lr_kir = defaultdict(list)
lr_kir_genes = set()
for r in lr_kir_rows:
    g = r["gene"].replace("KIRKIR", "KIR")
    lr_kir_genes.add(g)
    if r["sample"] in lr2sr and r["support"] not in SKIP:
        lr_kir[(r["sample"], g)].append(r["allele"].split(";"))

kpairs = sorted((l, s) for l, s in lr2sr.items() if l in lr_kir_samples and any(k[0] == s for k in sr_kir))
kgenes = sorted(lr_kir_genes & {g for _, g in sr_kir})
kdetail = []
for lr_id, sr_id in kpairs:
    for g in kgenes:
        cn, sr = sr_kir.get((sr_id, g), (0, []))
        lr = lr_kir.get((lr_id, g), [])
        row = {"LRS_ID": lr_id, "WGS_ID": sr_id, "gene": g,
               "LR_haps": len(lr), "SR_CN": cn,
               "LR": " | ".join(";".join(c) for c in lr) or "-", "SR": " | ".join(sr) or "-",
               "presence": f"{'+' if lr else '-'}/{'+' if cn else '-'}",
               "LR_ambiguous": int(any(len(c) > 1 for c in lr))}
        for n in (3, 5, 7):
            m, d = best_match(lr, sr, kir_key(n))
            row[f"match_d{n}"], row["compared"] = m, d
        kdetail.append(row)

with open(f"{out}/KIR.detail.tsv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(kdetail[0]), delimiter="\t")
    w.writeheader(); w.writerows(kdetail)

ksumm = []
for g in kgenes:
    rows = [r for r in kdetail if r["gene"] == g]
    d = sum(r["compared"] for r in rows)
    s = {"gene": g, "samples": len(rows),
         "both+": sum(r["presence"] == "+/+" for r in rows),
         "both-": sum(r["presence"] == "-/-" for r in rows),
         "LR+SR-": sum(r["presence"] == "+/-" for r in rows),
         "LR-SR+": sum(r["presence"] == "-/+" for r in rows),
         "alleles_compared": d}
    s["presence_agree"] = f"{(s['both+'] + s['both-']) / len(rows):.3f}"
    for n in (3, 5, 7):
        s[f"conc_d{n}"] = f"{sum(r[f'match_d{n}'] for r in rows) / d:.3f}" if d else "NA"
    ksumm.append(s)
with open(f"{out}/KIR.summary.tsv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=list(ksumm[0]), delimiter="\t")
    w.writeheader(); w.writerows(ksumm)

print(f"HLA: {len(pairs)} paired samples, {len(genes)} genes -> {out}/HLA.summary.tsv")
print(f"KIR: {len(kpairs)} paired samples, {len(kgenes)} genes -> {out}/KIR.summary.tsv")
