#!/usr/bin/env python3
"""Excel workbook + figures for SpecImmune LR results and the LR vs SR comparison (English labels).

Usage:
  python3 05_report.py <id_map.csv> <results_dir> <out_dir> [pre_fix_compare_dir]
    id_map.csv            columns WGS_ID, LRS_ID
    results_dir           has summary.{HLA,KIR}.long.tsv, summary.status.tsv, compare_SR/
    pre_fix_compare_dir   optional: 04_compare_sr.py output from before a fix (side-by-side columns)
Needs pandas, openpyxl, matplotlib (conda env twb_report). Output contains sample data: keep it local.
"""
import csv, os, sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

idmap_f, res, out = sys.argv[1:4]
pre_dir = sys.argv[4] if len(sys.argv) > 4 else None
post_dir = os.path.join(res, "compare_SR")
os.makedirs(out, exist_ok=True)

HLA_GENES = ["A", "B", "C", "DRB1", "DQA1", "DQB1", "DPA1", "DPB1", "DRB3", "DRB4", "DRB5"]
KIR_GENES = ["KIR3DL3", "KIR2DS2", "KIR2DL2", "KIR2DL3", "KIR2DP1", "KIR2DL1", "KIR3DP1", "KIR2DL4",
             "KIR3DL1", "KIR3DS1", "KIR2DL5A", "KIR2DL5B", "KIR2DS3", "KIR2DS5", "KIR2DS1", "KIR2DS4", "KIR3DL2"]
VER_LABEL = {"post": "After fix", "pre": "Before fix"}
VER_TAG = {"post": "post", "pre": "pre"}     # sheet-name suffix

# ---------------------------------------------------------------- data
# keep_default_na=False: pandas would otherwise turn the string "NA" (gene not detected) into a missing value
lr2sr = {r["LRS_ID"].strip(): r["WGS_ID"].strip() for r in csv.DictReader(open(idmap_f))}
status = pd.read_csv(f"{res}/summary.status.tsv", sep="\t", keep_default_na=False)
detail = {}
for cls in ("HLA", "KIR"):
    detail[(cls, "post")] = pd.read_csv(f"{post_dir}/{cls}.detail.tsv", sep="\t", keep_default_na=False)
    if pre_dir:
        detail[(cls, "pre")] = pd.read_csv(f"{pre_dir}/{cls}.detail.tsv", sep="\t", keep_default_na=False)
paired = sorted(set(detail[("HLA", "post")]["LRS_ID"]) | set(detail[("KIR", "post")]["LRS_ID"]))
samples = sorted(status["sample"].unique())
lr_only = [s for s in samples if s not in paired]
group = {s: ("With SR" if s in paired else "LR only") for s in samples}

long = {}
for cls in ("HLA", "KIR"):
    d = pd.read_csv(f"{res}/summary.{cls}.long.tsv", sep="\t", dtype=str, keep_default_na=False)
    d["gene"] = d["gene"].str.replace("KIRKIR", "KIR").str.replace("HLA-", "")
    d["allele"] = d["allele"].str.replace("KIRKIR", "KIR").str.replace("HLA-", "")
    long[cls] = d


def first_cands(s, n=3):
    """'a;b;c;d' -> 'a;b;c (+1)' so cells stay readable"""
    c = [x for x in str(s).split(";") if x]
    return ";".join(c[:n]) + (f" (+{len(c) - n})" if len(c) > n else "")


# ---------------------------------------------------------------- workbook (pandas writes, openpyxl styles)
xlsx = os.path.join(out, "LR_SR_comparison.xlsx")
sheets = {}

sheets["Samples"] = pd.DataFrame([{
    "LRS_ID": s, "WGS_ID (SR)": lr2sr.get(s, "") if s in paired else "", "Group": group[s],
    **{f"{c} status": ("done" if v == "done" else "missing")
       for c, v in status[status["sample"] == s].set_index("class")["status"].items()}}
    for s in samples]).sort_values(["Group", "LRS_ID"], ascending=[False, True])


def tidy_detail(df, cls):
    d = df.copy()
    d["LR"] = d["LR"].astype(str).str.replace("KIRKIR", "KIR").str.replace("HLA-", "")
    d["SR"] = d["SR"].astype(str)
    d["LR"] = d["LR"].apply(lambda v: " | ".join(first_cands(h) for h in v.split(" | ")))
    if cls == "HLA":
        cols = {"LRS_ID": "LRS_ID", "WGS_ID": "WGS_ID", "gene": "Gene", "LR": "LR call (first 3 candidates)",
                "SR": "SR call", "compared": "Alleles compared", "match_f1": "Match 1-field",
                "match_f2": "Match 2-field", "match_f3": "Match 3-field", "match_f4": "Match 4-field",
                "LR_ambiguous": "LR has tied candidates"}
    else:
        cols = {"LRS_ID": "LRS_ID", "WGS_ID": "WGS_ID", "gene": "Gene", "presence": "Presence (LR/SR)",
                "LR_haps": "LR usable haplotypes", "SR_CN": "SR copy number", "LR": "LR call (first 3 candidates)",
                "SR": "SR call", "compared": "Alleles compared", "match_d3": "Match 3-digit",
                "match_d5": "Match 5-digit", "match_d7": "Match 7-digit", "LR_ambiguous": "LR has tied candidates"}
    return d[list(cols)].rename(columns=cols)


for cls in ("HLA", "KIR"):
    for ver in ("post", "pre"):
        if (cls, ver) in detail:
            sheets[f"{cls}_detail_{VER_TAG[ver]}"] = tidy_detail(detail[(cls, ver)], cls)

for cls, genes in (("HLA", HLA_GENES), ("KIR", KIR_GENES)):
    d = long[cls]
    rows = []
    for s in samples:
        r = {"LRS_ID": s, "Group": group[s]}
        sd = d[d["sample"] == s]
        for g in genes:
            for h in ("1", "2"):
                x = sd[(sd["gene"] == g) & (sd["haplotype"] == h)]
                if x.empty:
                    r[f"{g}_{h}"] = ""
                    continue
                x = x.iloc[0]
                r[f"{g}_{h}"] = "NO_SUPPORT" if x["support"] == "NO_SUPPORT" else first_cands(x["allele"], 2)
        rows.append(r)
    sheets[f"{cls}_LR_calls"] = pd.DataFrame(rows).sort_values(["Group", "LRS_ID"], ascending=[False, True])

flag_rows = []
for cls in ("HLA", "KIR"):
    d = long[cls]
    f = d[d["support"].isin(["NO_SUPPORT", "LOW_SUPPORT"])]
    for _, x in f.iterrows():
        flag_rows.append({"LRS_ID": x["sample"], "Group": group.get(x["sample"], ""), "Class": cls, "Gene": x["gene"],
                          "Haplotype": x["haplotype"], "Support": x["support"], "N fraction": x["n_frac"],
                          "Assembled length": x["seq_len"], "SpecImmune call (first 2 candidates)": first_cands(x["allele"], 2)})
sheets["Support_flags"] = pd.DataFrame(flag_rows)

with pd.ExcelWriter(xlsx, engine="openpyxl") as w:
    for name in ("README", "HLA_concordance", "KIR_concordance"):
        pd.DataFrame({"x": []}).to_excel(w, sheet_name=name, index=False)
    for name, df in sheets.items():
        df.to_excel(w, sheet_name=name, index=False)

wb = load_workbook(xlsx)
ARIAL = "Arial"
HEAD_FILL = PatternFill("solid", fgColor="1F3A5F")


def style_table(ws, header_row=1):
    for row in ws.iter_rows():
        for c in row:
            c.font = Font(name=ARIAL, size=10, bold=c.font.bold)
    for c in ws[header_row]:
        if c.value is not None:
            c.font = Font(name=ARIAL, size=10, bold=True, color="FFFFFF")
            c.fill = HEAD_FILL
            c.alignment = Alignment(wrap_text=True, vertical="center")
    ws.freeze_panes = ws.cell(row=header_row + 1, column=2)
    if ws.max_row > header_row:
        ws.auto_filter.ref = f"A{header_row}:{get_column_letter(ws.max_column)}{ws.max_row}"
    for col in ws.columns:
        L = max((len(str(c.value)) for c in col if c.value is not None), default=8)
        ws.column_dimensions[col[0].column_letter].width = min(max(10, L * 1.05), 48)


for name in sheets:
    style_table(wb[name])


def concordance_sheet(ws, cls):
    """Rates are formulas over the detail sheets (SUMIFS), so they update if a detail row is edited."""
    ws.delete_rows(1, ws.max_row)
    levels = [("2-field", "Match 2-field"), ("1-field", "Match 1-field"), ("4-field", "Match 4-field")] if cls == "HLA" \
        else [("3-digit (protein)", "Match 3-digit"), ("5-digit", "Match 5-digit"), ("7-digit", "Match 7-digit")]
    genes = HLA_GENES if cls == "HLA" else KIR_GENES
    vers = [v for v in ("post", "pre") if (cls, v) in detail]
    ws["A1"] = f"{cls}: concordance between LR (SpecImmune) and SR ({len(paired)} paired samples)"
    ws["A1"].font = Font(name=ARIAL, size=12, bold=True)
    ws["A2"] = ("Concordance = matching alleles / alleles compared (best pairing per sample x gene; with tied LR "
                "candidates, any match counts). Formulas reference the detail sheets.")
    ws["A2"].font = Font(name=ARIAL, size=9, italic=True, color="595959")
    hdr = ["Gene"]
    for v in vers:
        hdr += [f"{VER_LABEL[v]} | alleles compared"] + [f"{VER_LABEL[v]} | {lv}" for lv, _ in levels]
    if cls == "KIR":
        hdr += [f"{VER_LABEL[v]} | presence agreement" for v in vers]
    for j, h in enumerate(hdr, 1):
        ws.cell(row=4, column=j, value=h)
    for i, g in enumerate(genes, 5):
        ws.cell(row=i, column=1, value=g)
        j = 2
        for v in vers:
            name = f"{cls}_detail_{VER_TAG[v]}"
            dfc, sh, n = sheets[name], f"'{name}'", len(sheets[name]) + 1
            col = lambda c: get_column_letter(list(dfc.columns).index(c) + 1)
            G = f"{sh}!${col('Gene')}$2:${col('Gene')}${n}"
            CMP = f"{sh}!${col('Alleles compared')}$2:${col('Alleles compared')}${n}"
            ws.cell(row=i, column=j, value=f"=SUMIFS({CMP},{G},$A{i})")
            cmp_cell = f"{get_column_letter(j)}{i}"
            j += 1
            for _, mcol in levels:
                M = f"{sh}!${col(mcol)}$2:${col(mcol)}${n}"
                c = ws.cell(row=i, column=j, value=f'=IF({cmp_cell}=0,"",SUMIFS({M},{G},$A{i})/{cmp_cell})')
                c.number_format = "0.0%"
                j += 1
        if cls == "KIR":
            for v in vers:
                name = f"{cls}_detail_{VER_TAG[v]}"
                dfc, sh, n = sheets[name], f"'{name}'", len(sheets[name]) + 1
                gc = get_column_letter(list(dfc.columns).index("Gene") + 1)
                pc = get_column_letter(list(dfc.columns).index("Presence (LR/SR)") + 1)
                G, P = f"{sh}!${gc}$2:${gc}${n}", f"{sh}!${pc}$2:${pc}${n}"
                c = ws.cell(row=i, column=j, value=f'=IFERROR((COUNTIFS({G},$A{i},{P},"+/+")+COUNTIFS({G},$A{i},{P},"-/-"))/COUNTIFS({G},$A{i}),"")')
                c.number_format = "0.0%"
                j += 1
    style_table(ws, header_row=4)
    ws.freeze_panes = "B5"
    ws.column_dimensions["A"].width = 12
    for j in range(2, len(hdr) + 1):
        ws.column_dimensions[get_column_letter(j)].width = 18


concordance_sheet(wb["HLA_concordance"], "HLA")
concordance_sheet(wb["KIR_concordance"], "KIR")

ws = wb["README"]
ws.delete_rows(1, ws.max_row)
notes = [
    ("SpecImmune long-read (LR) typing vs short-read (SR) typing", True),
    (f"Samples: {len(samples)} LR samples; {len(paired)} with SR results (group 'With SR'), {len(lr_only)} LR only.", False),
    ("SR sources: HLA = DRAGEN 4.5; KIR = GENY. LR source: SpecImmune (TWB fork, branch twb-main).", False),
    ("'Before fix' / 'After fix': results before and after the SV segment coordinate fix (TWB_CHANGES.md #8); "
     "'After fix' is the current result.", False),
    ("", False),
    ("Sheets", True),
    ("HLA_concordance, KIR_concordance: per-gene concordance, computed by formulas from the detail sheets.", False),
    ("HLA/KIR_detail_post, _pre: LR call, SR call and match counts for each paired sample x gene (post = after fix, pre = before fix).", False),
    ("HLA_LR_calls, KIR_LR_calls: LR calls for all samples (up to 2 tied candidates per cell), sorted by group.", False),
    ("Support_flags: cells whose assembled haplotype is mostly N (NO_SUPPORT >= 90%, LOW_SUPPORT 50-90%).", False),
    ("", False),
    ("Notes on interpretation", True),
    ("NO_SUPPORT means the call is unreliable, not that the gene is absent; use NA / blank LR calls for gene presence.", False),
    ("SpecImmune is not fully reproducible between runs; rely on HLA 2-field and KIR 3-digit resolution (TWB_CHANGES.md #9).", False),
    ("HLA-DRB1: of the 8 discordant samples, read-level checks show 6 LR errors and 2 SR errors (TWB_CHANGES.md #10).", False),
    ("Only 17 paired samples: concordance rates are indicative only.", False),
    ("This file contains participant genotype data. Keep it local; do not upload or share.", True),
]
for i, (t, b) in enumerate(notes, 1):
    c = ws.cell(row=i, column=1, value=t)
    c.font = Font(name=ARIAL, size=11 if i == 1 else 10, bold=b)
ws.column_dimensions["A"].width = 120
wb.save(xlsx)
print("xlsx ->", xlsx)

# ---------------------------------------------------------------- figures
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": "#BDBDBD",
                     "axes.linewidth": 0.6, "xtick.color": "#4A4A4A", "ytick.color": "#4A4A4A"})
INK, MUTED, SURFACE = "#1F1F1F", "#6B6B6B", "#FFFFFF"

# --- Figure 1: LR support status, paired samples | LR-only samples
SUP = {"NA": 0, "OK": 1, "LOW": 2, "NO": 3}
sup_cmap = ListedColormap(["#EDEDED", "#1B64BE", "#84B9F3", "#E8590C"])


def support_matrix(cls, genes, smp):
    key = defaultdict(list)
    for _, x in long[cls].iterrows():
        key[(x["sample"], x["gene"])].append(x["support"])
    M = []
    for g in genes:
        row = []
        for s in smp:
            v = key.get((s, g), [])
            if not v or all(z == "NA" for z in v):
                row.append(SUP["NA"])
            elif "NO_SUPPORT" in v:
                row.append(SUP["NO"])
            elif "LOW_SUPPORT" in v:
                row.append(SUP["LOW"])
            else:
                row.append(SUP["OK"])
        M.append(row)
    return M


fig = plt.figure(figsize=(17, 9.5), facecolor=SURFACE)
gs = fig.add_gridspec(2, 2, width_ratios=[len(paired) + 6, len(lr_only)], height_ratios=[len(HLA_GENES), len(KIR_GENES)],
                      wspace=0.04, hspace=0.08, left=0.07, right=0.99, top=0.86, bottom=0.07)
for r, (cls, genes) in enumerate((("HLA", HLA_GENES), ("KIR", KIR_GENES))):
    for c, (smp, title) in enumerate(((paired, f"With SR ({len(paired)})"), (lr_only, f"LR only ({len(lr_only)})"))):
        ax = fig.add_subplot(gs[r, c])
        ax.imshow(support_matrix(cls, genes, smp), aspect="auto", cmap=sup_cmap, vmin=-0.5, vmax=3.5, interpolation="nearest")
        ax.set_xticks([x - 0.5 for x in range(1, len(smp))], minor=True)
        ax.set_yticks([y - 0.5 for y in range(1, len(genes))], minor=True)
        ax.grid(which="minor", color=SURFACE, linewidth=0.6 if c == 0 else 0.25)
        ax.tick_params(which="minor", length=0)
        ax.set_yticks(range(len(genes)))
        ax.set_yticklabels(genes if c == 0 else [], fontsize=8)
        if r == 1 and c == 0:
            ax.set_xticks(range(len(smp)))
            ax.set_xticklabels([s.replace("LRS_2025", "") for s in smp], rotation=90, fontsize=6.5)
        else:
            ax.set_xticks([])
        if r == 0:
            ax.set_title(title, fontsize=11, color=INK, loc="left", fontweight="bold")
        if c == 0:
            ax.set_ylabel(cls, fontsize=10, color=INK, fontweight="bold")
fig.text(0.07, 0.955, "SpecImmune long-read typing: read support per gene", fontsize=15, fontweight="bold", color=INK)
fig.text(0.07, 0.925, "Each cell = one sample x gene (worse of the two haplotypes). Left: samples with SR results; right: LR-only samples.",
         fontsize=10, color=MUTED)
fig.legend(handles=[Patch(facecolor="#1B64BE", label="OK: both haplotypes supported by reads"),
                    Patch(facecolor="#84B9F3", label="LOW_SUPPORT: assembled sequence 50-90% N"),
                    Patch(facecolor="#E8590C", label="NO_SUPPORT: >= 90% N, call unreliable"),
                    Patch(facecolor="#EDEDED", label="NA: gene not detected")],
           loc="upper right", bbox_to_anchor=(0.99, 0.985), ncol=2, frameon=False, fontsize=9, handlelength=1.2)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(out, f"fig1_LR_support.{ext}"), dpi=200)
plt.close(fig)

# --- Figure 2: concordance with SR (paired samples), before | after fix
CON = {"agree": 0, "both_absent": 1, "partial": 2, "disagree": 3, "lr_missing": 4}
con_cmap = ListedColormap(["#1B64BE", "#84B9F3", "#F18A59", "#C92A2B", "#9E9E9E"])


def concord_cell(r, cls):
    """category + label text for one detail row"""
    if cls == "HLA":
        lr_none, sr_none = r["LR"] in ("-", ""), r["SR"] in ("-", "")
        if lr_none and sr_none:
            return CON["both_absent"], ""
        if lr_none:
            return CON["lr_missing"], "no LR"
        if sr_none:
            return CON["disagree"], "no SR"
        m, n = int(r["match_f2"]), int(r["compared"])
    else:
        p = r["presence"]
        if p == "-/-":
            return CON["both_absent"], ""
        if p == "-/+":
            return CON["lr_missing"], "no LR"
        if p == "+/-":
            return CON["disagree"], "no SR"
        m, n = int(r["match_d3"]), int(r["compared"])
    if n == 0:
        return CON["lr_missing"], "-"
    if m == n:
        return CON["agree"], ""
    return (CON["partial"] if m > 0 else CON["disagree"]), f"{m}/{n}"


vers = [v for v in ("pre", "post") if ("HLA", v) in detail]
fig = plt.figure(figsize=(7.2 * len(vers) + 1, 10.5), facecolor=SURFACE)
gs = fig.add_gridspec(2, len(vers), height_ratios=[len(HLA_GENES), len(KIR_GENES)], wspace=0.06, hspace=0.08,
                      left=0.08, right=0.99, top=0.86, bottom=0.09)
for c, ver in enumerate(vers):
    for r, (cls, genes) in enumerate((("HLA", HLA_GENES), ("KIR", KIR_GENES))):
        d = detail[(cls, ver)]
        M, T = [], []
        for g in genes:
            row, trow = [], []
            for s in paired:
                x = d[(d["LRS_ID"] == s) & (d["gene"] == g)]
                k, t = concord_cell(x.iloc[0], cls) if len(x) else (CON["lr_missing"], "")
                row.append(k)
                trow.append(t)
            M.append(row)
            T.append(trow)
        ax = fig.add_subplot(gs[r, c])
        ax.imshow(M, aspect="auto", cmap=con_cmap, vmin=-0.5, vmax=4.5, interpolation="nearest")
        for yi, trow in enumerate(T):
            for xi, t in enumerate(trow):
                if t:
                    ax.text(xi, yi, t, ha="center", va="center", fontsize=6.5,
                            color="#FFFFFF" if M[yi][xi] == CON["disagree"] else INK)
        ax.set_xticks([x - 0.5 for x in range(1, len(paired))], minor=True)
        ax.set_yticks([y - 0.5 for y in range(1, len(genes))], minor=True)
        ax.grid(which="minor", color=SURFACE, linewidth=1.2)
        ax.tick_params(which="minor", length=0)
        ax.set_yticks(range(len(genes)))
        ax.set_yticklabels(genes if c == 0 else [], fontsize=8)
        if r == 1:
            ax.set_xticks(range(len(paired)))
            ax.set_xticklabels([s.replace("LRS_2025", "") for s in paired], rotation=90, fontsize=7)
        else:
            ax.set_xticks([])
        if r == 0:
            ax.set_title(f"{VER_LABEL[ver]} (HLA 2-field / KIR 3-digit)", fontsize=11, color=INK, loc="left", fontweight="bold")
        if c == 0:
            ax.set_ylabel(cls, fontsize=10, color=INK, fontweight="bold")
fig.text(0.08, 0.955, f"Concordance between LR and SR typing ({len(paired)} paired samples)", fontsize=15, fontweight="bold", color=INK)
fig.text(0.08, 0.925, "Cell text = matching alleles / alleles compared; 'no LR' / 'no SR' = gene detected by one side only. "
         "Before/after = SV segment coordinate fix.", fontsize=10, color=MUTED)
fig.legend(handles=[Patch(facecolor="#1B64BE", label="Concordant"), Patch(facecolor="#84B9F3", label="Gene absent in both"),
                    Patch(facecolor="#F18A59", label="Partly concordant (1/2)"), Patch(facecolor="#C92A2B", label="Discordant"),
                    Patch(facecolor="#9E9E9E", label="No usable LR call")],
           loc="upper right", bbox_to_anchor=(0.99, 0.985), ncol=3, frameon=False, fontsize=9, handlelength=1.2)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(out, f"fig2_LR_vs_SR_concordance.{ext}"), dpi=200)
plt.close(fig)
print("figures ->", out)
