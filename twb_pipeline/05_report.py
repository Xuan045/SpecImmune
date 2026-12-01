#!/usr/bin/env python3
"""Excel workbook + figures for SpecImmune LR results and the LR vs SR comparison.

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
from matplotlib import font_manager
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import pandas as pd
from openpyxl import load_workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

idmap_f, res, out = sys.argv[1:4]
pre_dir = sys.argv[4] if len(sys.argv) > 4 else None
post_dir = os.path.join(res, "compare_SR")
os.makedirs(out, exist_ok=True)

HLA_GENES = ["A", "B", "C", "DRB1", "DQA1", "DQB1", "DPA1", "DPB1", "DRB3", "DRB4", "DRB5"]
KIR_GENES = ["KIR3DL3", "KIR2DS2", "KIR2DL2", "KIR2DL3", "KIR2DP1", "KIR2DL1", "KIR3DP1", "KIR2DL4",
             "KIR3DL1", "KIR3DS1", "KIR2DL5A", "KIR2DL5B", "KIR2DS3", "KIR2DS5", "KIR2DS1", "KIR2DS4", "KIR3DL2"]

# ---------------------------------------------------------------- data
lr2sr = {r["LRS_ID"].strip(): r["WGS_ID"].strip() for r in csv.DictReader(open(idmap_f))}
status = pd.read_csv(f"{res}/summary.status.tsv", sep="\t")
detail = {}
for cls in ("HLA", "KIR"):
    detail[(cls, "post")] = pd.read_csv(f"{post_dir}/{cls}.detail.tsv", sep="\t", keep_default_na=False)
    if pre_dir:
        detail[(cls, "pre")] = pd.read_csv(f"{pre_dir}/{cls}.detail.tsv", sep="\t", keep_default_na=False)
paired = sorted(set(detail[("HLA", "post")]["LRS_ID"]) | set(detail[("KIR", "post")]["LRS_ID"]))
samples = sorted(status["sample"].unique())
lr_only = [s for s in samples if s not in paired]
group = {s: ("有 SR" if s in paired else "僅 LR") for s in samples}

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

sheets["樣本清單"] = pd.DataFrame([{
    "LRS_ID": s, "WGS_ID (SR)": lr2sr.get(s, "") if s in paired else "", "組別": group[s],
    **{f"{c} 狀態": ("完成" if v == "done" else "缺少")
       for c, v in status[status["sample"] == s].set_index("class")["status"].items()}}
    for s in samples]).sort_values(["組別", "LRS_ID"], ascending=[False, True])


def tidy_detail(df, cls):
    d = df.copy()
    d["LR"] = d["LR"].astype(str).str.replace("KIRKIR", "KIR").str.replace("HLA-", "")
    d["SR"] = d["SR"].astype(str)
    d["LR"] = d["LR"].apply(lambda v: " | ".join(first_cands(h) for h in v.split(" | ")))
    if cls == "HLA":
        cols = {"LRS_ID": "LRS_ID", "WGS_ID": "WGS_ID", "gene": "基因", "LR": "LR 分型（前 3 個候選）",
                "SR": "SR 分型", "compared": "比較的 allele 數", "match_f1": "1-field 相符",
                "match_f2": "2-field 相符", "match_f3": "3-field 相符", "match_f4": "4-field 相符",
                "LR_ambiguous": "LR 有並列候選"}
    else:
        cols = {"LRS_ID": "LRS_ID", "WGS_ID": "WGS_ID", "gene": "基因", "presence": "有無 (LR/SR)",
                "LR_haps": "LR 可用 haplotype 數", "SR_CN": "SR 拷貝數", "LR": "LR 分型（前 3 個候選）",
                "SR": "SR 分型", "compared": "比較的 allele 數", "match_d3": "3 位數相符",
                "match_d5": "5 位數相符", "match_d7": "7 位數相符", "LR_ambiguous": "LR 有並列候選"}
    return d[list(cols)].rename(columns=cols)


for cls in ("HLA", "KIR"):
    for ver, tag in (("post", "修正後"), ("pre", "修正前")):
        if (cls, ver) in detail:
            sheets[f"{cls}配對明細_{tag}"] = tidy_detail(detail[(cls, ver)], cls)

for cls, genes in (("HLA", HLA_GENES), ("KIR", KIR_GENES)):
    d = long[cls]
    rows = []
    for s in samples:
        r = {"LRS_ID": s, "組別": group[s]}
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
    sheets[f"{cls}_LR分型"] = pd.DataFrame(rows).sort_values(["組別", "LRS_ID"], ascending=[False, True])

flag_rows = []
for cls in ("HLA", "KIR"):
    d = long[cls]
    f = d[d["support"].isin(["NO_SUPPORT", "LOW_SUPPORT"])]
    for _, x in f.iterrows():
        flag_rows.append({"LRS_ID": x["sample"], "組別": group.get(x["sample"], ""), "類別": cls, "基因": x["gene"],
                          "haplotype": x["haplotype"], "支持度": x["support"], "N 比例": x["n_frac"],
                          "組裝長度": x["seq_len"], "SpecImmune 分型（前 2 個候選）": first_cands(x["allele"], 2)})
sheets["支持度標記"] = pd.DataFrame(flag_rows)

with pd.ExcelWriter(xlsx, engine="openpyxl") as w:
    pd.DataFrame({"x": []}).to_excel(w, sheet_name="說明", index=False)
    pd.DataFrame({"x": []}).to_excel(w, sheet_name="HLA一致率", index=False)
    pd.DataFrame({"x": []}).to_excel(w, sheet_name="KIR一致率", index=False)
    for name, df in sheets.items():
        df.to_excel(w, sheet_name=name, index=False)

wb = load_workbook(xlsx)
ARIAL = "Arial"
HEAD_FILL = PatternFill("solid", fgColor="1F3A5F")
SUB_FILL = PatternFill("solid", fgColor="DCE6F1")
thin = Side(style="thin", color="BFBFBF")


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
        ws.column_dimensions[col[0].column_letter].width = min(max(10, L * 1.1), 48)


for name in sheets:
    style_table(wb[name])


def concordance_sheet(ws, cls):
    """Rates are formulas over the detail sheets (SUMIFS), so they update if a detail row is edited."""
    ws.delete_rows(1, ws.max_row)
    levels = [("2-field", "2-field 相符"), ("1-field", "1-field 相符"), ("4-field", "4-field 相符")] if cls == "HLA" \
        else [("3 位數（蛋白）", "3 位數相符"), ("5 位數", "5 位數相符"), ("7 位數", "7 位數相符")]
    genes = HLA_GENES if cls == "HLA" else KIR_GENES
    vers = [("post", "修正後")] + ([("pre", "修正前")] if (cls, "pre") in detail else [])
    ws["A1"] = f"{cls}：LR (SpecImmune) 與 SR 的一致率（{len(paired)} 個配對樣本）"
    ws["A1"].font = Font(name=ARIAL, size=12, bold=True)
    ws["A2"] = "一致率 = 相符的 allele 數 ÷ 比較的 allele 數（每個樣本×基因以最佳配對計算；LR 有並列候選時任一相符即算）。公式引用各配對明細工作表。"
    ws["A2"].font = Font(name=ARIAL, size=9, italic=True, color="595959")
    hdr = ["基因"]
    for _, tag in vers:
        hdr += [f"{tag}｜比較數"] + [f"{tag}｜{lv}" for lv, _ in levels]
    if cls == "KIR":
        for _, tag in vers:
            hdr += [f"{tag}｜有無一致"]
    for j, h in enumerate(hdr, 1):
        c = ws.cell(row=4, column=j, value=h)
    for i, g in enumerate(genes, 5):
        ws.cell(row=i, column=1, value=g)
        j = 2
        for ver, tag in vers:
            sh = f"'{cls}配對明細_{tag}'"
            dfc = sheets[f"{cls}配對明細_{tag}"]
            col = lambda name: get_column_letter(list(dfc.columns).index(name) + 1)
            n = len(dfc) + 1
            G, CMP = f"{sh}!${col('基因')}$2:${col('基因')}${n}", f"{sh}!${col('比較的 allele 數')}$2:${col('比較的 allele 數')}${n}"
            ws.cell(row=i, column=j, value=f"=SUMIFS({CMP},{G},$A{i})")
            cmp_cell = f"{get_column_letter(j)}{i}"
            j += 1
            for _, mcol in levels:
                M = f"{sh}!${col(mcol)}$2:${col(mcol)}${n}"
                c = ws.cell(row=i, column=j, value=f'=IF({cmp_cell}=0,"",SUMIFS({M},{G},$A{i})/{cmp_cell})')
                c.number_format = "0.0%"
                j += 1
        if cls == "KIR":
            for ver, tag in vers:
                sh = f"'{cls}配對明細_{tag}'"
                dfc = sheets[f"{cls}配對明細_{tag}"]
                n = len(dfc) + 1
                gc = get_column_letter(list(dfc.columns).index("基因") + 1)
                pc = get_column_letter(list(dfc.columns).index("有無 (LR/SR)") + 1)
                G, P = f"{sh}!${gc}$2:${gc}${n}", f"{sh}!${pc}$2:${pc}${n}"
                c = ws.cell(row=i, column=j, value=f'=IFERROR((COUNTIFS({G},$A{i},{P},"+/+")+COUNTIFS({G},$A{i},{P},"-/-"))/COUNTIFS({G},$A{i}),"")')
                c.number_format = "0.0%"
                j += 1
    style_table(ws, header_row=4)
    ws.freeze_panes = "B5"
    ws.column_dimensions["A"].width = 12
    for j in range(2, len(hdr) + 1):
        ws.column_dimensions[get_column_letter(j)].width = 16


concordance_sheet(wb["HLA一致率"], "HLA")
concordance_sheet(wb["KIR一致率"], "KIR")

ws = wb["說明"]
ws.delete_rows(1, ws.max_row)
notes = [
    ("SpecImmune 長讀長 (LR) 分型與短讀長 (SR) 比對", True),
    (f"樣本：{len(samples)} 個 LR 樣本；{len(paired)} 個有 SR 結果（組別「有 SR」），{len(lr_only)} 個僅 LR。", False),
    ("SR 來源：HLA = DRAGEN 4.5；KIR = GENY。LR 來源：SpecImmune（TWB fork，twb-main）。", False),
    ("「修正前／修正後」：SV 片段座標錯位修正（TWB_CHANGES.md 第 8 項）前後的結果；修正後為目前結果。", False),
    ("", False),
    ("工作表", True),
    ("HLA一致率、KIR一致率：各基因的一致率，以公式從配對明細計算。", False),
    ("HLA/KIR配對明細_修正後／修正前：每個配對樣本×基因的 LR 與 SR 分型與相符數。", False),
    ("HLA_LR分型、KIR_LR分型：全部樣本的 LR 分型（每格最多 2 個並列候選），依組別排序。", False),
    ("支持度標記：組裝序列 N 比例過高的格子（NO_SUPPORT ≥ 90%、LOW_SUPPORT 50–90%）。", False),
    ("", False),
    ("解讀注意", True),
    ("NO_SUPPORT 代表該分型不可靠，不代表基因不存在；基因有無請看 LR 是否為 NA／空白。", False),
    ("SpecImmune 重跑結果不完全相同，建議以 HLA 2-field、KIR 3 位數為準（TWB_CHANGES.md 第 9 項）。", False),
    ("HLA-DRB1：8 個不一致中，reads 驗證顯示 6 個是 LR 判錯、2 個是 SR 判錯（TWB_CHANGES.md 第 10 項）。", False),
    ("配對樣本只有 17 個，一致率僅供參考。", False),
    ("本檔含受試者分型資料，僅限本機使用，請勿上傳或外流。", True),
]
for i, (t, b) in enumerate(notes, 1):
    c = ws.cell(row=i, column=1, value=t)
    c.font = Font(name=ARIAL, size=11 if i == 1 else 10, bold=b)
ws.column_dimensions["A"].width = 110
wb.save(xlsx)
print("xlsx ->", xlsx)

# ---------------------------------------------------------------- figures
font_manager.fontManager.addfont(os.path.expanduser("~/.fonts/NotoSansCJKtc-Regular.otf"))
font_manager.fontManager.addfont(os.path.expanduser("~/.fonts/NotoSansCJKtc-Bold.otf"))
plt.rcParams.update({"font.family": "Noto Sans CJK TC", "font.size": 9, "axes.edgecolor": "#BDBDBD",
                     "axes.linewidth": 0.6, "xtick.color": "#4A4A4A", "ytick.color": "#4A4A4A"})
INK, MUTED, SURFACE = "#1F1F1F", "#6B6B6B", "#FFFFFF"

# --- Figure 1: LR support status, paired samples | LR-only samples
SUP = {"NA": 0, "OK": 1, "LOW": 2, "NO": 3}
sup_cmap = ListedColormap(["#EDEDED", "#1B64BE", "#84B9F3", "#E8590C"])


def support_matrix(cls, genes, smp):
    d = long[cls]
    key = defaultdict(list)
    for _, x in d.iterrows():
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


genes_all = [("HLA", g) for g in HLA_GENES] + [("KIR", g) for g in KIR_GENES]
fig = plt.figure(figsize=(17, 9.5), facecolor=SURFACE)
gs = fig.add_gridspec(2, 2, width_ratios=[len(paired) + 6, len(lr_only)], height_ratios=[len(HLA_GENES), len(KIR_GENES)],
                      wspace=0.04, hspace=0.08, left=0.07, right=0.99, top=0.86, bottom=0.07)
for r, (cls, genes) in enumerate((("HLA", HLA_GENES), ("KIR", KIR_GENES))):
    for c, (smp, title) in enumerate(((paired, f"有 SR 對照（{len(paired)}）"), (lr_only, f"僅 LR（{len(lr_only)}）"))):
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
fig.text(0.07, 0.955, "SpecImmune 長讀長分型：每個基因的 reads 支持度", fontsize=15, fontweight="bold", color=INK)
fig.text(0.07, 0.925, "每格 = 一個樣本×基因（兩條 haplotype 取較差者）。左：有 SR 可對照的樣本；右：只有 LR 的樣本。",
         fontsize=10, color=MUTED)
fig.legend(handles=[Patch(facecolor="#1B64BE", label="OK：兩條都有 reads 支持"),
                    Patch(facecolor="#84B9F3", label="LOW_SUPPORT：組裝序列 50–90% 是 N"),
                    Patch(facecolor="#E8590C", label="NO_SUPPORT：≥90% 是 N，分型不可靠"),
                    Patch(facecolor="#EDEDED", label="NA：未偵測到此基因")],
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
            return CON["lr_missing"], "LR無"
        if sr_none:
            return CON["disagree"], "SR無"
        m, n = int(r["match_f2"]), int(r["compared"])
    else:
        p = r["presence"]
        if p == "-/-":
            return CON["both_absent"], ""
        if p == "-/+":
            return CON["lr_missing"], "LR無"
        if p == "+/-":
            return CON["disagree"], "SR無"
        m, n = int(r["match_d3"]), int(r["compared"])
    if n == 0:
        return CON["lr_missing"], "—"
    if m == n:
        return CON["agree"], ""
    return (CON["partial"] if m > 0 else CON["disagree"]), f"{m}/{n}"


vers = [v for v in (("pre", "修正前"), ("post", "修正後")) if ("HLA", v[0]) in detail]
fig = plt.figure(figsize=(7.2 * len(vers) + 1, 10.5), facecolor=SURFACE)
gs = fig.add_gridspec(2, len(vers), height_ratios=[len(HLA_GENES), len(KIR_GENES)], wspace=0.06, hspace=0.08,
                      left=0.08, right=0.99, top=0.86, bottom=0.09)
for c, (ver, tag) in enumerate(vers):
    for r, (cls, genes) in enumerate((("HLA", HLA_GENES), ("KIR", KIR_GENES))):
        d = detail[(cls, ver)].fillna("-")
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
                            color="#FFFFFF" if M[yi][xi] in (CON["disagree"],) else INK)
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
            ax.set_title(f"{tag}（HLA 2-field／KIR 3 位數）", fontsize=11, color=INK, loc="left", fontweight="bold")
        if c == 0:
            ax.set_ylabel(cls, fontsize=10, color=INK, fontweight="bold")
fig.text(0.08, 0.955, f"LR 與 SR 的分型一致性（{len(paired)} 個配對樣本）", fontsize=15, fontweight="bold", color=INK)
fig.text(0.08, 0.925, "格內數字 = 相符 allele 數／比較數；「LR無」「SR無」= 只有一方偵測到此基因。修正前後指 SV 片段座標錯位修正。",
         fontsize=10, color=MUTED)
fig.legend(handles=[Patch(facecolor="#1B64BE", label="一致"), Patch(facecolor="#84B9F3", label="兩者都沒有此基因"),
                    Patch(facecolor="#F18A59", label="部分一致（1/2）"), Patch(facecolor="#C92A2B", label="不一致"),
                    Patch(facecolor="#9E9E9E", label="LR 沒有可用分型")],
           loc="upper right", bbox_to_anchor=(0.99, 0.985), ncol=3, frameon=False, fontsize=9, handlelength=1.2)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(out, f"fig2_LR_vs_SR_concordance.{ext}"), dpi=200)
plt.close(fig)
print("figures ->", out)
