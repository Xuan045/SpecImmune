# TWB 版 SpecImmune 修改紀錄

本 fork 以 [deepomicslab/SpecImmune](https://github.com/deepomicslab/SpecImmune) `main`（commit `96c41fcf`）為基礎，
用於在 Nano4 上跑台灣人體生物資料庫（TWB）LRS PacBio HiFi 樣本的 HLA / KIR / CYP / IG_TR 分型。

- 分支：`twb-main`（所有 TWB 修改），`main` 保持與 upstream 同步
- 跟上 upstream：`git fetch upstream && git merge upstream/main`（在 `twb-main` 上）

## 目錄配置

```
<ROOT>/                              專案根目錄（不在 git 裡）
├── SpecImmune/                       本 repo（fork）
│   └── twb_pipeline/                 TWB 批次流程（config.sh、00–03 script）
├── pipeline -> SpecImmune/twb_pipeline   symlink，舊路徑仍可用
├── resources/  db/  ref/  pharmvar-6.2.29/
├── results/  extracted_reads/  logs/
```

不進 git 的檔案：`twb_pipeline/samples.tsv`（樣本清單）、`twb_pipeline/config.local.sh`（資料路徑、Slurm 帳號，
參考 `config.local.sh.example`）。**本 repo 為 public，不要 commit 任何樣本編號、分型結果或受試者資料。**

---

## 2026-11-27

### 1. `scripts/annoKIR.pl`：KIR BLAST 精修沒有生效（upstream bug）

- **現象**：`Sequences/KIR.blast.summary.txt` 是空檔，KIR 最終結果其實沒有經過 BLAST 精修，
  多個基因（KIR2DS3、KIR3DS1、KIR3DP1…）留下一長串候選 allele。
- **原因**：`make_db.py` 建 KIR 資料庫時在 IPD 名稱前多加一次 `KIR`（例如 `KIRKIR2DL1`），
  資料夾、allele FASTA（`KIR.allele.1.KIRKIR2DL1.fasta`）和 `refine_typing.py` 讀的 tag 都用這個名稱；
  `annoKIR.pl` 卻寫死成 `KIR2DL1`，找不到 FASTA 就逐一跳過，一次 BLAST 都沒跑。
- **修正**：若資料庫有 `KIR<基因>` 資料夾就用該名稱來組 BLAST db、FASTA 路徑和 tag，否則沿用原名；
  特殊參數判斷（KIR3DL2、KIR3DL3、KIR2DL5）仍以原基因名稱比對，行為不變。
- **驗證**：用 1 個測試樣本的既有輸出重跑 `annoKIR.pl`，`KIR.blast.summary.txt` 從 0 行變成 2552 行，
  tag 為 `KIRKIR2DL1_1` 等格式，與 `refine_typing.py` 一致。
- **影響**：修正前跑出的 KIR 結果都要重跑。
- **實際重跑驗證**（測試樣本，完整 pipeline）：`KIR.blast.summary.txt` 有 22 組基因×haplotype 的結果。
  與修正前相比：1 個基因改判為不同 allele；數個基因由單一 allele 變成「分數並列最高」的一串候選
  （多數候選前 5 碼相同，只差最後兩碼）；其餘不變。

**已知但未修改**：`annoKIR.pl` 中 `$cutoff` 遇到 KIR3DL3 設為 800 後沒有重設，
排在後面的 KIR3DP1、KIR3DS1、KIR2DL5A/B 也用 800 當 alignment 長度門檻。維持 upstream 行為，待確認。

### 2. BLAST 無法執行 → 另建 `SpecImmune_blast` 環境（`twb_pipeline/`）

- **現象**：log 出現 `makeblastdb/blastn: error while loading shared libraries: libnsl.so.1`。
- **原因**：`environment.yml` pin 的 `blast=2.5.0` 需要 `libnsl.so.1`，env 裡只有 `libnsl.so.3`。
  `make_db.py` 用 `os.system` 呼叫 makeblastdb，失敗不會中止，結果 **所有** 資料庫
  （HLA、KIR、IG_TR、HLA_CDS、CYP）都沒有 BLAST index，HLA 的 BLAST 精修也全部沒跑。
- **修正**：
  - 新建 conda env `SpecImmune_blast`（blast 2.17），不更動主環境；`config.sh` 的 `BLAST_ENV`。
  - `01_run_specimmune.sbatch` 執行前把它放到 PATH 最前面，並先測 `blastn -version`。
  - 新增 `00d_build_blastdb.sh` 補建所有 BLAST index（命名規則同 `make_db.py`）；`00_install.sh` 也呼叫它。
- **影響**：在測試樣本上，修正前後 HLA 結果差異很大：DRB1 第二個 allele 的 allele group 改變，
  DPB1 從同型合子變成異型合子，HLA-J、DQB1 也有變化（詳細比對只留在本機 `<ROOT>/notes/`，不進 git）。
  修正前的 HLA/KIR 結果不可用。正式大量跑之前，建議用已有臨床 HLA 分型的樣本驗證。

### 3. hg38 bwa index 被多個 job 同時寫壞（`twb_pipeline/`）

- **現象**：IG_TR log 出現 `[bwa_index] Update BWT... [fread] Unexpected end of file`。
- **原因**：`db_objects.py` 若找不到 `hg38.bwt` 會在分型 job 裡自行 `bwa index`；CYP 與 IG_TR 同時啟動，
  兩個 job 對同一組檔案建 index（各約 30 分鐘），互相覆蓋。全量 200 樣本會更嚴重。
- **修正**：
  - `00c_prepare_refs.sbatch hg38`：在 prep job 中建一次 index，先寫到 `.tmp` 前綴，完成後才改名，`.sa` 存在代表完整。
  - `01_run_specimmune.sbatch`：CYP/IG_TR 開跑前檢查 `.fai/.bwt/.sa`，缺少就報錯，不讓 SpecImmune 自己建。
  - `02_submit.sh`：prep 拆成 `SI_prep_hg38`（IG_TR、CYP 等待）與 `SI_prep_cyp`（CYP 等待）。

### 4. CYP 資料庫只有 1 條序列（`twb_pipeline/`、資料）

- **原因**：repo 內的 `pharmvar-6.2/` 只有 VCF/TSV，沒有 FASTA；`find -name "*.fasta"` 什麼都沒找到，
  `make_db.py` 只放進 `CYP2D7.fasta` 一條序列，CYP 分型結果是空的。
- **修正**：
  - 改用 PharmVar 6.2.29 完整下載（含 15 個 `*.haplotypes.fasta`，2458 條序列），放在 `ROOT/resources/pharmvar-6.2.29/`；
    repo 內的 `pharmvar-6.2/` 保持 upstream 原狀。
  - `00c_prepare_refs.sbatch cyp`：找不到 FASTA 就報錯；建完檢查序列數 > 1 且有 BLAST db。
  - `02_submit.sh`、`01_run_specimmune.sbatch`：CYP 資料庫為空時直接停止。
- **結果**：`resources/db/CYP/CYP.full.fasta` 共 2000 條序列（DPYD 的 `rs…` 條目依 upstream 設計略過）。
- **備註**：CYP1A2 有進資料庫，但不在 `gene_dist/CYP.gene.bed`，可能不會輸出分型。

### 5. 組裝序列幾乎全是 N 的 haplotype 仍會輸出分型 → summary 加上支持度標記（`twb_pipeline/03_collect_results.py`）

- **現象**：部分 gene×haplotype 沒有 BLAST 結果，但最終結果表仍有 allele。
- **原因**：SpecImmune 組裝出的 haplotype 序列（`Sequences/<class>.allele.<hap>.<gene>.fasta`）幾乎全是 N，
  表示該 haplotype 上幾乎沒有 reads 支持這個基因；`-perc_identity 95` 的 BLAST 找不到任何 hit，
  SpecImmune 便沿用第一階段的猜測寫進結果。KIR 常見（基因有無與拷貝數變異，例如 3DL1/3DS1 同一位點），
  HLA 主要出現在偽基因（HLA-N、S、V）。這是資料特性，不是程式錯誤，但結果表上看不出來。
- **修正**：`03_collect_results.py` 對 HLA、KIR 每個 gene×haplotype 計算組裝序列的 N 比例：
  - `NO_SUPPORT`：N ≥ 90%，或有分型卻沒有組裝序列 → wide 表該格改成 `NO_SUPPORT`
  - `LOW_SUPPORT`：50% ≤ N < 90% → 保留分型，列入 flags
  - long 表新增 `seq_len`、`n_frac`、`support` 欄位，原始分型保留；被標記者另列 `summary.<class>.flags.tsv`
- **門檻依據**：測試樣本中 N 比例呈雙峰，多數 < 5%，另一群 ≥ 90%；KIR 有不少落在 20–50%（部分區段覆蓋不足，未標記）。
  門檻可在腳本開頭 `NO_SUPPORT_N`、`LOW_SUPPORT_N` 調整。
- **解讀**：`NO_SUPPORT` 的格子應視為「無證據」，不可當成分型結果使用。

### 不需處理的 log 訊息

- 畫 PDF 時 `visualization.py` 的 `TypeError: unsupported format string passed to NoneType.__format__`：只影響圖，不影響分型。
- `WARNING: hg38 not provided`：子步驟未帶 `--hg38` 時印出，hg38 實際有設定。
- `Unexpected base "Y"/"R"`、sklearn `InconsistentVersionWarning`、WhatsHap WARNING：正常。
