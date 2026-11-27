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
  **注意：`NO_SUPPORT` 不等於基因缺失。** 與 SR 比對（第 7 項）發現，SR 判定缺失的基因在 LR 是 `NA`；
  `NO_SUPPORT` 的格子在 SR 幾乎都判定存在，只是 LR 組裝失敗（KIR3DP1 最常見），第一階段的猜測有時仍正確。
  判斷基因有無請看 `NA`，不要看 `NO_SUPPORT`。

### 6. SpecImmune 中途失敗但 job 顯示 COMPLETED（`twb_pipeline/`）

- **現象**：全量 200 樣本跑完，Slurm 全部 COMPLETED，但有 1 個 HLA、2 個 KIR 樣本沒有 `*.final.type.result.formatted.txt`。
- **原因**：`make_fa_from_path.py` 在某個基因（HLA-DRB1、KIR2DL1）的 phasing 片段 `hap1_seg.fa` 是截斷的，
  pysam 開檔失敗；`main.py` 用 `os.system` 呼叫子步驟，錯誤不會中止，最後 exit 0。
  `03_collect_results.py` 原本只要有任何 `*result*.txt`（包含第一階段的 `*.type.result.txt`）就算 done，所以沒抓到。
- **修正**：
  - `01_run_specimmune.sbatch`：跑完檢查最終結果檔，不存在就 `exit 1`，Slurm 會顯示 FAILED。
  - `03_collect_results.py`：status 改用與 01 相同的最終結果檔判斷。
- **根本原因**（upstream bug，`scripts/refine_haplotype_pipe.sh` + `parsesv2seg_speclong.py`）：
  有 phased SV 的基因，pipeline 先用 SNV+SV 合併的 VCF 做 `bcftools consensus`（SV 已套用，序列長度改變），
  `parsesv2seg_speclong.py` 卻用 **參考座標** 從這條 consensus 切片段，再由 graph 重新套一次 DEL。
  這 3 個樣本的缺失很大（DRB1 3 kb；KIR2DL1 1.6 kb + 3.5 kb），最後一段落在 consensus 長度之外，切出空序列，
  `make_fa_from_path.py` 開檔失敗；而它在失敗前已建好空的 `*_asm.fa`，pipeline 用 `[ -f ]` 判斷就把空檔
  `mv` 蓋掉 `*.raw.fa`，之後全部步驟連鎖失敗。
- **修正（只修當掉的部分）**：`refine_haplotype_pipe.sh` 在 `make_fa_from_path.py` 失敗時刪掉 `*_asm.fa`
  並保留原本的 consensus，判斷改用 `[ -s ]`。這 3 個樣本已重跑。

### 8. 已知未修：有 DEL 的 haplotype 組裝序列錯位（upstream bug，影響分型準確度）

- 同第 6 項的座標錯位，在片段沒超出範圍時 **不會報錯**，只是切到錯的位置，組出錯位的 haplotype。
- 檢查方式：把 `Genes_step2/<gene>_work/hap?/hap?_seg.fa` 每段與 individual reference 同座標比對（忽略 N），
  一致率約 0.25（隨機）即為錯位，正常應接近 1。
- 全量 200 樣本：325 個含 DEL 片段的 gene×haplotype 中，錯位比例依基因不同，
  HLA-DRB1 26/26、HLA-DRB4 53/53、KIR2DL1 96/110、KIR2DP1 9/10、MICA/MICB 全部，HLA-DPA2 只有 3/94；
  共 114 個樣本至少一個 haplotype 受影響。
- 與 SR 比對：17 個配對樣本中 4 個 DRB1 有錯位，其中 3 個與 SR 不一致（DRB1 共 8 個不一致）。
  KIR2DL1 錯位的 haplotype 3 位數大多仍與 SR 一致，影響主要在非編碼區或較高解析度。
- 正確修法需要讓切片段用的序列與座標一致（例如用 `bcftools consensus -c` 產生 chain 轉換座標，
  或切片段時改用沒有套用 DEL/INV/DUP 的 consensus），尚未實作，建議回報 upstream。

### 7. 與短讀長（SR）分型比對：`twb_pipeline/04_compare_sr.py`

- 比對 SpecImmune LR 結果與 SR（DRAGEN HLA、GENY KIR）結果，ID 對照表與 SR 結果路徑都由參數傳入：
  `python3 04_compare_sr.py <id_map.csv> <sr_results_dir> <lr_summary_prefix> <out_dir> [raw]`
- 規則：每個 sample×gene 用最佳一對一配對算一致數；LR 有多個並列候選時，任一候選相符即算相符；
  SR HLA 只報一個 allele 時視為同型合子。HLA 依 1–4 field、KIR 依 3/5/7 位數比較。
  預設不使用 `NO_SUPPORT` 的格子；加 `raw` 則納入。
- **首次結果**（2026-11-27，可配對的 17 個樣本；細節只留在本機）：
  - HLA 第一類 A/B/C：2-field 一致率約 94%；DQA1、DQB1、DPA1 為 100%，DPB1 約 94%。
  - **HLA-DRB1 只有約 76%（2-field）**，不一致多數是 LR 給出很長且跨 allele group 的候選清單，
    或罕見 allele，SR 則是常見 allele。DRB1 需要另外驗證。
  - LR 偶爾給出罕見 allele（第二欄編號很大的 allele），而 SR 給的是常見 allele，這類 LR 結果要小心。
  - KIR 基因有無：用 `NA` 判斷時與 SR 完全一致（17 個基因）；把 `NO_SUPPORT` 當成缺失則 KIR3DP1 只有 71% 一致。
  - KIR allele（3 位數，蛋白層級）：多數基因 ≥ 93%；KIR3DL2 約 78%、KIR2DL5A 約 75–89%。
  - 7 位數一致率普遍偏低（30–90%），兩種方法在非編碼區的解析度都有限，不建議使用。
  - 樣本數少，以上僅供參考。

### 不需處理的 log 訊息

- 畫 PDF 時 `visualization.py` 的 `TypeError: unsupported format string passed to NoneType.__format__`：只影響圖，不影響分型。
- `WARNING: hg38 not provided`：子步驟未帶 `--hg38` 時印出，hg38 實際有設定。
- `Unexpected base "Y"/"R"`、sklearn `InconsistentVersionWarning`、WhatsHap WARNING：正常。
