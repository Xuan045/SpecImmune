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

### 8. 有 DEL 的 haplotype 組裝序列錯位（upstream bug，影響分型準確度）→ 已修正

- **現象**：同第 6 項的座標錯位，在片段沒超出範圍時 **不會報錯**，只是切到錯的位置，組出錯位的 haplotype，
  最終 BLAST 分型就根據這條錯的序列。
- **原因**（`scripts/refine_haplotype_pipe.sh`、`scripts/parsesv2seg_speclong.py`）：
  1. 一般資料類型（非 traditional/2D/Direct/SIRV）用 SNV+SV 合併的 VCF 做 `bcftools consensus`，DEL/INV/DUP 已經套進 `*.raw.fa`。
  2. `parsesv2seg_speclong.py` 卻用 **參考座標**（SV VCF 的位置）從這條 `*.raw.fa` 切片段，序列總長 `mhc_end` 也取自它。
  3. `matching` 找出路徑後，`make_fa_from_path.py` 依路徑把片段接起來時又跳過一次 DEL → 同一個缺失處理兩次，
     缺失之後的片段全部錯位，最後一段可能整段落在序列外（第 6 項的當掉）。
- **修正**：
  - `refine_haplotype_pipe.sh`：在一般資料類型的 consensus 之後，另外用「排除 graph 會處理的 SV（SVTYPE 不是 INS 的記錄）」
    的 VCF（`<sample>.<gene>.snv_sv.nograph.vcf.gz`）做一條 consensus `<gene>.{1,2}.segsrc.fa`，並用 `bcftools consensus -c`
    輸出參考→consensus 的座標對照 `<gene>.{1,2}.segsrc.chain`；`parsesv2seg_speclong.py` 改從這條序列切片段。
    建不出來時印 warning 並沿用原本行為。traditional 等資料類型與 HLA-A/B/C（不走 graph）不受影響。
  - `parsesv2seg_speclong.py`：新增 `--chain` 參數；有 chain 時，片段的起訖座標先依 chain 換算再切，序列總長改用參考長度。
  - INS 仍套用在 consensus 裡（graph 不處理 INS），與 upstream 的設計一致。
- **檢查方式**：把 `Genes_step2/<gene>_work/hap?/hap?_seg.fa` 每段的 **開頭 200 bp** 與 individual reference 同座標比對（忽略 N），
  一致率約 0.25（隨機）即為錯位，正常應接近 1。（最初用整段逐位比對，片段內有 INS 時也會掉到 0.25，造成高估。）
- **修正前的影響**（全量 200 樣本，開頭 200 bp 指標）：329 個含 DEL 片段的 gene×haplotype 中，
  HLA-DRB1 26/27、HLA-DRB4 28/53、KIR2DL1 99/113、KIR2DP1 9/10、MICA/MICB 全部、HLA-DPA2 3/94 等；
  共 107 個樣本、130 個 sample×class（HLA 58、KIR 72）受影響。實際只有 DEL 會觸發，所有片段檔都沒有 INV/DUP 片段。
- **驗證**（1 個測試樣本）：DRB1、KIR2DL1 缺失之後的片段一致率從 0.21–0.32 回到 0.90–1.00；
  KIR2DL1 其中一條 haplotype 的分型改變，修正後與 SR 一致；DRB1 有改變但仍與 SR 不一致，DRB1 可能還有其他問題，待查。
- **重跑**：受影響的 130 個 sample×class 已用修正版重跑；修正前的結果移到 `<ROOT>/results/_pre_svfix_20261127/`
  （清單在該資料夾的 `README.tsv`），不刪除。
- **重跑結果**（2026-11-30）：130 個 task 全部完成，沒有 task 退回舊做法。317 個含 DEL 片段的 haplotype 全部對齊；
  僅 3 條 DRB1 片段的開頭 200 bp 一致率偏低，皆因片段開頭 30 bp 內有插入（逐位比對的限制），不是錯位。
  與 SR 比對（17 個配對樣本）：KIR2DL1 3 位數一致率 92.9% → 96.4%、KIR2DS4 95.8% → 100%；HLA-DRB1 不變（76.5%）。
  修正前的比對結果保留在 `<ROOT>/results/compare_SR_pre_svfix/`。
- **長度驗證**（2026-12-02）：組出的 haplotype 長度應等於「不套 DEL 的 consensus 長度 − 該 haplotype 所有 DEL 的長度（各扣一次）」。
  修正前錯位的 188 條中可比較的 169 條：修正後 169/169 完全等於預期；修正前 144 條剛好少一個 DEL 長度（DEL 被扣兩次）、
  20 條為其他錯誤（例如最後一段被截斷）。其餘 19 條在重跑時第一階段改挑兩個不同 allele，改走雙範本路線，無法比較。
- **適用範圍**：只有第一階段把兩個 allele 判成相同時（`long_read_typing.py` 的 `is_hom()`），才走 `refine_haplotype_pipe.sh`
  的片段圖；兩個 allele 不同時走 `refine_haplotype_2ref_pipe.sh`，沒有片段圖，不受此 bug 影響。
  修正前的單一範本路線中，DEL 區被低深度遮罩（`--mask`）的 haplotype 幾乎不會錯位（bcftools 會跳過遮罩區內的變異，DEL 沒被套用）：
  全部被遮掉 2/94 錯位，至少一個沒被遮掉 186/235 錯位。
- **已知邊界情況**：INS 剛好位於 DEL 起點時，換算後插入序列會落在被刪除的片段中而遺失；屬複雜 SV，應極少見，未處理。

### 9. SpecImmune 重跑結果不完全相同（未處理）

- 第 8 項重跑時發現，與該修正無關的基因（例如 HLA-A、TAP1、DMA）結果也有變化，表示同一份資料跑兩次結果不完全一致。
- 比較重跑前後的最終分型（每個 gene×haplotype 的完整字串）：
  - HLA 不受第 8 項影響的基因：94.7% 完全相同；5.0% 只是並列候選清單的成員或順序不同（有共同的 2-field allele）；0.3% 蛋白層級改變。
  - KIR 不受影響的基因：66.3% 完全相同；32.1% 候選清單不同但有共同的 3 位數 allele；1.5% 蛋白層級改變。
  - 受第 8 項影響的基因：蛋白層級改變約 1%，與上述背景差不多；變化主要在高解析度。
- 推測來源是 phasing 或多執行緒比對的隨機性，尚未查證。解讀時應以 2-field（HLA）或 3 位數（KIR）為主。

### 10. HLA-DRB1 與 SR 不一致的原因（調查結果，未修改）

- 以 reads 直接驗證 17 個配對樣本中的 8 個 DRB1 不一致（抽出的 HLA reads 比對到候選 allele 完整序列，數 identity ≥ 0.99、長度 ≥ 3 kb 的 reads）：
  **6 個是 SpecImmune 判錯**（reads 明確支持 SR 的 allele），**2 個是 SR 判錯**（SR 給的 allele 在 reads 中完全不存在，DQ 連鎖也不符）。
- SpecImmune 出錯的步驟：4 個在第一階段就選錯；2 個第一階段正確，第二階段（組裝 + BLAST）反而改錯。
- **根本原因：DRB1 的 read bin 被旁系／偽基因 reads 汙染。** 分到 DRB1 的 reads 約 60% 與任何 DRB1 allele 的一致率 < 0.95，
  真正的 DRB1 reads 只有 15–20%。這些 reads 在 hg38 上落在 DRB9 區（chr6:32.46–32.48 Mb）與 DRB5 位置（其他 DR haplotype 的 DRB2/7/8 等）。
  SpecImmune 的資料庫（IMGT `hla_gen.fasta`）只有 DRB1/3/4/5 的 genomic 序列，沒有 DRB2/6/7/8/9；read binning 用容許兩端 clip 的
  局部比對 identity（門檻 0.85），這些 reads 便被歸到最相似的 DRB1，干擾第一階段選 allele 與第二階段的 phasing／組裝。
- 可能的修法（尚未實作）：在 read binning 加入 DR 區偽基因的 decoy 序列（例如 hg38 主序列與 alt contig 上的 DRB2/6/7/8/9），
  或對 DRB1 reads 加上「長片段比對一致率」的過濾。細節記在本機 `<ROOT>/notes/`。

### 12. 雙範本路線：被遮罩的 DEL 變成一串 N 而不是被刪除（未處理）

- 第一階段挑出兩個不同 allele 時（`refine_haplotype_2ref_pipe.sh`），DEL 只靠 `bcftools consensus` 套用，沒有片段圖。
  若 DEL 區被低深度遮罩，bcftools 會跳過遮罩區內的變異，該刪除的序列沒有刪，而是留下一串 N。
- 全量 200 樣本：雙範本路線中 HLA 82 個、KIR 101 個 DEL 落在遮罩區（約 10–15%），以 KIR2DL1（70）、HLA-DRB5（61）最多。
- 對分型的影響（BLAST 比對時多出一段 N）尚未評估。

### 11. 報表：`twb_pipeline/05_report.py`

- 產出 Excel（一致率以 SUMIFS 公式從配對明細計算、配對明細修正前後、全部樣本的 LR 分型、支持度標記）與兩張圖：
  `fig1_LR_support`（每個樣本×基因的 reads 支持度，左：有 SR 的樣本，右：僅 LR）、
  `fig2_LR_vs_SR_concordance`（配對樣本的一致性，修正前｜修正後）。
- `python3 05_report.py <id_map.csv> <results_dir> <out_dir> [pre_fix_compare_dir]`，需 conda env `twb_report`（pandas、openpyxl、matplotlib）。
  Excel 與圖的標籤全部為英文。輸出含受試者資料，只放本機。
- 讀 TSV 時要 `keep_default_na=False`：pandas 預設會把 `NA` 字串當缺值，「未偵測到」會被誤判。

### 不需處理的 log 訊息

- 畫 PDF 時 `visualization.py` 的 `TypeError: unsupported format string passed to NoneType.__format__`：只影響圖，不影響分型。
- `WARNING: hg38 not provided`：子步驟未帶 `--hg38` 時印出，hg38 實際有設定。
- `Unexpected base "Y"/"R"`、sklearn `InconsistentVersionWarning`、WhatsHap WARNING：正常。
