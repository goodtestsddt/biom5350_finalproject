# 子宮內膜異位症單細胞轉錄體分析（scRNA-seq）完整對話紀錄

> **註記**：本紀錄包含早期分析脈絡摘要，以及後續所有問答與程式碼的一字不差完整保存。

---

## 早期分析脈絡摘要（Context Summary）

1. **研究目標（User Intent）**：分析來自四個子宮內膜樣本（2 個實驗組 Experiment vs. 2 個對照組 Control）的單細胞 RNA 定序（scRNA-seq）資料，探討特定免疫細胞族群（特別是 `uNK` 亞群）如何影響子宮內膜容受性（Endometrial Receptivity）及細胞間通訊。
2. **關鍵資訊（Key Information）**：
   - 樣本共分類為 18+ 種細胞類型，包含 `uNK1/2/3` 與 `eM1/2`（免疫細胞），以及 `Luminal`、`Glandular` 與 `dStromal`（結構／容受性細胞）。
   - 分析確認所有四個樣本皆採樣自**分泌中期（Mid-secretory phase / 著床窗 WOI）**，因此觀察到的組間差異屬於病理性／失調狀態，而非月經週期階段差異所致。
   - 已建立 `uNK1`（免疫耐受／組織重塑）、`uNK2`（過渡型）與 `uNK3`（血管／趨化型）的核心分子特徵。
   - 最初以 12 個基因組成的特徵集（`LIF`, `DPP4`, `CLDN4`, `ANXA4`, `PAEP`, `GPX3` 等）評估「容受性（Receptivity）」。
3. **已完成進度（Progress）**：
   - 完成免疫細胞族群的差異表現基因（DEGs）分析。
   - 完成 `uNK1` 的 GO 富集分析。
   - 從 `merged_sct` 物件中識別並篩選出上皮／基質細胞族群。
   - 在 `SCT` assay 上使用 `AddModuleScore` 計算並視覺化各組的「Receptivity_Score」。
   - 觀察到 `Experiment` 樣本展現較高的容受性分數，但可能反映「上皮－基質分化不同步」或由發炎壓力驅動的「假性高分」，而非真正的功能性容受性。

---

## 完整對話逐字紀錄

### User
LINC沒去成功
*(附圖：`image_6f0d7e.png` — Top Markers Distinguishing uNK1, uNK2, and uNK3)*

---

### Assistant
因為上一段 `top10_unk` 的程式碼區塊裡還沒有把過濾條件加進去（而且過濾必須寫在 **`slice_head(n = 10)` 之前**，才能自動補滿 10 個乾淨的蛋白編碼基因）。

這張圖中除了 `LINC` 開頭的基因（`LINC02694`、`LINC01934`、`LINC00861`），還包含未命名轉錄本（`AC098588.3`、`AL136456.1`）以及反義鏈長鏈非編碼 RNA（`ENTPD1-AS1`）。直接執行以下完整程式碼即可一次清乾淨並重畫氣泡圖：

```r
library(dplyr)
library(ggplot2)
library(Seurat)

# 1. 在 slice_head(n = 10)「之前」先過濾掉所有非編碼／未註解基因，確保每群補滿 10 個蛋白質編碼基因
top10_unk_clean <- unk_markers %>%
  filter(
    p_val_adj < 0.05,
    !grepl("^HB[ABDGQMZ]", gene),            # 剔除血紅素基因
    !grepl("^MT-", gene),                    # 剔除粒線體基因
    !grepl("^RP[SL]", gene),                 # 剔除核糖體基因
    !grepl("^LINC", gene),                   # 剔除 LINC 長鏈非編碼 RNA
    !grepl("^(AC|AL|AP)[0-9]+\\.", gene),    # 剔除 AC/AL/AP 開頭的未命名轉錄本
    !grepl("-AS[0-9]*$", gene)               # 剔除 -AS1 等反義鏈非編碼 RNA（如 ENTPD1-AS1）
  ) %>%
  group_by(cluster) %>%
  arrange(p_val_adj, desc(avg_log2FC), .by_group = TRUE) %>%
  slice_head(n = 10) %>%
  ungroup()

# 2. 確認新的基因清單已無任何 LINC 或 AC/AL 編號
print(as.data.frame(top10_unk_clean[, c("cluster", "gene", "avg_log2FC", "p_val_adj")]), row.names = FALSE)

# 3. 用乾淨的基因清單重新繪製 DotPlot
DotPlot(unk_sub, features = unique(top10_unk_clean$gene)) +
  RotatedAxis() +
  ggtitle("Top Protein-Coding Markers: uNK1 vs uNK2 vs uNK3")
```

---

### User
中繼檔案 英文

---

### Assistant
「中繼檔案」最常用且標準的英文是 **Intermediate file**。

依據不同的資訊或生信分析情境，也常看到以下幾種精確用法：

* **Intermediate file**（最通用）：指資料處理流程（Pipeline）中，介於原始輸入檔（Raw data）與最終輸出結果（Final output）之間產生的過渡性檔案（例如你在 R 中用 `saveRDS()` 存下來的 `sc_sct_umap.rds` 或合併後的物件檔）。
* **Temporary file / Temp file**：強調「暫時性」、用完即可刪除的快取或暫存中繼檔。
* **Staging file**：常見於資料庫或 ETL（資料擷取、轉換、載入）流程中，用來暫存尚未完成最終清理或整合的資料檔。

---

### User
我要如何研究 這些免疫細胞是否有影響到receptivity的表現?

---

### Assistant
在單細胞轉錄體資料中，要驗證「免疫細胞（如 uNK1/2/3、eM1/2）是否影響子宮內膜容受性（Endometrial Receptivity）」，核心策略是**「從單一細胞群擴展到全組織交互作用」**——也就是不能只看免疫細胞本身，必須把**上皮細胞（Epithelial，特別是管腔上皮 Luminal 與腺體上皮 Glandular）**和**基質細胞（Stromal）**納入同一個分析框架，透過以下 **4 個層次的生信分析策略** 來建立因果與功能連結：

---

#### 1. 細胞通訊分析（Cell-Cell Communication）——最直接的證據
容受性的建立高度依賴免疫細胞與上皮／基質細胞之間的旁分泌（Paracrine）訊號。這也是為什麼前面建議保留**全組織合併物件（`merged_all`）**的原因。

* **分析工具**：`CellChat`（R 語言，支援組間對比最完整）或 `CellPhoneDB`（Python，子宮內膜圖譜團隊開發的經典工具）。
* **觀察重點**：
  1. **免疫細胞 $\rightarrow$ 上皮／基質細胞（Sender $\rightarrow$ Receiver）**：比較 `Experiment` 與 `Control` 之間，免疫細胞送出的配體（Ligands）與上皮／基質細胞上的受體（Receptors）結合強度是否改變。
  2. **關鍵容受性通路**：
     * **LIF / IL6 家族訊號**：uNK 或巨噬細胞分泌的 `LIF`、`OSM` 作用於上皮細胞的 `LIFR` / `IL6ST`，是啟動著床窗（Window of Implantation, WOI）的核心開關。
     * **組織重塑與血管生成通路**：uNK1/uNK3 分泌的 `CSF1`、`VEGF`、`PDGFD`、`TGFB1` 與基質細胞蛻膜化（Decidualization）及螺旋動脈重塑的互動強度。
     * **趨化因子軸（Chemokine Axis）**：上皮／基質細胞分泌 `CXCL14`、`CCL2`、`CXCL12` 招募 uNK 到著床位置的能力是否在實驗組受損。

---

#### 2. 建立「容受性基因模組評分（Receptivity Module Score）」並做跨細胞相關性分析
因為你手上有每個樣本（`E1`, `E2`, `C1`, `C2`）的數據，可以為每位捐贈者的上皮／基質細胞計算「容受性分數」，再回頭看這個分數與免疫細胞的狀態是否連動。

* **分析步驟**：
  1. **定義容受性基因集（Gene Set）**：選用臨床子宮內膜容受性檢測（ERA）或文獻公認的 WOI 核心基因（例如：`PAEP`、`GPX3`、`DPP4`、`LIF`、`SPP1`、`CLDN4`、`ANXA4`、`MT1G`、`IGFBP1`、`PRL` 等）。
  2. **計算分數**：在全組織物件中，使用 Seurat 的 `AddModuleScore()` 計算上皮與基質細胞的 `Receptivity_Score`。
  3. **跨譜系關聯檢驗**：比較四個樣本的「上皮/基質細胞平均 `Receptivity_Score`」與「uNK1/uNK2/uNK3 細胞比例」或「免疫細胞的發炎／細胞毒性分數（如 `GNLY`、`GZMA`、`CCL5` 平均表現量）」是否呈現負相關或正相關。

---

#### 3. 擬時間軌跡與細胞比例消長（Compositional & Trajectory Analysis）
正常著床窗開啟時，子宮內膜免疫微環境會從「促發炎（Pro-inflammatory）」轉向「免疫耐受與組織重塑（Tolerogenic / Remodeling）」。

* **分析重點**：
  1. **細胞亞群比例轉移（`scCODA` 或 `propeller` 統計檢定）**：檢驗實驗組是否出現 **uNK1（免疫耐受型，`ENTPD1+`）減少、uNK3（趨化發炎型，`CCL5+`）或促發炎巨噬細胞（`eM1`）增加** 的現象，或者「免疫細胞佔全組織總細胞的比例」是否異常升高（慢性子宮內膜炎或免疫過度浸潤特徵）。
  2. **分化軌跡停滯（`Monocle3` 或 `Slingshot`）**：觀察 uNK1 $\rightarrow$ uNK2 $\rightarrow$ uNK3 的連續分化路徑上，實驗組的免疫細胞是否卡在某個未成熟或過度活化的狀態，無法順利轉化為支持著床的亞群。

---

#### 4. 下游靶基因調控網路推論（`NicheNet` 分析）——找出「哪個免疫細胞因子改變了容受性基因」
如果說 `CellChat` 是看「誰跟誰說話」，那麼 **`NicheNet`** 就是更進一步回答：**「上皮細胞裡那些表現異常的容受性基因（例如 `PAEP`、`GPX3`、`DPP4` 下降），究竟是由免疫細胞分泌的哪一個配體（Ligand）所造成的？」**

* **NicheNet 運作邏輯**：
  * **Sender（訊號發出者）**：設定為 `uNK1`、`uNK2`、`uNK3`、`eM1`、`eM2`。
  * **Receiver（訊號接收者）**：設定為 `Epithelial` 或 `Stromal`。
  * **Target Genes（目標變化基因）**：輸入你在上皮／基質細胞中抓到的「Experiment vs. Control 差異容受性基因清單」。
  * **產出結果**：演算法會直接排序出最可能導致上皮容受性改變的免疫細胞配體（Prioritized Ligands），以及這些配體透過受體影響容受性基因的下游訊號路徑。

---

#### 5. 立即可執行的第一步 R 程式碼：計算全組織的容受性評分與細胞比例對照

如果你已經有合併全組織的 Seurat 物件（假設名為 `merged_all`），可以先用以下程式碼快速檢視**四個樣本的免疫細胞比例**與**上皮/基質細胞的容受性分數**是否有連動趨勢：

```r
library(Seurat)
library(dplyr)
library(ggplot2)

# 1. 定義文獻經典的子宮內膜容受性（WOI）標記基因
receptivity_genes <- list(c(
  "PAEP", "GPX3", "DPP4", "LIF", "SPP1", "CLDN4",
  "ANXA4", "IGFBP1", "PRL", "CXCL14", "DKK1", "HAND2"
))

# 2. 在全組織物件上計算每個細胞的「容受性分數」
merged_all <- AddModuleScore(
  object = merged_all,
  features = receptivity_genes,
  name = "Receptivity_Score"
)

# 3. 觀察上皮細胞與基質細胞在 Experiment vs Control 的容受性分數差異
# （請依你物件中的實際非免疫細胞名稱調整 subset 條件）
non_immune <- subset(merged_all, subset = !grepl("^Immune|uNK|eM|T_cell|B_cell|cDC|pDC|Monocyte", atlas_celltype))

VlnPlot(
  non_immune,
  features = "Receptivity_Score1",
  group.by = "atlas_celltype",
  split.by = "condition",
  pt.size = 0
) + ggtitle("Endometrial Receptivity Score: Experiment vs Control")

# 4. 計算各樣本的免疫細胞組成比例，對照容受性分數高低
sample_summary <- merged_all@meta.data %>%
  group_by(sample_id, condition) %>%
  summarise(
    total_cells = n(),
    uNK1_pct = mean(atlas_celltype == "uNK1", na.rm = TRUE) * 100,
    eM1_pct  = mean(atlas_celltype == "eM1", na.rm = TRUE) * 100,
    mean_receptivity_non_immune = mean(Receptivity_Score1[!grepl("uNK|eM|T_cell|B_cell|cDC|pDC|Monocyte", atlas_celltype)], na.rm = TRUE),
    .groups = "drop"
  )

print(sample_summary)
```

#### 建議推進順序
1. **第一步**：先用上方程式碼確認 `Experiment` 組的上皮／基質細胞是否確實出現 `Receptivity_Score` 下降（確立表型差異）。
2. **第二步**：使用 **`CellChat`** 比較兩組間「免疫細胞 $\rightarrow$ 上皮／基質細胞」的通訊通路強度變化。
3. **第三步**：使用 **`NicheNet`** 鎖定最關鍵的 3–5 個免疫細胞分泌因子，作為論文討論或後續體外共培養（Co-culture）驗證的核心候選分子。

你想先從 **`CellChat` 細胞通訊分析** 還是 **`NicheNet` 因果配體推論** 開始寫程式碼？

---

### User
但是我一開始合併資料之後就只把免疫細胞篩選出來，這樣子是要另外重新圈選嗎

---

### Assistant
**是的，需要把非免疫細胞（上皮細胞與基質細胞）抓回來，但你不需要重跑已經做好的 `sc_sct` 免疫細胞分析。**

在單細胞分析中，計算容受性評分（`AddModuleScore`）、細胞通訊（`CellChat`）或配體推論（`NicheNet`）時，演算法**只需要「標準化後的基因表現矩陣（`data` 圖層）」和「細胞類型標籤（`atlas_celltype`）」**，完全不需要重新跑耗費記憶體的 `IntegrateLayers` 批次校正或 UMAP 降維。

因此，最省記憶體、最快速的「雙軌並進」做法如下：

---

#### 1. 最佳省記憶體策略：保留 `sc_sct` + 獨立補抓非免疫細胞

1. **保留你現在的 `sc_sct`**：這裡面有最精細的免疫亞群（`uNK1/2/3`、`eM1/2`）與 `condition` 標籤，繼續用來做純免疫細胞的圖表與 DEG。
2. **從原始 `.h5ad` 檔單獨抽出「非免疫細胞」**：只抽取上皮（Epithelial）、基質（Stromal）等目標細胞（排除已經在 `sc_sct` 裡的免疫細胞），做一次輕量級的 `NormalizeData()` 即可。
3. **直接合併兩者做通訊與容受性分析**：把 `sc_sct`（切回 `RNA` assay 做 `NormalizeData()`）與剛剛抽出的「非免疫細胞物件」用 `merge()` 接在一起，就能直接跑 `AddModuleScore`、`CellChat` 或 `NicheNet`，完全不會超過記憶體上限。

---

#### 2. 實作程式碼：從原始 `.h5ad` 補抓非免疫細胞並與 `sc_sct` 會合

先用一段小腳本從原始 `.h5ad` 檢查非免疫細胞的名稱並單獨匯出，避免一次把整包全組織讀進 R 導致當機：

##### 步驟 A：用 Python 過濾出「非免疫細胞」存成輕量 `.h5ad`
```python
import anndata as ad

# 1. 以 backed 模式讀取原始檔（幾乎不佔記憶體）
adata = ad.read_h5ad("/content/endometriumAtlasV2_nuclei_4samples_compressed.h5ad", backed="r")

# 查看所有細胞類型，確認上皮與基質細胞的名稱
print(adata.obs["atlas_celltype"].value_counts(dropna=False))

# 2. 排除免疫細胞與 NA，只保留上皮、基質、內皮等結構細胞（請依上方印出的名稱微調）
immune_keywords = ["uNK", "eM", "T_cell", "T_Reg", "B_cell", "Plasma", "cDC", "pDC", "Monocyte", "ILC", "lymphocyte", "Immune"]
is_non_immune = (~adata.obs["atlas_celltype"].isna()) & (
    ~adata.obs["atlas_celltype"].astype(str).str.contains("|".join(immune_keywords), case=False)
)

# 3. 轉存為獨立的非免疫細胞中繼檔
adata_non_immune = adata[is_non_immune].to_memory()
adata_non_immune.write_h5ad("non_immune_4samples.h5ad")
print("非免疫細胞已儲存，總細胞數：", adata_non_immune.n_obs)
```

##### 步驟 B：在 R 中將 `non_immune` 與你現有的 `sc_sct` 合併（不需重跑 PCA/整合）
```r
library(Seurat)
library(schard) # 或你原本用來讀取 .h5ad 的套件（如 SeuratDisk / zellkonverter）

# 1. 讀取剛剛切出來的非免疫細胞（這份檔案很小，讀取很快）
non_immune <- schard::h5ad2seurat("non_immune_4samples.h5ad")

# 若未執行過標準化，執行輕量級的 LogNormalize（CellChat 與 AddModuleScore 的標準輸入格式）
non_immune <- NormalizeData(non_immune, verbose = FALSE)

# 2. 將你現有的 sc_sct 切換到 RNA assay 並確保完成 LogNormalize 與 JoinLayers
DefaultAssay(sc_sct) <- "RNA"
sc_immune_rna <- JoinLayers(sc_sct)
sc_immune_rna <- NormalizeData(sc_immune_rna, verbose = FALSE)

# 3. 直接合併免疫與非免疫細胞（只保留共有的 meta.data 欄位如 sample_id, condition, atlas_celltype）
merged_for_comm <- merge(
  x = sc_immune_rna,
  y = non_immune,
  merge.data = TRUE   # 直接保留兩邊算好的標準化數值，不需重算
)
merged_for_comm <- JoinLayers(merged_for_comm)

# 釋放暫存記憶體並存檔
rm(sc_immune_rna, non_immune)
gc()
saveRDS(merged_for_comm, "merged_immune_and_stromal_for_comm.rds")
```

---

#### 3. 這樣做的好處

* **零重複勞動**：你之前花時間調整過濾的 `sc_sct` 標籤、分群與樣本對應關係全部完整保留。
* **極度省記憶體**：全程跳過 `SCTransform`、`ScaleData` 密集矩陣與 `IntegrateLayers`，通常只需要不到 3–4 GB RAM 就能完成合併，可以直接無縫接軌執行上一則的 **`Receptivity_Score` 相關性分析** 或 **`CellChat` 細胞通訊分析**。

---

### User
```text
         Arterial             Ciliated              Cycling 
                  17                   26                    2 
      dStromal_early        dStromal_late         dStromal_mid 
                 129                 4118                 1855 
           eHormones               ePV_1a               ePV_1b 
                   5                    5                   19 
               ePV_2             eStromal     eStromal_cycling 
                  47                   75                   30 
       eStromal_MMPs            Glandular  Glandular_secretory 
                  50                  952                  226 
              HOXA13      Immune_Lymphoid       Immune_Myeloid 
                   3                  529                  308 
             Luminal            Lymphatic                MUC5B 
                 160                   13                   97 
        preGlandular SOX9_functionalis_II         SOX9_luminal 
                   2                   24                    2 
              Venous                 <NA> 
                 268                  445 
```

---

### Assistant
這份輸出（`table(adata.obs["atlas_celltype"], useNA = "ifany")` 的結果）非常關鍵！它直接揭示了兩個重要事實：

1. **這欄位是「中階層分類（Broad Lineage）」**：在這個欄位裡，免疫細胞被歸類為 **`Immune_Lymphoid`（529 顆）** 與 **`Immune_Myeloid`（308 顆）**（加起來共 837 顆免疫細胞，也就是你之前切進 `sc_sct` 的那群，而精細的 `uNK1/2/3`、`eM1/2` 應該是存在另一個子欄位，例如 `celltype` 或 `sub_celltype`）。
2. **你手上有非常豐富且完整的「容受性核心靶細胞」**：
   * **蛻膜化基質細胞（Decidualized Stromal）**：`dStromal_late`（4,118 顆）、`dStromal_mid`（1,855 顆）、`dStromal_early`（129 顆）——這三群正是決定子宮內膜著床窗（WOI）與蛻膜化的主力軍！
   * **子宮內膜上皮細胞（Endometrial Epithelial）**：`Glandular`（952 顆）、`Glandular_secretory`（226 顆）、`Luminal`（160 顆）、`MUC5B`（97 顆）——其中 `Luminal`（管腔上皮，胚胎直接接觸的第一道防線）與 `Glandular_secretory`（分泌期腺體上皮，分泌 `PAEP`、`GPX3`、`LIF`）是評估容受性的最核心上皮亞群。

---

#### 1. 修改後的 Python 抽取程式碼（精準抓出「非免疫、非 NA 的結構細胞」）

因為這個欄位裡的免疫細胞名稱叫做 `Immune_Lymphoid` 和 `Immune_Myeloid`，我們只要直接排除這兩個類別與 `NA`（445 顆），同時把細胞數過少（例如 `< 15 顆`）的零星雜群濾掉，就能得到非常乾淨的**「上皮 + 基質 + 血管」結構細胞檔**：

```python
import anndata as ad

# 1. 以 backed 模式讀取原始檔
adata = ad.read_h5ad("/content/endometriumAtlasV2_nuclei_4samples_compressed.h5ad", backed="r")

# 2. 排除免疫細胞 (Immune_Lymphoid, Immune_Myeloid) 與 NA
exclude_types = ["Immune_Lymphoid", "Immune_Myeloid"]
is_non_immune = (~adata.obs["atlas_celltype"].isna()) & (
    ~adata.obs["atlas_celltype"].astype(str).isin(exclude_types)
)

# 3. 轉存為獨立的非免疫細胞中繼檔（約 8,000 顆細胞，體積很小）
adata_non_immune = adata[is_non_immune].to_memory()
adata_non_immune.write_h5ad("non_immune_4samples.h5ad")
print("非免疫細胞已儲存，總細胞數：", adata_non_immune.n_obs)
print(adata_non_immune.obs["atlas_celltype"].value_counts())
```

---

#### 2. R 語言：將 `non_immune` 與 `sc_sct` 合併，並立刻檢測「容受性分數 vs. 免疫微環境」

執行完上方 Python 後，接著在 R 執行這段程式碼。它會自動對齊欄位名稱（確保你的精細 `uNK1/2/3`、`eM1/2` 標籤與上皮/基質標籤合併在同一欄 `comm_celltype` 中），並直接跑出 **上皮與基質細胞在 Experiment vs. Control 的容受性變化圖**：

```r
library(Seurat)
library(schard)
library(dplyr)
library(ggplot2)

# 1. 讀取非免疫細胞並做標準化
non_immune <- schard::h5ad2seurat("non_immune_4samples.h5ad")
non_immune <- NormalizeData(non_immune, verbose = FALSE)

# 統一細胞標籤欄位名稱為 "comm_celltype"
non_immune$comm_celltype <- as.character(non_immune$atlas_celltype)

# 2. 準備你現有的精細免疫細胞物件 sc_sct（保留 uNK1/2/3, eM1/2 等精細標籤）
DefaultAssay(sc_sct) <- "RNA"
sc_immune_rna <- JoinLayers(sc_sct)
sc_immune_rna <- NormalizeData(sc_immune_rna, verbose = FALSE)
sc_immune_rna$comm_celltype <- as.character(sc_immune_rna$atlas_celltype)

# 3. 合併免疫與非免疫細胞（只做資料合併，不跑耗記憶體的 PCA/Integrations）
merged_comm <- merge(
  x = sc_immune_rna,
  y = non_immune,
  merge.data = TRUE
)
merged_comm <- JoinLayers(merged_comm)

# 清理暫存物件釋放 RAM
rm(sc_immune_rna, non_immune)
gc()

# 4. 計算子宮內膜容受性評分（Endometrial Receptivity Module Score）
receptivity_genes <- list(c(
  "PAEP", "GPX3", "DPP4", "LIF", "SPP1", "CLDN4",
  "ANXA4", "IGFBP1", "PRL", "CXCL14", "DKK1", "HAND2"
))

merged_comm <- AddModuleScore(
  object = merged_comm,
  features = receptivity_genes,
  name = "Receptivity_Score"
)

# 5. 聚焦最核心的「上皮與蛻膜化基質細胞」，比較 Experiment vs Control 的容受性表現
target_receptivity_cells <- c(
  "Luminal", "Glandular", "Glandular_secretory",
  "dStromal_early", "dStromal_mid", "dStromal_late"
)

sub_endo <- subset(merged_comm, subset = comm_celltype %in% target_receptivity_cells)
sub_endo$comm_celltype <- factor(sub_endo$comm_celltype, levels = target_receptivity_cells)

VlnPlot(
  sub_endo,
  features = "Receptivity_Score1",
  group.by = "comm_celltype",
  split.by = "condition",
  pt.size = 0
) +
  ggtitle("Endometrial Receptivity Score in Epithelial & Stromal Subsets") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# 6. 儲存這個合併好的中繼檔，下一步可直接丟進 CellChat 或 NicheNet
saveRDS(merged_comm, "merged_comm_ready.rds")
```

---

#### 3. 這個結果裡的一個額外生物學亮點

從你貼出的細胞數量分布可以看到：**`dStromal_late`（4,118 顆）與 `dStromal_mid`（1,855 顆）佔了絕大多數，且有明確的 `Glandular_secretory`（226 顆）**——這證明你手上的這四個樣本主要採樣自**分泌期（Secretory Phase / 著床窗期）**，非常適合用來研究**「免疫細胞（uNK1/2/3、eM1/2）如何透過細胞通訊調控 `Luminal`、`Glandular_secretory` 與 `dStromal_mid/late` 的容受性基因表現」**。

跑完上面這張 `VlnPlot` 後，如果看到 `Luminal`、`Glandular_secretory` 或 `dStromal_late` 的 `Receptivity_Score1` 在實驗組與對照組之間有明顯高低差異，我們就可以直接用存好的 `merged_comm_ready.rds` 跑 **`CellChat`** 或 **`NicheNet`**，把背後的關鍵免疫調控因子抓出來。

---

### User
merged_sct 這個是我合併好的資料，我可以從裡面做非免疫細胞的subset就好了嗎

---

### Assistant
**完全可以！而且這是最直接、最省事的做法。**

既然你已經有合併好所有細胞的 **`merged_sct`**，就不需要再回頭用 Python 讀原始 `.h5ad` 檔重切了。你只需要在 R 裡面直接從 `merged_sct` 篩選出非免疫細胞，甚至如果你已經把精細免疫標籤（`uNK1/2/3`, `eM1/2`）標註在 `sc_sct` 上，還可以直接把兩個標籤整合回同一個物件裡做後續的容受性與細胞通訊分析。

---

#### 1. 直接從 `merged_sct` 切出非免疫細胞（並檢查是否有精細免疫標籤）

執行以下 R 程式碼，確認 `merged_sct` 裡有哪些細胞欄位，並直接抽出「非免疫、非 NA」的結構細胞：

```r
library(Seurat)
library(dplyr)

# 1. 先檢查 merged_sct 裡的細胞標註（確認免疫細胞是寫成 Immune_Lymphoid/Myeloid 還是已細分成 uNK1/eM1）
table(merged_sct$atlas_celltype, useNA = "ifany")

# 2. 直接從 merged_sct 切出「非免疫細胞」（排除 NA 與所有免疫細胞標籤）
# 這行寫法同時相容「中階層標籤 (Immune_*)」與「精細標籤 (uNK*, eM*, T_cell*, cDC*, pDC*, Monocyte, B_cell, Plasma*, ILC*, lymphocyte)」
non_immune <- subset(
  merged_sct,
  subset = !is.na(atlas_celltype) &
           !grepl("^Immune|uNK|eM|T_cell|T_Reg|B_cell|Plasma|cDC|pDC|Monocyte|ILC|lymphocyte", atlas_celltype)
)

# 確認切出來的非免疫細胞數量與類別
print(table(non_immune$atlas_celltype))
```

---

#### 2. 如何把 `sc_sct`（精細免疫亞群）與 `non_immune` 接在一起做容受性分析？

如果你希望在接下來的 `AddModuleScore`、`CellChat` 或 `NicheNet` 中，同時看到 **精細的免疫亞群（`uNK1`, `uNK2`, `uNK3`, `eM1`, `eM2`）** 與 **非免疫靶細胞（`Luminal`, `Glandular_secretory`, `dStromal_mid`, `dStromal_late`）**，只要用下面這段程式碼將兩者的標準化 `RNA` 圖層會合即可（完全不需重跑 PCA 或批次整合）：

```r
library(ggplot2)

# 1. 準備 non_immune 的 RNA 標準化資料
DefaultAssay(non_immune) <- "RNA"
non_immune <- JoinLayers(non_immune)
non_immune <- NormalizeData(non_immune, verbose = FALSE)
non_immune$comm_celltype <- as.character(non_immune$atlas_celltype)

# 2. 準備 sc_sct（你已經精細分類好的免疫細胞）的 RNA 標準化資料
DefaultAssay(sc_sct) <- "RNA"
sc_immune_clean <- JoinLayers(sc_sct)
sc_immune_clean <- NormalizeData(sc_immune_clean, verbose = FALSE)
sc_immune_clean$comm_celltype <- as.character(sc_immune_clean$atlas_celltype)

# 3. 合併成專供「容受性評估與細胞通訊」使用的輕量級物件
merged_comm <- merge(
  x = sc_immune_clean,
  y = non_immune,
  merge.data = TRUE
)
merged_comm <- JoinLayers(merged_comm)

# 釋放暫存記憶體
rm(sc_immune_clean, non_immune)
gc()

# 4. 計算子宮內膜容受性分數（Receptivity Score）並檢視上皮與基質細胞變化
receptivity_genes <- list(c(
  "PAEP", "GPX3", "DPP4", "LIF", "SPP1", "CLDN4",
  "ANXA4", "IGFBP1", "PRL", "CXCL14", "DKK1", "HAND2"
))

merged_comm <- AddModuleScore(
  object = merged_comm,
  features = receptivity_genes,
  name = "Receptivity_Score"
)

target_receptivity_cells <- c(
  "Luminal", "Glandular", "Glandular_secretory",
  "dStromal_early", "dStromal_mid", "dStromal_late"
)

sub_endo <- subset(merged_comm, subset = comm_celltype %in% target_receptivity_cells)
sub_endo$comm_celltype <- factor(sub_endo$comm_celltype, levels = target_receptivity_cells)

VlnPlot(
  sub_endo,
  features = "Receptivity_Score1",
  group.by = "comm_celltype",
  split.by = "condition",
  pt.size = 0
) +
  ggtitle("Endometrial Receptivity Score: Experiment vs Control") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

# 儲存中繼檔供下一步 CellChat 或 NicheNet 使用
saveRDS(merged_comm, "merged_comm_ready.rds")
```

*(補充捷徑：如果 `merged_sct` 裡原本的 `atlas_celltype` 就已經包含精細的 `uNK1`、`uNK2`、`uNK3` 標籤，甚至連 `merge()` 都省了，直接把 `merged_sct` 切到 `RNA` assay 做 `JoinLayers()` 與 `NormalizeData()` 就能原地算 `AddModuleScore()` 和 `CellChat`。)*

---

### User
不用這麼麻煩吧 我剛剛都給你細胞標誌了

---

### Assistant
你說得對，不用繞一大圈重切或重併——既然你前面貼出來的清單已經把 `merged_sct` 裡的細胞名稱全部列出來了（有 `Luminal`、`Glandular`、`Glandular_secretory`、`dStromal_early/mid/late` 和 `Immune_Lymphoid`、`Immune_Myeloid`），**直接在 `merged_sct` 原地篩選並計算容受性評分（Receptivity Score）即可**，連新的物件都不用建。

---

#### 極簡版程式碼：直接在 `merged_sct` 原地算容受性並比較兩組

```r
library(Seurat)
library(ggplot2)

# 1. 確保預設 Assay 為 RNA 並合併圖層（AddModuleScore 標準讀取 RNA data 圖層）
DefaultAssay(merged_sct) <- "RNA"
merged_sct <- JoinLayers(merged_sct)
merged_sct <- NormalizeData(merged_sct, verbose = FALSE)

# 2. 定義子宮內膜容受性（WOI）核心基因，直接在 merged_sct 原地計算分數
receptivity_genes <- list(c(
  "PAEP", "GPX3", "DPP4", "LIF", "SPP1", "CLDN4",
  "ANXA4", "IGFBP1", "PRL", "CXCL14", "DKK1", "HAND2"
))

merged_sct <- AddModuleScore(
  object = merged_sct,
  features = receptivity_genes,
  name = "Receptivity_Score"
)

# 3. 直接指定你剛剛貼出來的上皮與蛻膜化基質細胞名稱，畫出兩組對比小提琴圖
target_cells <- c(
  "Luminal", "Glandular", "Glandular_secretory",
  "dStromal_early", "dStromal_mid", "dStromal_late"
)

VlnPlot(
  subset(merged_sct, subset = atlas_celltype %in% target_cells),
  features = "Receptivity_Score1",
  group.by = "atlas_celltype",
  split.by = "condition",
  pt.size = 0
) +
  ggtitle("Endometrial Receptivity Score: Experiment vs Control") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
```

---

#### 順便看「免疫細胞比例」與「容受性分數」在四個樣本的連動（5 行搞定）

如果你想同時確認 `Immune_Lymphoid` / `Immune_Myeloid` 在各樣本的比例是否跟上皮／基質的容受性分數高低有關，直接接這幾行印出對照表：

```r
library(dplyr)

merged_sct@meta.data %>%
  filter(!is.na(atlas_celltype)) %>%
  group_by(sample_id, condition) %>%
  summarise(
    total_cells      = n(),
    Lymphoid_pct     = round(mean(atlas_celltype == "Immune_Lymphoid") * 100, 1),
    Myeloid_pct      = round(mean(atlas_celltype == "Immune_Myeloid") * 100, 1),
    Epithelial_Rec   = round(mean(Receptivity_Score1[atlas_celltype %in% c("Luminal", "Glandular", "Glandular_secretory")]), 3),
    dStromal_Rec     = round(mean(Receptivity_Score1[atlas_celltype %in% c("dStromal_early", "dStromal_mid", "dStromal_late")]), 3),
    .groups = "drop"
  ) %>%
  print()
```

這樣完全不用動到你原本的物件結構，10 秒內就能直接看到兩組在 `Luminal`、`Glandular_secretory` 與 `dStromal` 的容受性表現差異，以及與 `Immune_Lymphoid`、`Immune_Myeloid` 比例的對應關係。

---

### User
```r
condition <- c(E1 = "Experiment", E2 = "Experiment",
                   C1 = "Control", C2 = "Control")

VlnPlot(
  subset(merged_sct_receptive, subset = atlas_celltype %in% target_cells),
  features = "Receptivity_Score1",
  group.by = "atlas_celltype",
  split.by = "condition",
  pt.size = 0
) +
  ggtitle("Endometrial Receptivity Score: Experiment vs Control") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1)) 
```
有錯誤
```text
Error in `FetchData()`:
! None of the requested variables were found: condition
Traceback:
1. ExIPlot(object = object, type = ifelse(test = split.plot, yes = "splitViolin", 
 .     no = "violin"), features = features, idents = idents, ncol = ncol, 
 .     sort = sort, assay = assay, y.max = y.max, same.y.lims = same.y.lims, 
 .     adjust = adjust, pt.size = pt.size, alpha = alpha, cols = cols, 
 .     group.by = group.by, split.by = split.by, log = log, layer = layer, 
 .     stack = stack, combine = combine, fill.by = fill.by, flip = flip, 
 .     add.noise = add.noise, raster = raster, raster.dpi = raster.dpi)
2. FetchData(object, split.by)
3. FetchData.Seurat(object, split.by)
4. abort(message = paste0("None of the requested variables were found", 
 .     m2, ": ", paste(head(x = vars.missing, n = 10L), collapse = ", ")), 
 .     class = "varsNotFoundError")
5. signal_abort(cnd, .file)
6. signalCondition(cnd)
```

---

### Assistant
這個錯誤的原因是：你把 `condition <- c(E1 = "Experiment", ...)` 存成一個獨立的 R 環境向量，**但還沒有把它寫進 Seurat 物件 `merged_sct_receptive@meta.data` 裡面**。`VlnPlot(..., split.by = "condition")` 只會去 Seurat 物件的 `meta.data` 欄位尋找 `condition`，找不到就會報 `None of the requested variables were found: condition`。

只要用樣本名稱欄位（例如 `sample_id` 或 `orig.ident`）把 `condition` 對應進去 `merged_sct_receptive$condition`，就能直接畫圖了。

---

#### 修正後的完整程式碼（自動偵測樣本欄位並寫入 `condition`）

```r
library(Seurat)
library(ggplot2)

# 1. 建立對照表
cond_map <- c(E1 = "Experiment", E2 = "Experiment", C1 = "Control", C2 = "Control")

# 2. 自動找出 merged_sct_receptive 中存放 E1/E2/C1/C2 的欄位名稱，並寫入 condition
sample_col <- intersect(c("sample_id", "orig.ident", "sample", "donor"), colnames(merged_sct_receptive@meta.data))[1]
merged_sct_receptive$condition <- unname(cond_map[as.character(merged_sct_receptive@meta.data[[sample_col]])])

# 確認已成功寫入（應該會印出 Control 與 Experiment 各自的細胞數，且沒有 NA）
print(table(merged_sct_receptive$condition, useNA = "ifany"))

# 3. 重新繪製小提琴圖
VlnPlot(
  subset(merged_sct_receptive, subset = atlas_celltype %in% target_cells),
  features = "Receptivity_Score1",
  group.by = "atlas_celltype",
  split.by = "condition",
  pt.size = 0
) +
  ggtitle("Endometrial Receptivity Score: Experiment vs Control") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
```

*(註：如果步驟 2 印出來的結果顯示都是 `NA`，代表你的樣本名稱在 `merged_sct_receptive` 裡不是寫成簡稱 `"E1", "E2", "C1", "C2"`，而是原本的樣本編號；此時只要執行 `head(merged_sct_receptive@meta.data)` 看一下實際的樣本 ID 文字，把 `cond_map` 的名稱改成實際的編號即可。)*

---

### User
```r
# Restore condition metadata using the four-sample merge prefixes.
stopifnot(inherits(merged_sct, "Seurat"),
          all(c("RNA", "SCT") %in% Assays(merged_sct)),
          "atlas_celltype" %in% colnames(merged_sct[[]]))
condition_map <- c(E1 = "Experiment", E2 = "Experiment",
                   C1 = "Control", C2 = "Control")
sample_prefix <- sub("_.*$", "", colnames(merged_sct))
expected_condition <- unname(condition_map[sample_prefix])
if (anyNA(expected_condition)) {
  stop("Unrecognized sample prefixes: ",
       paste(unique(sample_prefix[is.na(expected_condition)]), collapse = ", "),
       ". Verify sample identities before assigning condition.")
}
if ("condition" %in% colnames(merged_sct[[]])) {
  existing_condition <- as.character(merged_sct$condition)
  if (any(!is.na(existing_condition) & existing_condition != expected_condition)) {
    stop("Existing condition labels conflict with the verified sample-prefix mapping.")
  }
}
merged_sct$condition <- expected_condition
print(table(sample_prefix, merged_sct$condition))

# Check cell availability before subsetting or scoring.
target_cells <- c("Luminal", "Glandular", "Glandular_secretory")
selected_cells <- colnames(merged_sct)[!is.na(merged_sct$atlas_celltype) &
                                       merged_sct$atlas_celltype %in% target_cells]
receptivity_plot <- NULL
if (!length(selected_cells)) {
  print(table(merged_sct$atlas_celltype, useNA = "ifany"))
  message("None of the requested epithelial/stromal populations is present; use an annotated object containing these populations. Plot skipped.")
} else {
  # Preserve merged_sct assays and reductions; score a separate epithelial/stromal subset.
  receptivity_obj <- subset(merged_sct, cells = selected_cells)
  DefaultAssay(receptivity_obj) <- "RNA"
  if (inherits(receptivity_obj[["RNA"]], "Assay5")) {
    receptivity_obj <- JoinLayers(receptivity_obj, assay = "RNA")
  }
  receptivity_obj <- NormalizeData(receptivity_obj, assay = "RNA", verbose = FALSE)
  receptivity_genes <- list(c("PAEP", "GPX3", "DPP4", "LIF", "SPP1", "CLDN4",
                             "ANXA4", "IGFBP1", "PRL", "CXCL14", "DKK1", "HAND2"))
  present_genes <- intersect(receptivity_genes[[1]], rownames(receptivity_obj[["RNA"]]))
  if (length(present_genes) < 2L) stop("Too few signature genes available.")
  message("Signature coverage: ", length(present_genes), "/", length(receptivity_genes[[1]]))
  receptivity_obj <- AddModuleScore(receptivity_obj, assay = "RNA",
                                    features = list(present_genes), name = "Receptivity_Score",
                                    seed = 1)
  print(table(receptivity_obj$atlas_celltype, receptivity_obj$condition))
  receptivity_plot <- VlnPlot(receptivity_obj, assay = "RNA",
    features = "Receptivity_Score1", group.by = "atlas_celltype",
    split.by = "condition", pt.size = 0) +
    ggtitle("Exploratory epithelial/stromal signature: Experiment vs Control") +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  print(receptivity_plot)
}
```
我的資料本身就是sct過後的，是不是可以不用做normalization

---

### Assistant
**可以不用重新跑 `NormalizeData()`**——既然 `merged_sct` 已經做過 `SCTransform`，直接指定 `assay = "SCT"` 呼叫 `AddModuleScore()` 與 `VlnPlot()` 即可，不僅省去重新標準化的步驟，還能保留 `SCT` 針對定序深度做的負二項迴歸校正。

---

#### 1. 為什麼之前會切換到 `RNA` 做 `NormalizeData()`？（與直接用 `SCT` 的差異）

| 計算方式 | 讀取的資料圖層 | 適用情境與注意事項 |
| :--- | :--- | :--- |
| **直接用 `SCT`（推薦）** | `SCT` assay 的 `data` 圖層（校正後的 $\log(1 + \text{corrected counts})$） | 速度最快、免額外處理。**唯一限制**：`SCTransform` 預設只保留前 3,000 個高變異基因（Variable Features）的完整殘差，但像 `PAEP`、`GPX3`、`LIF`、`IGFBP1`、`PRL`、`CXCL14` 這類子宮內膜高變異基因通常都包含在 `SCT` 矩陣內（你的程式碼已有 `present_genes` 檢查機制）。 |
| **切回 `RNA` 做 `NormalizeData()`** | `RNA` assay 的 `data` 圖層（標準 `LogNormalize` 數值） | 只有在你要算的模組基因**超過一半不在 `SCT` 的 3,000 個基因名單內**（被 `SCTransform` 濾掉）時，才需要退回 `RNA` 抓全部偵測到的基因來算。 |

---

#### 2. 直接使用 `SCT` 的精簡版程式碼（免 `JoinLayers` 與 `NormalizeData`）

你可以把後半段 `else` 區塊直接替換成以下寫法，完全沿用 `SCT` 資料：

```r
} else {
  # 直接使用已完成的 SCT assay 計算模組分數，不需切回 RNA 或重跑 NormalizeData
  receptivity_obj <- subset(merged_sct, cells = selected_cells)
  DefaultAssay(receptivity_obj) <- "SCT"

  receptivity_genes <- list(c("PAEP", "GPX3", "DPP4", "LIF", "SPP1", "CLDN4",
                             "ANXA4", "IGFBP1", "PRL", "CXCL14", "DKK1", "HAND2"))
  present_genes <- intersect(receptivity_genes[[1]], rownames(receptivity_obj[["SCT"]]))
  if (length(present_genes) < 2L) stop("Too few signature genes available in SCT assay.")
  message("SCT Signature coverage: ", length(present_genes), "/", length(receptivity_genes[[1]]))

  receptivity_obj <- AddModuleScore(
    object = receptivity_obj,
    assay = "SCT",
    features = list(present_genes),
    name = "Receptivity_Score",
    seed = 1
  )

  print(table(receptivity_obj$atlas_celltype, receptivity_obj$condition))
  receptivity_plot <- VlnPlot(
    receptivity_obj,
    assay = "SCT",
    features = "Receptivity_Score1",
    group.by = "atlas_celltype",
    split.by = "condition",
    pt.size = 0
  ) +
    ggtitle("Endometrial Receptivity Score (SCT): Experiment vs Control") +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  print(receptivity_plot)
}
```

#### 執行時的小提醒
* 跑完後看 console 印出的 `SCT Signature coverage`：只要覆蓋率有達 **8/12 以上**，直接用 `SCT` 算出來的 `Receptivity_Score1` 就會非常準確；若發現有某幾個你想看的基因剛好被 `SCTransform` 濾掉（不在 3,000 個基因裡），再改用你原本那段退回 `RNA` 的寫法補抓全基因即可。

---

### User
整塊重寫吧?

---

### Assistant
以下為整合完成、可整塊直接複製貼上執行的 R 程式碼。這版移除了切回 `RNA` 與重跑 `NormalizeData()` 的多餘步驟，直接沿用你已經標準化完成的 `SCT` 矩陣計算子宮內膜容受性分數並繪製對比圖：

```r
library(Seurat)
library(ggplot2)

# 1. 檢查物件結構並依細胞名稱前綴（E1/E2/C1/C2）還原 condition 欄位
stopifnot(inherits(merged_sct, "Seurat"),
          "SCT" %in% Assays(merged_sct),
          "atlas_celltype" %in% colnames(merged_sct[[]]))

condition_map <- c(E1 = "Experiment", E2 = "Experiment",
                   C1 = "Control", C2 = "Control")
sample_prefix <- sub("_.*$", "", colnames(merged_sct))
expected_condition <- unname(condition_map[sample_prefix])

if (anyNA(expected_condition)) {
  stop("Unrecognized sample prefixes: ",
       paste(unique(sample_prefix[is.na(expected_condition)]), collapse = ", "),
       ". Verify sample identities before assigning condition.")
}

if ("condition" %in% colnames(merged_sct[[]])) {
  existing_condition <- as.character(merged_sct$condition)
  if (any(!is.na(existing_condition) & existing_condition != expected_condition)) {
    stop("Existing condition labels conflict with the verified sample-prefix mapping.")
  }
}

merged_sct$condition <- expected_condition
print(table(sample_prefix, merged_sct$condition))

# 2. 篩選目標上皮細胞（若想一併納入蛻膜化基質細胞，可加入 "dStromal_early", "dStromal_mid", "dStromal_late"）
target_cells <- c("Luminal", "Glandular", "Glandular_secretory")
selected_cells <- colnames(merged_sct)[!is.na(merged_sct$atlas_celltype) &
                                       merged_sct$atlas_celltype %in% target_cells]

receptivity_plot <- NULL
if (!length(selected_cells)) {
  print(table(merged_sct$atlas_celltype, useNA = "ifany"))
  message("None of the requested epithelial populations is present; plot skipped.")
} else {
  # 3. 直接使用 SCT assay 計算容受性模組分數（免 JoinLayers 與 NormalizeData）
  receptivity_obj <- subset(merged_sct, cells = selected_cells)
  DefaultAssay(receptivity_obj) <- "SCT"
  receptivity_obj$atlas_celltype <- factor(receptivity_obj$atlas_celltype, levels = target_cells)

  receptivity_genes <- c("PAEP", "GPX3", "DPP4", "LIF", "SPP1", "CLDN4",
                         "ANXA4", "IGFBP1", "PRL", "CXCL14", "DKK1", "HAND2")
  present_genes <- intersect(receptivity_genes, rownames(receptivity_obj[["SCT"]]))

  if (length(present_genes) < 2L) {
    stop("Too few signature genes available in SCT assay.")
  }
  message("SCT Signature coverage: ", length(present_genes), "/", length(receptivity_genes),
          " (", paste(present_genes, collapse = ", "), ")")

  receptivity_obj <- AddModuleScore(
    object = receptivity_obj,
    assay = "SCT",
    features = list(present_genes),
    name = "Receptivity_Score",
    seed = 1
  )

  print(table(receptivity_obj$atlas_celltype, receptivity_obj$condition))

  # 4. 繪製兩組對比小提琴圖
  receptivity_plot <- VlnPlot(
    object = receptivity_obj,
    assay = "SCT",
    features = "Receptivity_Score1",
    group.by = "atlas_celltype",
    split.by = "condition",
    pt.size = 0
  ) +
    ggtitle("Endometrial Receptivity Score (SCT): Experiment vs Control") +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))

  print(receptivity_plot)
}
```

---

### User
分數高是好還是不好呢
*(附圖：`image_805324.png` — Endometrial Receptivity Score (SCT): Experiment vs Control)*

---

### Assistant
從生理與生物學定義來說，**`Receptivity_Score`（子宮內膜容受性評分）高，代表「這群上皮細胞正高度啟動著床窗（Window of Implantation, WOI）的分泌期基因程式」**——在生理狀態下通常代表內膜準備好接受胚胎著床（正向容受性），但在疾病（如子宮內膜異位症或發炎）的對照研究中，還必須結合**採樣時間點**與**微環境是否同步**來判斷它是「正常的容受性高」還是「時間錯位／發炎假象」。

這張圖顯示在 **`Luminal`（管腔上皮）、`Glandular`（腺體上皮）與 `Glandular_secretory`（分泌期腺體）** 這三群核心上皮細胞中，`Experiment`（藍綠色）的分數中位數（約 `0.35–0.50`）全部明顯高於 `Control`（粉紅色，約 `-0.20–0.20`），且在 `Luminal` 細胞中差異最懸殊。這在單細胞研究中有兩種主要的生物學解讀，必須先核對你的樣本背景才能定論：

---

#### 1. 「分數高」在生物學上的兩種可能意義

| 情境 | 什麼時候「分數高是好事（正常生理）」？ | 什麼時候「分數高反而是異常（病理失調）」？ |
| :--- | :--- | :--- |
| **採樣週期背景** | **情況一：採樣時間點差異（Menstrual Phase Bias）**<br>如果 `E1, E2` 採樣自**分泌中期（Mid-secretory / 著床窗期）**，而 `C1, C2` 採樣自**增生期（Proliferative）或分泌早期**，那麼 `Experiment` 分數高只是忠實反映了黃體素誘導的正常生理變化，並非疾病本身讓容受性變好。 | **情況二：相同週期下的「時間軸錯位（Asynchrony）」或發炎過度反應**<br>如果 `E1, E2` 與 `C1, C2` 都採樣自完全相同的分泌期天數，實驗組分數異常衝高可能代表：<br>1. **上皮與基質分化不同步（Epithelial-Stromal Asynchrony）**：臨床上著床失敗常見「腺體過早成熟（Advanced endometrium）」，導致著床窗提早關閉，胚胎反而無法著床。<br>2. **發炎細胞激素（如 `CXCL14`、`SPP1`）過度刺激**：我們挑選的基因清單中包含 `CXCL14`、`SPP1`、`GPX3` 等同時受發炎與氧化壓力上調的基因，慢性發炎微環境（如 uNK 過度活化）也會把這些基因推高，造成「假性高分」。 |

---

#### 2. 如何快速確認是哪一種？（兩步驗證程式碼）

你可以執行以下兩段檢查：第一段看是清單裡的**哪幾個特定基因**把實驗組的分數拉高（是 `PAEP`、`LIF`、`DPP4` 這種純著床基因，還是 `CXCL14`、`SPP1` 這種發炎／趨化基因）；第二段確認這四位捐贈者在基質細胞（`dStromal_mid / late`）的分數是否也同步升高。

```r
library(Seurat)
library(ggplot2)

# 1. 拆解分數來源：看這 12 個容受性基因在三群上皮細胞中到底是誰在上升
receptivity_genes <- c("PAEP", "GPX3", "DPP4", "LIF", "SPP1", "CLDN4",
                       "ANXA4", "IGFBP1", "PRL", "CXCL14", "DKK1", "HAND2")
present_genes <- intersect(receptivity_genes, rownames(receptivity_obj[["SCT"]]))

DotPlot(
  receptivity_obj,
  features = present_genes,
  group.by = "atlas_celltype",
  split.by = "condition",
  cols = c("#F8766D", "#00BFC4")
) + RotatedAxis() + ggtitle("Individual Receptivity Genes in Epithelial Subsets")

# 2. 檢查四個捐贈者（E1, E2, C1, C2）各自的分數分布，排除單一病人拉高平均
VlnPlot(
  receptivity_obj,
  features = "Receptivity_Score1",
  group.by = "sample_prefix",
  pt.size = 0
) + ggtitle("Receptivity Score across 4 Donors")
```

---

#### 3. 與你前面免疫細胞發現的關鍵連結

把這張圖和你前面在 `uNK1` 抓到的差異基因對照起來看，會發現一個高度一致的整體現象：
* 前面在 **`uNK1`** 裡，實驗組大幅上升的前幾名基因正好就是 **`PAEP`、`CXCL14`、`GPX3`**，同時 **`ESR1` 下降**。
* 現在在 **`Luminal` 與 `Glandular` 上皮細胞**裡，實驗組的容受性模組分數也全面高於對照組。

這強烈暗示你的 `Experiment` 組（`E1, E2`）整體處於比 `Control` 組（`C1, C2`）**更強烈或更晚期的黃體素／分泌期微環境**（或是伴有強烈 `CXCL14` 趨化與 `uNK` 活化反應的發炎微環境）。跑完上面那張 `DotPlot` 拆解出個別基因後，就能清楚分辨這是單純的「月經週期階段差異」，還是「特定容受性因子失調」。

---

### User
這四個樣本都是分泌中期

---

### Assistant
**既然四個樣本都已經確定採樣自「分泌中期（Mid-secretory Phase / 著床窗期）」，就徹底排除了「月經週期採樣時間不同」的干擾。**

在這個前提下，`Experiment` 組（`E1, E2`）在 `Luminal`、`Glandular`、`Glandular_secretory` 的容受性評分顯著高於 `Control`（`C1, C2`），**不再只是單純的生理週期進度較快，而是「在相同著床窗期內，實驗組內膜出現了異常的基因調控失衡（Dysregulated Receptivity / Microenvironment）」**。

---

#### 1. 同為分泌中期，「實驗組分數異常高」的三大病理意義

結合你前面在 `uNK1` 看到的免疫變化（`GNLY`、`GZMA`、`NKG7` 上升，同時 `PAEP`、`CXCL14`、`GPX3` 升高且 `ESR1` 下降），這個現象在子宮內膜病理生理學上主要指向三個核心機制：

| 病理機制假說 | 分子表現特徵 | 臨床與生物學意義（為什麼反而不利著床？） |
| :--- | :--- | :--- |
| **一、子宮內膜「過度成熟／著床窗提前關閉」**<br>*(Advanced / Out-of-Phase Endometrium)* | `PAEP`、`GPX3` 過度分泌、上皮 `ESR1` 過度下調 | 正常著床窗（WOI）需要精準的黃體素反應強度與時間窗口。若實驗組在分泌中期就出現比正常分泌中期高出許多的分泌期標記，代表上皮細胞出現**「過早成熟（Premature maturation）」**或**「上皮－基質分化不同步（Epithelial-Stromal Asynchrony）」**——當胚胎抵達宮腔時，最佳黏附窗口可能已經提早關閉。 |
| **二、發炎／氧化壓力驅動的「假性高分」**<br>*(Inflammation & Oxidative Stress Driven)* | `CXCL14`、`SPP1`、`GPX3`、`MT1G`、`MT2A` 同步大幅飆升 | 你用的容受性基因集裡包含 `GPX3`（抗氧化酵素）、`CXCL14`（uNK 趨化因子）與 `SPP1`（骨橋蛋白，同時受發炎與細胞激素調控）。在慢性子宮內膜發炎或微環境壓力下，上皮細胞會代償性大量表現 `GPX3` 清除自由基、並分泌 `CXCL14` 召募免疫細胞，**把整個模組分數拉高，但真正決定胚胎黏附的關鍵因子（如 `LIF`、`DPP4`、`CLDN4`）可能並未同步上升甚至反而受抑制**。 |
| **三、免疫－上皮正回饋失控**<br>*(Immune-Epithelial Feed-Forward Loop)* | 上皮高表現 `CXCL14` $\leftrightarrow$ `uNK1` 高表現 `GZMA`、`GNLY`、`NKG7` | 上皮細胞過度分泌 `CXCL14` 會大量招募並活化 `uNK` 細胞；而過度活化的 `uNK` 釋放細胞毒性顆粒（`GZMA`、`GNLY`）與細胞激素，反過來刺激上皮產生發炎與分泌壓力反應，破壞原本應維持「免疫耐受（Tolerogenic）」的著床微環境。 |

---

#### 2. 關鍵驗證：拆開「真正的著床黏附基因」與「發炎／抗氧化基因」

現在最關鍵的一步，是把那 12 個容受性基因拆開來看——確認實驗組到底是真的連 **`LIF`、`DPP4`、`CLDN4`、`ANXA4`** 這些「胚胎黏附開關」都變高，還是只有 **`PAEP`、`GPX3`、`CXCL14`、`SPP1`** 這些「分泌與發炎壓力指標」在衝高。

直接執行以下 R 程式碼即可得到答案：

```r
library(Seurat)
library(ggplot2)
library(dplyr)

# 1. 畫出每個容受性基因在三群上皮細胞（Experiment vs Control）的個別表現對比
receptivity_genes <- c(
  "LIF", "DPP4", "CLDN4", "ANXA4",        # 核心著床與胚胎黏附開關
  "PAEP", "GPX3", "CXCL14", "SPP1",       # 分泌期分泌物、抗氧化與免疫趨化
  "IGFBP1", "PRL", "DKK1", "HAND2"        # 蛻膜化與黃體素下游調控
)
present_genes <- intersect(receptivity_genes, rownames(receptivity_obj[["SCT"]]))

DotPlot(
  receptivity_obj,
  features = present_genes,
  group.by = "atlas_celltype",
  split.by = "condition",
  cols = c("#F8766D", "#00BFC4")
) +
  RotatedAxis() +
  ggtitle("Dissecting Receptivity Genes in Mid-Secretory Epithelium")

# 2. 同步檢查「蛻膜化基質細胞（dStromal_early/mid/late）」在兩組的分數是否也偏高（檢驗上皮與基質是否同步）
stromal_cells <- c("dStromal_early", "dStromal_mid", "dStromal_late")
stromal_obj <- subset(merged_sct, subset = atlas_celltype %in% stromal_cells)
DefaultAssay(stromal_obj) <- "SCT"
stromal_obj$atlas_celltype <- factor(stromal_obj$atlas_celltype, levels = stromal_cells)

stromal_obj <- AddModuleScore(
  object = stromal_obj,
  assay = "SCT",
  features = list(present_genes),
  name = "Stromal_Rec_Score",
  seed = 1
)

VlnPlot(
  stromal_obj,
  assay = "SCT",
  features = "Stromal_Rec_Score1",
  group.by = "atlas_celltype",
  split.by = "condition",
  pt.size = 0
) +
  ggtitle("Mid-Secretory Decidualized Stromal Score: Experiment vs Control")
```

---

#### 3. 跑完這兩張圖後的判讀基準

* **如果 `DotPlot` 顯示 `CXCL14`、`GPX3`、`PAEP`、`SPP1` 爆衝，但 `LIF`、`DPP4` 沒變甚至下降**：就證實實驗組並非「容受性更好」，而是陷入**發炎與氧化壓力反應**（且高表現的 `CXCL14` 正是驅動你前面看到 `uNK1` 過度活化的直接元兇）。
* **如果上皮細胞（`Luminal/Glandular`）分數高，但基質細胞（`dStromal_mid/late`）在實驗組沒有同步升高（甚至降低）**：就證實存在臨床上典型的**「上皮－基質分化不同步（Epithelial-Stromal Asynchrony）」**，這是導致分泌中期內膜無法順利支援胚胎著床的重要病理特徵。

---

### User
"LIF", "DPP4", "CLDN4", "ANXA4", 請給我這四個基因的功能

---

### Assistant
**`LIF`、`DPP4`、`CLDN4`、`ANXA4`** 是子宮內膜進入「著床窗（Window of Implantation, WOI）」時，管腔上皮（Luminal）與腺體上皮（Glandular）執行**胚胎附著、細胞重塑與免疫微環境調節**的四個核心功能基因。以下為各基因在子宮內膜容受性中的具體功能解析：

| 基因符號（全名） | 主要表現位置與週期變化 | 分子功能與在子宮內膜容受性中的核心角色 | 異常或表現不足的臨床意義 |
| :--- | :--- | :--- | :--- |
| **`LIF`**<br>*(Leukemia Inhibitory Factor，白血病抑制因子)* | 主要由**腺體上皮（Glandular）**與管腔上皮在**分泌中期**大量分泌（受黃體素與雌激素協同誘導）。 | **啟動胚胎著床的「主開關」**。<br>分泌後與管腔上皮及胚胎滋養層上的 `LIFR / gp130` 受體結合，活化 **JAK1-STAT3** 訊號路徑，直接誘發上皮細胞產生胞飲突（Pinopodes）、重塑細胞表面黏附分子，並啟動基質蛻膜化反應。 | 表現不足會導致上皮無法進入容受狀態，是反覆著床失敗（RIF）與不明原因不孕最經典的分子缺陷之一。 |
| **`DPP4`**<br>*(Dipeptidyl Peptidase 4，雙基胜肽酶 4 / CD26)* | 高度集中於**分泌中期腺體上皮（`Glandular_secretory`）**與管腔上皮表面；增生期幾乎不表現。 | **細胞外基質重塑與免疫趨化因子調節器**。<br>1. 作為細胞膜上的外切蛋白酶，能切割並調節多種趨化因子（如 `CXCL12`、`CCL5`）與胜肽活性，微調著床局部的免疫細胞（如 uNK）募集平衡。<br>2. 參與上皮細胞與細胞外基質（Fibronectin / Collagen）的黏附互動，協助胚胎定位（Apposition）與附著。 | 臨床上常作為內膜是否成功進入分泌中期的黃金指標；若表現過低代表黃體素反應不足或內膜發育遲緩。 |
| **`CLDN4`**<br>*(Claudin 4，緊密連接蛋白 4)* | 專一表現於**管腔上皮（`Luminal`）與腺體上皮**細胞間的緊密連接（Tight Junctions），於著床窗期顯著上升。 | **重塑上皮屏障極性與旁細胞通透性**。<br>正常未懷孕時，上皮細胞緊密排列以阻擋外來物；進入著床窗時，`CLDN4` 參與上皮緊密連接的動態重組，調節細胞間離子與營養物質（組織營養液 Histotroph）向宮腔分泌，並協助上皮細胞進行「極性轉換（Loss of apical-basal polarity）」，讓胚胎滋養層得以穿越上皮屏障。 | 表現異常會破壞上皮極性重塑與宮腔液微環境穩定，影響胚胎附著後的早期侵入（Invasion）。 |
| **`ANXA4`**<br>*(Annexin A4，膜聯蛋白 A4)* | 受黃體素直接誘導，在**分泌中期管腔與腺體上皮**細胞質及細胞膜內側大幅上調（可達增生期的數倍）。 | **細胞膜修復、胞吐分泌與抗凋亡保護**。<br>1. 屬於鈣離子依賴性磷脂結合蛋白，負責調控腺體上皮將富含營養與細胞激素（如 `PAEP`、`LIF`）的分泌小泡透過胞吐作用（Exocytosis）釋放入宮腔。<br>2. 在胚胎滋養層接觸並擠壓管腔上皮時，協助維持細胞膜完整性並抑制過早細胞凋亡，提供穩定的著床界面。 | 表現下降會削弱腺體分泌功能與上皮對胚胎接觸壓力的耐受度，降低著床成功率。 |

---

#### 這四個基因在著床過程中的協同分工

如果把胚胎著床比喻成「飛機降落」，這四個基因分別負責不同環節，因此比單純受發炎刺激就會上升的 `CXCL14` 或 `GPX3` 更能直接反映**真實的胚胎著床能力**：

1. **`LIF` 發出降落指令**：透過 STAT3 訊號喚醒整片子宮內膜進入著床窗。
2. **`ANXA4` 啟動分泌與後勤支援**：將腺體製造的營養液與關鍵因子（包含 `LIF` 與 `PAEP`）順利分泌到宮腔。
3. **`CLDN4` 調整跑道表面結構**：重組管腔上皮的緊密連接與細胞極性，讓原本排斥異物的上皮表面轉為允許胚胎黏附與穿越。
4. **`DPP4` 進行表面黏附與微環境微調**：修飾細胞表面受體與趨化因子梯度，確保胚胎穩固附著且局部免疫反應維持在適度狀態。

---

### User
How do endometrial immune cells influence endometrial receptivity during the window of implantation in healthy women compared to patients with endometriosis?  我的題目是這樣 請幫我挑選適合的基因

---

### Assistant
針對你的研究題目：**「健康女性與子宮內膜異位症（Endometriosis）患者在著床窗（WOI）期間，子宮內膜免疫細胞如何影響內膜容受性？」**，基因挑選不能只用泛用型清單，必須精準扣緊 **Endometriosis 在分泌中期的三大病理特徵**：**黃體素阻抗（Progesterone Resistance）**、**慢性發炎與細胞毒性偏移（Pro-inflammatory & Cytotoxic Shift）**，以及 **蛻膜化與血管重塑受損（Impaired Decidualization & Vascular Remodeling）**。

建議將基因拆分為 **4 大功能模組（Panels）** 來設計你的圖表與評分系統：

---

#### 1. 模組 A：上皮細胞「真實著床容受性」基因集（Epithelial Receptivity Panel）
這組基因用來評估 `Luminal`（管腔上皮）與 `Glandular_secretory`（分泌期腺體上皮）在面對胚胎時的黏附與分泌能力，刻意排除易受發炎干擾的基因，讓分數更能反映真實著床功能：

* **核心黏附與著床開關（4 個）**：
  * `LIF`：啟動著床窗的主細胞激素（Endometriosis 患者在分泌中期常表現不足）。
  * `DPP4` (CD26)：分泌中期腺體上皮的黃金標記，調節局部趨化因子與基質黏附。
  * `CLDN4`：管腔上皮緊密連接重塑蛋白，調節上皮極性轉換以利滋養層侵入。
  * `ANXA4`：受黃體素誘導的胞吐與抗凋亡蛋白，維持著床界面穩定。
* **分泌期營養與醣蛋白（4 個）**：
  * `PAEP` (Glycodelin)：分泌期腺體最主要的免疫調節醣蛋白，抑制母體對胚胎的排斥。
  * `GPX3`：分泌期抗氧化酵素，保護胚胎免受氧化壓力傷害。
  * `SPP1` (Osteopontin)：管腔上皮表面與胚胎整合素（Integrin $\alpha_v\beta_3$）直接結合的關鍵黏附配體。
  * `MUC1` / `MUC16`：抗黏附黏蛋白（在正常著床窗局部需適度下調或重組，若異常過高會阻礙胚胎著床）。
* **荷爾蒙受體敏感度指標（2 個，觀察黃體素阻抗）**：
  * `PGR`（黃體素受體）與 `ESR1`（雌激素受體 $\alpha$）：正常分泌中期上皮的 `ESR1` 必須顯著下調；若 Endometriosis 患者上皮 `ESR1` 殘留過高，就是典型的**黃體素阻抗**證據。

---

#### 2. 模組 B：基質細胞「蛻膜化與血管重塑」基因集（Stromal Decidualization Panel）
用來檢測 `dStromal_early`、`dStromal_mid`、`dStromal_late` 是否出現「上皮－基質分化不同步（Asynchrony）」或蛻膜化受阻：

* **經典蛻膜化核心標記（4 個）**：
  * `IGFBP1`、`PRL`（催乳素）、`FOXO1`、`HAND2`：黃體素驅動基質細胞蛻膜化的四大支柱（Endometriosis 患者常因 `HAND2` 與 `FOXO1` 下降而導致蛻膜化不全）。
* **Wnt 訊號與著床窗調控（3 個）**：
  * `DKK1`、`WNT4`、`SFRP4`：`DKK1` 負責抑制過度 Wnt 活性以促進蛻膜成熟。
* **細胞外基質重塑（2 個）**：
  * `IL15`（基質細胞分泌以維持 uNK 存活與增殖的關鍵因子）、`TIMP3`。

---

#### 3. 模組 C：免疫細胞「耐受重塑 vs. 過度發炎毒殺」基因集（Immune Functional Shift Panel）
用來對比健康組與 Endometriosis 組的 `uNK1/2/3` 與 `eM1/2` 是否從「支持著床的耐受型」偏移向「破壞著床的發炎毒殺型」：

* **免疫耐受與組織重塑（健康 WOI 應高表現，Endometriosis 常受損）**：
  * `ENTPD1` (CD39)：uNK1 核心標記，將促發炎 ATP 轉化為免疫抑制腺苷。
  * `CSF1`、`VEGFA`、`PDGFD`、`TGFB1`：uNK 與 eM2 分泌用來促進螺旋動脈重塑與滋養層生長的營養因子。
  * `CD163`、`MRC1` (CD206)、`IL10`：組織修復型巨噬細胞（eM2）標記。
* **細胞毒性與促發炎活化（Endometriosis 異常升高會傷害著床）**：
  * `GZMA`、`GZMB`、`GZMH`、`GNLY`、`PRF1`、`NKG7`：溶細胞顆粒蛋白，過度釋放會破壞上皮屏障與著床微環境。
  * `CCL5`、`XCL1`、`XCL2`、`TNF`、`IL1B`、`NFKBIA`：促發炎趨化與發炎小體訊號。

---

#### 4. 模組 D：免疫－上皮／基質「跨細胞對話配體－受體對」（Ligand-Receptor Pairs）
這組基因是串聯整篇題目因果關係的關鍵，可直接用於 `DotPlot` 或 `CellChat` / `NicheNet` 驗證：

1. **`IL15` (Stromal) $\rightarrow$ `IL2RB` / `IL2RG` (uNK)**：基質細胞招募並滋養 uNK 的軸線（若基質黃體素阻抗導致 `IL15` 下降，uNK1 發育會受阻）。
2. **`CXCL14` / `CXCL12` (Epithelial/Stromal) $\rightarrow$ `CXCR4` (uNK)**：內膜招募 uNK 聚集到著床區的趨化軸線。
3. **`CSF1` (uNK) $\rightarrow$ `CSF1R` (eM1/eM2)**：uNK 誘導巨噬細胞向組織修復型極化的免疫內部協作軸線。
4. **`TGFB1` / `OSM` / `LIF` (Immune) $\rightarrow$ `TGFBR1/2` / `LIFR` (Epithelial/Stromal)**：免疫細胞直接調控上皮容受性與基質蛻膜化的旁分泌軸線。

---

#### 5. 立即可用的 R 語言基因清單向量（可直接複製貼進你的程式）

```r
# 1. 上皮真實容受性基因集（用於 Luminal / Glandular / Glandular_secretory）
epi_receptivity_genes <- c(
  "LIF", "DPP4", "CLDN4", "ANXA4",
  "PAEP", "GPX3", "SPP1", "MUC1",
  "PGR", "ESR1"
)

# 2. 基質蛻膜化基因集（用於 dStromal_early / mid / late）
stromal_decid_genes <- c(
  "IGFBP1", "PRL", "FOXO1", "HAND2",
  "DKK1", "WNT4", "IL15", "TIMP3"
)

# 3. 免疫細胞功能偏移基因集（用於 uNK1/2/3 與 eM1/2）
immune_tolerance_genes <- c("ENTPD1", "CSF1", "VEGFA", "PDGFD", "TGFB1", "CD163", "MRC1", "IL10")
immune_cytotoxic_genes <- c("GZMA", "GZMB", "GZMH", "GNLY", "PRF1", "NKG7", "CCL5", "XCL1", "TNF", "IL1B")

# 4. 一次為上皮與基質計算對應的容受性／蛻膜化評分（沿用 SCT assay）
DefaultAssay(merged_sct) <- "SCT"

valid_epi <- intersect(epi_receptivity_genes, rownames(merged_sct[["SCT"]]))
valid_str <- intersect(stromal_decid_genes, rownames(merged_sct[["SCT"]]))

merged_sct <- AddModuleScore(merged_sct, assay = "SCT", features = list(valid_epi), name = "Epi_Receptivity", seed = 1)
merged_sct <- AddModuleScore(merged_sct, assay = "SCT", features = list(valid_str), name = "Stromal_Decid", seed = 1)
```

透過這四組基因，你的論文敘事邏輯會非常完整：**先用模組 A 與 B 證明 Endometriosis 在分泌中期出現「上皮容受性失調／黃體素阻抗（`ESR1` 殘留）」與「基質蛻膜化（`HAND2`/`FOXO1`/`IL15`）不同步」，再用模組 C 揭示 `uNK` 與 `eM` 從耐受重塑型（`ENTPD1`/`CSF1`）偏移向過度細胞毒性發炎型（`GNLY`/`GZMA`/`CCL5`），最後用模組 D 鎖定兩者之間的通訊斷裂點。**

---

### User
應該是模組a比較適合

---

### Assistant
**選模組 A（上皮真實容受性基因集）作為核心評估指標非常精準**——因為胚胎著床的第一步就是滋養層與 **管腔上皮（`Luminal`）** 接觸並接受 **分泌期腺體（`Glandular_secretory`）** 的旁分泌支援，這兩群細胞最能直接反映子宮內膜異位症（Endometriosis）在著床窗期（WOI）的容受性變化。

不過在把模組 A 放進 `AddModuleScore()` 計算分數之前，有一個**關鍵的生信方法學細節**必須先拆開處理，否則分數會互相抵銷：

---

#### 1. 模組 A 的關鍵微調：把「正向容受基因」與「負向阻抗基因」分開算

模組 A 裡包含兩類方向完全相反的基因：
* **正向容受性基因（Positive Receptivity，正常 WOI 應該高）**：`LIF`、`DPP4`、`CLDN4`、`ANXA4`、`PAEP`、`GPX3`、`SPP1`、`PGR`
* **負向黃體素阻抗／抗黏附基因（Progesterone Resistance / Anti-adhesive，正常 WOI 應該下降，Endometriosis 常異常殘留）**：`ESR1`（雌激素受體 $\alpha$）、`MUC1`、`MUC16`

如果把這兩類直接混在同一個 `AddModuleScore()` 裡，實驗組若同時出現「`PAEP` 升高」與「`ESR1` 殘留升高」，兩者一正一負會把模組平均分數拉平。**拆成兩個分數（或算出「淨容受性指數 = 正向分數 − 負向分數」）**，在論文圖表上會更有說服力。

---

#### 2. 立即可執行的模組 A 完整分析程式碼（直接沿用 `SCT`）

這段程式碼會針對 `Luminal`、`Glandular`、`Glandular_secretory` 計算：**1. 正向容受性評分**、**2. 黃體素阻抗評分（`ESR1`/`MUC1`）**，並畫出個別基因拆解氣泡圖，讓你一眼看出是哪幾個核心基因在驅動變化：

```r
library(Seurat)
library(ggplot2)
library(dplyr)

# 1. 篩選核心上皮細胞並沿用 SCT assay
target_epi <- c("Luminal", "Glandular", "Glandular_secretory")
epi_obj <- subset(merged_sct, subset = !is.na(atlas_celltype) & atlas_celltype %in% target_epi)
DefaultAssay(epi_obj) <- "SCT"
epi_obj$atlas_celltype <- factor(epi_obj$atlas_celltype, levels = target_epi)

# 2. 拆分為「正向著床容受基因」與「負向黃體素阻抗/抗黏附基因」
pos_rec_genes <- intersect(
  c("LIF", "DPP4", "CLDN4", "ANXA4", "PAEP", "GPX3", "SPP1", "PGR"),
  rownames(epi_obj[["SCT"]])
)
neg_res_genes <- intersect(
  c("ESR1", "MUC1", "MUC16"),
  rownames(epi_obj[["SCT"]])
)

message("正向基因覆蓋 (", length(pos_rec_genes), "): ", paste(pos_rec_genes, collapse = ", "))
message("負向基因覆蓋 (", length(neg_res_genes), "): ", paste(neg_res_genes, collapse = ", "))

# 3. 分別計算兩個模組分數
epi_obj <- AddModuleScore(epi_obj, assay = "SCT", features = list(pos_rec_genes), name = "Pos_Receptivity", seed = 1)
if (length(neg_res_genes) >= 1) {
  epi_obj <- AddModuleScore(epi_obj, assay = "SCT", features = list(neg_res_genes), name = "Neg_Resistance", seed = 1)
}

# 4. 圖一：個別基因拆解 DotPlot（對比 Control vs Experiment 在三群上皮的變化）
all_mod_a <- c(pos_rec_genes, neg_res_genes)
p_dot <- DotPlot(
  epi_obj,
  assay = "SCT",
  features = all_mod_a,
  group.by = "atlas_celltype",
  split.by = "condition",
  cols = c("#F8766D", "#00BFC4")
) +
  RotatedAxis() +
  ggtitle("Module A Epithelial Receptivity & Hormone Resistance Markers")
print(p_dot)

# 5. 圖二：正向容受性分數 vs 負向阻抗分數（並排小提琴圖）
p_vln_pos <- VlnPlot(
  epi_obj, assay = "SCT", features = "Pos_Receptivity1",
  group.by = "atlas_celltype", split.by = "condition", pt.size = 0
) + ggtitle("Positive Receptivity Score") + theme(axis.text.x = element_text(angle = 30, hjust = 1))

if ("Neg_Resistance1" %in% colnames(epi_obj[[]])) {
  p_vln_neg <- VlnPlot(
    epi_obj, assay = "SCT", features = "Neg_Resistance1",
    group.by = "atlas_celltype", split.by = "condition", pt.size = 0
  ) + ggtitle("Progesterone Resistance / Anti-Adhesive Score (ESR1/MUC1)") + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  print(p_vln_pos + p_vln_neg)
} else {
  print(p_vln_pos)
}
```

---

#### 3. 跑出圖表後的判讀重點與下一步銜接

1. **看 `DotPlot` 中的功能分化**：
   * 如果實驗組主要是 **`PAEP`、`GPX3`、`SPP1` 升高**，但 **`LIF`、`DPP4`、`CLDN4` 持平或下降**，且 **`ESR1` / `MUC1` 偏高**，這就為你的論文建立了一個極強的論點：**Endometriosis 患者在分泌中期呈現「不完整的容受性啟動（Partial / Dysregulated Receptivity）」——分泌與壓力反應被過度推高，但真正決定胚胎黏附的開關（`LIF`/`DPP4`）與黃體素下調（`ESR1` 抑制）卻未到位。**
2. **與免疫細胞建立直接因果連結**：
   * 確認完上皮模組 A 的異常特徵後，下一步只要把你前面分好群的免疫細胞（`uNK1/2/3`、`eM1/2`）與這群 `epi_obj` 放進 **`CellChat`** 或 **`NicheNet`**，就能直接回答題目後半段：**「是哪一群免疫細胞（例如 `uNK1` 減少或 `uNK3`/`eM1` 分泌發炎因子）導致了上皮細胞模組 A 的異常？」**

---

### User
```r
immune_tolerance_genes <- c("ENTPD1", "CSF1", "VEGFA", "PDGFD", "TGFB1", "CD163", "MRC1", "IL10")
immune_cytotoxic_genes <- c("GZMA", "GZMB", "GZMH", "GNLY", "PRF1", "NKG7", "CCL5", "XCL1", "TNF", "IL1B") 
```
這個評分的部分沒實作

---

### Assistant
以下為針對你精細免疫細胞物件（`sc_sct`）實作 **「免疫耐受與組織重塑（Immune Tolerance & Remodeling）」** 與 **「細胞毒性與促發炎（Cytotoxicity & Pro-inflammatory）」** 雙模組評分的完整 R 程式碼。

這段程式沿用你的 `SCT` assay 進行計算，不僅能畫出兩組在各免疫亞群（`uNK1/2/3`、`eM1/2` 等）的並排對比小提琴圖，還會計算「耐受－毒殺淨平衡指數（Tolerance-to-Cytotoxicity Balance）」，並匯出每位捐贈者（`E1, E2, C1, C2`）的免疫評分摘要表，方便你直接與模組 A 的上皮容受性分數做跨譜系對照。

---

#### 完整 R 程式碼：計算與視覺化免疫雙模組評分（直接沿用 `sc_sct` 的 `SCT` assay）

```r
library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)

# 1. 檢查物件並設定預設為 SCT assay
stopifnot(inherits(sc_sct, "Seurat"),
          "SCT" %in% Assays(sc_sct),
          "atlas_celltype" %in% colnames(sc_sct[[]]))

DefaultAssay(sc_sct) <- "SCT"
Idents(sc_sct) <- "atlas_celltype"

# 若 sc_sct 尚未建立 condition 欄位，自動依細胞前綴（E1/E2/C1/C2）還原
if (!"condition" %in% colnames(sc_sct[[]])) {
  condition_map <- c(E1 = "Experiment", E2 = "Experiment",
                     C1 = "Control", C2 = "Control")
  sample_prefix <- sub("_.*$", "", colnames(sc_sct))
  sc_sct$sample_prefix <- sample_prefix
  sc_sct$condition <- unname(condition_map[sample_prefix])
}

# 2. 定義並檢核免疫功能雙模組基因（確保基因存在於 SCT 矩陣內）
immune_tolerance_genes <- c("ENTPD1", "CSF1", "VEGFA", "PDGFD", "TGFB1", "CD163", "MRC1", "IL10")
immune_cytotoxic_genes <- c("GZMA", "GZMB", "GZMH", "GNLY", "PRF1", "NKG7", "CCL5", "XCL1", "TNF", "IL1B")

valid_tol <- intersect(immune_tolerance_genes, rownames(sc_sct[["SCT"]]))
valid_cyto <- intersect(immune_cytotoxic_genes, rownames(sc_sct[["SCT"]]))

message("Tolerance 基因覆蓋 (", length(valid_tol), "/", length(immune_tolerance_genes), "): ",
        paste(valid_tol, collapse = ", "))
message("Cytotoxic 基因覆蓋 (", length(valid_cyto), "/", length(immune_cytotoxic_genes), "): ",
        paste(valid_cyto, collapse = ", "))

# 3. 計算兩個模組分數與「淨耐受平衡分數（Tolerance - Cytotoxic）」
sc_sct <- AddModuleScore(
  object = sc_sct,
  assay = "SCT",
  features = list(valid_tol),
  name = "Immune_Tolerance",
  seed = 1
)

sc_sct <- AddModuleScore(
  object = sc_sct,
  assay = "SCT",
  features = list(valid_cyto),
  name = "Immune_Cytotoxic",
  seed = 1
)

sc_sct$Immune_Net_Balance <- sc_sct$Immune_Tolerance1 - sc_sct$Immune_Cytotoxic1

# 4. 聚焦核心先天免疫亞群（自動篩選物件中存在的 uNK 與巨噬細胞亞群）
target_immune <- intersect(
  c("uNK1", "uNK2", "uNK3", "eM1", "eM2", "cDC1", "cDC2", "pDC", "Monocyte"),
  levels(factor(sc_sct$atlas_celltype))
)
sub_imm <- subset(sc_sct, subset = atlas_celltype %in% target_immune)
sub_imm$atlas_celltype <- factor(sub_imm$atlas_celltype, levels = target_immune)

# 5. 圖一：並排比較各免疫亞群在 Control vs Experiment 的雙模組分數
p_tol <- VlnPlot(
  sub_imm, assay = "SCT", features = "Immune_Tolerance1",
  group.by = "atlas_celltype", split.by = "condition", pt.size = 0
) +
  ggtitle("Immune Tolerance & Remodeling Score") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "none")

p_cyto <- VlnPlot(
  sub_imm, assay = "SCT", features = "Immune_Cytotoxic1",
  group.by = "atlas_celltype", split.by = "condition", pt.size = 0
) +
  ggtitle("Cytotoxic & Pro-inflammatory Score") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

print(p_tol + p_cyto)

# 6. 圖二：逐一拆解兩組基因在各免疫亞群的個別變化氣泡圖（DotPlot）
p_imm_dot <- DotPlot(
  sub_imm,
  assay = "SCT",
  features = unique(c(valid_tol, valid_cyto)),
  group.by = "atlas_celltype",
  split.by = "condition",
  cols = c("#F8766D", "#00BFC4")
) +
  RotatedAxis() +
  ggtitle("Tolerance vs. Cytotoxic Gene Expression across Immune Subsets")
print(p_imm_dot)

# 7. 輸出四位捐贈者（E1, E2, C1, C2）在 uNK 與 eM 的平均分數摘要表（可與模組 A 上皮分數對照）
if (!"sample_prefix" %in% colnames(sub_imm[[]])) {
  sub_imm$sample_prefix <- sub("_.*$", "", colnames(sub_imm))
}

immune_donor_summary <- sub_imm@meta.data %>%
  group_by(sample_prefix, condition, atlas_celltype) %>%
  summarise(
    cell_count     = n(),
    mean_Tolerance = round(mean(Immune_Tolerance1), 3),
    mean_Cytotoxic = round(mean(Immune_Cytotoxic1), 3),
    net_Balance    = round(mean(Immune_Net_Balance), 3),
    .groups = "drop"
  )

print(as.data.frame(immune_donor_summary), row.names = FALSE)
```

---

#### 執行後的關鍵判讀與後續串聯

1. **觀察 `uNK1` 與 `eM2` 的分數變化**：
   * 在健康著床窗（Control）中，**`uNK1`** 通常展現最高的 `Immune_Tolerance1`（由 `ENTPD1`、`CSF1`、`PDGFD`、`TGFB1` 支撐），而 **`eM2`** 則高表現 `CD163`、`MRC1`、`IL10`。
   * 若 Endometriosis 組（Experiment）在 `uNK1/2/3` 或 `eM1` 出現 **`Immune_Cytotoxic1`（`GNLY`、`GZMA`、`GZMB`、`CCL5`、`TNF`）顯著上升**，或 **`Immune_Net_Balance` 明顯下降**，就能直接證實患者在分泌中期的免疫微環境從「組織重塑與耐受」偏移向「發炎毒殺」。
2. **將免疫分數與模組 A（上皮容受性分數）做對照**：
   * 執行完上方程式碼後，你可以把 `immune_donor_summary` 裡的 `mean_Cytotoxic` / `mean_Tolerance` 與模組 A 算出的 `Pos_Receptivity1` / `Neg_Resistance1` 放在一起比較，檢視這四個樣本的免疫失衡程度是否與上皮容受性異常呈現一致趨勢。

---

### User
> 將免疫分數與模組 A（上皮容受性分數）做對照：
> - 執行完上方程式碼後，你可以把 immune_donor_summary 裡的 mean_Cytotoxic / mean_Tolerance 與模組 A 算出的 Pos_Receptivity1 / Neg_Resistance1 放在一起比較，檢視這四個樣本的免疫失衡程度是否與上皮容受性異常呈現一致趨勢。

===>請問這個要怎麼做比較呢?

---

### Assistant
因為免疫細胞（`sc_sct`）與上皮細胞（`epi_obj`）是來自**同一批四位捐贈者（`E1, E2, C1, C2`）的兩群不同細胞**，不能用「單顆細胞對單顆細胞」直接一對一相減，而是要採用 **「捐贈者層級整合（Donor-level Aggregation / Pseudo-bulk Profile）」**——也就是先算出**每位捐贈者**在特定免疫亞群（例如 `uNK1` 或全部 `uNK`）的平均免疫分數，再與**同一位捐贈者**在特定上皮亞群（例如 `Luminal` 或 `Glandular_secretory`）的平均容受性分數透過 `sample_prefix` 合併對照。

由於樣本數是 $n = 4$（2 位對照組 + 2 位子宮內膜異位症組），在統計與視覺化上最適合觀察**「四個樣本的排序方向是否一致（Trend / Concordance）」**，而不是單看容易受樣本數限制的 p 值。

---

#### 1. 完整 R 程式碼：整合四位捐贈者的「免疫分數」與「上皮容受性分數」

直接執行以下程式碼，它會自動從你剛跑完的 `epi_obj` 與 `sub_imm`（或 `sc_sct`）整理出對照總表，並畫出**雙軸聯動趨勢圖（Co-variation Plot）**與**標準化熱圖（Heatmap）**：

```r
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

# 1. 確保 epi_obj 有 sample_prefix 欄位，並計算每位捐贈者在各上皮亞群的平均分數
if (!"sample_prefix" %in% colnames(epi_obj[[]])) {
  epi_obj$sample_prefix <- sub("_.*$", "", colnames(epi_obj))
}

epi_donor_summary <- epi_obj@meta.data %>%
  group_by(sample_prefix, condition, atlas_celltype) %>%
  summarise(
    epi_cells       = n(),
    Pos_Receptivity = round(mean(Pos_Receptivity1, na.rm = TRUE), 3),
    Neg_Resistance  = if ("Neg_Resistance1" %in% colnames(epi_obj[[]])) {
      round(mean(Neg_Resistance1, na.rm = TRUE), 3)
    } else { NA_real_ },
    .groups = "drop"
  )

# 2. 聚焦最具代表性的「一對互動細胞」做直接對照（例如：uNK1 vs. Luminal 上皮）
# （你也可以把 "uNK1" 改成 "uNK2" / "uNK3"，或把 "Luminal" 改成 "Glandular_secretory"）
imm_uNK1 <- immune_donor_summary %>%
  filter(atlas_celltype == "uNK1") %>%
  select(sample_prefix, condition, uNK1_count = cell_count,
         uNK1_Tolerance = mean_Tolerance, uNK1_Cytotoxic = mean_Cytotoxic, uNK1_Balance = net_Balance)

epi_Luminal <- epi_donor_summary %>%
  filter(atlas_celltype == "Luminal") %>%
  select(sample_prefix, Luminal_count = epi_cells,
         Luminal_PosRec = Pos_Receptivity, Luminal_NegRes = Neg_Resistance)

# 透過 sample_prefix 合併成一張「四位捐贈者總對照表」
donor_combined <- left_join(imm_uNK1, epi_Luminal, by = "sample_prefix")
print(as.data.frame(donor_combined), row.names = FALSE)

# 3. 視覺化 A：散佈聯動圖（觀察 uNK1 細胞毒性/耐受分數 vs. Luminal 容受性/阻抗分數的連動方向）
p1 <- ggplot(donor_combined, aes(x = uNK1_Cytotoxic, y = Luminal_PosRec, color = condition, label = sample_prefix)) +
  geom_point(size = 5) +
  geom_text(vjust = -1.1, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c("Control" = "#F8766D", "Experiment" = "#00BFC4")) +
  labs(
    title = "uNK1 Cytotoxicity vs. Luminal Positive Receptivity",
    x = "uNK1 Mean Cytotoxic Score",
    y = "Luminal Mean Positive Receptivity"
  ) +
  theme_classic()

p2 <- ggplot(donor_combined, aes(x = uNK1_Cytotoxic, y = Luminal_NegRes, color = condition, label = sample_prefix)) +
  geom_point(size = 5) +
  geom_text(vjust = -1.1, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c("Control" = "#F8766D", "Experiment" = "#00BFC4")) +
  labs(
    title = "uNK1 Cytotoxicity vs. Luminal Progesterone Resistance",
    x = "uNK1 Mean Cytotoxic Score",
    y = "Luminal Mean Resistance (ESR1/MUC1)"
  ) +
  theme_classic()

print(p1 + p2)
```

---

#### 2. 進階總覽：把所有主要免疫與上皮指標畫成「四樣本 Z-score 剖面圖」

如果你想同時比較 **`uNK1`、`uNK2`、`uNK3`、`eM1`、`eM2`** 與 **`Luminal`、`Glandular`、`Glandular_secretory`** 在 `C1, C2, E1, E2` 四個樣本中的整體高低模式（Pattern），用 Z-score 標準化熱圖最清楚：

```r
# 將「整體 uNK 免疫分數」與「整體上皮模組 A 分數」按捐贈者彙整
imm_overall <- sub_imm@meta.data %>%
  filter(grepl("^uNK", atlas_celltype)) %>%
  group_by(sample_prefix, condition) %>%
  summarise(
    Total_uNK_Tolerance = mean(Immune_Tolerance1, na.rm = TRUE),
    Total_uNK_Cytotoxic = mean(Immune_Cytotoxic1, na.rm = TRUE),
    Total_uNK_Balance   = mean(Immune_Net_Balance, na.rm = TRUE),
    .groups = "drop"
  )

epi_overall <- epi_obj@meta.data %>%
  group_by(sample_prefix) %>%
  summarise(
    Epi_Pos_Receptivity = mean(Pos_Receptivity1, na.rm = TRUE),
    Epi_Neg_Resistance  = mean(Neg_Resistance1, na.rm = TRUE),
    .groups = "drop"
  )

profile_df <- left_join(imm_overall, epi_overall, by = "sample_prefix") %>%
  arrange(condition, sample_prefix)

# 轉為長表格並對每個指標做跨樣本 Z-score 標準化，方便在同一張熱圖比較高低
heatmap_df <- profile_df %>%
  pivot_longer(cols = -c(sample_prefix, condition), names_to = "Metric", values_to = "Score") %>%
  group_by(Metric) %>%
  mutate(Z_score = as.numeric(scale(Score))) %>%
  ungroup()

heatmap_df$sample_label <- paste0(heatmap_df$sample_prefix, "\n(", heatmap_df$condition, ")")
heatmap_df$Metric <- factor(heatmap_df$Metric, levels = rev(c(
  "Total_uNK_Tolerance", "Total_uNK_Balance", "Total_uNK_Cytotoxic",
  "Epi_Pos_Receptivity", "Epi_Neg_Resistance"
)))

ggplot(heatmap_df, aes(x = sample_label, y = Metric, fill = Z_score)) +
  geom_tile(color = "white", linewidth = 1) +
  geom_text(aes(label = round(Score, 2)), color = "black", size = 4) +
  scale_fill_gradient2(low = "#3B82F6", mid = "white", high = "#EF4444", midpoint = 0) +
  labs(
    title = "Donor-Level Immune vs. Epithelial Receptivity Profile",
    subtitle = "Tile color = Row Z-score; Numbers = Actual Mean Module Score",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 12)
```

---

#### 3. 怎麼解讀對照出來的結果？（三大判讀情境）

拿到這張四樣本對照表與熱圖後，主要看 **`E1, E2` 與 `C1, C2` 是否呈現同步偏移**：

1. **情境一：同步惡化型（最經典的 Endometriosis 病理證據）**
   * `E1` 和 `E2` 的 `uNK_Cytotoxic` 均高於 `C1, C2`（同時 `uNK_Balance` 下降），且在同一批樣本中，`Epi_Neg_Resistance`（`ESR1`/`MUC1` 殘留）也同步高於 `C1, C2`（或 `Epi_Pos_Receptivity` 異常偏移）。
   * **意義**：證明患者內膜的「促發炎／毒殺免疫微環境」與「上皮黃體素阻抗／容受性失調」高度共變，支持免疫失衡干擾著床窗的假說。
2. **情境二：樣本內階梯連動（Dose-response 趨勢）**
   * 不僅 `Experiment` 組整體高於 `Control` 組，甚至在組內也呈現順序一致（例如若 `E2` 的 `uNK_Cytotoxic` 比 `E1` 更高，而 `E2` 的 `Epi_Neg_Resistance` 或特定異常指標也跟著比 `E1` 更極端）。
   * **意義**：即使只有 4 個樣本，這種單調一致的排序（Monotonic trend）在論文討論中也是非常有力的定量佐證。
3. **情境三：個體異質性（某一位病人特別極端）**
   * 如果發現 `E1` 和 `E2` 之間差異很大（例如只有 `E1` 同時出現高毒殺免疫與高上皮阻抗，而 `E2` 接近對照組），這能幫你避免過度推論，並在論文限制（Limitations）中精準說明子宮內膜異位症患者在分泌中期具有臨床異質性。

*(小提醒：這類跨細胞譜系的樣本平均分數對照屬於**共變性／相關性證據**；若要在機制上進一步證明「免疫細胞分泌的哪個分子直接改變了上皮模組 A 基因」，下一步就能接 **`CellChat`** 或 **`NicheNet`** 找出具體的配體－受體訊號軸。)*

---

### User
這該怎麼解讀呢
*(附圖：`image_8b3c81.png` — uNK1 Cytotoxicity vs. Stromal Receptivity Signature)*

---

### Assistant
這張散佈圖呈現了四位捐贈者（`C1, C2` 為健康對照組；`E1, E2` 為子宮內膜異位症實驗組）在「**uNK1 細胞毒性評分（X 軸）**」與「**基質細胞容受性模組評分（Y 軸）**」之間的跨細胞譜系對應關係。

從數據分布與圖表下方的技術註記來看，這張圖揭示了非常清晰的組間分離，但同時有兩個關鍵的計算細節在寫入論文或下結論前必須先校正：

---

#### 1. 視覺分布的三個直接觀察（從圖面數據解讀）

1. **X 軸與 Y 軸的完全組間分離（Clean Group Separation）**：
   * **uNK1 細胞毒性（X 軸）**：對照組 `C2`（~0.20）與 `C1`（~0.30）明顯偏低；實驗組 `E2`（~0.46）與 `E1`（~0.62）大幅升高，顯示患者在分泌中期的 `uNK1` 確實向促發炎與溶細胞毒殺狀態偏移。
   * **基質容受性模組（Y 軸）**：實驗組 `E2`（~0.38）與 `E1`（~0.52）同樣高於對照組 `C2`（~0.15）與 `C1`（~-0.14）。
2. **實驗組內部呈現「階梯式正相關（Dose-dependent Trend）」**：
   * 不僅實驗組整體位於右上象限，甚至在患者之間也呈現一致排序：**`E1` 的 uNK1 細胞毒性比 `E2` 更高（0.62 vs. 0.46），而 `E1` 的基質模組評分也同步比 `E2` 更高（0.52 vs. 0.38）**。這種單調遞增的趨勢支持「免疫毒殺微環境越強，基質細胞的異常反應程度也越劇烈」。
3. **健康對照組內部存在基線異質性**：
   * `C1` 的基質評分為負值（~-0.14），`C2` 則為正值（~0.15），代表健康女性在分泌中期的個體基線本來就有一定波動範圍。

---

#### 2. 解讀時必須修正的兩個重要技術陷阱（看圖表副標題與底部註記）

在直接拿這張圖推論生物學意義之前，圖上的副標題（`existing Receptivity_Score1`）與底部小字點出了兩個會影響數值意義的混雜因素：

| 潛在干擾因子 | 問題所在 | 修正做法與對生物學解讀的影響 |
| :--- | :--- | :--- |
| **一、Y 軸用的是舊版 `Receptivity_Score1`** | 這個分數混合了 `PAEP`、`GPX3`、`CXCL14`、`SPP1` 等發炎與趨化基因，以及上皮與基質基因。在基質細胞（Stromal）中，發炎刺激會讓 `CXCL14`、`SPP1`、`GPX3` 飆高，造成**「發炎與氧化壓力推高的假性高分」**，而非真正健康的蛻膜化功能。 | 應將 Y 軸替換為**模組 B 專屬的純基質蛻膜化評分（`IGFBP1`, `PRL`, `FOXO1`, `HAND2`, `DKK1`, `IL15`）**，或模組 A 的**純上皮正向容受／負向阻抗評分**，才能區分「真容受」與「發炎反應」。 |
| **二、所有基質亞群混在一起計算（`Pooled stromal means`）** | 你前面資料裡的基質細胞包含 `dStromal_early`（129 顆）、`dStromal_mid`（1,855 顆）、`dStromal_late`（4,118 顆）以及未蛻膜化的 `eStromal`。如果 `E1` 剛好 `dStromal_late` 比例特別高而 `C1` 較多 `dStromal_early`，平均值就會被細胞組成比例拉動。 | 應該**固定在單一主要亞群內比較**（例如只取細胞數最多的 `dStromal_late`，或上皮中的 `Luminal` / `Glandular_secretory`），消除亞群組成比例的干擾。 |

---

#### 3. 校正混雜因素的 R 程式碼（產出論文級精準對照圖）

執行以下程式碼，把 Y 軸換成**「單一精細亞群（`dStromal_late` 或 `Luminal`）的純功能評分」**，並在圖上標註每位捐贈者的實際細胞數（`n`），就能排除細胞比例偏差與發炎基因混淆：

```r
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

DefaultAssay(merged_sct) <- "SCT"
if (!"sample_prefix" %in% colnames(merged_sct[[]])) {
  merged_sct$sample_prefix <- sub("_.*$", "", colnames(merged_sct))
}

# 1. 計算「純基質蛻膜化評分（排除發炎基因）」與「上皮黃體素阻抗評分」
decid_genes <- intersect(c("IGFBP1", "PRL", "FOXO1", "HAND2", "DKK1", "WNT4", "IL15"), rownames(merged_sct[["SCT"]]))
resis_genes <- intersect(c("ESR1", "MUC1", "MUC16"), rownames(merged_sct[["SCT"]]))

merged_sct <- AddModuleScore(merged_sct, assay = "SCT", features = list(decid_genes), name = "Pure_Decid", seed = 1)
merged_sct <- AddModuleScore(merged_sct, assay = "SCT", features = list(resis_genes), name = "Epi_Resistance", seed = 1)

# 2. 彙整 uNK1（免疫側）與「單一主亞群 dStromal_late / Luminal（靶細胞側）」
unk1_df <- sub_imm@meta.data %>%
  filter(atlas_celltype == "uNK1") %>%
  group_by(sample_prefix, condition) %>%
  summarise(n_uNK1 = n(), uNK1_Cyto = mean(Immune_Cytotoxic1), .groups = "drop")

dstr_late_df <- merged_sct@meta.data %>%
  filter(atlas_celltype == "dStromal_late") %>%
  group_by(sample_prefix) %>%
  summarise(n_dStr = n(), Pure_Decid_Late = mean(Pure_Decid1), .groups = "drop")

luminal_df <- merged_sct@meta.data %>%
  filter(atlas_celltype == "Luminal") %>%
  group_by(sample_prefix) %>%
  summarise(n_Lum = n(), Lum_Resistance = mean(Epi_Resistance1), .groups = "drop")

clean_donor_df <- unk1_df %>%
  left_join(dstr_late_df, by = "sample_prefix") %>%
  left_join(luminal_df, by = "sample_prefix") %>%
  mutate(donor_label = paste0(sample_prefix, " (uNK1 n=", n_uNK1, ")"))

print(as.data.frame(clean_donor_df), row.names = FALSE)

# 3. 繪製兩張去混雜後的精準對照圖
p_str <- ggplot(clean_donor_df, aes(x = uNK1_Cyto, y = Pure_Decid_Late, color = condition, label = donor_label)) +
  geom_point(size = 5) +
  geom_text(vjust = -1.1, size = 3.5, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c("Control" = "#F8766D", "Experiment" = "#00BFC4")) +
  labs(title = "uNK1 Cytotoxicity vs. dStromal_late Decidualization",
       x = "Donor Mean uNK1 Cytotoxic Score", y = "dStromal_late Decidualization Score") +
  theme_classic()

p_epi <- ggplot(clean_donor_df, aes(x = uNK1_Cyto, y = Lum_Resistance, color = condition, label = donor_label)) +
  geom_point(size = 5) +
  geom_text(vjust = -1.1, size = 3.5, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c("Control" = "#F8766D", "Experiment" = "#00BFC4")) +
  labs(title = "uNK1 Cytotoxicity vs. Luminal Progesterone Resistance",
       x = "Donor Mean uNK1 Cytotoxic Score", y = "Luminal Resistance Score (ESR1/MUC1)") +
  theme_classic()

print(p_str + p_epi)
```

#### 總結這張圖的論文敘事價值
目前這張圖已經展現出 **`E1, E2` 在免疫毒殺活性與微環境反應強度上均與 `C1, C2` 完全分離，且 `E1 > E2` 呈現一致的階梯連動**。只要用上方程式碼將 Y 軸拆分為「純蛻膜化功能（`Pure_Decid`）」與「上皮黃體素阻抗（`Lum_Resistance`）」，就能精準說明：**實驗組的高分並非健康的容受性提升，而是伴隨高 `uNK1` 細胞毒性的發炎／黃體素阻抗失調狀態。**

---

### User
請問如何輸出這個聊天記錄

---

### Assistant
你可以透過以下幾種方式將這份包含程式碼與分析結果的聊天記錄完整匯出保存：

#### 1. 使用瀏覽器內建「列印成 PDF」（最完整、保留排版與圖片）
這是最推薦的方式，能完整保留程式碼區塊的格式、表格以及我們討論的圖表：
1. 在 Gemini 網頁版頁面空白處按右鍵，選擇 **「列印」（Print）**（或按快捷鍵 `Ctrl + P` / Mac 為 `Cmd + P`）。
2. 在「目的地 / 印表機」下拉選單中，選擇 **「另存為 PDF」（Save as PDF）**。
3. 展開「更多設定」，建議勾選 **「背景圖形」（Background graphics）** 以保留程式碼灰底框線，接著點擊 **「儲存」**。

---

#### 2. 建立公開分享連結（方便隨時回看或轉傳）
1. 在這則對話視窗的底部或右上角，找到 **「分享與匯出」（Share & export）** 圖示（通常是一個向上的箭頭或三個點選單）。
2. 點選 **「分享」（Share）** $\rightarrow$ 選擇 **「整個對話」（Entire chat）**。
3. 點擊 **「建立公開連結」（Create public link）**，將網址複製存進筆記軟體（如 Notion 或 Google Keep）即可隨時瀏覽。

---

#### 3. 直接在對話中請我幫你整理成「Markdown / R 腳本筆記」
如果你主要是為了保存這整套 **單細胞分析流程（從 `merged_sct` 篩選、模組 A/B/C 評分、到捐贈者層級對照圖）** 的可執行程式碼與判讀重點，你可以直接回覆請我幫你彙整成一份乾淨的 **「完整可執行 R 腳本（`.R`）與分析 SOP」**，然後直接點擊程式碼區塊右上角的 **「複製（Copy）」** 貼進 RStudio 或 Quarto/R Markdown 存檔。

---

#### 4. Google 帳號資料匯出（Google Takeout）
若未來需要批次備份所有歷史對話紀錄，可前往 [Google Takeout](https://takeout.google.com/)，取消全選後只勾選 **「Gemini 應用程式」（Gemini Apps）** 進行匯出，系統會將對話轉為 HTML/JSON 檔案供下載。

---

### User
請幫我把整份對話輸出成markdown，要一字不差