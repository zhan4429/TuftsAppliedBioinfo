# Single-Cell RNA-seq In R: From Cells To Cell Types

Applied Bioinformatics - Tufts University Department of Biology

> A step-by-step walk through the R script `s2_01_cells_to_cell_types.R`: every step, why we do it, the code, and the result it gives. Use it to read along in class, or to repeat the analysis on your own later. The script is general: it works for other 10x scRNA-seq projects after you change its SETTINGS section (Step 0).

**Data.** Human skin from Billi et al. 2022, *Sci Transl Med* ([paper](https://doi.org/10.1126/scitranslmed.abn2263), GEO [GSE186476](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186476)): 14 healthy people, and 7 people with cutaneous lupus (lesional and non-lesional skin from each patient). 28 samples, 10x Chromium 3′ v3, counted with Cell Ranger 9.0.0 (reference GRCh38-2024-A, introns counted).

**Starting point.** One Seurat object with all 28 samples, made in Session 1 by `s1_03_load_and_qc.R`: raw UMI counts, plus `sample`, `condition`, `patient` and three QC numbers (`nCount_RNA`, `nFeature_RNA`, `percent.mt`) for every cell. Any Seurat object with these columns works. In the code it is called `seurat_obj`.

**Software.** R 4.6.2 with Seurat 5.5.0, harmony and ggplot2 (`module load r/4.6.2` on the cluster, or the RStudio app in OnDemand with R version 4.6.2).

> **About the figures and outputs.** Each step shows the figure file the script saves (in `../figures/`) and the printed output. Figures and outputs come from the instructor's analysis of the full dataset (December 2026, paper's thresholds).

---

## Overview

| Step | What | Main output |
|---|---|---|
| – | Background: the Seurat package | what is inside a Seurat object |
| 0 | Set up and settings | folders, packages, all project-specific choices |
| 1 | Load the data | the Seurat object |
| 2 | Filter low-quality cells, one rule at a time | threshold histograms; cells removed by each rule; cells before/after per sample |
| 3 | Remove samples with too few good cells | 27 samples; QC violins |
| 4 | Normalize, choose variable genes, scale | top variable genes |
| 5 | PCA | PCA plot, elbow plot |
| 6 | UMAP without correction | UMAP colored by sample and condition |
| 7 | Harmony, UMAP again | corrected UMAP |
| 8 | Clusters | UMAP with cluster numbers |
| 9 | Marker genes | marker tables, top-marker dot plot |
| 10 | Name the cell types | known-marker dot plot, checks for unclear clusters, cell-type UMAP |
| 11 | Save and export | `.rds` object, cell table, (optional) count matrix |

---

## Background: The Seurat Package

[Seurat](https://satijalab.org/seurat/) is an R package for single-cell data, made by the Satija lab. It is one of the most widely used tools for scRNA-seq. We use **Seurat 5.5.0** (Seurat version 5) in R 4.6.2 (`module load r/4.6.2`; R version 4.6.2 in the RStudio app). Almost the whole analysis is a chain of Seurat functions; this section explains the one idea you need to read the code: the **Seurat object**.

### One object holds everything

A Seurat object is one R variable (here `seurat_obj`) that holds the counts **and** everything we calculate from them. Think of it as a box with labelled drawers:

```text
seurat_obj
├── assays          the expression data; here one assay, "RNA"
│   └── RNA
│       ├── counts      raw UMI counts            (genes x cells)   from Cell Ranger
│       ├── data        normalized counts         (genes x cells)   NormalizeData
│       ├── scale.data  scaled values             (variable genes x cells)  ScaleData
│       └── variable features: the 2,000 most variable genes        FindVariableFeatures
├── meta.data       one row per cell, one column per piece of information:
│                   sample, condition, nCount_RNA, nFeature_RNA, percent.mt,
│                   seurat_clusters, cell_type, ...
├── reductions      low-dimensional coordinates of each cell:
│                   pca, harmony, umap.unintegrated, umap.harmony
├── graphs          the cell-to-cell neighbor network                FindNeighbors
└── active.ident    the "identity" of each cell (by default the cluster number)
```

| Part | What it holds | How to look at it |
|---|---|---|
| `counts`, `data`, `scale.data` | genes × cells tables, called **layers** | `Layers(seurat_obj)`; `LayerData(seurat_obj, layer = "counts")[1:5, 1:3]` |
| `meta.data` | a data frame: one row per cell | `head(seurat_obj@meta.data)`; one column: `seurat_obj$sample` |
| `reductions` | PCA, Harmony, UMAP coordinates | `Reductions(seurat_obj)`; `Embeddings(seurat_obj, "umap.harmony")[1:3, ]` |
| identities | the group each cell belongs to (for markers and plots) | `Idents(seurat_obj)`; `table(Idents(seurat_obj))` |

Columns (genes × **cells**): in Seurat, each **column is a cell** and each **row is a gene**. `ncol(seurat_obj)` is the number of cells, `nrow(seurat_obj)` the number of genes.

### How the code works with the object

Almost every Seurat function takes the object, adds something to it, and gives the whole object back. So most lines look like this:

```r
seurat_obj <- NormalizeData(seurat_obj)     # adds the "data" layer
seurat_obj <- RunPCA(seurat_obj)            # adds the "pca" reduction
```

The `seurat_obj <-` at the start is important: without it, the result is printed and then lost. Plot functions (`DimPlot`, `VlnPlot`, `DotPlot`, `FeaturePlot`) are different: they do not change the object, they return a plot, which we save with `ggsave`.

| Step in this tutorial | Function | Adds to the object |
|---|---|---|
| Session 1 | `CreateSeuratObject`, `merge` | `counts` layers (one per sample); `meta.data` with `orig.ident`, `nCount_RNA`, `nFeature_RNA` |
| Session 1 | `PercentageFeatureSet`, `$sample <-` | `meta.data` columns `percent.mt`, `sample`, `condition`, `patient` |
| 2–3 | `subset` | nothing new: removes cells (columns) |
| 4 | `NormalizeData`, `FindVariableFeatures`, `ScaleData` | `data` and `scale.data` layers; the variable genes |
| 5 | `RunPCA` | reduction `pca` |
| 6 | `RunUMAP` | reduction `umap.unintegrated` |
| 7 | `IntegrateLayers(method = HarmonyIntegration)` | reduction `harmony` (the counts do not change) |
| 7 | `RunUMAP` | reduction `umap.harmony` |
| 8 | `FindNeighbors`, `FindClusters` | graphs; `meta.data` column `seurat_clusters`; identities = clusters |
| 10 | `$cell_type <-` | `meta.data` column `cell_type` |

### Layers in Seurat v5

When several samples are merged, Seurat v5 keeps one `counts` layer **per sample**. `JoinLayers` puts them into one table; `split` makes one layer per sample again (`split(seurat_obj[["RNA"]], f = seurat_obj$sample)` names them `counts.Healthy_D01`, `counts.Healthy_D02`, …). Harmony needs one layer per sample (Step 7); filtering and marker tests are easier with one joined table (Steps 1 and 9). That is why the script joins, splits, and joins again.

### Getting help

Type `?FindClusters` (or any function name) in RStudio to see its help page: the options, their defaults and an example. The Seurat website has longer tutorials ("vignettes"), for example the [PBMC 3k guided tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial) and the [integration tutorial](https://satijalab.org/seurat/articles/seurat5_integration).

---

## Step 0. Set Up And Settings

```r
setwd("/cluster/tufts/c27sp1bio0196/<your_utln>/wk8_9_scrnaseq/scripts")

library(Seurat)
library(ggplot2)
library(harmony)
library(patchwork)

dir.create("../figures", showWarnings = FALSE)
dir.create("../tables",  showWarnings = FALSE)
dir.create("../results", showWarnings = FALSE)
```

**Why.** All paths in the script start from the `scripts` folder (`../figures` = the `figures` folder next to it). `dir.create` makes the output folders if they do not exist yet; `showWarnings = FALSE` stays quiet if they already exist. `patchwork` puts several plots side by side.

### Settings

All choices that depend on the project are at the top of the script, in one place. For another project you change only this section; the rest of the script stays the same.

```r
INPUT_RDS <- "../results/s1_merged_raw.rds"

MIN_UMI   <- 500    # cell filter: at least this many UMIs
MIN_GENES <- 100    # cell filter: at least this many genes
MAX_MT    <- 10     # cell filter: at most this % of mitochondrial UMIs
MIN_CELLS <- 200    # sample filter: at least this many good cells per sample

N_PCS      <- 30    # number of principal components
RESOLUTION <- 0.5   # clustering resolution

TOP_MIN_PCT <- 0.5   # "top" marker genes must be expressed in >= 50% of the cluster's cells

known_markers <- list(
  "Basal KC"       = c("KRT5", "KRT14", "KRT15"),
  "Spinous KC"     = c("KRT1", "KRT10"),
  "Granular KC"    = c("FLG", "LORICRIN"),
  "Follicular KC"  = c("SOX9", "GJB6"),
  "Cycling"        = c("MKI67", "TOP2A"),
  "Fibroblast"     = c("COL1A1", "COL1A2", "DCN", "LUM"),
  "Endothelial"    = c("PECAM1", "VWF", "CDH5"),
  "Lymphatic EC"   = c("LYVE1", "PROX1", "CCL21"),
  "Pericyte"       = c("RGS5", "KCNJ8"),
  "Smooth muscle"  = c("MYH11", "ACTG2"),
  "T / NK"         = c("CD3D", "CD2", "NKG7"),
  "Myeloid"        = c("LYZ", "CD74", "HLA-DRA", "CD207"),
  "Mast"           = c("TPSAB1", "CPA3"),
  "B / plasma"     = c("MS4A1", "JCHAIN"),
  "Melanocyte"     = c("PMEL", "TYRP1", "MLANA"),
  "Schwann"        = c("MPZ", "PMP2"),
  "Eccrine gland"  = c("DCD", "SCGB2A2"),
  "Red blood cell" = c("HBB", "HBA1")
)

CHECK_CLUSTERS <- c("9", "18", "25")
CHECK_GENES    <- c("SOX9", "ABCA12", "FLG", "KRT14", "MT1X", "RPLP1", "COL1A1", "IFIT3", "KRT5")

ANNOTATION_FILE <- "../metadata/cluster_annotation.csv"
```

| Setting | What it is | Explained in |
|---|---|---|
| `INPUT_RDS` | the Seurat object to start from (course backup copy: `/cluster/tufts/workshop/applied_bi/data/wk8_9_scrnaseq/checkpoints/s1_merged_raw.rds`) | Step 1 |
| `MIN_UMI`, `MIN_GENES`, `MAX_MT` | cell filters; this project's paper used 500, 100, 10. Use your own from the Session 1 homework | Step 2 |
| `MIN_CELLS` | sample filter | Step 3 |
| `N_PCS` | principal components used for UMAP and clusters | Step 5 |
| `RESOLUTION` | cluster size | Step 8 |
| `TOP_MIN_PCT` | a gene must be expressed in at least this fraction of a cluster's cells to count as a "top" marker | Step 9 |
| `known_markers` | marker genes of the cell types you expect. This list is for **human skin**; replace it for another tissue | Step 10 |
| `CHECK_CLUSTERS`, `CHECK_GENES` | clusters that are hard to name, and genes to check for them. Fill in **after** Step 9: cluster numbers change from run to run | Step 10 |
| `ANNOTATION_FILE` | your cluster → cell type table | Step 10 |

---

## Step 1. Load The Data

```r
seurat_obj <- readRDS(INPUT_RDS)

seurat_obj
Layers(seurat_obj)
head(seurat_obj@meta.data)

seurat_obj <- JoinLayers(seurat_obj)
Layers(seurat_obj)
table(seurat_obj$sample)
```

**Look at the object first.** Typing the name of the object prints a short summary: number of genes ("features") and cells ("samples"; in Seurat, "samples" here means cells), the assays and the layers. `Layers` lists the count tables: one `counts.<sample>` layer per sample. `head(seurat_obj@meta.data)` shows the first 6 rows of the cell table.

**Output** (our analysis):

```text
An object of class Seurat 
31404 features across 68125 samples within 1 assay 
Active assay: RNA (31404 features, 0 variable features)
 28 layers present: counts.Healthy_D01, counts.Healthy_D02, counts.Healthy_D03, ...

 [1] "counts.Healthy_D01"     "counts.Healthy_D02"     "counts.Healthy_D03"    
 ...
[28] "counts.Lupus-NonLes_D7"

                                orig.ident nCount_RNA nFeature_RNA      sample
Healthy_D01_AAACGAAAGGGTTAGC-1 Healthy_D01       9290         3419 Healthy_D01
Healthy_D01_AAACGAACAATCAAGA-1 Healthy_D01      12148         4377 Healthy_D01
Healthy_D01_AAACGAACAGGTCCGT-1 Healthy_D01       6728         2997 Healthy_D01
...
                               condition patient percent.mt
Healthy_D01_AAACGAAAGGGTTAGC-1   healthy     H01   2.841765
Healthy_D01_AAACGAACAATCAAGA-1   healthy     H01   1.728680
Healthy_D01_AAACGAACAGGTCCGT-1   healthy     H01   4.072533
...
```

After `JoinLayers`:

```text
[1] "counts"
```

(Our analysis.) What to see:

- **31,404 features across 68,125 samples:** 31,404 genes and 68,125 cells. Seurat calls cells "samples" here. The reference has about 38,600 genes; genes found in fewer than 3 cells were dropped in Session 1 (`min.cells = 3`).
- **0 variable features:** we have not chosen variable genes yet (Step 4).
- **28 layers:** one `counts` layer per sample, named `counts.<sample>`. After `JoinLayers` there is one `counts` layer.
- **meta.data:** row names are the cell barcodes with the sample name in front (added by `merge` in Session 1, so barcodes from different samples stay unique). Columns: `orig.ident`, `nCount_RNA` and `nFeature_RNA` (made by Seurat), and `sample`, `condition`, `patient` and `percent.mt` (added by our Session 1 script). R prints the wide table in two parts.

**Why.** `readRDS` loads the object saved in Session 1 (`INPUT_RDS` in the settings; if you did not finish Session 1, set it to the course backup copy). In Seurat v5, merged samples are kept as separate count tables called **layers** (one per sample). `JoinLayers` puts them into one table, so we can filter all cells at once. We split them again in Step 4, because Harmony needs one layer per sample.

**Output.** Number of cells per sample:

```text
    Healthy_D01     Healthy_D02     Healthy_D03 ...     Healthy_D13 ...   Lupus-NonLes_D7
            698             927            1906 ...             109 ...              3628
```

(Our analysis: 28 samples, 68,125 cells in total; `Healthy_D13` has only 109.)

---

## Step 2. Filter Low-Quality Cells

Cell Ranger keeps every barcode that **looks** like a cell. Some of these are not good cells: empty droplets with a little free-floating RNA, broken cells, or dying cells. If we keep them, they can form their own clusters that look like a new cell type, and they add noise to every later step. We remove them with three QC numbers that Seurat calculated for every cell in Session 1.

We first **look** at where the thresholds cut, then **count** how many cells fail each rule, and then **apply the rules one at a time**, so you can see what each rule does. Applying them one at a time gives exactly the same cells as applying all three together; it is only easier to follow.

The thresholds are set in the settings (Step 0): `MIN_UMI <- 500`, `MIN_GENES <- 100`, `MAX_MT <- 10`, the values used in this project's paper. **Use your own thresholds from the Session 1 homework**, and write them in your report.

### The three QC numbers, one by one

**1. `nCount_RNA`: UMIs per cell (rule: at least `MIN_UMI`).**
The number of RNA molecules counted in the cell (each UMI = one molecule).

- *Too low:* the barcode may be an empty droplet that caught only free-floating ("ambient") RNA, or a cell that broke open and lost most of its RNA. There is not enough information to tell what the cell is.
- *Watch out:* some real cells are small and have little RNA (for example T cells or resting cells). A threshold that is too high removes them and makes those cell types look rarer than they are.
- *Here:* our Cell Ranger counts intronic reads, so cells have more UMIs than in the paper; 500 is a mild cut.

**2. `nFeature_RNA`: genes per cell (rule: at least `MIN_GENES`).**
The number of different genes with at least one UMI in the cell. It goes up and down together with the UMIs, but it tells you how **diverse** the cell's RNA is.

- *Too low:* very little information; the cell cannot be placed reliably in a cluster.
- *Very high (not filtered here):* a droplet with **two** cells (a doublet) can have unusually many genes and UMIs. Some analyses also remove cells above a maximum; we do not, but keep this in mind when a small cluster has markers of two cell types.
- *Note:* in Session 1, `CreateSeuratObject(..., min.cells = 3, min.features = 100)` already dropped cells with fewer than 100 genes. It then also dropped genes found in fewer than 3 cells of that sample, so a few cells end up just under 100 genes. That is why this rule still removes a handful of cells (11 in our analysis). It matters more if you choose a higher threshold.

**3. `percent.mt`: % of UMIs from mitochondrial genes (rule: at most `MAX_MT`).**
Mitochondria have their own small genome; its genes start with `MT-` (for example `MT-CO1`, `MT-ND1`).

- *Too high:* when a cell's outer membrane breaks, the RNA in the cytoplasm leaks out, but RNA inside the mitochondria (which have their own membranes) stays. The cell then looks mostly mitochondrial. A high `percent.mt` is a sign of a **damaged or dying** cell, often caused by the dissociation of the tissue.
- *Watch out:* some healthy cell types are naturally rich in mitochondria (very active cells, for example muscle-like cells), and the normal range differs between tissues. Look at the distribution before choosing a cut; 10% is common for human tissue, but not a rule.

### (a) Look first: where do the thresholds cut?

```r
meta <- seurat_obj@meta.data
p1 <- ggplot(meta, aes(x = nCount_RNA)) + geom_histogram(bins = 100) + scale_x_log10() +
      geom_vline(xintercept = MIN_UMI, color = "red") + labs(title = "UMIs per cell", x = "UMIs (log scale)")
p2 <- ggplot(meta, aes(x = nFeature_RNA)) + geom_histogram(bins = 100) + scale_x_log10() +
      geom_vline(xintercept = MIN_GENES, color = "red") + labs(title = "Genes per cell", x = "genes (log scale)")
p3 <- ggplot(meta, aes(x = percent.mt)) + geom_histogram(bins = 100) +
      geom_vline(xintercept = MAX_MT, color = "red") + labs(title = "Mitochondrial %", x = "% of UMIs")
ggsave("../figures/s2_qc_thresholds.png", p1 | p2 | p3, width = 15, height = 4, bg = "white")
```

`meta` is the table of all cells and their QC numbers. Each histogram counts how many cells have each value; the red line is your threshold. UMIs and genes are shown on a log scale because they range from hundreds to tens of thousands. `p1 | p2 | p3` (from the `patchwork` package) puts the three plots side by side.

![QC distributions with thresholds](assets/scrnaseq-cells-to-cell-types/s2_qc_thresholds.png)

**How to read it.** A good threshold sits in a valley: it cuts off a small group of low-quality cells (a separate bump or a long tail) without cutting into the main peak of good cells. If the red line cuts through the middle of the main peak, the threshold is too strict.

### (b) Count: how many cells fail each rule?

```r
fail_table <- data.frame(rule = c(paste("UMIs <", MIN_UMI), paste("genes <", MIN_GENES), paste("mito % >", MAX_MT)),
                         cells_failing = c(sum(meta$nCount_RNA < MIN_UMI),
                                           sum(meta$nFeature_RNA < MIN_GENES),
                                           sum(meta$percent.mt > MAX_MT)))
fail_table$percent_of_cells <- round(100 * fail_table$cells_failing / nrow(meta), 1)
fail_table
```

`meta$nCount_RNA < MIN_UMI` gives TRUE or FALSE for every cell; `sum()` counts the TRUEs. Each rule is counted on all cells, so a cell that fails two rules is counted twice.

**Output.**

```text
         rule cells_failing percent_of_cells
1  UMIs < 500            15              0.0
2 genes < 100            11              0.0
3 mito % > 10          7989             11.7
```

(Our analysis.) Almost all failing cells fail the mitochondrial rule: 11.7% of all cells have more than 10% mitochondrial UMIs. Only 26 cells have too few UMIs or genes.

### (c) Apply the rules one at a time

```r
cells_before <- table(seurat_obj$sample)
n_start <- ncol(seurat_obj)
seurat_obj <- subset(seurat_obj, subset = nCount_RNA >= MIN_UMI)
n_umi <- ncol(seurat_obj)
seurat_obj <- subset(seurat_obj, subset = nFeature_RNA >= MIN_GENES)
n_genes <- ncol(seurat_obj)
seurat_obj <- subset(seurat_obj, subset = percent.mt <= MAX_MT)
n_mt <- ncol(seurat_obj)
cells_after <- table(seurat_obj$sample)

step_table <- data.frame(step = c("start", paste("UMIs >=", MIN_UMI), paste("genes >=", MIN_GENES), paste("mito % <=", MAX_MT)),
                         cells_left = c(n_start, n_umi, n_genes, n_mt))
step_table$removed_in_this_step <- c(0, -diff(step_table$cells_left))
step_table
write.csv(step_table, "../tables/s2_cell_filter_steps.csv", row.names = FALSE)
```

Each `subset` keeps only the cells that pass one rule, and `ncol(seurat_obj)` counts the cells left. `diff()` takes the difference between neighbouring numbers, so `removed_in_this_step` is how many cells each rule removed **after** the rules before it.

**Output** (`../tables/s2_cell_filter_steps.csv`):

```text
          step cells_left removed_in_this_step
         start      68125                    0
   UMIs >= 500      68110                   15
  genes >= 100      68099                   11
  mito % <= 10      60117                 7982
```

(Our analysis.) The UMI and gene rules remove almost nothing: Cell Ranger already left out most empty droplets. The mitochondrial rule removes almost all of the 8,008 cells (12%). In (b), 7,989 cells failed the mitochondrial rule; here it removes 7,982, because 7 of those cells had already been removed by the UMI or gene rule.

**How to read it.** Compare with (b). The numbers can differ: a cell with few UMIs often also has few genes, so once the UMI rule has removed it, the gene rule finds nothing more to remove. The rule that removes the most cells is the one to check most carefully: is it removing damaged cells, or a real cell type?

### (d) The same, per sample

```r
filter_table <- data.frame(sample = names(cells_before),
                           before = as.vector(cells_before),
                           after  = as.vector(cells_after[names(cells_before)]))
filter_table$after[is.na(filter_table$after)] <- 0
filter_table$kept_percent <- round(100 * filter_table$after / filter_table$before, 1)
filter_table
write.csv(filter_table, "../tables/s2_cells_before_after_filter.csv", row.names = FALSE)
```

`as.vector(cells_after[names(cells_before)])` puts the "after" numbers in the same sample order as "before"; a sample with no cells left gets `NA`, which the next line turns into 0.

**Output** (`../tables/s2_cells_before_after_filter.csv`):

```text
         sample before after kept_percent
    Healthy_D01    698   662         94.8
    Healthy_D02    927   818         88.2
    Healthy_D03   1906  1701         89.2
    ...
   Lupus-Les_D4   2556  1927         75.4
    ...
    Healthy_D13    109    93         85.3
    ...
```

(Our analysis with the paper's thresholds: 68,125 cells before, 60,117 after, 88.2% kept. Full table: `../tables/s2_cells_before_after_filter.csv`.)

**How to read it.** Most samples should keep most of their cells: in our analysis, every sample kept 75–97%. The samples that lost the most were lesional and non-lesional lupus samples (`Lupus-Les_D4` 75%, `Lupus-Les_D2` 79%, `Lupus-NonLes_D3` 79%, `Lupus-NonLes_D2` 80%). A sample that loses many cells had many damaged or empty-looking cells: check its `percent.mt` violin from Session 1, and think about how hard that skin sample was to dissociate.

---

## Step 3. Remove Samples With Too Few Good Cells

`MIN_CELLS <- 200` is set in the settings (Step 0).

```r
cells_per_sample <- table(seurat_obj$sample)
cells_per_sample
small_samples <- names(cells_per_sample)[cells_per_sample < MIN_CELLS]
small_samples
seurat_obj <- subset(seurat_obj, subset = !(sample %in% small_samples))
ncol(seurat_obj)
```

**Why.** Step 2 judged single cells; now we judge whole samples. A sample with very few good cells gives unreliable results per sample: its cell-type proportions are based on a handful of cells, and its pseudobulk counts (Session 3) are weak. We use a **rule with a number** instead of removing a sample by name: the same rule applies to every sample, and it is easy to report ("samples with fewer than 200 cells after QC were removed").

| Code | Meaning |
|---|---|
| `table(seurat_obj$sample)` | number of cells per sample, after Step 2 |
| `names(...)[cells_per_sample < MIN_CELLS]` | names of the samples with fewer than 200 cells |
| `sample %in% small_samples` | TRUE for cells from those samples |
| `!( ... )` | NOT: keep all other cells |

**Output.** Cells per sample, the samples removed, and the total number of cells left:

```text
small_samples
[1] "Healthy_D13"          # 93 cells after filtering; the next smallest sample, Lupus-Les_D6, has 295
ncol(seurat_obj)
[1] 60024
```

**Why 200?** Before filtering, the smallest sample (`Healthy_D13`) had 111 cells and the next smallest (`Healthy_D01`) had 712. Any cut-off between about 150 and 500 gives the same result; 200 is a round number. To be honest: we chose the rule after seeing `Healthy_D13`, which is common in practice. That is why you also check that the removed sample is really a technical failure, and write both the rule and the sample in your report.

### Is `Healthy_D13` a failed sample, or just a small one?

The Cell Ranger report of `Healthy_D13` says: 111 cells, 98.4% sequencing saturation, and few UMIs and genes per cell, although it had the most reads of all samples.

**What is sequencing saturation?** Each RNA molecule captured in a droplet gets its own UMI (a random tag). During library preparation the molecules are copied by PCR, so one molecule can give many reads. Reads with the same cell barcode, UMI and gene are copies of **one** molecule, and Cell Ranger counts them once. Sequencing saturation is the fraction of reads that are such copies:

```text
saturation = 1 - (number of different molecules found / number of reads)
```

| Sample | Read pairs | Cells | Median UMIs per cell | Saturation | Meaning |
|---|---|---|---|---|---|
| `Lupus-NonLes_D6` | 39 million | 1,276 | 7,611 | 48.6% | about half of the reads found a new molecule: normal |
| `Healthy_D13` | 184 million | 111 | 2,595 | 98.4% | only 1.6% of reads found a new molecule; almost all reads were copies |

**Why is 98.4% bad here?** High saturation on its own is not a problem: it means the library was sequenced deeply enough, and more reads would add little. The problem is the combination. `Healthy_D13` got the **most** reads of all samples, but it still has only 111 cells and about 2,600 UMIs per cell, far fewer than `Lupus-NonLes_D6` with far fewer reads. So the library itself contained very few different molecules: few cells and/or little RNA were captured before sequencing. More sequencing cannot fix that; it only reads the same molecules again. `Healthy_D13` is a failed library, not just a small sample.

**Rule.** Remove data only for a clear reason, and always write the rule, the removed samples and the reason in your report.

After this step: 27 samples (13 healthy, 7 lesional, 7 non-lesional).

```r
p <- VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
             group.by = "sample", pt.size = 0, ncol = 1) &
     theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7))
ggsave("../figures/s2_qc_violin_after_filter.png", p, width = 12, height = 12, bg = "white")
```

![QC violins after filtering](assets/scrnaseq-cells-to-cell-types/s2_qc_violin_after_filter.png)

**How to read it.** Each violin shows the distribution of one QC number for one sample. Compare with the Session 1 violins (`s1_qc_violin.png`): the low tails of genes and UMIs and the high tail of `percent.mt` should now be cut at your thresholds, and `Healthy_D13` is gone.

---

## Step 4. Normalize, Choose Variable Genes, Scale

```r
seurat_obj[["RNA"]] <- split(seurat_obj[["RNA"]], f = seurat_obj$sample)

seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj)
head(VariableFeatures(seurat_obj), 20)
seurat_obj <- ScaleData(seurat_obj)
```

| Function | What it does | Why |
|---|---|---|
| `split(...)` | one count layer per sample again | Harmony (Step 7) works sample by sample |
| `NormalizeData` | for each cell: counts ÷ total UMIs × 10,000, then log | cells with more UMIs (deeper) become comparable to cells with fewer |
| `FindVariableFeatures` | picks the 2,000 genes that differ most between cells | these carry the cell-type signal; most other genes are similar in all cells or too noisy |
| `ScaleData` | each gene: mean 0, variance 1 | so that very highly expressed genes do not dominate the next step |

**Output.** The 20 most variable genes:

```text
 [1] "DCT"      "TYRP1"    "PMEL"     "CALML5"   "HLA-DPA1" "KRT2"    
 [7] "HLA-DQA1" "C15orf48" "HOPX"     "KRT15"    "G0S2"     "HLA-DPB1"
[13] "KRT17"    "MLANA"    "PTGDS"    "SBSN"     "APOD"     "CLIC3"   
[19] "EREG"     "KRT77"   
```

(Our analysis.) Most of these are cell-type genes: melanocytes (DCT, TYRP1, PMEL, MLANA), keratinocytes (KRT2, KRT15, KRT17, KRT77, SBSN, CALML5, HOPX), antigen-presenting myeloid cells (HLA-DPA1, HLA-DQA1, HLA-DPB1), and fibroblasts or vessel-associated cells (PTGDS, APOD). There are no mitochondrial (`MT-`) or ribosomal (`RPL`, `RPS`) genes: a good sign for the QC.

**How to read it.** You should recognise cell-type genes here (for example keratins in keratinocytes, collagens in fibroblasts, immune genes). If the list were full of mitochondrial or ribosomal genes, QC would need another look.

---

## Step 5. PCA

```r
seurat_obj <- RunPCA(seurat_obj, npcs = 50)

p <- DimPlot(seurat_obj, reduction = "pca", group.by = "sample", shuffle = TRUE) +
     theme(legend.text = element_text(size = 6))
ggsave("../figures/s2_pca_by_sample.png", p, width = 9, height = 6, bg = "white")

p <- ElbowPlot(seurat_obj, ndims = 50)
ggsave("../figures/s2_elbow.png", p, width = 6, height = 4, bg = "white")
```

**Why.** Each cell has 2,000 numbers (one per variable gene). PCA summarizes them into a few **principal components** (PCs): PC1 is the direction with the most variation between cells, PC2 the next, and so on. Most of the real structure (cell types) is in the first 20–30 PCs; later PCs are mostly noise.

![PCA, colored by sample](assets/scrnaseq-cells-to-cell-types/s2_pca_by_sample.png)

`shuffle = TRUE` draws the cells in random order. Without it, cells are drawn sample by sample, so the last samples are painted on top and hide the others; the plot then looks as if one sample dominates.

**How to read it.** Each dot is a cell, placed by its PC1 and PC2 values. Separate groups are usually different cell types. If one color (one sample) sits apart from the others, the sample differs technically.

![Elbow plot](assets/scrnaseq-cells-to-cell-types/s2_elbow.png)

**How to read it.** The y-axis is how much variation each PC explains. The curve drops fast and then becomes flat (the "elbow"). In our analysis it drops steeply until about PC 9 and flattens slowly after PC 20. PCs after the elbow add little. The paper used 30 PCs; we use `N_PCS <- 30` too (set in the settings; if you change it, run the steps after this one again). Using a few more PCs than the elbow is usually safe; using too few can merge cell types.

---

## Step 6. UMAP Without Correction

```r
seurat_obj <- RunUMAP(seurat_obj, dims = 1:N_PCS, reduction = "pca", reduction.name = "umap.unintegrated")
p <- DimPlot(seurat_obj, reduction = "umap.unintegrated", group.by = c("sample", "condition"), ncol = 2, shuffle = TRUE) &
     theme(legend.text = element_text(size = 6))
ggsave("../figures/s2_umap_before_harmony.png", p, width = 16, height = 6, bg = "white")
```

**Why.** UMAP draws the cells in 2D from the first 30 PCs: cells with similar expression end up close together. We first draw it **without** any correction, to see whether cells group by cell type or by sample.

![UMAP before Harmony, by sample (left) and condition (right)](assets/scrnaseq-cells-to-cell-types/s2_umap_before_harmony.png)

**How to read it.** In our analysis, the major cell groups are already separate before correction, and most groups contain cells from many samples. Inside the large keratinocyte group (bottom), cells partly form sample-specific patches. If one group of cells splits into pieces that each come mostly from one sample, that is a **batch effect**: each sample was processed and sequenced on its own. Some separation by condition can be real biology (for example interferon-activated keratinocytes in lupus skin). Distances between far-apart groups in a UMAP do not mean much; look at which cells are together.

---

## Step 7. Harmony, Then UMAP Again

```r
seurat_obj <- IntegrateLayers(seurat_obj, method = HarmonyIntegration,
                        orig.reduction = "pca", new.reduction = "harmony")
seurat_obj <- RunUMAP(seurat_obj, dims = 1:N_PCS, reduction = "harmony", reduction.name = "umap.harmony")
p <- DimPlot(seurat_obj, reduction = "umap.harmony", group.by = c("sample", "condition"), ncol = 2, shuffle = TRUE) &
     theme(legend.text = element_text(size = 6))
ggsave("../figures/s2_umap_after_harmony.png", p, width = 16, height = 6, bg = "white")

p <- DimPlot(seurat_obj, reduction = "umap.harmony", split.by = "condition", group.by = "condition") + NoLegend()
ggsave("../figures/s2_umap_split_by_condition.png", p, width = 15, height = 5, bg = "white")
```

**Why.** Harmony moves cells in PCA space so that cells of the same type from different samples come together, while different cell types stay apart. It uses the sample layers made in Step 4. The result is a new reduction called `harmony`; we use it for the UMAP and for clustering.

![UMAP after Harmony, by sample (left) and condition (right)](assets/scrnaseq-cells-to-cell-types/s2_umap_after_harmony.png)

**How to read it.** Samples should now be mixed inside each group of cells; in our analysis, the sample-specific patches in the keratinocyte group are much smaller. Check that known biology is still visible: correction that is too strong can also remove real differences.

![UMAP after Harmony, one panel per condition](assets/scrnaseq-cells-to-cell-types/s2_umap_split_by_condition.png)

**How to read it.** `split.by = "condition"` draws one panel per condition with the same UMAP coordinates. With many cells on top of each other, the colored plot above can hide one condition; separate panels show whether every cell group is present in healthy, lesional and non-lesional skin, and whether some group is larger in one condition.

**Important.** Harmony changes only the PCA coordinates, **not the counts**. Differential expression (Session 3) uses the original counts.

---

## Step 8. Clusters

```r
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:N_PCS)
seurat_obj <- FindClusters(seurat_obj, resolution = RESOLUTION)
cluster_sizes <- as.data.frame(table(seurat_obj$seurat_clusters))
colnames(cluster_sizes) <- c("cluster", "cells")
cluster_sizes
write.csv(cluster_sizes, "../tables/s2_cells_per_cluster.csv", row.names = FALSE)

p <- DimPlot(seurat_obj, reduction = "umap.harmony", group.by = "seurat_clusters", label = TRUE) + NoLegend()
ggsave("../figures/s2_umap_clusters.png", p, width = 8, height = 7, bg = "white")
```

**Why.** `FindNeighbors` finds, for every cell, the most similar other cells (in the Harmony space). `FindClusters` cuts this network into groups of cells that are more connected to each other than to the rest. `resolution` controls the size: lower = fewer, bigger clusters; higher = more, smaller clusters. The paper used 0.5 (`RESOLUTION <- 0.5` in the settings).

`FindClusters` first prints a short report. In our analysis: `Number of nodes: 60024` (cells), `Number of communities: 26` (clusters). "Louvain" is the name of the clustering method; "modularity" (0.94) measures how well the network splits into groups (closer to 1 = clearer groups).

**Output.** Number of cells in each cluster (`../tables/s2_cells_per_cluster.csv`):

```text
   cluster cells
1        0 10813
2        1  7433
3        2  6485
4        3  5661
5        4  3084
6        5  2993
7        6  2796
8        7  2577
9        8  2139
10       9  2045
11      10  1864
12      11  1796
13      12  1452
14      13  1370
15      14  1237
16      15   977
17      16   946
18      17   640
19      18   598
20      19   552
21      20   534
22      21   513
23      22   489
24      23   453
25      24   383
26      25   194
```

(Our analysis: 26 clusters, numbered 0 to 25; the paper also had 26. Seurat numbers clusters from the largest to the smallest.)

![UMAP with cluster numbers](assets/scrnaseq-cells-to-cell-types/s2_umap_clusters.png)

**How to read it.** Each number is a cluster. A cluster is **not** automatically a cell type: one cell type can be split into several clusters (for example keratinocytes at different stages), and a small cluster can be doublets or damaged cells. Steps 9 and 10 decide what each cluster is.

---

## Step 9. Marker Genes

```r
seurat_obj <- JoinLayers(seurat_obj)
markers <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.5,
                          max.cells.per.ident = 500)
write.csv(markers, "../tables/s2_cluster_markers_all.csv", row.names = FALSE)

good_markers <- markers[markers$p_val_adj < 0.05 & markers$pct.1 >= TOP_MIN_PCT, ]
top10 <- do.call(rbind, lapply(split(good_markers, good_markers$cluster),
                 function(x) head(x[order(-x$avg_log2FC), ], 10)))
write.csv(top10, "../tables/s2_cluster_markers_top10.csv", row.names = FALSE)
```

**Why.** For each cluster, `FindAllMarkers` compares its cells with all other cells and lists genes that are higher there. These **marker genes** tell us what the cluster is.

| Option | Meaning |
|---|---|
| `only.pos = TRUE` | only genes higher in the cluster (not lower) |
| `min.pct = 0.25` | gene expressed in at least 25% of the cells in the cluster or in the rest |
| `logfc.threshold = 0.5` | at least 0.5 log2 fold change (about 1.4×) |
| `max.cells.per.ident = 500` | use at most 500 cells per cluster: much faster, same top genes |

`JoinLayers` first, because marker tests need all counts in one table.

`good_markers` keeps genes that are significant (`p_val_adj < 0.05`) and expressed in at least half of the cluster's cells (`pct.1 >= TOP_MIN_PCT`). `top10` then keeps the 10 genes with the highest fold change (`avg_log2FC`) for each cluster. **Why the extra filter?** The genes with the highest fold change are often rare genes found in only a few cells of the cluster (tiny dots in the dot plot). In a first run without the filter, the top fold-change genes of cluster 0 were CLCA4 and CYP1A1, found in few cells; with the filter they are CHP2, KRT1 and F2RL1, expressed in most cells of the cluster.

**Output.** `../tables/s2_cluster_markers_top10.csv`, columns: `p_val`, `avg_log2FC`, `pct.1` (% of cells in the cluster with the gene), `pct.2` (% in all other cells), `p_val_adj`, `cluster`, `gene`.

```text
   gene cluster avg_log2FC pct.1 pct.2 p_val_adj
   CHP2       0       2.60 0.698 0.135   2.7e-70
   KRT1       0       2.56 0.997 0.303  1.9e-133
  F2RL1       0       2.33 0.557 0.163   2.9e-34
   ...
   CD3G       1       8.10 0.519 0.006   7.4e-69
   CD3D       1       7.87 0.662 0.008   1.0e-99
   CD3E       1       7.86 0.614 0.007   5.4e-78
```

(Our analysis. Example: KRT1 is in 99.7% of cluster 0's cells and 30.3% of all other cells: cluster 0 is spinous keratinocytes. CD3 genes are in more than half of cluster 1's cells and almost no other cells: T cells.)

```r
top3 <- do.call(rbind, lapply(split(good_markers, good_markers$cluster),
                function(x) head(x[order(-x$avg_log2FC), ], 3)))
p <- DotPlot(seurat_obj, features = unique(top3$gene), group.by = "seurat_clusters") +
     theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7))
ggsave("../figures/s2_dotplot_top3_markers.png", p, width = 18, height = 8, bg = "white")
```

![Top 3 marker genes per cluster](assets/scrnaseq-cells-to-cell-types/s2_dotplot_top3_markers.png)

**How to read a dot plot.** Rows are clusters, columns are genes. **Dot size** = % of cells in the cluster that express the gene. **Color** = average expression in those cells. A good marker has a big, dark dot in one cluster (or a few related clusters) and small, light dots elsewhere.

---

## Step 10. Name The Cell Types

```r
p <- DotPlot(seurat_obj, features = known_markers, group.by = "seurat_clusters") +
     theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 7),
           strip.text.x = element_text(angle = 90, hjust = 0, size = 9))
ggsave("../figures/s2_dotplot_known_markers.png", p, width = 18, height = 9, bg = "white")
```

**Why.** Step 9 found markers without any prior knowledge. Here we check genes that are **known** to mark each cell type, from the `known_markers` list in the settings. For human skin: KC = keratinocyte (basal → spinous → granular as they mature toward the skin surface; follicular KC line the hair follicle); EC = endothelial cell; pericytes and smooth muscle cells surround vessels; Schwann cells wrap nerves; red blood cells come from blood in the biopsy; CD207 marks Langerhans cells, the myeloid cells of the epidermis. For another tissue, replace the list with that tissue's markers. Together, the two dot plots let you give every cluster a name you can justify.

![Known skin cell-type markers per cluster](assets/scrnaseq-cells-to-cell-types/s2_dotplot_known_markers.png)

**How to read it.** Genes are grouped by cell type along the top. For each cluster (row), find the group of genes with big, dark dots: that is its likely cell type.

### When A Cluster Is Hard To Name

Most clusters are easy: one group of known markers has big, dark dots. A few are not. This is normal in every real dataset, and there is often **no single right answer**. What matters is that you collect evidence, choose a careful name, and write down why.

Clusters are usually hard to name for one of four reasons:

| Possible reason | What you see |
|---|---|
| **A state or subtype** of a known cell type (for example stressed or interferon-activated cells) | markers of one cell type, plus a group of extra genes (stress, interferon, cell cycle) |
| **Doublets**: two cells in one droplet | markers of two unrelated cell types in the same cells; more genes and UMIs than similar clusters; often small, and placed between two big groups on the UMAP |
| **Low-quality cells** | weaker cell-type markers; few genes; high mitochondrial, ribosomal or metallothionein (`MT1X`, `MT2A`) genes |
| **A cell type missing from your marker list** | strong, specific top genes that are not in `known_markers`: search them (for example in the [Human Protein Atlas](https://www.proteinatlas.org/humanproteome/single+cell)) |

The script collects the evidence for the clusters you list in `CHECK_CLUSTERS` (settings):

```r
# (a) more marker genes of these clusters
check_top10 <- top10[top10$cluster %in% CHECK_CLUSTERS, c("cluster", "gene", "pct.1", "pct.2", "avg_log2FC")]
rownames(check_top10) <- NULL
check_top10

# (b) QC numbers per cluster
p <- VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
             group.by = "seurat_clusters", pt.size = 0, ncol = 1)
ggsave("../figures/s2_qc_violin_by_cluster.png", p, width = 12, height = 10, bg = "white")

# (c) where do the cells of each cluster come from?
cluster_by_sample <- table(seurat_obj$seurat_clusters, seurat_obj$sample)
write.csv(as.data.frame.matrix(cluster_by_sample), "../tables/s2_cells_per_cluster_and_sample.csv")
top_sample_percent <- round(100 * apply(cluster_by_sample, 1, max) / rowSums(cluster_by_sample), 1)
top_sample_percent

cluster_by_condition <- round(100 * prop.table(table(seurat_obj$seurat_clusters, seurat_obj$condition), 1), 1)
cluster_by_condition
write.csv(as.data.frame.matrix(cluster_by_condition), "../tables/s2_condition_percent_per_cluster.csv")

# (d) where are the genes expressed on the UMAP?
p <- FeaturePlot(seurat_obj, features = CHECK_GENES, reduction = "umap.harmony", ncol = 3, order = TRUE)
ggsave("../figures/s2_featureplot_check_genes.png", p, width = 15, height = 13, bg = "white")
```

| Code | What it tells you |
|---|---|
| (a) `check_top10` | the top 10 genes of only the unclear clusters, with `pct.1` (in the cluster) and `pct.2` (elsewhere). `rownames(...) <- NULL` replaces long row names with simple numbers |
| (b) violins by cluster | a cluster with much **lower** genes/UMIs or **higher** `percent.mt` than its neighbors: low quality. Much **higher** genes and UMIs: maybe doublets |
| (c) `table(cluster, sample)` | cells per cluster and sample. `apply(..., 1, max) / rowSums(...)` gives, for each cluster (row), the % of cells from its biggest sample. If one sample makes most of a cluster (for example > 50% while it has only 5% of all cells), the cluster may be a technical effect of that sample |
| (c) `prop.table(..., 1)` | % of each cluster's cells from each condition (each row adds up to 100). A cluster found mostly in lesional skin may be a disease-related **state**: interesting biology, not an error |
| (d) `FeaturePlot` | colors each cell by one gene. `order = TRUE` draws the expressing cells on top. Shows whether a gene is in the whole cluster or only in some of its cells |

An optional extra test compares an unclear cluster with its closest neighbor directly, instead of with all other cells:

```r
head(FindMarkers(seurat_obj, ident.1 = "9", ident.2 = "10", only.pos = TRUE), 20)
```

**Output.**

Our analysis, with `CHECK_CLUSTERS <- c("9", "18", "25")`. (a) Top genes of the unclear clusters (first 5 of 10 per cluster shown):

```text
   cluster     gene pct.1 pct.2 avg_log2FC
1        9     NEBL 0.744 0.275   3.095079
2        9    CASZ1 0.682 0.246   2.962366
3        9   ABCA12 0.537 0.228   2.904370
4        9   FHIP1A 0.865 0.398   2.875684
5        9    CERS3 0.512 0.213   2.713387
...
11      18     MT1X 0.778 0.648   1.850490
12      18 MIR205HG 0.600 0.414   1.440454
13      18     KRT5 0.714 0.358   1.306493
14      18  SLC25A5 0.662 0.688   1.228861
15      18    KRT14 0.711 0.414   1.141986
...
21      25     PI16 0.505 0.096   3.277752
22      25      LUM 0.825 0.161   2.206231
23      25   COL1A1 0.990 0.261   1.958757
24      25    IFIT1 0.515 0.207   1.957687
25      25    CD248 0.655 0.134   1.949595
...
```

(c) `top_sample_percent`: % of each cluster's cells from its biggest sample:

```text
   0    1    2    3    4    5    6    7    8    9   10   11   12   13   14   15 
25.3 18.7 28.9 18.5 19.5 15.5 27.8 16.9 10.1 18.8 16.6 23.7 31.0 15.8 29.1 11.6 
  16   17   18   19   20   21   22   23   24   25 
38.4 18.3 22.1 13.0 13.3 14.4 17.0 23.6 17.5 31.4 
```

`cluster_by_condition`: % of each cluster's cells from each condition. For comparison, of **all** cells, 40.1% are healthy, 23.5% lesional and 36.5% non-lesional.

```text
     healthy lesional nonlesional
  0     34.2     21.2        44.6
  1     36.9     21.9        41.2
  2     33.0     19.1        47.9
  3     50.8     17.3        31.9
  4     33.0     27.5        39.5
  5     44.5     29.2        26.3
  6     62.6     17.1        20.4
  7     46.8     23.8        29.4
  8     37.5     34.2        28.3
  9     37.7     31.1        31.2
  10    33.5     31.7        34.9
  11    30.9     21.0        48.1
  12    63.8     16.8        19.4
  13    36.4     20.7        42.9
  14     9.5     64.2        26.4
  15    53.4     20.5        26.1
  16    35.2     16.5        48.3
  17    55.6     19.1        25.3
  18    58.7     12.7        28.6
  19    54.0     20.3        25.7
  20    36.3     33.1        30.5
  21    44.6     28.1        27.3
  22    61.1     23.1        15.7
  23    32.9     52.8        14.3
  24    57.2     29.8        13.1
  25    20.6     17.5        61.9
```

**What the checks show in our analysis.**

- **No cluster comes from one sample.** The biggest sample gives at most 38% of a cluster (cluster 16, mostly `Lupus-NonLes_D1`, the largest sample with 12% of all cells). So no cluster is just one sample's technical effect.
- **Cluster 14 (KRT6, KRT16, S100A8/9) is 64% lesional**, while only 23.5% of all cells are lesional. This is a disease-related keratinocyte **state**, not an error: a good example of a cluster that matters for the biology.
- **Cluster 18:** its top genes are weak markers. MT1X, RPLP1 and RPLP0 are found in almost as many other cells (`pct.2` 0.65–0.97) as in cluster 18. Its cells also have far fewer genes than the other basal keratinocytes (median about 870 vs about 3,000 genes; see the violin plot). This fits low-quality cells.
- **Cluster 25:** its cells have about 4,800 genes and 19,000 UMIs (median), against about 3,000–3,700 genes and 7,000–10,600 UMIs in the other fibroblast clusters. Twice the RNA, plus keratinocyte genes, fits **doublets** (a fibroblast and a keratinocyte in one droplet) better than a real interferon-high fibroblast state. It is also small (194 cells).
- **Cluster 9:** normal QC numbers, cells from all conditions and many samples. It is a real keratinocyte group; the open question is only its exact name.

![QC numbers per cluster](assets/scrnaseq-cells-to-cell-types/s2_qc_violin_by_cluster.png)

**How to read it.** One violin per cluster. Compare each unclear cluster with clusters of the same cell type. In our analysis, cluster 18 has far fewer genes and UMIs than the other basal keratinocyte clusters (2 and 16), and cluster 25 has more genes and UMIs than the other fibroblast clusters (3, 6, 12). Cluster 23 (red blood cells) has very few genes: red blood cells have almost no RNA except hemoglobin. Some other small clusters (19, 20, 21, 24) also have few genes but clear markers; they are worth a second look, but few genes alone is not a reason to remove a cluster. `percent.mt` stops at 10 everywhere because of our filter.

![Genes for the unclear clusters on the UMAP](assets/scrnaseq-cells-to-cell-types/s2_featureplot_check_genes.png)

**How to read it.** Each panel colors the cells by one gene (grey = not detected, blue = high). In our analysis:

- **RPLP1** (a ribosomal gene) is high in almost all cells, so it cannot mark one cluster: a "marker" like this suggests low quality, not a cell type.
- **FLG** is only at the tip of the keratinocyte group (granular cells), and **SOX9** is mostly in the basal and follicular area.
- **IFIT3** (an interferon gene) is in many cell types, not only in cluster 25. Interferon response is a feature of lupus skin in general, so interferon genes alone do not define a cell type.
- **KRT14** and **KRT5** (keratinocyte genes) appear as scattered dots inside the fibroblast group: single cells with genes of two cell types, as expected for doublets.

**The three unclear clusters in our analysis.**

| Cluster | Evidence | Possible names |
|---|---|---|
| 9 (2,045 cells) | keratinocyte genes; some SOX9 and GJB6 (hair follicle markers), but also ABCA12 and CERS3 (made in upper, granular layers); sits between the basal and spinous keratinocytes on the UMAP; normal QC | follicular KC? / another keratinocyte state? |
| 18 (598 cells) | weaker KRT5 and KRT14 than the other basal clusters; top genes MT1X and ribosomal genes (RPLP0, RPLP1), which are high in most other cells too; few genes per cell | low-quality or stressed basal KC? |
| 25 (194 cells) | fibroblast genes (COL1A1, LUM, PI16) plus interferon genes (IFIT1, IFIT3); also some keratinocyte genes (KRT14, MIR205HG); lies inside the big fibroblast group; about twice the genes and UMIs of other fibroblasts | interferon-high fibroblasts? / fibroblast–keratinocyte doublets? |

**Decide and record.** For each unclear cluster, choose one of three actions and write the reason in your annotation table and report:

1. **Name it with a question mark**, for example `Follicular KC?`. Keep the cells.
2. **Merge it** with its closest cell type, for example `Fibroblast`, if the extra genes do not change what the cells are. For the main cell-type question, this is often enough.
3. **Remove it** (`low quality`, `doublet`) only with clear evidence from (b) or (c), and say so in the report.

Then check whether the choice changes your conclusions: if cluster 25 is a real interferon-high fibroblast state, it is interesting for a lupus study (Session 3); if it is doublets, it is not.

### Name The Clusters By Hand

```r
annotation_template <- data.frame(cluster = cluster_sizes$cluster, cells = cluster_sizes$cells, cell_type = "")
write.csv(annotation_template, "../tables/s2_cluster_annotation_TEMPLATE.csv", row.names = FALSE)
```

1. Open `../tables/s2_cluster_annotation_TEMPLATE.csv`: one row per cluster. The `cells` column shows the cluster size, to help you (a very small cluster is more often doublets or damaged cells); only `cluster` and `cell_type` are used.
2. Fill in `cell_type` for every cluster. Several clusters can get the same name. If you cannot decide, write what you think it is with a question mark, for example `doublet?` or `low quality?`.
3. Save it as `../metadata/cluster_annotation.csv` (`ANNOTATION_FILE` in the settings).

The table is your record of the decisions: anyone can see which cluster got which name.

```r
annotation <- read.csv(ANNOTATION_FILE, colClasses = "character")
seurat_obj$cell_type <- annotation$cell_type[match(as.character(seurat_obj$seurat_clusters), annotation$cluster)]
table(seurat_obj$cell_type, useNA = "ifany")
```

**Why.** `match` looks up each cell's cluster number in your table and returns its name, so every cell gets a `cell_type`. `colClasses = "character"` reads cluster numbers as text, so "10" stays "10".

**Output.** Number of cells per cell type (`NA` = a cluster you did not name):

```text
          Activated KC               Basal KC                Cycling          Eccrine gland 
                  1237                   7431                   1370                    383 
           Endothelial             Fibroblast Fibroblast (IFN-high?)         Follicular KC? 
                  3506                  10461                    194                   2045 
           Granular KC        Low quality KC?           Lymphatic EC                   Mast 
                  1864                    598                    640                    534 
            Melanocyte                Myeloid               Pericyte         Red blood cell 
                  2139                   1796                   2577                    453 
               Schwann          Smooth muscle             Spinous KC                T cells 
                   489                    977                  13897                   7433 
```

(Our analysis, with the annotation shown below. No `NA`: every cluster got a name.)

<details>
<summary>The instructor's annotation from our analysis (open after you made your own)</summary>

| Cluster | Name | Main evidence |
|---|---|---|
| 0, 4 | Spinous KC | KRT1, KRT10; cluster 4 also KRT2, KRTDAP (upper spinous) |
| 2, 16 | Basal KC | KRT5, KRT14, KRT15, COL17A1 |
| 9 | Follicular KC? | SOX9, GJB6 in part; ABCA12, CERS3 |
| 10 | Granular KC | FLG, LORICRIN, FLG2, KPRP |
| 13 | Cycling | MKI67, TOP2A |
| 14 | Activated KC | KRT6A/B/C, KRT16, S100A8, S100A9 |
| 18 | Low-quality KC? | weak KRT5/KRT14; MT1X, ribosomal genes |
| 1 | T cells | CD3D, CD3E, CD2, IL7R |
| 3, 6, 12, 19 | Fibroblast | COL1A1, COL1A2, DCN, LUM |
| 25 | Fibroblast (IFN-high?) | COL1A1, LUM, IFIT1, IFIT3 |
| 5, 21 | Endothelial | PECAM1, VWF, CDH5 |
| 17 | Lymphatic EC | LYVE1, PROX1, CCL21 |
| 7 | Pericyte | RGS5, KCNJ8 |
| 15 | Smooth muscle | MYH11, CNN1 |
| 11 | Myeloid | LYZ, CD74, HLA-DRA |
| 20 | Mast | TPSAB1, CPA3 |
| 8 | Melanocyte | PMEL, TYRP1, MLANA, DCT |
| 22 | Schwann | MPZ, S100B |
| 24 | Eccrine gland | DCD, SCGB2A2 |
| 23 | Red blood cell | HBB, HBA1 |

</details>

```r
p <- DimPlot(seurat_obj, reduction = "umap.harmony", group.by = "cell_type", label = TRUE, repel = TRUE)
ggsave("../figures/s2_umap_cell_types.png", p, width = 10, height = 7, bg = "white")
```

![UMAP with cell-type names](assets/scrnaseq-cells-to-cell-types/s2_umap_cell_types.png)

**How to read it.** Compare with Figure 1 of the paper (10 major cell types; keratinocytes are the largest group, about 25,000 cells, then fibroblasts, about 8,600). In our analysis, all keratinocyte groups together (basal, spinous, granular, follicular?, cycling, activated, low quality?) have about 28,400 cells, fibroblasts about 10,700, then T cells (7,433) and endothelial cells (3,506). Your numbers differ a little from the paper because of the Cell Ranger version (introns counted) and your QC choices. B and plasma cells did not form their own cluster in our analysis.

```r
cells_per_type <- as.data.frame(table(sample = seurat_obj$sample, cell_type = seurat_obj$cell_type))
write.csv(cells_per_type, "../tables/s2_cells_per_sample_and_type.csv", row.names = FALSE)
```

**Why.** Cells per sample and cell type: the starting table for cell-type proportions in Session 3.

---

## Step 11. Save And Export

```r
saveRDS(seurat_obj, "../results/s2_annotated.rds")
```

**Why.** Saves the whole object (counts, normalized data, PCA, Harmony, UMAP, clusters, cell types) for Session 3.

### What you share when you publish

GEO and journals ask for the raw reads (FASTQ) and the **processed data**. For processed data, share **raw counts** (UMI counts), not only normalized values: normalized values can be made again from raw counts, not the other way round.

| What | Before or after your QC? | Share? |
|---|---|---|
| FASTQ files | before everything | yes (SRA) |
| Per-sample Cell Ranger matrices (`filtered_feature_bc_matrix`) | before your QC | yes, the usual processed data |
| Table of the cells you kept (sample, condition, QC numbers, cluster, cell type, UMAP) | after your QC | yes |
| Raw counts of only the kept cells (or the `.rds` object) | after your QC | often |
| Normalized or Harmony-corrected values | after | optional |

```r
cell_info <- seurat_obj@meta.data
cell_info$barcode <- colnames(seurat_obj)
umap_xy <- Embeddings(seurat_obj, "umap.harmony")
cell_info$UMAP_1 <- umap_xy[, 1]
cell_info$UMAP_2 <- umap_xy[, 2]
write.csv(cell_info, "../tables/s2_cell_metadata.csv", row.names = FALSE)
```

**Why.** One row per analysed cell, with everything we know about it. Together with the per-sample Cell Ranger matrices, this lets anyone repeat your analysis exactly, or try their own QC.

```r
EXPORT_MATRIX <- FALSE
if (EXPORT_MATRIX) {
  library(Matrix)
  out <- "../results/s2_counts_after_qc"
  dir.create(out, showWarnings = FALSE)
  counts <- LayerData(seurat_obj, assay = "RNA", layer = "counts")
  writeMM(counts, file.path(out, "matrix.mtx"))
  write.table(data.frame(rownames(counts), rownames(counts), "Gene Expression"),
              file.path(out, "features.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.table(data.frame(colnames(counts)), file.path(out, "barcodes.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
  system(paste("gzip -f", file.path(out, "*")))
  list.files(out)
}
```

**Why.** Writes the raw counts of the analysed cells in the same 3-file format as Cell Ranger (`matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz`), which `Read10X` can read back. It can be about 1 GB, so it only runs if you set `EXPORT_MATRIX <- TRUE`. Seurat keeps only gene names, so the name is written in both of the first two columns of `features.tsv`.

---

## Summary

| Decision | Our choice | Where you record it |
|---|---|---|
| Samples removed | fewer than 200 cells after QC → `Healthy_D13` (library failure) | script + report |
| Cell QC thresholds | ≥500 UMIs, ≥100 genes, ≤10% mito (paper) or yours | script + report |
| Number of PCs | 30 | script + report |
| Batch correction | Harmony, by sample | script |
| Clustering resolution | 0.5 | script + report |
| Cluster names | `metadata/cluster_annotation.csv` | file + report |

**Three things to remember:**

1. Remove samples and cells for a clear, written reason.
2. Harmony corrects the picture (PCA, UMAP, clusters), not the counts.
3. A cluster is a group of similar cells; a cell type is a name you give it from marker genes, and you must be able to justify it.
