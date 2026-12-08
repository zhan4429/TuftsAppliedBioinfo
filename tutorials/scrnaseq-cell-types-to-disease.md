# Single-Cell RNA-seq In R: From Cell Types To Disease Differences

Applied Bioinformatics - Tufts University Department of Biology

> A step-by-step walk through the R script `s3_01_cell_types_to_disease.R`: cell-type proportions, an interferon module score, and pseudobulk differential expression with DESeq2. For every step: why we do it, the code, and the result it gives. The script is general: it works for other projects after you change its SETTINGS section (Step 0).

**Data.** Human skin from Billi et al. 2022, *Sci Transl Med* ([paper](https://doi.org/10.1126/scitranslmed.abn2263), GEO [GSE186476](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186476)): 13 healthy people (after removing one failed sample in Session 2), and 7 people with cutaneous lupus (lesional and non-lesional skin from each).

**Starting point.** The annotated Seurat object from Session 2 (`s2_annotated.rds`): 60,024 cells with `sample`, `condition`, `patient`, `cell_type`, raw counts and normalized data. In the code it is called `seurat_obj`.

**Software.** R 4.6.2 with Seurat 5.5.0, DESeq2, ggplot2 and patchwork (`module load r/4.6.2` on the cluster, or the RStudio app in OnDemand with R version 4.6.2).

> **About the figures and outputs.** Figures and outputs come from the instructor's analysis of the full dataset (December 2026).

---

## Overview

| Step | What | Main output |
|---|---|---|
| – | Background: one sample = one data point | why we work per sample |
| 0 | Set up and settings | packages, all project-specific choices |
| 1 | Load the data, group cell types into major types | the object with `major_type` |
| 2 | Cell-type proportions per sample | counts and % per sample, two plots, tests |
| 3 | Interferon module score | score per cell, score per sample, tests |
| 4 | Build pseudobulk samples (comparison 1: lesional vs non-lesional, paired) | genes × samples count table |
| 5 | DESeq2 | DE table |
| 6 | Look at the DE result | sample PCA, volcano plot, top genes, interferon genes |
| 7 | Comparison 2: lesional vs healthy (not paired) | the same outputs for a second comparison |
| 8 | Bonus comparisons | other conditions or cell types |

---

## Background: One Sample = One Data Point

### The question

We want to know whether lupus skin differs from healthy skin, and lesional from non-lesional skin. The conclusions should hold for **new patients**, not only for the cells we happened to sequence.

### Cells are not independent replicates

Cells from one person share that person's genes, age, treatment, skin site, and the way the sample was handled and sequenced. If one lupus patient's sample has a strong interferon response, all of its 2,000 cells show it. A test that counts each cell as one replicate thinks it has 2,000 pieces of evidence, while it really has one person. This mistake is called **pseudoreplication**: the p-values become tiny, and many "significant" results do not hold in new patients.

**The fix:** first summarise each sample, then compare samples.

| Question | Per cell (avoid for testing) | Per sample (what we do) |
|---|---|---|
| Does a cell type change in number? | pool all cells of a condition | % of the cell type **in each sample** (Step 2) |
| Does a gene set respond? | compare all cells' scores | **mean** score of each sample (Step 3) |
| Which genes change? | `FindMarkers` on all cells | **pseudobulk**: add up counts of each sample, then DESeq2 (Steps 4–5) |

The number of data points is then the number of people: 7 patients (paired), 13 healthy people. That is small, so only clear and consistent differences will be significant. This is honest: it is the real amount of evidence.

Per-cell plots (UMAPs, violins) are still useful **to look at** the data; we just do not use cells as replicates in tests.

### Paired samples

Each patient gave one lesional and one non-lesional sample. Comparing the two samples **of the same person** removes person-to-person differences, so smaller changes can be found with the same number of people. Paired tests: `wilcox.test(..., paired = TRUE)` (Steps 2–3) and DESeq2 with `~ patient + condition` (Step 5).

---

## Step 0. Set Up And Settings

```r
setwd("/cluster/tufts/c27sp1bio0196/<your_utln>/wk8_9_scrnaseq/scripts")

library(Seurat)
library(ggplot2)
library(patchwork)
library(Matrix)
library(DESeq2)
```

`Matrix` handles the sparse count tables (mostly zeros); `DESeq2` does the differential expression (as in Week 6).

### Settings

```r
INPUT_RDS <- "../results/s2_annotated.rds"

MAJOR_TYPES <- c(
  "Basal KC"               = "Keratinocyte",
  "Spinous KC"             = "Keratinocyte",
  "Granular KC"            = "Keratinocyte",
  "Follicular KC?"         = "Keratinocyte",
  "Cycling"                = "Keratinocyte",
  "Activated KC"           = "Keratinocyte",
  "Fibroblast"             = "Fibroblast",
  "Fibroblast (IFN-high?)" = "Fibroblast",
  "Endothelial"            = "Endothelial",
  "Lymphatic EC"           = "Endothelial",
  "Pericyte"               = "Pericyte / smooth muscle",
  "Smooth muscle"          = "Pericyte / smooth muscle",
  "T cells"                = "T cell",
  "Myeloid"                = "Myeloid",
  "Mast"                   = "Mast",
  "Melanocyte"             = "Melanocyte",
  "Schwann"                = "Schwann",
  "Eccrine gland"          = "Eccrine gland"
)

CONDITIONS <- c("healthy", "nonlesional", "lesional")

GENESET_FILE <- "../genesets/HALLMARK_INTERFERON_ALPHA_RESPONSE.txt"
SCORE_NAME   <- "IFNa_score"

DE_CELL_TYPE    <- "Keratinocyte"
DE1_CONDITION_1 <- "lesional"
DE1_CONDITION_2 <- "nonlesional"
DE1_PAIRED      <- TRUE
DE2_CONDITION_1 <- "lesional"
DE2_CONDITION_2 <- "healthy"
DE2_PAIRED      <- FALSE
MIN_PB_CELLS    <- 20
PADJ_CUTOFF     <- 0.05
LFC_CUTOFF      <- 1
```

| Setting | What it is | Explained in |
|---|---|---|
| `INPUT_RDS` | the Session 2 object (course backup copy: `/cluster/tufts/workshop/applied_bi/data/wk8_9_scrnaseq/checkpoints/s2_annotated.rds`) | Step 1 |
| `MAJOR_TYPES` | your Session 2 cell-type names (left) grouped into major types (right); names not in the list are left out | Step 1 |
| `CONDITIONS` | the conditions, in plot order | Step 1 |
| `GENESET_FILE`, `SCORE_NAME` | the gene set for the module score, and the name of the score | Step 3 |
| `DE_CELL_TYPE` | the major type for differential expression | Steps 3–5 |
| `DE1_CONDITION_1`, `DE1_CONDITION_2`, `DE1_PAIRED` | comparison 1: condition 1 vs condition 2 (the reference); log2 fold change > 0 = higher in condition 1. `PAIRED = TRUE`: the same people are in both conditions | Steps 4–6 |
| `DE2_CONDITION_1`, `DE2_CONDITION_2`, `DE2_PAIRED` | comparison 2, the same way | Step 7 |
| `MIN_PB_CELLS` | a sample needs at least this many cells of `DE_CELL_TYPE` | Step 4 |
| `PADJ_CUTOFF`, `LFC_CUTOFF` | what we call significant (adjusted p) and large (2-fold) | Steps 5–6 |

---

## Step 1. Load The Data And Group Cell Types

```r
seurat_obj <- readRDS(INPUT_RDS)
seurat_obj
table(seurat_obj$cell_type, useNA = "ifany")

seurat_obj$major_type <- unname(MAJOR_TYPES[as.character(seurat_obj$cell_type)])
table(seurat_obj$cell_type, seurat_obj$major_type, useNA = "ifany")

seurat_obj <- subset(seurat_obj, subset = !is.na(major_type))
ncol(seurat_obj)

seurat_obj$condition <- factor(seurat_obj$condition, levels = CONDITIONS)

sample_info <- unique(seurat_obj@meta.data[, c("sample", "condition", "patient")])
sample_info <- sample_info[order(sample_info$condition, sample_info$sample), ]
rownames(sample_info) <- sample_info$sample
sample_info
```

**Why.** Fine cell types (basal, spinous, granular keratinocytes, ...) are useful for describing the tissue, but for comparing conditions we group them: small groups give noisy percentages and too few cells for pseudobulk.

| Code | Meaning |
|---|---|
| `MAJOR_TYPES[as.character(seurat_obj$cell_type)]` | looks up each cell's name in the list and returns its major type; a name not in the list gives `NA` |
| `unname(...)` | drops the names that the look-up keeps, so we store plain text |
| `subset(..., !is.na(major_type))` | keeps cells with a major type (drops red blood cells and low-quality cells) |
| `factor(..., levels = CONDITIONS)` | fixes the order of conditions in plots and tables |
| `unique(...[, c("sample", "condition", "patient")])` | one row per sample: the sample table used in every later step |

**Output.**

```text
> ncol(seurat_obj)
[1] 58973

> sample_info
                         sample   condition patient
Healthy_D01         Healthy_D01     healthy     H01
...
Healthy_D14         Healthy_D14     healthy     H14
Lupus-NonLes_D1 Lupus-NonLes_D1 nonlesional      P1
...
Lupus-NonLes_D7 Lupus-NonLes_D7 nonlesional      P7
Lupus-Les_D1       Lupus-Les_D1    lesional      P1
...
Lupus-Les_D7       Lupus-Les_D7    lesional      P7
```

(Our analysis: 60,024 cells minus 453 red blood cells and 598 low-quality keratinocytes = 58,973 cells; 27 samples. The `patient` column links each lesional sample to the non-lesional sample of the same person: P1 to P7.)

---

## Step 2. Cell-Type Proportions Per Sample

### (a) Count and turn into percentages

```r
counts_table <- table(seurat_obj$sample, seurat_obj$major_type)
counts_table
write.csv(as.data.frame.matrix(counts_table), "../tables/s3_celltype_counts_per_sample.csv")

percent_table <- round(100 * prop.table(counts_table, 1), 2)
percent_table
write.csv(as.data.frame.matrix(percent_table), "../tables/s3_celltype_percent_per_sample.csv")
```

`table(sample, major_type)` counts cells for every sample (rows) and major type (columns). `prop.table(..., 1)` divides each row by its total, so each **sample** adds up to 1; × 100 gives %.

**Output** (our analysis, first columns):

```text
                  Eccrine gland Endothelial Fibroblast Keratinocyte  Mast
  Healthy_D01              0.76       14.66      31.30        15.88  0.46
  Healthy_D02              2.01       22.08      34.00        14.93  0.63
  ...
  Healthy_D11              0.00        0.00       0.00        88.51  0.00
  ...
  Lupus-NonLes_D1          0.00        2.74       5.10        85.43  0.53
  Lupus-NonLes_D2          0.00        3.12      16.52        11.15  0.91
  ...
```

### (b) Plot: one bar per sample

```r
prop_long <- as.data.frame(percent_table)
colnames(prop_long) <- c("sample", "major_type", "percent")
prop_long$condition <- sample_info[as.character(prop_long$sample), "condition"]
prop_long$patient   <- sample_info[as.character(prop_long$sample), "patient"]
prop_long$sample    <- factor(prop_long$sample, levels = sample_info$sample)
prop_long$condition <- factor(prop_long$condition, levels = CONDITIONS)

p <- ggplot(prop_long, aes(x = sample, y = percent, fill = major_type)) +
     geom_col() +
     facet_grid(. ~ condition, scales = "free_x", space = "free_x") +
     labs(x = NULL, y = "% of cells in the sample", fill = "cell type") +
     theme_bw() +
     theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))
ggsave("../figures/s3_proportions_per_sample.png", p, width = 12, height = 5, bg = "white")
```

`as.data.frame(percent_table)` makes the "long" format ggplot needs: one row per sample and cell type. We then look up each sample's condition and patient in `sample_info`. `facet_grid(. ~ condition)` puts the conditions side by side.

![Cell-type proportions per sample](assets/scrnaseq-cell-types-to-disease/s3_proportions_per_sample.png)

**How to read it.** Each bar is one sample (100%). In our analysis, samples differ a lot **within** each condition: keratinocytes are 4–89% of a sample, fibroblasts 0–44%. `Healthy_D11` has almost only keratinocytes and no fibroblasts or vessels. In this study, the epidermis (keratinocytes, melanocytes) and the dermis (fibroblasts, vessels, most immune cells) were digested separately and mixed 1:1; how well each part was dissociated changes the mix. These differences come from sample preparation, and they are larger than any disease effect.

### (c) Plot: one dot per sample, by condition

```r
p <- ggplot(prop_long, aes(x = condition, y = percent)) +
     geom_boxplot(outlier.shape = NA, colour = "grey50") +
     geom_line(data = prop_long[prop_long$condition != "healthy", ],
               aes(group = patient), colour = "grey70") +
     geom_point(aes(colour = condition), size = 1.5) +
     facet_wrap(~ major_type, scales = "free_y", ncol = 5) +
     labs(x = NULL, y = "% of cells in the sample") +
     theme_bw() +
     theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none")
ggsave("../figures/s3_proportions_by_condition.png", p, width = 13, height = 6, bg = "white")
```

`geom_line(aes(group = patient))` joins the lesional and non-lesional samples of the same patient (healthy people have only one sample, so they are left out of the lines). `facet_wrap(~ major_type, scales = "free_y")` gives one panel per cell type, each with its own y-axis.

![Proportions by condition, one dot per sample](assets/scrnaseq-cell-types-to-disease/s3_proportions_by_condition.png)

**How to read it.** Compare the boxes, and follow the grey lines: if most lines go the same way, the change is consistent within patients. In our analysis, melanocytes go up from non-lesional to lesional in all 7 patients; most other cell types go up in some patients and down in others.

### (d) Tests, one per cell type

```r
prop_tests <- data.frame(major_type = colnames(percent_table))
prop_tests$median_healthy      <- NA
prop_tests$median_nonlesional  <- NA
prop_tests$median_lesional     <- NA
prop_tests$p_les_vs_nonles     <- NA
prop_tests$p_nonles_vs_healthy <- NA
prop_tests$p_les_vs_healthy    <- NA

les_samples    <- sample_info$sample[sample_info$condition == "lesional"]
nonles_samples <- sample_info$sample[sample_info$condition == "nonlesional"]
hea_samples    <- sample_info$sample[sample_info$condition == "healthy"]
nonles_samples <- nonles_samples[match(sample_info[les_samples, "patient"], sample_info[nonles_samples, "patient"])]

for (i in seq_len(nrow(prop_tests))) {
  type   <- prop_tests$major_type[i]
  les    <- percent_table[les_samples, type]
  nonles <- percent_table[nonles_samples, type]
  hea    <- percent_table[hea_samples, type]
  prop_tests$median_healthy[i]      <- median(hea)
  prop_tests$median_nonlesional[i]  <- median(nonles)
  prop_tests$median_lesional[i]     <- median(les)
  prop_tests$p_les_vs_nonles[i]     <- wilcox.test(les, nonles, paired = TRUE, exact = FALSE)$p.value
  prop_tests$p_nonles_vs_healthy[i] <- wilcox.test(nonles, hea, exact = FALSE)$p.value
  prop_tests$p_les_vs_healthy[i]    <- wilcox.test(les, hea, exact = FALSE)$p.value
}
prop_tests$padj_les_vs_nonles     <- p.adjust(prop_tests$p_les_vs_nonles, method = "BH")
prop_tests$padj_nonles_vs_healthy <- p.adjust(prop_tests$p_nonles_vs_healthy, method = "BH")
prop_tests$padj_les_vs_healthy    <- p.adjust(prop_tests$p_les_vs_healthy, method = "BH")
prop_tests[, -1] <- signif(prop_tests[, -1], 3)
prop_tests
write.csv(prop_tests, "../tables/s3_proportion_tests.csv", row.names = FALSE)
```

| Code | Meaning |
|---|---|
| `match(...)` line | puts the non-lesional samples in the same patient order as the lesional ones, so that sample 1 of each list is patient P1, and so on. A paired test needs this |
| `for (i in ...)` | repeats the same tests for each cell type (row `i` of `prop_tests`) |
| `wilcox.test(les, nonles, paired = TRUE)` | Wilcoxon signed-rank test: are the within-patient differences mostly in one direction? |
| `wilcox.test(nonles, hea)` | Wilcoxon rank-sum test between two groups of different people (unpaired) |
| `exact = FALSE` | use the normal approximation (avoids warnings when values are tied) |
| `p.adjust(..., method = "BH")` | we ran 10 tests per comparison, one per cell type; Benjamini-Hochberg correction keeps the false discovery rate at 5% |

**Why Wilcoxon?** It uses ranks, not the values themselves, so it does not assume normal data and is not driven by one extreme sample. With 7 pairs, the smallest possible p-value of the paired test is about 0.02 (all 7 patients change in the same direction), so with 7 patients only a perfectly consistent change can reach p < 0.05.

**Output** (our analysis):

```text
                 major_type median_healthy median_nonlesional median_lesional p_les_vs_nonles padj_les_vs_nonles
1             Eccrine gland           0.76               0.24            0.61          0.1510              0.754
2               Endothelial          10.10               6.93            6.90          0.5540              1.000
3                Fibroblast          30.50              12.40            7.59          0.8000              1.000
4              Keratinocyte          15.90              36.00           41.40          0.5540              1.000
5                      Mast           0.71               0.69            1.03          0.8000              1.000
6                Melanocyte           2.03               2.78            5.88          0.0225              0.225
7                   Myeloid           2.68               1.65            2.16          1.0000              1.000
8  Pericyte / smooth muscle           8.92               4.22            5.75          0.9330              1.000
9                   Schwann           1.48               0.30            0.41          0.9330              1.000
10                   T cell           9.08               7.76            8.02          0.5540              1.000
```

(Shown: the lesional vs non-lesional columns; the file also has the comparisons with healthy. In our analysis, no adjusted p-value is below 0.2 in any comparison.)

**How to read it.** The medians suggest more keratinocytes and fewer fibroblasts in lupus samples, but the samples differ so much (Step 2b) that no difference is significant. Melanocytes go up in all 7 patients (p = 0.02), but after correcting for 10 tests the adjusted p-value is 0.23. The paper reported more myeloid cells in lupus skin; when each sample counts once, we do not see that (medians 2.7%, 1.7% and 2.2%).

**Proportions are linked.** Percentages add up to 100%. If keratinocytes go up because the epidermis was dissociated better, all dermal cell types go down, even if their real number did not change. Methods made for this kind of data exist (for example `propeller` in the speckle package, or scCODA); with 7 patients and this much sample-to-sample variation, they will not change the main message.

---

## Step 3. Interferon Module Score

**What is interferon?** Interferon alpha (IFN-α) is a signal that cells release during viral infection. It makes nearby cells switch on hundreds of **interferon-stimulated genes** (ISGs) that block virus replication. In lupus, the interferon signal is high even without infection, and it is thought to drive the disease. The paper found a strong interferon response in lupus keratinocytes.

**The gene set.** `HALLMARK_INTERFERON_ALPHA_RESPONSE` from MSigDB (97 genes) lists genes that go up after IFN-α. It is in `../genesets/` as a text file with one gene per line.

### (a) Read the gene set

```r
geneset <- readLines(GENESET_FILE)
length(geneset)
geneset_found <- geneset[geneset %in% rownames(seurat_obj)]
length(geneset_found)
setdiff(geneset, geneset_found)
```

`readLines` reads one gene per line. `%in% rownames(seurat_obj)` keeps the genes that exist in our data (gene names can differ between gene set and reference versions; genes found in fewer than 3 cells were also removed in Session 1). `setdiff` lists the genes that were not found.

**Output.**

```text
> length(geneset)
[1] 97
> length(geneset_found)
[1] 97
> setdiff(geneset, geneset_found)
character(0)
```

(Our analysis: all 97 genes of the set are in our data; `character(0)` means an empty list, so no gene is missing.)

### (b) One score per cell

```r
set.seed(1)
seurat_obj <- AddModuleScore(seurat_obj, features = list(geneset_found), name = SCORE_NAME)
score_col <- paste0(SCORE_NAME, "1")
summary(seurat_obj@meta.data[[score_col]])

p <- FeaturePlot(seurat_obj, features = score_col, reduction = "umap.harmony", order = TRUE) +
     scale_colour_gradient2(low = "blue", mid = "lightgrey", high = "red", midpoint = 0)
ggsave("../figures/s3_ifn_score_umap.png", p, width = 8, height = 7, bg = "white")

p <- VlnPlot(seurat_obj, features = score_col, group.by = "major_type", split.by = "condition",
             pt.size = 0) +
     theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("../figures/s3_ifn_score_violin_by_type.png", p, width = 14, height = 5, bg = "white")
```

**How `AddModuleScore` works.** For each cell: the average (normalized) expression of the gene-set genes, **minus** the average of control genes. Control genes are chosen at random, but with expression levels similar to the gene-set genes (Seurat sorts all genes into 24 bins by average expression and picks 100 control genes from the same bin as each gene-set gene). The subtraction removes the effect of how much RNA a cell has overall. A score above 0: the gene set is higher than expected in that cell; below 0: lower.

| Code | Meaning |
|---|---|
| `set.seed(1)` | the control genes are random; a fixed seed gives the same scores every time |
| `features = list(geneset_found)` | a list, because `AddModuleScore` can score several gene sets at once |
| `name = SCORE_NAME` | Seurat adds a number for each gene set: the column is `IFNa_score1` |
| `scale_colour_gradient2(..., midpoint = 0)` | blue below 0, grey at 0, red above 0 |
| `split.by = "condition"` | for each major type, one violin per condition |

**Output.**

```text
     Min.   1st Qu.    Median      Mean   3rd Qu.      Max. 
-0.274923 -0.096646 -0.005277  0.041019  0.120177  1.328213 
```

(Our analysis, all 58,973 cells.) Half of the cells score below about 0 and half above; a few cells reach 1.3. The mean (0.04) is higher than the median because of these high-scoring cells.

![Interferon score on the UMAP](assets/scrnaseq-cell-types-to-disease/s3_ifn_score_umap.png)

![Interferon score per major type and condition](assets/scrnaseq-cell-types-to-disease/s3_ifn_score_violin_by_type.png)

**How to read it.** On the UMAP, red cells (score above 0) are found in every cell group, not only in immune cells. In the violins, the score is higher in lupus skin than in healthy skin in every major cell type, and the **non-lesional** violins are often as high as or higher than the lesional ones (for example endothelial cells, fibroblasts, melanocytes, T cells). Interferon acts on the whole skin of lupus patients, even where it looks normal. The violins are per cell: good for seeing the pattern, but not for testing (Background).

### (c) One score per sample, in keratinocytes

```r
de_cells <- seurat_obj$major_type == DE_CELL_TYPE
score_per_sample <- tapply(seurat_obj@meta.data[[score_col]][de_cells], seurat_obj$sample[de_cells], mean)
cells_per_sample <- table(seurat_obj$sample[de_cells])
score_table <- data.frame(sample = names(score_per_sample),
                          cells = as.vector(cells_per_sample[names(score_per_sample)]),
                          mean_score = round(as.vector(score_per_sample), 4))
score_table$condition <- factor(sample_info[score_table$sample, "condition"], levels = CONDITIONS)
score_table$patient   <- sample_info[score_table$sample, "patient"]
score_table <- score_table[order(score_table$condition, score_table$sample), ]
score_table
write.csv(score_table, "../tables/s3_ifn_score_per_sample.csv", row.names = FALSE)
```

`tapply(values, groups, mean)` splits the scores of the keratinocytes by sample and takes the mean of each group: one number per sample. `cells` tells you how many cells each mean is based on.

```r
p <- ggplot(score_table, aes(x = condition, y = mean_score)) +
     geom_boxplot(outlier.shape = NA, colour = "grey50") +
     geom_line(data = score_table[score_table$condition != "healthy", ],
               aes(group = patient), colour = "grey70") +
     geom_point(aes(colour = condition), size = 2) +
     labs(x = NULL, y = paste("mean", SCORE_NAME, "per sample"), title = DE_CELL_TYPE) +
     theme_bw() + theme(legend.position = "none")
ggsave("../figures/s3_ifn_score_per_sample.png", p, width = 5, height = 4, bg = "white")

les    <- score_table$mean_score[match(les_samples, score_table$sample)]
nonles <- score_table$mean_score[match(nonles_samples, score_table$sample)]
hea    <- score_table$mean_score[match(hea_samples, score_table$sample)]
wilcox.test(les, nonles, paired = TRUE, exact = FALSE)
wilcox.test(nonles, hea, exact = FALSE)
wilcox.test(les, hea, exact = FALSE)
```

The same tests as in Step 2d, now on the per-sample mean scores. `match(les_samples, score_table$sample)` takes the scores in the same patient order as before.

**Output.**

```text
            sample cells mean_score   condition patient
       Healthy_D01   104    -0.0940     healthy     H01
       Healthy_D02   119    -0.1189     healthy     H02
       ...                                   (all 13 healthy: -0.150 to -0.052)
   Lupus-NonLes_D1  6269    -0.1174 nonlesional      P1
   Lupus-NonLes_D2   293     0.2006 nonlesional      P2
   Lupus-NonLes_D3   551     0.2705 nonlesional      P3
   Lupus-NonLes_D4  1241     0.2710 nonlesional      P4
   Lupus-NonLes_D5   670    -0.0174 nonlesional      P5
   Lupus-NonLes_D6    45    -0.0007 nonlesional      P6
   Lupus-NonLes_D7  2738    -0.0236 nonlesional      P7
      Lupus-Les_D1   817    -0.1022    lesional      P1
      Lupus-Les_D2   100    -0.1186    lesional      P2
      Lupus-Les_D3  1082    -0.0488    lesional      P3
      Lupus-Les_D4  1218    -0.0646    lesional      P4
      Lupus-Les_D5   792     0.2487    lesional      P5
      Lupus-Les_D6   120     0.1586    lesional      P6
      Lupus-Les_D7  2707     0.1313    lesional      P7
```

p-values of the three tests (our analysis): lesional vs non-lesional (paired) 0.55; non-lesional vs healthy 0.002; lesional vs healthy 0.01.

![Mean keratinocyte interferon score per sample](assets/scrnaseq-cell-types-to-disease/s3_ifn_score_per_sample.png)

**How to read it.** All healthy samples are low and close together. Both lupus conditions are higher than healthy skin (p = 0.002 and 0.01), but lesional and non-lesional skin do not differ: the lines go up in 4 patients and down in 3. Three patients (P2, P3, P4) have their highest score in the **non-lesional** sample. Patient P1 has a low score in both samples. The paper reported that keratinocytes of non-lesional lupus skin already have a high interferon response: the skin looks normal, but the cells are already "primed" (prelesional).

---

## Step 4. Build Pseudobulk Samples

### Two files: the main script runs the DE steps twice

Steps 4–6 are the same for every comparison, so they are in a second file, `s3_02_pseudobulk_de.R`. Part 3 of the main script sets comparison 1 and runs that file; Part 4 sets comparison 2 and runs it again (Step 7):

```r
DE_CONDITION_1 <- DE1_CONDITION_1
DE_CONDITION_2 <- DE1_CONDITION_2
DE_PAIRED      <- DE1_PAIRED
source("s3_02_pseudobulk_de.R", echo = TRUE, max.deparse.length = 300)
```

`source()` runs a whole R file, as if you typed its lines one by one. `echo = TRUE` prints each line and its result, so you can follow it in the console (`max.deparse.length` lets it print long lines in full). To go step by step instead, set the three `DE_...` lines, then open `s3_02_pseudobulk_de.R` and run it line by line. The code below is from that file.

The first lines of `s3_02_pseudobulk_de.R` make a short name for the comparison, used at the end of every output file name, so comparison 2 does not overwrite comparison 1:

```r
comparison <- paste0(DE_CONDITION_1, "_vs_", DE_CONDITION_2, "_", DE_CELL_TYPE)
comparison <- gsub("[^A-Za-z0-9]+", "_", comparison)
comparison
```

`gsub("[^A-Za-z0-9]+", "_", ...)` replaces every run of characters that are not letters or digits by `_`, so a cell type such as "T cell" or "Pericyte / smooth muscle" gives a safe file name (`T_cell`, `Pericyte_smooth_muscle`).

```text
[1] "lesional_vs_nonlesional_Keratinocyte"
```

**Idea.** For each sample, add up the raw counts of all its keratinocytes. Each sample becomes one column of counts, like a bulk RNA-seq sample. Then we can use DESeq2, which you know from Week 6, with one column per person.

```text
counts of one sample's cells          pseudobulk
gene   cell1 cell2 cell3 ... cell800    gene   Lupus-Les_D1  Lupus-NonLes_D1 ...
KRT14      3     0     5 ...       2    KRT14       1520             1102
IFI27      1     2     0 ...       4    IFI27        890              120
```

### (a) Keep one cell type and two conditions

```r
de_obj <- subset(seurat_obj, subset = major_type == DE_CELL_TYPE &
                                      condition %in% c(DE_CONDITION_1, DE_CONDITION_2))
table(de_obj$sample)
```

### (b) Add up the counts per sample

```r
counts <- LayerData(de_obj, assay = "RNA", layer = "counts")
pb_samples <- unique(de_obj$sample)
pb_counts <- matrix(0, nrow = nrow(counts), ncol = length(pb_samples),
                    dimnames = list(rownames(counts), pb_samples))
for (s in pb_samples) {
  pb_counts[, s] <- rowSums(counts[, de_obj$sample == s, drop = FALSE])
}
dim(pb_counts)
pb_counts[1:5, 1:4]
```

| Code | Meaning |
|---|---|
| `LayerData(..., layer = "counts")` | the **raw** UMI counts (genes × cells). Not normalized data, and not Harmony: DESeq2 needs raw counts |
| `matrix(0, ...)` | an empty table: one row per gene, one column per sample |
| `for (s in pb_samples)` | for each sample... |
| `counts[, de_obj$sample == s, drop = FALSE]` | ...take the columns (cells) of that sample; `drop = FALSE` keeps a table even if a sample has one cell |
| `rowSums(...)` | ...and add up each gene over those cells |

**Output.**

```text
> dim(pb_counts)
[1] 31404    14
> pb_counts[1:5, 1:4]
                Lupus-Les_D1 Lupus-Les_D2 Lupus-Les_D3 Lupus-Les_D4
ENSG00000241860           64            1            7           12
ENSG00000291215          106           11          106          103
LINC01409                 21            0           21           20
ENSG00000290784           20            2           42           46
LINC00115                 20            6           15           38
```

(Our analysis: 31,404 genes × 14 samples. Genes without a gene symbol in the reference keep their Ensembl ID, such as `ENSG00000241860`. Samples with few cells, such as `Lupus-Les_D2` with 100 keratinocytes, have small counts.)

### (c) Sample table, and remove small samples

```r
pb_info <- sample_info[pb_samples, ]
pb_info$cells <- as.vector(table(de_obj$sample)[pb_samples])
pb_info$total_counts <- colSums(pb_counts)
pb_info
too_few <- pb_info$sample[pb_info$cells < MIN_PB_CELLS]
too_few

pb_info <- pb_info[!(pb_info$sample %in% too_few), ]
if (DE_PAIRED) {
  patient_n <- table(pb_info$patient)
  pb_info <- pb_info[pb_info$patient %in% names(patient_n)[patient_n == 2], ]
}
pb_info
pb_counts <- pb_counts[, pb_info$sample]
write.csv(pb_info, paste0("../tables/s3_pseudobulk_samples_", comparison, ".csv"), row.names = FALSE)
```

**Why.** A pseudobulk sample made of very few cells is noisy. We remove samples with fewer than `MIN_PB_CELLS` cells. In a paired design, a patient without both samples cannot be compared with itself, so we keep only patients with 2 samples left (`patient_n == 2`).

**Output** (our analysis):

```text
         sample   condition patient cells total_counts
   Lupus-Les_D1    lesional      P1   817     33310333
   Lupus-Les_D2    lesional      P2   100      1927550
   Lupus-Les_D3    lesional      P3  1082     23406662
   Lupus-Les_D4    lesional      P4  1218     23772950
   Lupus-Les_D5    lesional      P5   792     30730057
   Lupus-Les_D6    lesional      P6   120      3179020
   Lupus-Les_D7    lesional      P7  2707     42329692
Lupus-NonLes_D1 nonlesional      P1  6269     67229702
Lupus-NonLes_D2 nonlesional      P2   293      6796093
Lupus-NonLes_D3 nonlesional      P3   551     16140129
Lupus-NonLes_D4 nonlesional      P4  1241     13394310
Lupus-NonLes_D5 nonlesional      P5   670     11971399
Lupus-NonLes_D6 nonlesional      P6    45       967220
Lupus-NonLes_D7 nonlesional      P7  2738     40308622

> too_few
character(0)
```

**How to read it.** All 14 samples have at least 20 keratinocytes, so all 7 patients are kept. The smallest is `Lupus-NonLes_D6` with 45 cells. With `MIN_PB_CELLS <- 50`, it would be removed, and patient P6 with it (6 pairs left). Choose the threshold before you look at the DE result, and report it. The total counts per pseudobulk sample range from about 1 million (`Lupus-NonLes_D6`) to 67 million (`Lupus-NonLes_D1`): DESeq2 corrects for this with size factors, but the small samples are noisier.

---

## Step 5. DESeq2

```r
pb_info$condition <- factor(pb_info$condition, levels = c(DE_CONDITION_2, DE_CONDITION_1))
pb_info$patient   <- factor(pb_info$patient)
if (DE_PAIRED) {
  design_formula <- ~ patient + condition
} else {
  design_formula <- ~ condition
}
design_formula

dds <- DESeqDataSetFromMatrix(countData = round(pb_counts), colData = pb_info, design = design_formula)
keep <- rowSums(counts(dds) >= 10) >= 3
table(keep)
dds <- dds[keep, ]
dds <- DESeq(dds)
resultsNames(dds)

res <- results(dds, contrast = c("condition", DE_CONDITION_1, DE_CONDITION_2))
summary(res, alpha = PADJ_CUTOFF)
```

| Code | Meaning |
|---|---|
| `factor(..., levels = c(DE_CONDITION_2, DE_CONDITION_1))` | the reference (non-lesional) first |
| `~ patient + condition` | the paired design: compare conditions **within** each patient. The last term is the one we test |
| `round(pb_counts)` | DESeq2 needs whole numbers (the sums already are; `round` makes sure) |
| `keep <- rowSums(counts(dds) >= 10) >= 3` | keep genes with at least 10 counts in at least 3 samples; very low genes cannot be tested well and only add to the multiple-testing burden |
| `DESeq(dds)` | size factors (sequencing depth), dispersion (gene variability), and a test for each gene |
| `contrast = c("condition", "lesional", "nonlesional")` | log2 fold change = lesional / non-lesional; > 0 means higher in lesional |
| `summary(res, alpha = 0.05)` | number of genes up and down at adjusted p < 0.05 |

**Why does `patient` help?** Without it, DESeq2 compares 7 lesional samples with 7 non-lesional samples as two groups of different people; differences between people go into the "noise", and fewer genes are significant. With `patient` in the design, each patient's own level is taken out first, and only the lesional/non-lesional difference within each person is tested.

**Output.**

```text
> table(keep)
keep
FALSE  TRUE 
12402 19002 
> resultsNames(dds)
[1] "Intercept"                          "patient_P2_vs_P1"                  
[3] "patient_P3_vs_P1"                   "patient_P4_vs_P1"                  
[5] "patient_P5_vs_P1"                   "patient_P6_vs_P1"                  
[7] "patient_P7_vs_P1"                   "condition_lesional_vs_nonlesional"
```

(Our analysis.) 19,002 of 31,404 genes are kept for testing. `resultsNames` shows one coefficient per patient (compared with patient P1) and one for the condition: the patient terms take out each person's own level, and `condition_lesional_vs_nonlesional` is the effect we test. `summary(res)` prints the number of genes up (LFC > 0) and down (LFC < 0) at adjusted p < 0.05:

```text
out of 19002 with nonzero total read count
adjusted p-value < 0.05
LFC > 0 (up)       : 6, 0.032%
LFC < 0 (down)     : 0, 0%
outliers [1]       : 0, 0%
low counts [2]     : 5158, 27%
(mean count < 24)
```

`low counts`: 5,158 genes with a mean count below 24 get no adjusted p-value (see below).

### Save the result table

```r
res_table <- as.data.frame(res)
res_table$gene <- rownames(res_table)
res_table <- res_table[order(res_table$padj), c("gene", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")]
res_table$in_geneset <- res_table$gene %in% geneset
head(res_table, 20)
write.csv(res_table, paste0("../tables/s3_de_", comparison, ".csv"), row.names = FALSE)
saveRDS(dds, paste0("../results/s3_dds_", comparison, ".rds"))

sig <- !is.na(res_table$padj) & res_table$padj < PADJ_CUTOFF
table(direction = ifelse(res_table$log2FoldChange[sig] > 0, "up", "down"))
sig_large <- sig & abs(res_table$log2FoldChange) >= LFC_CUTOFF
sum(sig_large)
```

| Column | Meaning |
|---|---|
| `baseMean` | mean normalized count over all samples |
| `log2FoldChange` | lesional vs non-lesional; 1 = 2× higher in lesional, −1 = 2× lower |
| `lfcSE` | uncertainty of the fold change |
| `pvalue`, `padj` | p-value, and adjusted p-value (Benjamini-Hochberg). `NA` = gene not tested (for example, one extreme outlier sample) |
| `in_geneset` | `TRUE` for genes in the interferon gene set |

**Output.**

```text
        gene baseMean log2FoldChange lfcSE  pvalue   padj in_geneset
1  LINC00540    172.3           2.55  0.49 2.2e-07 0.0031      FALSE
2     IGFBP3    882.4           1.64  0.34 1.1e-06 0.0076      FALSE
3    ADIPOR2   1459.6           0.63  0.13 1.6e-06 0.0076      FALSE
4       KPRP    520.5           1.93  0.42 5.6e-06 0.0200      FALSE
5      LCE6A     72.3           3.56  0.80 8.4e-06 0.0230      FALSE
6     ELMOD1    221.1           2.14  0.50 1.7e-05 0.0390      FALSE
7    SLC22A3    272.4           1.00  0.24 3.1e-05 0.0620      FALSE
8      KRT23   1224.6           1.48  0.37 5.6e-05 0.0980      FALSE
...
direction
up
 6
[1] 5      # significant and at least 2-fold
```

(Our analysis, first rows. 19,002 genes were tested; 5,158 got `padj = NA`. DESeq2 sets `padj` to `NA` for genes with very low mean counts ("independent filtering": they could never be significant, so leaving them out of the correction gives the other genes more power), and for genes with an extreme outlier sample.)

**How to read it.** Only 6 genes are significant, all higher in lesional skin. None of them is an interferon gene. KPRP and LCE6A are made in the outer (granular and cornified) layers of the epidermis; their increase may partly reflect a different mix of keratinocyte layers in lesional skin (see "A warning: composition vs expression" below). With 7 patients and samples as different as in Step 6a, only consistent changes reach significance.

---

## Step 6. Look At The DE Result

### (a) Sample PCA

```r
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
p <- plotPCA(vsd, intgroup = c("condition", "patient"), returnData = TRUE)
pct <- round(100 * attr(p, "percentVar"))
p <- ggplot(p, aes(x = PC1, y = PC2, colour = condition, label = patient)) +
     geom_point(size = 3) + geom_text(vjust = -0.8, size = 3, show.legend = FALSE) +
     labs(x = paste0("PC1 (", pct[1], "%)"), y = paste0("PC2 (", pct[2], "%)"),
          title = paste("Pseudobulk samples:", DE_CELL_TYPE)) +
     theme_bw()
ggsave(paste0("../figures/s3_pseudobulk_pca_", comparison, ".png"), p, width = 6, height = 5, bg = "white")
```

`varianceStabilizingTransformation` (the same as DESeq2's `vst`, but it also works when only a few genes are tested, as in small cell types) puts counts on a log-like scale where PCA works well. `plotPCA(..., returnData = TRUE)` returns the coordinates, which we plot with patient labels.

![PCA of the pseudobulk samples](assets/scrnaseq-cell-types-to-disease/s3_pseudobulk_pca_lesional_vs_nonlesional_Keratinocyte.png)

**How to read it.** If the two samples of each patient sat close together, person-to-person differences would be large, and the paired design would remove a lot of noise. In our analysis this is not the case: the two samples of each patient are far apart, and lesional and non-lesional samples are mixed. Compare with Step 3c: the samples on the left of PC1 (non-lesional P2, P3, P4; lesional P5, P6) are the ones with the highest interferon scores. The biggest difference between these samples seems to be the strength of the interferon response, not lesional vs non-lesional.

### (b) Volcano plot

```r
plot_table <- res_table[!is.na(res_table$padj), ]
plot_table$group <- "not significant"
plot_table$group[plot_table$padj < PADJ_CUTOFF & plot_table$log2FoldChange > 0] <- paste("higher in", DE_CONDITION_1)
plot_table$group[plot_table$padj < PADJ_CUTOFF & plot_table$log2FoldChange < 0] <- paste("higher in", DE_CONDITION_2)
top_labels <- head(plot_table[plot_table$padj < PADJ_CUTOFF, ], 15)
p <- ggplot(plot_table, aes(x = log2FoldChange, y = -log10(padj), colour = group)) +
     geom_point(size = 0.8, alpha = 0.6) +
     ggrepel::geom_text_repel(data = top_labels, aes(label = gene), size = 3, show.legend = FALSE, max.overlaps = Inf) +
     geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = "dashed", colour = "grey50") +
     geom_vline(xintercept = c(-LFC_CUTOFF, LFC_CUTOFF), linetype = "dashed", colour = "grey50") +
     scale_colour_manual(values = setNames(c("red", "blue", "grey70"),
                                           c(paste("higher in", DE_CONDITION_1), paste("higher in", DE_CONDITION_2), "not significant"))) +
     labs(title = paste(DE_CELL_TYPE, ":", DE_CONDITION_1, "vs", DE_CONDITION_2), colour = NULL) +
     theme_bw()
ggsave(paste0("../figures/s3_de_volcano_", comparison, ".png"), p, width = 8, height = 6, bg = "white")
```

Each dot is a gene: x = log2 fold change, y = −log10(adjusted p), so higher = more significant. Dashed lines: adjusted p = 0.05 and 2-fold change. The 15 most significant genes are labelled; `ggrepel::geom_text_repel` (from the ggrepel package, installed together with Seurat) moves the labels so that they do not overlap.

![Volcano plot](assets/scrnaseq-cell-types-to-disease/s3_de_volcano_lesional_vs_nonlesional_Keratinocyte.png)

**How to read it.** In our analysis, only 6 genes are above the dashed line (red: higher in lesional), and none are blue. Most genes sit close to 0 on both axes. Some genes have very large fold changes (to the far left and right) but are not significant: they change a lot in one or two patients only (for example S100A8, log2 fold change 4.8, adjusted p = 0.49). (In this figure, made before the script used `geom_text_repel`, the labels ADIPOR2 and IGFBP3 overlap; your figure will have separated labels.)

### (c) The top genes, sample by sample

```r
top_genes <- head(res_table$gene[!is.na(res_table$padj)], 6)
norm_counts <- counts(dds, normalized = TRUE)
gene_long <- data.frame(gene      = rep(top_genes, each = ncol(norm_counts)),
                        sample    = rep(colnames(norm_counts), times = length(top_genes)),
                        condition = rep(pb_info$condition, times = length(top_genes)),
                        patient   = rep(pb_info$patient, times = length(top_genes)),
                        count     = as.vector(t(norm_counts[top_genes, ])))
gene_long$gene <- factor(gene_long$gene, levels = top_genes)
p <- ggplot(gene_long, aes(x = condition, y = count + 1))
if (DE_PAIRED) {
  p <- p + geom_line(aes(group = patient), colour = "grey70") +
           geom_point(aes(colour = condition), size = 2)
} else {
  p <- p + geom_point(aes(colour = condition), size = 2, position = position_jitter(width = 0.1, height = 0))
}
p <- p + scale_y_log10() +
     facet_wrap(~ gene, scales = "free_y", ncol = 3) +
     labs(x = NULL, y = "normalized counts + 1 (log scale)") +
     theme_bw() + theme(legend.position = "none")
ggsave(paste0("../figures/s3_de_top_genes_", comparison, ".png"), p, width = 8, height = 5, bg = "white")
```

`if (DE_PAIRED) { ... } else { ... }` runs the first block for a paired comparison (lines join the two samples of a patient) and the second block otherwise (no pairs, so no lines; `position_jitter` spreads the dots a little sideways so they do not hide each other).

`counts(dds, normalized = TRUE)` gives counts divided by each sample's size factor, so samples are comparable. The `data.frame(...)` lines build the long format: one row per gene and sample (`t()` turns the table so that `as.vector` reads it gene by gene). `+ 1` avoids log(0).

![Top 6 genes, one line per patient](assets/scrnaseq-cell-types-to-disease/s3_de_top_genes_lesional_vs_nonlesional_Keratinocyte.png)

**How to read it.** Each line is one patient. A convincing gene goes the same way in (almost) all patients. A gene driven by one patient with a huge change is less convincing, even if its p-value is small. In our analysis, ADIPOR2 and IGFBP3 go up in 6–7 of 7 patients (ADIPOR2 by only about 1.5-fold, but very consistently). LCE6A is close to 0 in both samples of several patients, so its result rests on a few patients.

### (d) Interferon genes in the DE result

```r
ifn_in_de <- res_table[res_table$in_geneset, ]
head(ifn_in_de, 20)
sum(ifn_in_de$padj < PADJ_CUTOFF & ifn_in_de$log2FoldChange > 0, na.rm = TRUE)
nrow(ifn_in_de)
write.csv(ifn_in_de, paste0("../tables/s3_de_geneset_genes_", comparison, ".csv"), row.names = FALSE)
```

**Output.**

```text
             gene baseMean log2FoldChange lfcSE pvalue padj in_geneset
1          CXCL11    346.9           3.81  2.03  0.060 0.79       TRUE
2            ELF1   2781.4           0.24  0.13  0.070 0.80       TRUE
3         TMEM140     28.8          -0.98  0.57  0.083 0.81       TRUE
4         EIF2AK2    607.7          -0.66  0.39  0.085 0.81       TRUE
5           TDRD7    129.2          -0.36  0.21  0.089 0.81       TRUE
...
[1] 0      # interferon genes significantly up
[1] 96     # interferon genes tested
```

**How to read it.** If many interferon genes were significantly up in lesional keratinocytes, the DE result would show the same as a higher interferon score in lesional skin. In our analysis, none of the 96 tested interferon genes is significant, and their fold changes are small and go both ways (26 of 96 positive). This agrees with Step 3c: the keratinocyte interferon score does not differ between lesional and non-lesional skin, because non-lesional skin already has a strong interferon response. The DE and the score tell the same story.

### A warning: composition vs expression

The `Keratinocyte` pseudobulk mixes basal, spinous, granular and activated keratinocytes. In Session 2, activated keratinocytes (KRT6, KRT16, S100A8/9) were 64% from lesional skin. If lesional samples contain more activated keratinocytes, genes typical of activated keratinocytes go up in the pseudobulk even if no single cell changed its expression. To separate the two, run the DE for one sub-type only: in `MAJOR_TYPES`, give `"Basal KC"` its own major type (for example `"Basal KC" = "Basal keratinocyte"`), set `DE_CELL_TYPE <- "Basal keratinocyte"`, and run Part 0 and Part 3 of the main script again (Steps 1 and 4–6).

---

## Step 7. Comparison 2: Lesional vs Healthy

Comparison 1 found few differences between lesional and non-lesional skin, and Step 3 showed why: the interferon response is already high in non-lesional skin. Healthy skin is different: its keratinocyte interferon score was clearly lower (Step 3c). Part 4 of the main script runs the same DE steps for lesional vs healthy:

```r
DE_CONDITION_1 <- DE2_CONDITION_1     # "lesional"
DE_CONDITION_2 <- DE2_CONDITION_2     # "healthy"
DE_PAIRED      <- DE2_PAIRED          # FALSE
source("s3_02_pseudobulk_de.R", echo = TRUE, max.deparse.length = 300)
```

**What is different from comparison 1.**

| | Comparison 1 | Comparison 2 |
|---|---|---|
| Conditions | lesional vs non-lesional | lesional vs healthy |
| People | the same 7 patients | 7 patients vs 13 healthy people |
| Design | `~ patient + condition` | `~ condition` |
| Samples removed for few cells | a patient is removed with its pair | only that sample |
| Top-genes plot | lines join the two samples of a patient | dots only |
| Output files end with | `_lesional_vs_nonlesional_Keratinocyte` | `_lesional_vs_healthy_Keratinocyte` |

**Why is an unpaired comparison harder to interpret?** The two groups are different people. Everything else that differs between them (age, sex, the body site of the biopsy, how and when the samples were processed) stays in the comparison, and DESeq2 cannot separate it from the disease. A DE gene here means "different between these lupus lesions and these healthy people", not necessarily "caused by lupus".

**Output** (our analysis). The 20 pseudobulk samples: all 13 healthy and all 7 lesional samples have at least 20 keratinocytes (smallest: `Healthy_D06` with 69).

```text
> design_formula
~condition
> table(keep)
keep
FALSE  TRUE 
12504 18900 
> resultsNames(dds)
[1] "Intercept"                     "condition_lesional_vs_healthy"
> summary(res, alpha = PADJ_CUTOFF)

out of 18900 with nonzero total read count
adjusted p-value < 0.05
LFC > 0 (up)       : 598, 3.2%
LFC < 0 (down)     : 471, 2.5%
outliers [1]       : 0, 0%
low counts [2]     : 1466, 7.8%
(mean count < 3)

> head(res_table, 12)
                gene baseMean log2FoldChange lfcSE   pvalue     padj in_geneset
1              KRT71     39.4         -24.84  3.12  1.8e-15  3.1e-11      FALSE
2              ISG15   1029.7           6.43  0.83  6.8e-15  5.9e-11       TRUE
3    ENSG00000273338    208.7          -1.79  0.23  1.0e-14  6.1e-11      FALSE
4               BST2    822.3           8.17  1.08  3.9e-14  1.7e-10       TRUE
5           HS3ST3A1     17.8           3.30  0.47  2.7e-12  9.2e-09      FALSE
6               XAF1    307.4           4.30  0.64  1.5e-11  3.7e-08      FALSE
7                MX2     68.1           6.75  1.00  1.5e-11  3.7e-08      FALSE
8               IFI6    921.9           6.14  0.94  6.5e-11  1.4e-07      FALSE
9               GBP1    355.9           2.61  0.40  9.8e-11  1.9e-07      FALSE
10             DDX60    218.1           3.52  0.55  1.1e-10  1.9e-07       TRUE
11            CXCL10    240.2           8.12  1.26  1.2e-10  1.9e-07       TRUE
12               MX1    322.2           4.76  0.75  1.9e-10  2.7e-07       TRUE
...
> sum(sig_large)
[1] 585
> sum(ifn_in_de$padj < PADJ_CUTOFF & ifn_in_de$log2FoldChange > 0, na.rm = TRUE)
[1] 46
> nrow(ifn_in_de)
[1] 95
```

![PCA of the pseudobulk samples, lesional vs healthy](assets/scrnaseq-cell-types-to-disease/s3_pseudobulk_pca_lesional_vs_healthy_Keratinocyte.png)

![Volcano plot, lesional vs healthy](assets/scrnaseq-cell-types-to-disease/s3_de_volcano_lesional_vs_healthy_Keratinocyte.png)

![Top 6 genes, lesional vs healthy](assets/scrnaseq-cell-types-to-disease/s3_de_top_genes_lesional_vs_healthy_Keratinocyte.png)

**How to read it.**

- **Sample PCA:** healthy samples are mostly on the left of PC1 (36%) and lesional samples to the right, but the groups overlap: lesional P3 and P4 lie among the healthy samples.
- **Many more DE genes:** 1,069 (598 up, 471 down; 585 at least 2-fold) vs 6 in comparison 1. Lesional skin differs much more from healthy skin than from the non-lesional skin of the same patient.
- **Interferon genes:** 46 of the 95 tested interferon genes are significantly up, none down, and most of the top genes are interferon-stimulated genes (ISG15, BST2, MX2, IFI6, CXCL10, MX1, ...), often more than 30-fold higher. `in_geneset` is `FALSE` for some of them (XAF1, MX2, IFI6, GBP1) only because they are not in the Hallmark list; they are well-known interferon genes too. This agrees with Step 3c (lesional vs healthy score, p = 0.01) and with the paper.
- **A warning from the top gene:** KRT71, the most significant gene, is a hair-follicle keratin with a log2 fold change of −24.8. The top-genes plot shows that it is high in only 3 healthy samples and 1 lesional sample and zero in all the others: it depends on whether a biopsy happened to contain hair follicles, not on lupus. The huge fold change comes from DESeq2's outlier handling: with 7 or more samples per group, a single extreme count is treated as an outlier and replaced, so the one high lesional sample was left out of the fit and the lesional mean became close to 0. Very large fold changes from near-zero counts are unreliable; always look at the samples behind a top gene. This is also the price of an unpaired comparison: differences between groups of people and biopsy sites end up in the result.
- **One story from Steps 3–7:** lupus keratinocytes respond to interferon in both lesional and non-lesional skin. So interferon genes appear when lupus skin is compared with healthy skin (comparison 2), but not when the two samples of one patient are compared (comparison 1).

---

## Step 8. Bonus Comparisons

Change SETTINGS and run Part 3 or Part 4 again; the output files get new names automatically (`comparison`).

| Comparison | Settings | Note |
|---|---|---|
| non-lesional vs healthy | `DE2_CONDITION_1 <- "nonlesional"` (Part 4) | is "prelesional" skin already different from healthy skin? |
| other cell types | run `s3_03_de_other_cell_types.R` (homework): fibroblasts, endothelial cells, T cells and myeloid cells, both comparisons, with a summary table | it first shows the cells per sample: myeloid cells are few in some samples (3–5 cells), so only 4 patient pairs are left for myeloid cells, and 6 for T cells |
| one keratinocyte sub-type | in `MAJOR_TYPES`, `"Basal KC" = "Basal keratinocyte"`; `DE_CELL_TYPE <- "Basal keratinocyte"` | composition vs expression (Step 6) |
| the paper's interferon genes | `GENESET_FILE <- "../genesets/paper_KC_IFN_signature.txt"` and `SCORE_NAME <- "paper_KC_IFN_score"`, then run Parts 0–2 (Steps 1–3) again | 140 genes induced by IFN-α in keratinocytes (Billi et al. 2022, Data File S2); 61 are also in the Hallmark set. Do the two scores agree? A fibroblast version is in `paper_FB_IFN_signature.txt` |

---

## Summary

| Decision | Our choice | Where you record it |
|---|---|---|
| Unit of replication | the sample (person) | report |
| Major types | `MAJOR_TYPES`; red blood cells and low-quality cells left out | script + report |
| Proportion tests | Wilcoxon on per-sample %; paired for lesional vs non-lesional; BH correction | script + report |
| Interferon score | Hallmark IFN-α (97 genes), `AddModuleScore`, mean per sample | script + report |
| DE | pseudobulk keratinocytes, DESeq2; lesional vs non-lesional `~ patient + condition` (paired), lesional vs healthy `~ condition`; ≥ 20 cells per sample, genes ≥ 10 counts in ≥ 3 samples, adjusted p < 0.05 | script + report |

**Three things to remember:**

1. Cells are not replicates; people are. Summarise per sample, then test.
2. Pseudobulk + DESeq2 = bulk RNA-seq methods for single-cell data; pairing removes person-to-person differences.
3. Proportions add up to 100% and depend on tissue handling; a change in cell-type mix can look like a change in gene expression.
