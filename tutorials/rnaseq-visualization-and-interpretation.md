# Bulk RNA-seq In R: Visualization And Interpretation

Applied Bioinformatics - Tufts University Department of Biology

> A step-by-step walk through the R script `s3_01_visualize_and_interpret.R`: shrunken fold changes, MA plot, volcano plot, heatmap, pathway analysis with fgsea, and a table for the ChIP-seq sessions. For every step: why we do it, the code, the result, and **how to judge it**. The script is general: it works for other projects after you change its SETTINGS section.

**Data.** RNA-seq of C4-2 prostate cancer cells from He et al. 2021, *Nat Commun* ([paper](https://doi.org/10.1038/s41467-021-21860-7), GEO [GSE136129](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136129)): 3 control cultures (CON, DMSO) and 3 enzalutamide-resistant cultures (ENZ).

**Starting point.** The DESeq2 object from Session 2 (`s2_dds.rds`, called `dds` in the code): Salmon counts of the 6 samples, imported with tximport, low-count genes removed, `DESeq()` already run with the design `~ condition`. And `s2_gene_names.rds`: a table to turn GENCODE gene IDs into gene names.

**Software.** R 4.6.2 with DESeq2, apeglm, ggplot2, pheatmap and fgsea (`module load r/4.6.2` on the cluster, or the RStudio app in OnDemand with R version 4.6.2).

> **About the figures and outputs.** Figures and outputs come from the instructor's analysis of the full-depth data. Some of them are still being added: places marked *coming soon* will be filled before class.

---

## Overview

| Part | What | Main output |
|---|---|---|
| – | Background: how to read a DE result | what log2 fold change, p-value and padj mean |
| Settings | Packages and settings | all project-specific choices in one place |
| 0 | Load the Session 2 results | `dds`, the DE table `de_table` |
| 1 | Shrink the fold changes (lfcShrink) | shrunken log2 fold changes; before/after plot |
| 2 | The paper's genes, sample by sample | dot plot of normalized counts |
| 3 | MA plot | fold change vs mean count |
| 4 | Volcano plot | fold change vs significance |
| 5 | Heatmap of the top genes | z-scores of 50 genes × 6 samples |
| 6 | Pathway analysis (fgsea) | Hallmark gene sets up or down in ENZ |
| 7 | Save the DE table for ChIP-seq | `s3_de_for_chipseq_ENZ_vs_CON.csv` |
| – | Judge the result | the "after" part of the checklist |

---

## Background: How To Read A DE Result

DESeq2 tested every gene with the same question: *is the mean expression in ENZ different from the mean in CON, more than we expect from the differences between replicates?* For every gene it gives:

| Column | Meaning | Example |
|---|---|---|
| `baseMean` | mean normalized count over all 6 samples | 1,200 |
| `log2FoldChange` | how much higher (+) or lower (−) in ENZ, on a log2 scale | +1 = 2× higher; −2 = 4× lower |
| `stat` | the test statistic: fold change divided by its uncertainty | large = clear change |
| `pvalue` | chance of a difference this large if nothing really changed | |
| `padj` | p-value adjusted for testing ~20,000 genes (Benjamini–Hochberg) | `padj < 0.05`: we accept about 5% false discoveries among the significant genes |

Two things to keep in mind in every plot today:

1. **Significance is not size.** A gene can have a tiny `padj` and a small fold change (very consistent, many reads), or a large fold change and no significance (few reads, noisy). Report both.
2. **n = 3 cultures of one cell line.** The results describe these cells under these conditions. They are not results in patients.

> **Before you look at the plots, write down what you expect** (the "before" part of the [checklist](pipeline-checklist.html)). From the paper: KLK3, KLK2, TMPRSS2, FKBP5 and NKX3-1 (classic AR targets) down in ENZ; CXXC5, ID1, ID3 and PFN2 up; the Hallmark androgen response gene set down.

---

## Settings: Packages And Settings

```r
setwd("/cluster/tufts/c27sp1bio0196/<your_utln>/wk6_7_rnaseq/scripts")
```

```r
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(fgsea)
library(apeglm)     # for lfcShrink(type = "apeglm")

# SETTINGS: change these for your project

# from Session 2 (course backup copies: /cluster/tufts/workshop/applied_bi/data/wk6_7_rnaseq/checkpoints/)
INPUT_DDS        <- "../results/s2_dds.rds"
INPUT_GENE_NAMES <- "../results/s2_gene_names.rds"

# the comparison (the same as in Session 2)
REFERENCE_GROUP <- "CON"
TEST_GROUP      <- "ENZ"
PADJ_CUTOFF     <- 0.05

# how to shrink the fold changes for the plots (lfcShrink, Part 1)
# "apeglm" = the method recommended by the DESeq2 authors; "normal" = the older method (no extra package needed)
SHRINK_TYPE <- "apeglm"

# genes to label in the plots (He et al. 2021)
GENES_TO_LABEL <- c("KLK3", "KLK2", "TMPRSS2", "FKBP5", "NKX3-1", "CXXC5", "ID1", "ID3", "PFN2")

# heatmap: the top N genes (smallest adjusted p-value)
TOP_N_HEATMAP <- 50

# gene sets for pathway analysis: MSigDB Hallmark, human gene symbols
GMT_FILE <- "../genesets/h.all.v2024.1.Hs.symbols.gmt"
# one gene set to look at in detail
GENESET_TO_PLOT <- "HALLMARK_ANDROGEN_RESPONSE"
```

| Setting | What it is | Explained in |
|---|---|---|
| `INPUT_DDS`, `INPUT_GENE_NAMES` | the Session 2 results (backup copies in the course `checkpoints/` folder) | Part 0 |
| `REFERENCE_GROUP`, `TEST_GROUP` | the comparison: "up" means higher in `TEST_GROUP` | Part 0 |
| `PADJ_CUTOFF` | adjusted p-value cut-off for "significant" | Background |
| `SHRINK_TYPE` | how to shrink fold changes: `"apeglm"` (recommended) or `"normal"` | Part 1 |
| `GENES_TO_LABEL` | genes to show in the plots (from the paper) | Parts 2, 4 |
| `TOP_N_HEATMAP` | how many top genes in the heatmap | Part 5 |
| `GMT_FILE`, `GENESET_TO_PLOT` | gene sets for pathway analysis; one set to plot in detail | Part 6 |

For another project you change only these lines.

---

## Part 0. Load The Session 2 Results

**Why.** Session 3 starts where Session 2 stopped. We do not run DESeq2 again; we load the saved object and ask it for the result of our comparison. If you fell behind, use the backup copies (`/cluster/tufts/workshop/applied_bi/data/wk6_7_rnaseq/checkpoints/`).

```r
dir.create("../figures", showWarnings = FALSE)
dir.create("../tables",  showWarnings = FALSE)

dds <- readRDS(INPUT_DDS)
gene_names <- readRDS(INPUT_GENE_NAMES)
dds

res <- results(dds, contrast = c("condition", TEST_GROUP, REFERENCE_GROUP), alpha = PADJ_CUTOFF)
de_table <- data.frame(gene_id = rownames(res),
                       gene_name = gene_names$gene_name[match(rownames(res), gene_names$gene_id)],
                       baseMean = res$baseMean,
                       log2FoldChange = res$log2FoldChange,
                       stat = res$stat,
                       padj = res$padj)
de_table$significant <- !is.na(de_table$padj) & de_table$padj < PADJ_CUTOFF
comparison <- paste0(TEST_GROUP, "_vs_", REFERENCE_GROUP)
```

`contrast = c("condition", TEST_GROUP, REFERENCE_GROUP)` says: compare ENZ with CON, and a positive fold change means higher in ENZ. Always check this direction; a flipped contrast turns every "up" into "down".

**Output (`dds`):**

*(The output will be shown here before class.)*

**Check.** 6 samples (or 5), the genes kept by the filter of Session 2, and `design: ~condition`.

---

## Part 1. Shrink The Fold Changes (lfcShrink)

**Why.** A gene with very few reads can get a huge fold change by chance: 2 reads in CON and 8 in ENZ is a "4× increase" that means almost nothing. In plots and lists sorted by fold change, these noisy genes push out the real, well-measured changes. `lfcShrink` pulls uncertain fold changes towards 0 and leaves well-measured ones almost unchanged. It changes **only** the fold change, **not** the p-values: the list of significant genes stays the same.

```r
# Genes with few reads can get a very large log2 fold change only by chance (for example 2 reads vs 8 reads).
# lfcShrink pulls these noisy fold changes towards 0; fold changes of genes with many reads stay almost the same.
# It changes only the fold change, NOT the p-values: which genes are significant stays the same.
# We use the shrunken fold change for the MA plot, the volcano plot and the table for ChIP-seq.
coef_name <- paste0("condition_", TEST_GROUP, "_vs_", REFERENCE_GROUP)
resultsNames(dds)          # coef_name must be in this list
res_shrunk <- lfcShrink(dds, coef = coef_name, type = SHRINK_TYPE)
de_table$log2FoldChange_shrunk <- res_shrunk$log2FoldChange[match(de_table$gene_id, rownames(res_shrunk))]

# compare: before and after shrinking (each dot = one gene)
p <- ggplot(de_table, aes(x = log2FoldChange, y = log2FoldChange_shrunk, color = log10(baseMean + 1))) +
  geom_point(size = 0.5, alpha = 0.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  labs(title = "log2 fold change before and after lfcShrink",
       x = "log2 fold change (DESeq2 results)", y = "log2 fold change (shrunken)",
       color = "log10 mean count") +
  theme_bw()
ggsave(paste0("../figures/s3_lfcshrink_before_after_", comparison, ".png"), p, width = 6, height = 5, bg = "white")
```

`coef_name` must be one of the names in `resultsNames(dds)` (here `condition_ENZ_vs_CON`). apeglm needs the coefficient name, not the `contrast`.

*(Figure coming soon: log2 fold change before and after lfcShrink.)*

**How to read it.** Each dot is a gene. Dots on the dashed line were not changed by shrinking. Genes with many reads (light colour) stay on the line; genes with few reads (dark) are pulled towards 0 on the y-axis: their large raw fold changes were not reliable.

**Check.** Do the paper's genes keep their direction and most of their size? They should: they have many reads. *(The instructor's result will be added here before class.)*

---

## Part 2. The Paper's Genes, Sample By Sample

**Why.** Before the summary plots, look at the genes you have a prediction for, in every sample. These are **positive controls**: if KLK3 did not go down, something would be wrong (a label swap, a wrong contrast) and every other result would be in doubt.

```r
norm_counts <- counts(dds, normalized = TRUE)
plot_ids <- de_table$gene_id[de_table$gene_name %in% GENES_TO_LABEL]

# a "long" table: one line per gene and sample
gene_plot_data <- data.frame()
for (id in plot_ids) {
  one_gene <- data.frame(gene_name = de_table$gene_name[de_table$gene_id == id],
                         sample = colnames(dds),
                         condition = dds$condition,
                         normalized_count = norm_counts[id, ])
  gene_plot_data <- rbind(gene_plot_data, one_gene)
}

p <- ggplot(gene_plot_data, aes(x = condition, y = normalized_count, color = condition)) +
  geom_point(size = 2) +
  facet_wrap(~ gene_name, scales = "free_y") +
  labs(title = "Normalized counts of the paper's genes", x = NULL, y = "Normalized count") +
  theme_bw()
ggsave("../figures/s3_paper_genes_counts.png", p, width = 8, height = 6, bg = "white")
```

*(Figure coming soon: Normalized counts of the paper's genes per sample.)*

**How to read it.** One panel per gene, one dot per sample. The y-axis is the normalized count (corrected for library size), each panel with its own scale. Check that the 3 replicates of a group are close together and that the groups are apart.

**Check.** KLK3, KLK2, TMPRSS2, FKBP5, NKX3-1 lower in ENZ? CXXC5, ID1, ID3, PFN2 higher? Any gene that does not follow the paper? *(The instructor's result will be added here before class.)*

---

## Part 3. MA Plot

**Why.** An MA plot shows every gene at once: how strongly it is expressed (x-axis, mean normalized count, "A" for average) against how much it changes (y-axis, log2 fold change, "M"). It shows whether the change is balanced (as many genes up as down) and where the significant genes are.

```r
p <- ggplot(de_table, aes(x = baseMean, y = log2FoldChange_shrunk, color = significant)) +
  geom_point(size = 0.6, alpha = 0.5) +
  scale_x_log10() +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "red3")) +
  geom_hline(yintercept = 0) +
  labs(title = paste("MA plot,", TEST_GROUP, "vs", REFERENCE_GROUP),
       x = "Mean normalized count (log scale)", y = "log2 fold change (shrunken)") +
  theme_bw()
ggsave(paste0("../figures/s3_ma_plot_", comparison, ".png"), p, width = 6, height = 5, bg = "white")
```

*(Figure coming soon: MA plot.)*

**How to read it.** Each dot is a gene; red = significant (`padj < 0.05`). Most genes sit around 0. On the left (few reads) only large changes can be significant; on the right (many reads) even small changes can be.

**Check.** The cloud should be centred on 0 across the whole x-axis. A cloud that bends away from 0 would point to a normalization problem.

---

## Part 4. Volcano Plot

**Why.** The volcano plot shows size (x-axis, shrunken fold change) and significance (y-axis, −log10 padj) together, so you can see the genes that change a lot **and** are clearly significant (top left and top right).

```r
volcano_data <- de_table[!is.na(de_table$padj), ]
volcano_data$minus_log10_padj <- -log10(volcano_data$padj)
label_data <- volcano_data[volcano_data$gene_name %in% GENES_TO_LABEL, ]

p <- ggplot(volcano_data, aes(x = log2FoldChange_shrunk, y = minus_log10_padj, color = significant)) +
  geom_point(size = 0.6, alpha = 0.5) +
  scale_color_manual(values = c("FALSE" = "grey70", "TRUE" = "red3")) +
  geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = "dashed") +
  geom_text(data = label_data, aes(label = gene_name), color = "black", size = 3, vjust = -0.7) +
  labs(title = paste("Volcano plot,", TEST_GROUP, "vs", REFERENCE_GROUP),
       x = "log2 fold change (shrunken)", y = "-log10 adjusted p-value") +
  theme_bw()
ggsave(paste0("../figures/s3_volcano_", comparison, ".png"), p, width = 6, height = 5, bg = "white")
```

*(Figure coming soon: Volcano plot.)*

**How to read it.** Higher = more significant; further from 0 = bigger change. The dashed line is `padj = 0.05`. The paper's genes are labelled.

**Check.** Where are KLK3 and ID1? Number of genes up / down (from Session 2). *(The instructor's result will be added here before class.)*

---

## Part 5. Heatmap Of The Top Genes

**Why.** The heatmap shows the top genes in every sample. It answers: do all three replicates agree, or is the result carried by one sample?

```r
vsd <- vst(dds, blind = FALSE)
top_ids <- de_table$gene_id[order(de_table$padj)][1:TOP_N_HEATMAP]
heat_values <- assay(vsd)[top_ids, ]
rownames(heat_values) <- de_table$gene_name[match(top_ids, de_table$gene_id)]

# scale = "row": each gene is shown as a z-score (above or below its own mean)
png(paste0("../figures/s3_heatmap_top", TOP_N_HEATMAP, "_", comparison, ".png"),
    width = 1600, height = 2400, res = 250)
pheatmap(heat_values, scale = "row", fontsize_row = 6,
         annotation_col = data.frame(condition = dds$condition, row.names = colnames(dds)),
         main = paste("Top", TOP_N_HEATMAP, "genes"))
dev.off()
```

*(Figure coming soon: Heatmap of the top 50 genes.)*

**How to read it.** Rows = genes, columns = samples. `scale = "row"` turns each gene into z-scores: red = above that gene's own mean, blue = below. So colours compare samples **within** a gene, not genes with each other. The trees show which samples and genes are most similar.

**Check.** The samples should split into CON and ENZ at the top of the tree, and each row should be consistent within a group. A column that looks different from its replicates is a sample to look at again (back to the PCA of Session 2).

---

## Part 6. Pathway Analysis (fgsea)

**Why.** A list of hundreds of genes is hard to interpret one gene at a time. Pathway analysis asks: are the genes of a known **gene set** (for example "genes turned on by androgen") found more at the top or at the bottom of our ranked list than by chance? We use **pre-ranked GSEA** (fgsea), like the paper: all tested genes are ranked from most up to most down, with no cut-off.

**Gene sets.** MSigDB **Hallmark** (50 gene sets, each a well-defined biological state or process, made by combining many other sets). Small and easy to read: a good first look.

```r
# rank ALL tested genes by the DESeq2 test statistic (positive = up in TEST_GROUP).
# (The statistic already takes the noise into account, so we rank by it, not by the shrunken fold change.)
rank_data <- de_table[!is.na(de_table$stat) & !is.na(de_table$gene_name), ]
# a gene name can appear twice (two gene IDs): keep the one with the largest absolute statistic
rank_data <- rank_data[order(abs(rank_data$stat), decreasing = TRUE), ]
rank_data <- rank_data[!duplicated(rank_data$gene_name), ]
ranks <- rank_data$stat
names(ranks) <- rank_data$gene_name
length(ranks)

pathways <- gmtPathways(GMT_FILE)
length(pathways)

set.seed(42)
gsea_res <- fgsea(pathways = pathways, stats = ranks, minSize = 15, maxSize = 500)
gsea_res <- gsea_res[order(gsea_res$padj), ]
head(gsea_res[, c("pathway", "NES", "padj", "size")], 15)

# save (the leadingEdge column is a list: turn it into text first)
gsea_table <- as.data.frame(gsea_res)
gsea_table$leadingEdge <- sapply(gsea_table$leadingEdge, paste, collapse = ";")
write.csv(gsea_table, paste0("../tables/s3_fgsea_hallmark_", comparison, ".csv"), row.names = FALSE)

# bar plot: significant pathways, NES > 0 = up in TEST_GROUP
plot_gsea <- gsea_table[gsea_table$padj < PADJ_CUTOFF, ]
plot_gsea$pathway <- factor(plot_gsea$pathway, levels = plot_gsea$pathway[order(plot_gsea$NES)])
p <- ggplot(plot_gsea, aes(x = NES, y = pathway, fill = NES > 0)) +
  geom_col() +
  scale_fill_manual(values = c("FALSE" = "steelblue", "TRUE" = "red3"),
                    labels = c(paste("down in", TEST_GROUP), paste("up in", TEST_GROUP)), name = NULL) +
  labs(title = paste("Hallmark pathways, padj <", PADJ_CUTOFF), x = "Normalized enrichment score (NES)", y = NULL) +
  theme_bw()
ggsave(paste0("../figures/s3_fgsea_hallmark_", comparison, ".png"), p, width = 8, height = 6, bg = "white")

# enrichment plot for one gene set
p <- plotEnrichment(pathways[[GENESET_TO_PLOT]], ranks) +
  labs(title = GENESET_TO_PLOT)
ggsave(paste0("../figures/s3_enrichment_", GENESET_TO_PLOT, ".png"), p, width = 6, height = 4, bg = "white")
```

The ranking uses `stat` (fold change divided by its uncertainty), so genes that change clearly and consistently are at the ends of the list. Two gene IDs can share one gene name; we keep the one with the larger statistic, because gene sets use names.

**Output (top of `gsea_res`):**

*(The output will be shown here before class.)*

| Column | Meaning |
|---|---|
| `NES` | normalized enrichment score: > 0 the set is towards the top (up in ENZ), < 0 towards the bottom (down in ENZ) |
| `padj` | adjusted p-value over the 50 sets |
| `size` | genes of the set found in our list |
| `leadingEdge` | the genes that drive the result (saved in the table) |

*(Figure coming soon: Significant Hallmark pathways.)*
*(Figure coming soon: Enrichment plot of the androgen response gene set.)*

**How to read the enrichment plot.** The x-axis is the ranked gene list (left = most up in ENZ, right = most down). Each black tick is a gene of the set. The green line is the running enrichment score: it goes up at each gene of the set and down between them. A peak far below 0 near the right end means the set's genes sit among the most down-regulated genes.

**Check.** Is HALLMARK_ANDROGEN_RESPONSE down (NES < 0)? Which sets are up? Do they fit the paper's story (loss of classic AR activity; development / morphogenesis genes up)? *(The instructor's result will be added here before class.)*

---

## Part 7. Save The DE Table For ChIP-seq

**Why.** In the ChIP-seq sessions you ask *where* AR binds in CON and ENZ cells. Linking binding sites to genes that change in expression needs this table.

```r
de_for_chipseq <- de_table[, c("gene_id", "gene_name", "baseMean", "log2FoldChange", "log2FoldChange_shrunk", "padj", "significant")]
de_for_chipseq$direction <- "not significant"
de_for_chipseq$direction[de_for_chipseq$significant & de_for_chipseq$log2FoldChange > 0] <- "up"
de_for_chipseq$direction[de_for_chipseq$significant & de_for_chipseq$log2FoldChange < 0] <- "down"
table(de_for_chipseq$direction)
write.csv(de_for_chipseq, paste0("../tables/s3_de_for_chipseq_", comparison, ".csv"), row.names = FALSE)

sessionInfo()
```

**Output:** `../tables/s3_de_for_chipseq_ENZ_vs_CON.csv`: gene ID, gene name, mean count, log2 fold change (raw and shrunken), padj, and `direction` (up / down / not significant).

---

## Judge The Result (After)

Go through the "after" part of the [checklist](pipeline-checklist.html) and write down your answers:

| Question | Where you find the answer |
|---|---|
| Did the positive controls go the expected way? | Parts 2 and 4 |
| Do the replicates agree, or is one sample driving the result? | Part 5; PCA in Session 2 |
| Does the pathway result fit the biology? | Part 6 |
| Does it agree with the paper? If the numbers differ, why? | the paper used hg19, TopHat, edgeR; we used GRCh38 + GENCODE v49, Salmon, DESeq2 — expect the same direction, not the same numbers |
| What can this design not show? | n = 3 cultures of one cell line; no patients |
| Is everything recorded? | versions (`sessionInfo()` at the end of the script), settings, paths of all figures |

---

## Summary

| Part | You learned |
|---|---|
| 1 | Shrink fold changes for plots and ranking by size; p-values do not change |
| 2 | Look at known genes in every sample first: they are your positive controls |
| 3–4 | MA and volcano plots show all genes: size, significance and balance |
| 5 | A heatmap shows whether the replicates agree |
| 6 | Pre-ranked pathway analysis turns a ranked gene list into biology |
| 7 | Save a clean table for the next analysis (ChIP-seq) |
