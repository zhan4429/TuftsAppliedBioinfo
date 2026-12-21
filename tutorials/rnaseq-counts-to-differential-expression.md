# Bulk RNA-seq In R: From Counts To Differential Expression

Applied Bioinformatics - Tufts University Department of Biology

> A step-by-step walk through the R script `s2_01_differential_expression.R`: from Salmon's counts to a list of genes that change between control and enzalutamide-resistant cells, with tximport and DESeq2. For every step: why we do it, the code, the result, and **what to check before you go on**. The script is general: it works for other projects after you change its SETTINGS section.

**Data.** RNA-seq of C4-2 prostate cancer cells from He et al. 2021, *Nat Commun* ([paper](https://doi.org/10.1038/s41467-021-21860-7), GEO [GSE136129](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136129)): 3 control cultures (CON, DMSO) and 3 enzalutamide-resistant cultures (ENZ), paired-end 51 bp, 151–209 million read pairs per sample.

**Starting point.** The instructor's full-depth Salmon results of the 6 samples (Session 1, `full_run/<sample>/salmon/quant.sf`), the sample table `samples.tsv`, and a transcript-to-gene table made from GENCODE v49.

**Software.** R 4.6.2 with tximport, DESeq2, ggplot2 and pheatmap (`module load r/4.6.2` on the cluster, or the RStudio app in OnDemand with R version 4.6.2).

> **About the figures and outputs.** Figures and outputs come from the instructor's analysis of the full-depth data. Some of them are still being added: places marked *coming soon* will be filled before class.

---

## Overview

| Part | What | Main output |
|---|---|---|
| – | Background: counts, normalization, the design | what DESeq2 needs and what it does |
| Settings | Packages and settings | all project-specific choices in one place |
| 1 | The sample table and the Salmon files | `samples`, `files` |
| 2 | Transcript counts → gene counts (tximport) | `txi` |
| 3 | The DESeq2 object, library sizes, filter | `dds`; `s2_library_sizes.png` |
| 4 | Normalized counts of known genes (no statistics yet) | `s2_known_genes_normalized_counts.csv` |
| 5 | Do the samples group? (VST, PCA, distances) | `s2_pca.png`, `s2_sample_distances.png` |
| Exercise | Find the mistake in a sample table | `s2_exercise_pca.png`, `s2_exercise_klk3.png` |
| – | Keep or remove ENZ_rep2? | a written decision |
| 6 | Differential expression | `s2_de_all_genes_ENZ_vs_CON.csv`, `s2_de_significant_ENZ_vs_CON.csv` |
| 7 | The paper's genes (positive controls) | `s2_paper_genes_ENZ_vs_CON.csv` |
| 8 | Save for Session 3 | `s2_dds.rds`, `s2_gene_names.rds` |

---

## Background: Counts, Normalization And The Design

### What goes in: counts, not TPM

For each gene and each sample, we need **the number of reads** (counts). DESeq2 uses the counts to judge how certain a difference is: 5 reads vs 10 reads could easily be chance, 5,000 vs 10,000 is not. Values like TPM hide how many reads were seen, so they are good for describing expression, but not for testing it.

Salmon gives counts per **transcript** (`NumReads` in `quant.sf`). We add them up per **gene** with **tximport** (Part 2).

### Why normalize?

Samples get different numbers of reads. A sample with twice as many reads has about twice as many reads for every gene, even if nothing changed. DESeq2 computes one **size factor** per sample and uses it to put all samples on the same scale. It does not use the total read number for this, but the "typical" gene: for each gene, each sample is compared with that gene's average over all samples, and the size factor is the **median** of these ratios. A few very highly expressed genes (like KLK3 here) therefore do not distort it.

### The design: what do we compare?

DESeq2 needs to know which samples belong to which group, and what to compare. This is the **design formula**. Here it is the simplest one:

```r
design = ~ condition
```

"Expression depends on the condition (CON or ENZ)." With pairs (for example two samples from each patient) or batches, the design would have more terms (`~ patient + condition`), as in the scRNA-seq module. The first level of `condition` is the **reference**: we set it to CON, so a positive log2 fold change means **higher in ENZ**.

### What DESeq2 does, in three steps

1. **Size factors**: one per sample (normalization).
2. **Dispersion**: for every gene, how much the counts vary between replicates of the same group, beyond chance. With only 3 replicates per group, one gene's own estimate is noisy, so DESeq2 "borrows" information from all genes with a similar mean count.
3. **Test**: for every gene, is the difference between groups large compared with the variation between replicates? (Wald test.) Then the p-values are adjusted for the number of genes tested.

> **Before you run anything, write down what you expect** (the "before" part of the [checklist](pipeline-checklist.html)): the replicates of each group should be similar; KLK3, KLK2, TMPRSS2, FKBP5 and NKX3-1 should be lower in ENZ; CXXC5, ID1, ID3 and PFN2 higher. And from Session 1: ENZ_rep2 has a lot of ribosomal RNA. Does it matter for the gene counts?

---

## Settings: Packages And Settings

```r
setwd("/cluster/tufts/c27sp1bio0196/<your_utln>/wk6_7_rnaseq/scripts")
```

```r
library(tximport)
library(DESeq2)
library(ggplot2)
library(pheatmap)

# Salmon results: one folder per sample. Default = the instructor's full-depth run.
SALMON_DIR <- "/cluster/tufts/workshop/applied_bi/data/wk6_7_rnaseq/full_run"
# (your own class run with the small FASTQ files: SALMON_DIR <- "../results")

# the sample table
SAMPLE_SHEET <- "../metadata/samples.tsv"

# samples to leave out (write down why in your report). Example: EXCLUDE_SAMPLES <- c("ENZ_rep2")
EXCLUDE_SAMPLES <- c()

# transcript -> gene table (made from the same GENCODE v49 GTF as the Salmon index)
TX2GENE_FILE <- "/cluster/tufts/biocontainers/datasets/genome_resources/human/GRCh38/annotation/gencode.v49.tx2gene.tsv"

# the comparison: TEST_GROUP vs REFERENCE_GROUP ("up" = higher in TEST_GROUP)
REFERENCE_GROUP <- "CON"
TEST_GROUP      <- "ENZ"

# keep a gene if it has at least MIN_COUNT reads in at least MIN_SAMPLES samples
MIN_COUNT   <- 10
MIN_SAMPLES <- 3          # = the size of the smallest group (2 if you leave one sample out)

# adjusted p-value cut-off for "significant"
PADJ_CUTOFF <- 0.05

# genes from the paper to check (He et al. 2021)
#   classic AR target genes: expected DOWN in ENZ
#   CXXC5 and the "new" AR target genes ID1, ID3, PFN2: expected UP in ENZ
GENES_TO_CHECK <- c("KLK3", "KLK2", "TMPRSS2", "FKBP5", "NKX3-1", "CXXC5", "ID1", "ID3", "PFN2")
```

| Setting | What it is | Explained in |
|---|---|---|
| `SALMON_DIR` | the folder with one Salmon folder per sample; default = instructor's full-depth run | Part 1 |
| `SAMPLE_SHEET` | the sample table | Part 1 |
| `EXCLUDE_SAMPLES` | samples to leave out (empty = use all) | "Keep or remove ENZ_rep2?" |
| `TX2GENE_FILE` | transcript → gene table (same annotation as the Salmon index) | Part 2 |
| `REFERENCE_GROUP`, `TEST_GROUP` | the comparison; "up" = higher in `TEST_GROUP` | Part 6 |
| `MIN_COUNT`, `MIN_SAMPLES` | the low-count filter | Part 3 |
| `PADJ_CUTOFF` | adjusted p-value cut-off for "significant" | Part 6 |
| `GENES_TO_CHECK` | genes from the paper (positive controls) | Parts 4, 7 |

For another project you change only these lines.

---

## Part 0. Folders

```r
dir.create("../figures", showWarnings = FALSE)
dir.create("../tables",  showWarnings = FALSE)
dir.create("../results", showWarnings = FALSE)
```

`showWarnings = FALSE`: no message if the folder already exists.

---

## Part 1. The Sample Table And The Salmon Files

**Why.** Every later step trusts this table: which sample is CON and which is ENZ. A mistake here does not stop the analysis; it gives a wrong answer (see the exercise after Part 5).

```r
samples <- read.delim(SAMPLE_SHEET)
samples

# leave out the samples in EXCLUDE_SAMPLES (nothing happens if it is empty)
samples <- samples[!samples$sample %in% EXCLUDE_SAMPLES, ]
cat("Samples used:", samples$sample, "\n")

# the condition must be a "factor"; the first level is the reference group
samples$condition <- factor(samples$condition, levels = c(REFERENCE_GROUP, TEST_GROUP))
rownames(samples) <- samples$sample

# one quant.sf file per sample, named by sample
files <- file.path(SALMON_DIR, samples$sample, "salmon", "quant.sf")
names(files) <- samples$sample
files
# every file must exist (all TRUE)
file.exists(files)
```

- `factor(..., levels = c(REFERENCE_GROUP, TEST_GROUP))` makes CON the first level, the reference.
- `rownames(samples) <- samples$sample`: DESeq2 matches the table rows to the count columns by these names.
- `file.path(SALMON_DIR, samples$sample, "salmon", "quant.sf")` builds one path per sample.

**Output:**

*(The output will be shown here before class.)*

**Check.** 6 samples (3 CON, 3 ENZ; or 5 if you left one out), and `file.exists(files)` is `TRUE` six times. A `FALSE` means a wrong path or a sample name that does not match its folder: fix it before you go on.

---

## Part 2. Transcript Counts → Gene Counts (tximport)

**Why.** Salmon counted reads per transcript, but we test genes: short reads often fit several transcripts of the same gene equally well, so a gene's count is much more reliable than a transcript's count. tximport reads all `quant.sf` files and adds up the transcripts of each gene, using the transcript-to-gene table.

```r
tx2gene <- read.delim(TX2GENE_FILE, header = FALSE,
                      col.names = c("transcript_id", "gene_id", "gene_name"))
head(tx2gene)

# Salmon counted transcripts; tximport adds them up per gene.
# ignoreAfterBar = TRUE: GENCODE transcript names can look like "ENST...|ENSG...|..."; keep only the first part.
txi <- tximport(files, type = "salmon",
                tx2gene = tx2gene[, c("transcript_id", "gene_id")],
                ignoreAfterBar = TRUE)

# txi has three tables with one row per gene and one column per sample:
#   counts (estimated reads), abundance (TPM), length (effective gene length)
names(txi)
dim(txi$counts)
head(round(txi$counts))

# a gene_id -> gene_name table, to show gene names instead of IDs
gene_names <- unique(tx2gene[, c("gene_id", "gene_name")])
```

- `ignoreAfterBar = TRUE`: GENCODE transcript names can look like `ENST...|ENSG...|...`; only the part before the first `|` is used to look them up in the table.
- `txi` has three tables (genes × samples): `counts` (estimated reads), `abundance` (TPM), `length` (effective gene length per sample). DESeq2 uses the counts and the lengths.

**Output:**

*(The output will be shown here before class.)*

**Check.** Tens of thousands of genes × 6 samples. If tximport stops with "None of the transcripts in the quantification files are present in the first column of tx2gene", the Salmon index and the table come from different annotations (Session 1, Question 3).

---

## Part 3. The DESeq2 Object, Library Sizes And The Filter

**Why.** `DESeqDataSetFromTximport` puts the counts, the sample table and the design together in one object, `dds`. Then we look at the library sizes and remove genes with too few reads to be tested.

```r
# design = ~ condition : compare the conditions (the simplest design)
dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ condition)
dds

# library size = total reads counted for each sample
lib_size <- data.frame(sample = colnames(dds),
                       condition = samples$condition,
                       million_reads = colSums(counts(dds)) / 1e6)
lib_size
write.csv(lib_size, "../tables/s2_library_sizes.csv", row.names = FALSE)

p <- ggplot(lib_size, aes(x = sample, y = million_reads, fill = condition)) +
  geom_col() +
  labs(title = "Reads counted per sample", x = NULL, y = "Million reads") +
  theme_bw()
ggsave("../figures/s2_library_sizes.png", p, width = 6, height = 4, bg = "white")

# remove genes with very few reads: they cannot be tested well
keep <- rowSums(counts(dds) >= MIN_COUNT) >= MIN_SAMPLES
table(keep)
dds <- dds[keep, ]
nrow(dds)
```

*(Figure coming soon: Reads counted per sample.)*

**How to read it.** One bar per sample: millions of reads counted for genes. Differences of 1.5–2× between samples are normal and corrected by the size factors. ENZ_rep2 had many more reads sequenced than most samples, but many of them were rRNA and are not counted for genes: where is it here?

**The filter.** A gene is kept if it has at least `MIN_COUNT = 10` reads in at least `MIN_SAMPLES = 3` samples (the size of the smallest group). A gene that is "on" only in one group (3 samples) can still pass.

| | Number |
|---|---|
| Genes before the filter | *coming soon* |
| Genes kept (`table(keep)`) | *coming soon* |

**Check.** Most genes in the annotation are not expressed in one cell line, so removing more than half of them is normal.

---

## Part 4. Normalized Counts Of Known Genes (No Statistics Yet)

**Why.** Before any test, look at a few genes you have a prediction for. If KLK3 is not lower in the ENZ samples here, a test will not fix it: check the sample table first.

```r
# size factors correct for different library sizes
dds <- estimateSizeFactors(dds)
sizeFactors(dds)

norm_counts <- counts(dds, normalized = TRUE)
check_ids <- gene_names$gene_id[gene_names$gene_name %in% GENES_TO_CHECK]
check_ids <- check_ids[check_ids %in% rownames(norm_counts)]
check_table <- data.frame(gene_id = check_ids,
                          gene_name = gene_names$gene_name[match(check_ids, gene_names$gene_id)],
                          round(norm_counts[check_ids, ]))
check_table
write.csv(check_table, "../tables/s2_known_genes_normalized_counts.csv", row.names = FALSE)
```

`sizeFactors(dds)` prints one number per sample: about 1 = an average library; 2 = twice the usual depth, so its counts are divided by 2.

**Output:**

*(The output will be shown here before class.)*

**Check.** Size factors; KLK3 much lower in all ENZ samples? ID1, CXXC5 higher? Does ENZ_rep2 look like ENZ_rep1 and ENZ_rep3? *(The instructor's result will be added here before class.)*

---

## Part 5. Do The Samples Group? (VST, PCA, Sample Distances)

**Why.** If the replicates of each group are similar and the groups are different, the samples should form two clear groups. A sample that sits on its own, or with the wrong group, needs a closer look before the test.

**VST** (variance stabilizing transformation) turns counts into log-like values where the variation no longer depends so much on the mean. It is for plots and clustering only; the test (Part 6) uses the raw counts. `blind = TRUE` means the transformation does not use the groups, so the plots are not biased towards the answer we expect.

```r
# VST (variance stabilizing transformation): log-like values, good for plots, NOT for testing
vsd <- vst(dds, blind = TRUE)

p <- plotPCA(vsd, intgroup = "condition") +
  geom_text(aes(label = name), vjust = -1, size = 3) +
  ggtitle("PCA of the samples (top 500 variable genes)") +
  theme_bw()
ggsave("../figures/s2_pca.png", p, width = 6, height = 5, bg = "white")

# distance between every pair of samples (small = similar)
sample_dist <- as.matrix(dist(t(assay(vsd))))
png("../figures/s2_sample_distances.png", width = 1600, height = 1400, res = 250)
pheatmap(sample_dist, main = "Distance between samples",
         annotation_col = samples[, "condition", drop = FALSE])
dev.off()
```

*(Figure coming soon: PCA of the samples.)*

**How to read the PCA.** Each dot is a sample. PC1 (x-axis) is the direction of the largest differences between samples, PC2 the second largest; the % tells how much of the variation each one explains. Samples close together have similar expression of the top 500 most variable genes.

*(Figure coming soon: Distances between samples.)*

**How to read the heatmap.** Each square is the distance between two samples (darker / smaller = more similar). The tree on the side groups similar samples.

**Check.** Does PC1 separate CON from ENZ? What % does it explain? Where is ENZ_rep2: with the ENZ samples, or apart? *(The instructor's result will be added here before class.)*

---

## Exercise: Find The Mistake

A colleague sends you another sample table, `../metadata/samples_swapped.tsv`. Something is wrong with it. The short script `s2_00_find_the_mistake.R` makes the same PCA and a plot of KLK3, coloured by the conditions in that table:

```r
library(tximport)
library(DESeq2)
library(ggplot2)

SALMON_DIR   <- "/cluster/tufts/workshop/applied_bi/data/wk6_7_rnaseq/full_run"
SAMPLE_SHEET <- "../metadata/samples_swapped.tsv"
TX2GENE_FILE <- "/cluster/tufts/biocontainers/datasets/genome_resources/human/GRCh38/annotation/gencode.v49.tx2gene.tsv"
CHECK_GENE   <- "KLK3"

dir.create("../figures", showWarnings = FALSE)

# 1. the sample table you were given
samples <- read.delim(SAMPLE_SHEET)
samples
samples$condition <- factor(samples$condition, levels = c("CON", "ENZ"))
rownames(samples) <- samples$sample

# 2. gene counts (the same as s2_01, Parts 1-3)
files <- file.path(SALMON_DIR, samples$sample, "salmon", "quant.sf")
names(files) <- samples$sample
tx2gene <- read.delim(TX2GENE_FILE, header = FALSE, col.names = c("transcript_id", "gene_id", "gene_name"))
txi <- tximport(files, type = "salmon", tx2gene = tx2gene[, c("transcript_id", "gene_id")], ignoreAfterBar = TRUE)
dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ condition)
dds <- dds[rowSums(counts(dds) >= 10) >= 3, ]
dds <- estimateSizeFactors(dds)

# 3. PCA, colored by the condition in the table you were given
vsd <- vst(dds, blind = TRUE)
p <- plotPCA(vsd, intgroup = "condition") +
  geom_text(aes(label = name), vjust = -1, size = 3) +
  ggtitle(paste("PCA with", basename(SAMPLE_SHEET))) +
  theme_bw()
ggsave("../figures/s2_exercise_pca.png", p, width = 6, height = 5, bg = "white")
p

# 4. one known gene, per sample, by the condition in the table
gene_id <- tx2gene$gene_id[tx2gene$gene_name == CHECK_GENE][1]
gene_data <- data.frame(sample = colnames(dds),
                        condition = dds$condition,
                        normalized_count = counts(dds, normalized = TRUE)[gene_id, ])
gene_data
p <- ggplot(gene_data, aes(x = condition, y = normalized_count, color = condition, label = sample)) +
  geom_point(size = 3) +
  geom_text(vjust = -1, size = 3) +
  labs(title = paste(CHECK_GENE, "with", basename(SAMPLE_SHEET)), x = NULL, y = "Normalized count") +
  theme_bw()
ggsave("../figures/s2_exercise_klk3.png", p, width = 5, height = 4, bg = "white")
p
```

*(Figure coming soon: PCA with the swapped sample table.)*
*(Figure coming soon: KLK3 with the swapped sample table.)*

**What to see.** The PCA dots are in the same places as before (the data did not change), but the colours no longer match the groups: one "ENZ" dot sits with the CON samples and one "CON" dot with the ENZ samples. In the KLK3 plot, one "ENZ" sample has CON-like (high) KLK3 and one "CON" sample has ENZ-like KLK3. The conditions of CON_rep2 and ENZ_rep2 are swapped. A test with this table would still run and give a list of genes, just a wrong one.

---

## Keep Or Remove ENZ_rep2?

In Session 1 you found that ENZ_rep2 has a lot of ribosomal RNA: only 26% of its read pairs map to one place (others 74–81%) and Salmon assigns 35% of its reads (others 83–88%). But it still has about 50 million uniquely mapped read pairs, and rRNA reads are not counted for genes.

The decision depends on the **gene counts**, which you have now seen:

| Question | Where | If yes | If no |
|---|---|---|---|
| Does ENZ_rep2 group with the other ENZ samples on the PCA and in the distance heatmap? | Part 5 | its gene counts look like ENZ | it may distort the test |
| Do the known genes in ENZ_rep2 look like in ENZ_rep1 and ENZ_rep3? | Part 4 | | |
| Is its library size (counted reads) still reasonable? | Part 3 | | very few counted reads → noisy |

**Our decision:** *(The instructor's result will be added here before class.)*

To leave a sample out, set it in the SETTINGS and lower `MIN_SAMPLES` to the new smallest group size:

```r
EXCLUDE_SAMPLES <- c("ENZ_rep2")
MIN_SAMPLES <- 2
```

Whatever you decide, write it in your report with the reason. Removing a sample silently is the mistake to avoid. Try running the analysis both ways and compare.

---

## Part 6. Differential Expression

**Why.** Now that the data passed the checks, test every gene: is the difference between ENZ and CON larger than the variation between replicates?

**Before you run it, write down:** what is compared (ENZ vs CON), the design (`~ condition`), and what "up" means (higher in ENZ).

```r
# DESeq() does three steps: size factors, gene dispersions, and a test (Wald test) for every gene
dds <- DESeq(dds)
resultsNames(dds)

res <- results(dds, contrast = c("condition", TEST_GROUP, REFERENCE_GROUP), alpha = PADJ_CUTOFF)
summary(res)

# a clear table: gene name, mean count, log2 fold change, p-values
de_table <- data.frame(gene_id = rownames(res),
                       gene_name = gene_names$gene_name[match(rownames(res), gene_names$gene_id)],
                       baseMean = res$baseMean,
                       log2FoldChange = res$log2FoldChange,
                       lfcSE = res$lfcSE,
                       stat = res$stat,
                       pvalue = res$pvalue,
                       padj = res$padj)
de_table <- de_table[order(de_table$padj), ]
head(de_table, 20)

# how many genes go up or down?
significant <- !is.na(de_table$padj) & de_table$padj < PADJ_CUTOFF
n_up   <- sum(significant & de_table$log2FoldChange > 0)
n_down <- sum(significant & de_table$log2FoldChange < 0)
cat("Genes UP in", TEST_GROUP, ":", n_up, "\n")
cat("Genes DOWN in", TEST_GROUP, ":", n_down, "\n")

comparison <- paste0(TEST_GROUP, "_vs_", REFERENCE_GROUP)
write.csv(de_table, paste0("../tables/s2_de_all_genes_", comparison, ".csv"), row.names = FALSE)
write.csv(de_table[significant, ], paste0("../tables/s2_de_significant_", comparison, ".csv"), row.names = FALSE)
```

- `DESeq(dds)` runs the three steps of the Background: size factors, dispersions, Wald test.
- `resultsNames(dds)` shows the names of the coefficients (`condition_ENZ_vs_CON`).
- `results(..., contrast = c("condition", TEST_GROUP, REFERENCE_GROUP))` asks for ENZ vs CON explicitly; `alpha` tells DESeq2's own filter which cut-off we will use.
- The script turns the result into a plain table with gene names and sorts it by padj.

**Output:**

*(The output will be shown here before class.)*

**How to read `summary(res)`.**

| Line | Meaning |
|---|---|
| `LFC > 0 (up)` / `LFC < 0 (down)` | genes with adjusted p-value < 0.05, higher / lower in ENZ |
| `outliers` | genes with one extreme count in one sample; DESeq2 sets their p-value to NA |
| `low counts` | genes removed by DESeq2's own filter (too few reads to have a chance); their padj is NA |

**How to read the table** (`s2_de_all_genes_ENZ_vs_CON.csv`):

| Column | Meaning |
|---|---|
| `baseMean` | mean normalized count over all samples |
| `log2FoldChange` | log2(ENZ / CON): +1 = 2× higher in ENZ, −2 = 4× lower |
| `lfcSE` | the uncertainty of the log2 fold change |
| `stat` | log2FoldChange / lfcSE (the Wald statistic) |
| `pvalue`, `padj` | p-value, and p-value adjusted for the number of genes tested (Benjamini–Hochberg) |

**Check.** Number of genes up / down; are the top genes plausible (large changes, many reads)? *(The instructor's result will be added here before class.)*. With 3 vs 3 cultures of one cell line and very deep sequencing, thousands of significant genes are possible: many will have small fold changes. Significance is not size; Session 3 looks at both.

---

## Part 7. The Paper's Genes (Positive Controls)

**Why.** Genes with a known answer tell you whether the whole analysis worked: the sample table, the direction of the comparison, the counts. **Predict first**, then run.

```r
paper_genes <- de_table[de_table$gene_name %in% GENES_TO_CHECK,
                        c("gene_name", "baseMean", "log2FoldChange", "padj")]
paper_genes$direction <- ifelse(paper_genes$log2FoldChange > 0, "up", "down")
paper_genes$significant <- !is.na(paper_genes$padj) & paper_genes$padj < PADJ_CUTOFF
paper_genes
write.csv(paper_genes, paste0("../tables/s2_paper_genes_", comparison, ".csv"), row.names = FALSE)
```

**Output:**

*(The output will be shown here before class.)*

**Check.** Classic AR targets (KLK3, KLK2, TMPRSS2, FKBP5, NKX3-1) should be **down**, CXXC5, ID1, ID3 and PFN2 **up**. If one does not agree, check in this order: the direction of the contrast (ENZ vs CON), the sample table, that gene's counts in each sample (Part 4), and only then the biology. Our pipeline differs from the paper's (GRCh38 + Salmon + DESeq2 vs hg19 + TopHat + edgeR), so the numbers will differ; the **direction** should be the same.

---

## Part 8. Save For Session 3

```r
saveRDS(dds, "../results/s2_dds.rds")
saveRDS(gene_names, "../results/s2_gene_names.rds")
cat("Saved ../results/s2_dds.rds and ../results/s2_gene_names.rds\n")

sessionInfo()
```

`s2_dds.rds` keeps the whole DESeq2 object (counts, sample table, size factors, dispersions, test), so Session 3 can make plots without running DESeq2 again. If you ran the script twice (with and without ENZ_rep2), the last run is the one saved. Backup copies: `/cluster/tufts/workshop/applied_bi/data/wk6_7_rnaseq/checkpoints/`.

`sessionInfo()` prints the R and package versions: copy them into your methods paragraph.

---

## Judge The Result (After)

| Question | Where you find the answer |
|---|---|
| Was every input right? (sample table, all files found, annotation matches) | Parts 1–2 |
| Do the replicates group, and is any sample odd? | Parts 4–5 |
| Was the decision about ENZ_rep2 written down, with a reason? | "Keep or remove ENZ_rep2?" |
| Did you write the design and the direction **before** the test? | Part 6 |
| Did the positive controls pass? | Part 7 |
| Is everything recorded? (versions, settings, paths of figures and tables) | Part 8, `sessionInfo()` |

---

## Summary

| Part | You learned |
|---|---|
| 1–2 | Counts per gene come from Salmon's transcript counts (tximport); the sample table decides everything |
| 3 | Library sizes differ; size factors correct for it; genes with very few reads are removed |
| 4–5 | Look at known genes and at the samples (PCA) **before** testing |
| Exercise | A wrong sample table still gives a result; the plots show the mistake |
| 6 | DESeq2: size factors → dispersions → Wald test; padj corrects for testing many genes |
| 7 | Positive controls tell you whether the analysis worked |
