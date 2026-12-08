# scRNA-seq: From Cell Types To Disease Differences

Applied Bioinformatics - Tufts University Department of Biology

> In Session 2 you named the cell types. Today you use them to ask how lupus skin differs from healthy skin: which cell types change in number, which cells respond to interferon, and which genes change inside keratinocytes.

### What you do today, and why

1. **Compare cell-type proportions** (Part 1): does lupus skin have more or fewer cells of some type?
2. **Score the interferon response** (Part 2): interferon is a key signal in lupus. One score per cell tells us which cells respond, and how strongly.
3. **Find genes that change in keratinocytes** with **pseudobulk** differential expression: lesional vs non-lesional skin of the same patients (Part 3), then lesional vs healthy skin (Part 4).
4. **Interpret the results** (Part 5): what can and cannot be concluded from 7 patients.

In all three parts, one **sample** (one person's skin) is one data point, not one cell. This is the most important idea of today.

---

## Before You Start

Start the **RStudio** app in OnDemand (**Interactive Apps** > **RStudio**) with **R version 4.6.2, 4 cores, 32 GB memory, 3 hours**. We use **R 4.6.2** with **Seurat 5.5.0** and DESeq2 (in the RStudio app, choose R version 4.6.2; in a terminal or a job, use `module load r/4.6.2`).

In RStudio:

```r
setwd("/cluster/tufts/c27sp1bio0196/<your_utln>/wk8_9_scrnaseq/scripts")
file.exists("../results/s2_annotated.rds")    # should be TRUE
file.exists("../genesets/HALLMARK_INTERFERON_ALPHA_RESPONSE.txt")    # should be TRUE
library(DESeq2)                                # should load without an error
```

If `s2_annotated.rds` is missing (you did not finish Session 2), use the instructor's copy: in the SETTINGS section of the script, set `INPUT_RDS` to the backup path written in the comment below it (`/cluster/tufts/workshop/applied_bi/data/wk8_9_scrnaseq/checkpoints/s2_annotated.rds`).

Open `s3_01_cell_types_to_disease.R`. The differential expression steps are in a second file, `s3_02_pseudobulk_de.R`: Parts 3 and 4 of the main script set the two conditions to compare and then run that file with `source()`, once for each comparison. As in Session 2, everything that depends on this project is in the **SETTINGS** section. A step-by-step explanation of every line, with the plot each step makes, is in the tutorial [Single-Cell RNA-seq In R: From Cell Types To Disease Differences](../../tutorials/scrnaseq-cell-types-to-disease.html).

**Read the script first (5 minutes).** Be ready to explain:

- `MAJOR_TYPES`: what does it do with your Session 2 cell-type names? Which cell types are left out?
- Where does the script count cells **per sample**? Where does it average **per sample**? Where does it add up counts **per sample**?
- Which conditions are compared in Part 3 and in Part 4, and in which cell type? Which lines in SETTINGS would you change to compare other conditions?
- What does `source("s3_02_pseudobulk_de.R", echo = TRUE)` do?

Write down any line you do not understand; we go through these together. Then run the script **one part at a time** and look at every result.

---

## Part 0: Major Cell Types

In Session 2 you named 20 cell types, some of them very fine (basal, spinous, granular keratinocytes, ...). For comparisons between conditions we group them into **major cell types** (`MAJOR_TYPES` in SETTINGS): for example, all keratinocyte groups become `Keratinocyte`. Red blood cells and low-quality cells are not in the list, so they are left out.

Run Part 0. `table(seurat_obj$cell_type, seurat_obj$major_type, useNA = "ifany")` shows which name went to which major type; `NA` = left out.

**Check:** if you used different cell-type names in Session 2, edit `MAJOR_TYPES` so that every name you want to keep is on the left side.

---

## Part 1: Cell-Type Proportions

For each sample, the script counts the cells of each major type and turns the counts into percentages (each sample adds up to 100%).

| Output | What it shows |
|---|---|
| `../tables/s3_celltype_counts_per_sample.csv` | cells per sample and major type |
| `../tables/s3_celltype_percent_per_sample.csv` | the same as % of the sample |
| `../figures/s3_proportions_per_sample.png` | one bar per sample |
| `../figures/s3_proportions_by_condition.png` | one dot per sample; lines join the two samples of one patient |
| `../tables/s3_proportion_tests.csv` | median % per condition, and a test per cell type |

**Question 1.** Look at `s3_proportions_per_sample.png`. Do samples of the same condition look alike? What is the biggest difference between samples?

<details>
<summary>Answer</summary>

No, samples differ a lot, even within one condition. The biggest difference is keratinocytes vs fibroblasts: in our analysis, keratinocytes are 4–89% of a sample, fibroblasts 0–44%. `Healthy_D11` is almost only keratinocytes (89%) with no fibroblasts at all. In this study the epidermis (keratinocytes, melanocytes) and dermis (fibroblasts, vessels, immune cells) were digested separately and mixed 1:1, so how well each part was dissociated changes the proportions. These differences come from the sample preparation, not from the disease.

</details>

**Question 2.** Look at `s3_proportion_tests.csv` and `s3_proportions_by_condition.png`. Does any cell type differ clearly between conditions? The paper reported more myeloid cells in lupus skin. Do you see that?

<details>
<summary>Answer</summary>

In our analysis, no cell type differs after correction for multiple testing (all adjusted p-values > 0.2). Melanocytes are higher in lesional than in non-lesional skin in all 7 patients (paired p = 0.02), but with 10 tests the adjusted p-value is 0.23. Myeloid cells: median 2.7% (healthy), 1.6% (non-lesional), 2.2% (lesional), with two non-lesional samples at 10–12%: no clear increase when each sample counts once. With 7 patients and large differences between samples, only very large changes can be detected. Counting pooled cells instead of samples makes differences look much more certain than they are.

</details>

> **Proportions are linked.** Percentages add up to 100%: if one cell type goes up, the others must go down, even if their real number did not change. This is why proportion results must be read with care.

---

## Part 2: Interferon Score

Interferon alpha (IFN-α) is a signal that cells release during viral infection; in lupus it is high even without infection, and many "interferon-stimulated genes" (ISGs) go up. The **Hallmark interferon alpha response** gene set (97 genes, from MSigDB) lists these genes (`../genesets/HALLMARK_INTERFERON_ALPHA_RESPONSE.txt`).

`AddModuleScore` gives every cell one number: the average expression of the gene set, minus the average of random control genes with similar expression. A score above 0 means the gene set is higher than expected in that cell.

| Output | What it shows |
|---|---|
| `../figures/s3_ifn_score_umap.png` | the score of every cell on the UMAP |
| `../figures/s3_ifn_score_violin_by_type.png` | the score per major type, split by condition (one violin = many cells) |
| `../tables/s3_ifn_score_per_sample.csv`, `../figures/s3_ifn_score_per_sample.png` | the mean score of keratinocytes, **one value per sample** |

**Question 3.** In `s3_ifn_score_umap.png` and the violin plot, which cell types have the highest interferon score? Is the score higher in lupus samples?

<details>
<summary>Answer</summary>

In our analysis, the score is higher in lupus skin than in healthy skin in **every** major cell type, not only in immune cells: endothelial cells, fibroblasts, myeloid cells, T cells and pericytes all respond. Surprisingly, the violins of **non-lesional** skin are often as high as or higher than those of lesional skin (for example endothelial cells, fibroblasts, melanocytes, T cells). Interferon acts on the whole skin of lupus patients, even where the skin looks normal.

</details>

**Question 4.** Look at `s3_ifn_score_per_sample.png` (keratinocytes, one dot per sample). Which condition has the highest score: lesional or non-lesional? Why do we test the **per-sample** means instead of all cells?

<details>
<summary>Answer</summary>

In our analysis, all 13 healthy samples have low scores (−0.15 to −0.05). Lupus samples are higher: median about 0.00 in non-lesional and −0.05 in lesional skin. Non-lesional vs healthy: p = 0.002; lesional vs healthy: p = 0.01; lesional vs non-lesional (paired): p = 0.55. Within patients there is no consistent direction: the score is higher in the lesional sample for 4 patients and lower for 3 (patients P2, P3, P4 have their highest score in **non-lesional** skin). This matches the paper: keratinocytes of non-lesional lupus skin already have a strong interferon response ("prelesional" skin).

We test per-sample means because cells from the same person are not independent: they share the person's genes, age, treatment and sample handling. With thousands of cells, a test on cells gives tiny p-values even for differences that would not hold in new patients. The real number of independent data points is the number of people (here 7 patients and 13 healthy people).

</details>

---

## Part 3: Pseudobulk Differential Expression In Keratinocytes

### Why pseudobulk?

To find genes that change between conditions, we could compare all lesional cells with all non-lesional cells (`FindMarkers`). This treats each cell as an independent replicate, which they are not (Question 4): the result is thousands of "significant" genes, many false. **Pseudobulk** fixes this: for each sample, add up the raw counts of all its keratinocytes. Each sample becomes one column, like a bulk RNA-seq sample, and we can use DESeq2 as in Week 6.

```text
cells (columns) of one sample      →   one pseudobulk column per sample
gene  c1 c2 c3 ... c800                  gene   Lupus-Les_D1  Lupus-NonLes_D1  ...
KRT14  3  0  5 ...   2       sum →       KRT14       1520             1102
IFI27  1  2  0 ...   4                   IFI27        890              120
```

### Why a paired design?

Each of the 7 patients gave one lesional and one non-lesional sample. People differ a lot from each other; by comparing the two samples **of the same person**, these differences cancel out. In DESeq2 this is the design `~ patient + condition`: the `patient` term takes out the person-to-person differences, and `condition` is the effect we test.

### 3.1 Build the pseudobulk table

Run Part 3 of the main script. It sets the comparison (lesional vs non-lesional, paired) and runs `s3_02_pseudobulk_de.R`. To follow each step, you can instead open `s3_02_pseudobulk_de.R` and run it line by line (after setting `DE_CONDITION_1`, `DE_CONDITION_2` and `DE_PAIRED` as in Part 3). Steps 1–3 of that file keep keratinocytes from lesional and non-lesional samples, add up their counts per sample (`pb_counts`: genes × 14 samples), and remove samples with fewer than `MIN_PB_CELLS` (20) keratinocytes. If one sample of a patient is removed, the patient is removed (`DE_PAIRED <- TRUE`).

All output files of a comparison end with its name, for example `..._lesional_vs_nonlesional_Keratinocyte.png`, so Part 4 does not overwrite Part 3.

**Question 5.** Look at `pb_info` (`../tables/s3_pseudobulk_samples_lesional_vs_nonlesional_Keratinocyte.csv`). How many keratinocytes does each sample have? Which samples are small, and what does that mean for their pseudobulk counts?

<details>
<summary>Answer</summary>

In our analysis, keratinocytes per sample range from 45 (`Lupus-NonLes_D6`) to 6,269 (`Lupus-NonLes_D1`); `Lupus-Les_D2` has 100 and `Lupus-Les_D6` 120. All 14 samples pass `MIN_PB_CELLS <- 20`, so all 7 patients are kept. A sample with few cells has low total counts, so its gene values are noisier. DESeq2 handles different totals with its size factors, but a sample with very few cells still carries less information. If you raise `MIN_PB_CELLS` to 50, `Lupus-NonLes_D6` is removed and so is patient P6.

</details>

### 3.2 DESeq2

Step 4 of `s3_02_pseudobulk_de.R` runs DESeq2. `summary(res)` shows how many genes are significantly up and down in lesional keratinocytes (adjusted p-value < 0.05).

| Output | What it shows |
|---|---|
| `../tables/s3_de_lesional_vs_nonlesional_Keratinocyte.csv` | all genes: log2 fold change (lesional / non-lesional), p-value, adjusted p-value; `in_geneset` = interferon gene |
| `../figures/s3_pseudobulk_pca_lesional_vs_nonlesional_Keratinocyte.png` | the 14 pseudobulk samples on a PCA, colored by condition, labelled by patient |
| `../figures/s3_de_volcano_lesional_vs_nonlesional_Keratinocyte.png` | every gene: fold change vs significance |
| `../figures/s3_de_top_genes_lesional_vs_nonlesional_Keratinocyte.png` | the 6 most significant genes, sample by sample; lines join the two samples of a patient |
| `../tables/s3_de_geneset_genes_lesional_vs_nonlesional_Keratinocyte.csv` | the interferon genes in the DE result |

**Question 6.** In the PCA plot (`s3_pseudobulk_pca_lesional_vs_nonlesional_Keratinocyte.png`), do samples group by condition or by patient? What does that tell you about the design?

<details>
<summary>Answer</summary>

In our analysis, neither. Lesional and non-lesional samples are mixed along PC1 (32%) and PC2 (21%), and the two samples of each patient are far apart. Compare with Part 2: the samples on the left of PC1 are the ones with the highest keratinocyte interferon scores (non-lesional P2, P3, P4 and lesional P5, P6), whether they are lesional or not. So the biggest difference between these samples seems to be the strength of the interferon response, not lesional vs non-lesional. We still use the paired design, because it is the right design for this experiment, but here it removes little noise; if the two samples of each patient lay close together, it would help a lot.

</details>

**Question 7.** How many genes are significantly up and down in lesional keratinocytes? Which are the top genes? Are interferon genes among them?

<details>
<summary>Answer</summary>

In our analysis, only **6 genes** are significant (adjusted p < 0.05), all up in lesional skin: LINC00540, IGFBP3, ADIPOR2, KPRP, LCE6A and ELMOD1; none down. **No interferon gene** is significant (0 of 96 tested; for example IFI27, MX1 and ISG15 have log2 fold changes close to 0). This agrees with Part 2: the interferon response is already high in non-lesional skin, so it does not differ between the two. KPRP and LCE6A are made in the outer (granular and cornified) layers of the epidermis; their increase may partly reflect a different mix of keratinocyte layers in lesional skin (Part 4, discussion 1). Genes with large fold changes such as S100A8 (log2 fold change 4.8) are not significant, because they change in only some patients.

</details>

**Question 8.** Look at the top-genes plot (`s3_de_top_genes_lesional_vs_nonlesional_Keratinocyte.png`). Do all 7 patients change in the same direction for the top genes? Why is this plot useful next to the volcano plot?

<details>
<summary>Answer</summary>

In our analysis, ADIPOR2 and IGFBP3 go up in 6–7 of 7 patients: convincing, even though the change of ADIPOR2 is small (about 1.5-fold). LCE6A is less convincing: in several patients it is near 0 in both samples, and the result is driven by a few patients with large increases. A gene that goes up in 6 or 7 of 7 patients is a convincing result; a gene driven by one or two patients is not. The volcano plot shows only a summary per gene; the per-sample plot shows whether the result is consistent across people.

</details>

---

## Part 4: Lesional vs Healthy Skin

Part 3 compared lesional with non-lesional skin and found little: in Part 2, the interferon response was already high in non-lesional skin. Now compare lesional skin with **healthy** skin, where Part 2 showed a clear difference.

Run Part 4 of the main script. It runs the same steps (`s3_02_pseudobulk_de.R`) with `DE_CONDITION_1 <- "lesional"`, `DE_CONDITION_2 <- "healthy"` and `DE_PAIRED <- FALSE` (from `DE2_...` in SETTINGS).

**Not paired.** The healthy people and the patients are different people, so there is no `patient` term: the design is `~ condition`. Differences between people (age, sex, the body site of the biopsy) now stay in the comparison: some "DE genes" may come from these differences, not from lupus.

The outputs have the same names as in Part 3, ending in `_lesional_vs_healthy_Keratinocyte`. In the top-genes plot there are no lines (no pairs).

**Question 9.** How many genes are significantly up and down in lesional vs healthy keratinocytes? How does this compare with Part 3?

<details>
<summary>Answer</summary>

In our analysis, **1,069 genes** are significant (adjusted p < 0.05): 598 up and 471 down in lesional skin; 585 of them change at least 2-fold. Part 3 (lesional vs non-lesional) found only 6. Lesional skin is much more different from healthy skin than from the non-lesional skin of the same patient.

But be careful: not every difference is caused by lupus. The most significant gene is **KRT71**, a keratin of the hair follicle, with a log2 fold change of −24.8. The top-genes plot shows why: KRT71 is high in only 3 healthy samples and 1 lesional sample, and zero in all others, so it depends on whether the biopsy happened to contain hair follicles, not on the disease. (With 7 or more samples per group, DESeq2 treats a single extreme count as an outlier and replaces it; here this removed the one high lesional sample from the fit, which gave the huge fold change.) Always look at the samples behind a top gene before you believe it.

</details>

**Question 10.** Are interferon genes among the top genes now (`s3_de_geneset_genes_lesional_vs_healthy_Keratinocyte.csv`, `s3_de_volcano_lesional_vs_healthy_Keratinocyte.png`)? Does this agree with the interferon score in Part 2?

<details>
<summary>Answer</summary>

Yes. In our analysis, 46 of the 95 tested interferon genes are significantly up in lesional skin (none down), and many of the top 20 genes are interferon-stimulated genes: ISG15, BST2, XAF1, MX2, IFI6, CXCL10, MX1, OAS2, IFI44, IFI44L (several of them more than 30-fold higher, log2 fold change > 5). This agrees with Part 2: the keratinocyte interferon score of lesional skin was higher than that of healthy skin (p = 0.01). It also agrees with the paper, which reported interferon-stimulated genes among the top genes in lesional vs healthy (basal) keratinocytes.

Together, Parts 2–4 tell one story: lupus keratinocytes respond to interferon in both lesional and non-lesional skin, so the interferon genes show up when lupus skin is compared with healthy skin (Part 4), but not when the two lupus samples of a patient are compared with each other (Part 3).

</details>

---

## Part 5: Interpret The Results

**Discussion (10 minutes).** In small groups, discuss one question each, then report to the class.

1. **Composition or expression?** The `Keratinocyte` pseudobulk mixes basal, spinous, granular and activated keratinocytes. In Session 2, activated keratinocytes (KRT6, KRT16, S100A8/9) were 64% from lesional skin. If lesional samples simply contain more activated keratinocytes, some "DE genes" may reflect a change in the mix of keratinocyte types, not a change inside the same cells. How could you check this? (Hint: run Part 3 for one sub-type only. In `MAJOR_TYPES`, give `"Basal KC"` its own major type, for example `"Basal KC" = "Basal keratinocyte"`, and set `DE_CELL_TYPE <- "Basal keratinocyte"`.)
2. **Paired vs not paired.** Part 3 (lesional vs non-lesional) is paired; Part 4 (lesional vs healthy) is not. Which result do you trust more, and why? (Different people; the paper's healthy samples came from different body sites; no pairing. But Part 4 compares skin that differs more.)
3. **Pseudobulk vs cells.** How many DE genes would `FindMarkers` on all cells give, and why should we not trust that number?
4. **Interferon.** Your interferon score (Part 2) and the interferon genes in the DE result (Part 3): do they tell the same story?

**Question 11.** Write a short results paragraph: one sentence about cell-type proportions, one about the interferon score, and one or two about keratinocyte gene expression (lesional vs non-lesional, and lesional vs healthy). Include the number of patients and how you tested.

<details>
<summary>Answer</summary>

Example from our analysis: "Across 13 healthy donors and 7 lupus patients, cell-type proportions varied widely between samples, and no major cell type differed significantly between conditions (Wilcoxon tests on per-sample percentages, BH-adjusted p > 0.2). The keratinocyte interferon-α score was higher in both non-lesional (p = 0.002) and lesional (p = 0.01) lupus skin than in healthy skin, but did not differ between paired lesional and non-lesional samples (p = 0.55). Consistent with this, pseudobulk DESeq2 analysis of keratinocytes from 7 paired samples (design ~ patient + condition) found only 6 genes up and none down in lesional skin (adjusted p < 0.05), and no interferon-stimulated gene among them. In contrast, lesional keratinocytes differed strongly from those of the 13 healthy donors (unpaired design ~ condition; 598 genes up and 471 down), with 46 of 95 Hallmark interferon-α genes significantly up."

</details>

---

### Running it as a job instead

You can run the whole script as a job with `sbatch s3_01_cell_types_to_disease_job.sh` (4 cores, 24 GB, 30 minutes; the whole script takes about 2 minutes and uses about 15 GB of memory). Today, run it in RStudio, so you can look at each result.

---

## Takeaways

**Three things to carry forward:**

1. The unit of replication is the **person** (the sample), not the cell. Count, average and add up per sample before you test.
2. Pseudobulk + DESeq2 turns single-cell data into a design you know from bulk RNA-seq; a paired design (`~ patient + condition`) removes person-to-person differences.
3. Proportions add up to 100% and depend on how the tissue was dissociated; read them with care.

## Homework

- Finish Parts 0–4 and save all figures and tables.
- Findings report (your own words, no AI): the questions above, with your numbers and figures, and the paragraph from Question 11.
- Progress report: your settings (`MAJOR_TYPES`, `MIN_PB_CELLS`, the comparison), the samples and patients used in the DE, and the number of DE genes.
- **Other cell types:** run `s3_03_de_other_cell_types.R` (in RStudio, or `sbatch s3_03_de_other_cell_types_job.sh`). It runs the same pseudobulk DE (both comparisons) for fibroblasts, endothelial cells, T cells and myeloid cells, and writes a summary table (`../tables/s3_de_summary_other_cell_types.csv`). Look at Part 2 of the script first: how many cells of each type does each sample have? In your report, answer: Which cell type has the most DE genes in each comparison? Are interferon genes up in every cell type? Which comparisons lost samples or patients because of too few cells, and how does that affect what you can find?

**Bonus** (choose one):

- **Non-lesional vs healthy:** set `DE2_CONDITION_1 <- "nonlesional"` in SETTINGS and run Part 4 again. How many DE genes? Compare with lesional vs healthy: what does this say about "prelesional" skin?

- **Composition vs expression:** run Part 3 for basal keratinocytes only (see the hint in discussion question 1). Do the top genes stay the same?
- **The paper's own interferon genes:** in SETTINGS set `GENESET_FILE <- "../genesets/paper_KC_IFN_signature.txt"` and `SCORE_NAME <- "paper_KC_IFN_score"`, then run Parts 0–2 again. These 140 genes went up when the authors treated keratinocytes with IFN-α (Billi et al. 2022, Data File S2). Does this score give the same picture as the Hallmark score? Which genes are in both sets?
