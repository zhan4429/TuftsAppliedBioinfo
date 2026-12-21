# Bulk RNA-seq: Differential Expression

Applied Bioinformatics - Tufts University Department of Biology

> Today you turn Salmon's counts into a list of genes that change between control and enzalutamide-resistant cells, with DESeq2 in R.

> **Before, during, after.** Session 1 ended with "after" checks of the run. Today starts with the question every analysis must ask before any statistics: **is the data good enough to test?** Then you write down what you will test, and only then test it. Keep the [checklist](../../tutorials/pipeline-checklist.html) open.

### What you do today, and why

1. **Is the data good enough?** (Part 1): the QC numbers of all 6 samples, and the sample that looked different (ENZ_rep2).
2. **From Salmon to a gene count table** (Part 2): tximport and the DESeq2 object.
3. **Do the samples group the way they should?** (Part 3): normalized counts, PCA, sample distances, and an exercise: find the mistake in a sample table.
4. **Write the design, then test** (Part 4): DESeq2, ENZ vs CON.
5. **Positive controls** (Part 5): did the genes from the paper change the way the paper says?

A statistical test always gives an answer, even with a wrong sample table or a broken sample. The checks before the test are how you know the answer means something.

**The R tutorial.** Every part of today's script is explained step by step in the tutorial [Bulk RNA-seq In R: From Counts To Differential Expression](../../tutorials/rnaseq-counts-to-differential-expression.html): why, the code, the output, how to read it, and what to check. It also has a short background on counts, normalization and the design formula. Today's page is the short version for class; use the tutorial while you run the script.

---

## Before You Start

### Start RStudio

Start the **RStudio** app in OnDemand (**Interactive Apps** > **RStudio**) with **R version 4.6.2, 4 cores, 16 GB memory, 3 hours**. We use **R 4.6.2** with **DESeq2** and **tximport** (in a job: `module load r/4.6.2`).

In RStudio, set the working directory to your scripts folder and open the script:

```r
setwd("/cluster/tufts/c27sp1bio0196/<your_utln>/wk6_7_rnaseq/scripts")
```

Open `s2_01_differential_expression.R` (**File > Open File…**).

**Which data?** Today you use the instructor's **full-depth** Salmon results of all 6 samples (`/cluster/tufts/workshop/applied_bi/data/wk6_7_rnaseq/full_run/`), not your class run with 2 million read pairs. This is the `SALMON_DIR` setting at the top of the script. (Bonus at the end: run it on your class run and compare.)

### Read the script first (5 minutes)

As in Session 1, read the script before you run it. Be ready to explain:

- What is in the **SETTINGS** section, and which lines would you change for another project?
- Where does the script read its input, and where does it write its outputs?
- Which part makes the DESeq2 object, and which part does the test?

Then run it **one part at a time** (select the lines, Ctrl+Enter / Cmd+Enter) and look at each result before you go on.

---

## Part 1: Is The Data Good Enough To Test? (After The Run)

Look again at the numbers of the full-depth run (Session 1, Part 5):

```bash
column -t /cluster/tufts/c27sp1bio0196/shared/wk6_7_rnaseq/instructor/logs/full_run_summary.tsv
```

and open the instructor's MultiQC report (download it from `/cluster/tufts/workshop/applied_bi/data/wk6_7_rnaseq/full_run/multiqc/multiqc_report.html`). In MultiQC, look at the **General Statistics** table and the **Salmon** and **STAR** plots: does one sample stand out?

**Question 1.** You found in Session 1 that ENZ_rep2 has a lot of ribosomal RNA. List what you know about this sample so far, and what you still need to know before you keep it or remove it.

<details>
<summary>Answer</summary>

Known: only 26% of its read pairs map uniquely (others 74–81%), Salmon assigns 35% of its reads (others 83–88%), and its top sequences are rRNA. But it still has about 50 million uniquely mapped read pairs, and rRNA reads are not counted for genes. Still to know: are its **gene counts** like those of the other ENZ samples? That is what Part 3 shows (PCA, known genes). The decision depends on the gene counts, not on the rRNA alone.

</details>

---

## Part 2: From Salmon To A Gene Count Table

Run **Parts 0–3** of the script.

**Part 1 of the script: the sample table.** `samples.tsv` says which sample is CON and which is ENZ. The `condition` column becomes a **factor** whose first level is the reference group (`CON`). Check that every Salmon file exists (`file.exists(files)` must give `TRUE` six times).

**Part 2 of the script: tximport.** Salmon counted reads per **transcript**; we test **genes**. `tximport` adds up the transcripts of each gene, using the transcript-to-gene table made from the same GENCODE v49 annotation.

*(The output will be shown here before class.)*

**Question 2.** Why do we test genes and not transcripts here?

<details>
<summary>Answer</summary>

Most genes have several transcripts that share most of their exons. Short reads (51 bp) often fit several transcripts of the same gene equally well, so the count for one transcript is uncertain, while the count for the whole gene is reliable. Our question (which genes change?) is also asked at the gene level. Testing transcripts is possible (for example for alternative splicing), but needs more care and usually more reads.

</details>

**Part 3 of the script: the DESeq2 object, library sizes and the filter.** `DESeqDataSetFromTximport` puts the counts, the sample table and the design (`~ condition`) together in one object, `dds`. The script then plots the library size of each sample and removes genes with very few reads (at least `MIN_COUNT = 10` reads in at least `MIN_SAMPLES = 3` samples).

*(Figure coming soon: Library sizes.)*

| | Value |
|---|---|
| Genes before the filter | *coming soon* |
| Genes kept | *coming soon* |
| Million reads counted per sample | *coming soon* |

**Question 3.** The samples have different library sizes. Can we compare their raw counts directly?

<details>
<summary>Answer</summary>

No. A sample with twice as many reads has about twice as many reads for every gene, even if nothing changed. DESeq2 corrects for this with **size factors** (Part 4 of the script): one number per sample that scales its counts to a common level. Raw counts go into the test; DESeq2 uses the size factors inside the model.

</details>

**Question 4.** Why remove genes with very few reads before testing?

<details>
<summary>Answer</summary>

A gene with 0–5 reads in every sample cannot show a significant change, however large: there is too little information. Testing it only adds to the number of tests, which makes the multiple-testing correction stricter for all genes. Removing them also makes the analysis faster.

</details>

**Checkpoint 1.** You have `dds` and `../figures/s2_library_sizes.png`.

---

## Part 3: Do The Samples Group The Way They Should?

Run **Parts 4–5** of the script.

**Part 4 of the script: a first look at known genes.** `estimateSizeFactors` computes one size factor per sample, and `counts(dds, normalized = TRUE)` gives counts corrected for library size. The script prints a table of the paper's genes in every sample (`../tables/s2_known_genes_normalized_counts.csv`). Look at KLK3 and ID1 before any test: can you already see the difference? Is ENZ_rep2 like the other ENZ samples?

**Part 5 of the script: PCA and sample distances.** The **variance stabilizing transformation** (`vst`) turns counts into log-like values that are good for plots (not for testing). The PCA uses the 500 most variable genes and puts each sample as one dot: samples with similar expression are close together.

*(Figure coming soon: PCA.)*

*(Figure coming soon: Sample distances.)*

**Question 5.** Do the replicates group together? Where is ENZ_rep2? Would you keep it?

<details>
<summary>Answer</summary>

What to look for: the main axis (PC1) should separate CON from ENZ, with the replicates of each group close together. If ENZ_rep2 sits with the other ENZ samples, its gene counts are fine despite the rRNA: keep it and report the problem. If it sits apart, or with the CON samples, it may distort the test: remove it (`EXCLUDE_SAMPLES <- c("ENZ_rep2")` in the SETTINGS) and report why. You can also run the analysis both ways and compare.

</details>

### Exercise: find the mistake (10 minutes)

A colleague sends you another sample table: `../metadata/samples_swapped.tsv`. Something is wrong with it. Run the short script `s2_00_find_the_mistake.R` (open it in RStudio and run it all). It makes the same PCA and a plot of KLK3, coloured by the conditions in that table.

**Question 6.** What is wrong with the table, and how did the plots show it?

<details>
<summary>Answer</summary>

The conditions of CON_rep2 and ENZ_rep2 are swapped. On the PCA, the colours no longer match the groups: one "ENZ" dot sits among the CON dots and one "CON" dot among the ENZ dots. In the KLK3 plot, one "ENZ" sample has CON-like KLK3 (high) and one "CON" sample has ENZ-like KLK3. Label mix-ups like this happen in real labs (a tube or a file name). A test with the swapped table would still run and give a result, just a wrong one. This is why sample-level checks come before the test.

</details>

**Checkpoint 2.** You have the PCA and the distance plot, and you have decided (for now) whether to keep ENZ_rep2.

---

## Part 4: Write The Design, Then Test

Before you run the test, write in your notes, in words:

- **What is compared:** ENZ vs CON. One factor, two levels. No pairs, no batches.
- **The design:** `~ condition`.
- **The reference group:** CON (`REFERENCE_GROUP`). A **positive** log2 fold change means **higher in ENZ**.

Then run **Part 6** of the script. `DESeq()` does three steps: size factors, a dispersion for every gene (how much it varies between replicates), and a test for every gene (Wald test). `results(dds, contrast = c("condition", "ENZ", "CON"))` gets the result for our comparison.

*(The output will be shown here before class.)*

How to read `summary(res)`:

| Line | Meaning |
|---|---|
| `LFC > 0 (up)` / `LFC < 0 (down)` | genes with adjusted p-value < 0.05, higher / lower in ENZ |
| `outliers` | genes with one extreme count in one sample; DESeq2 sets their p-value to NA |
| `low counts` | genes removed by DESeq2's own filter (too few reads to have a chance); padj = NA |

**Question 7.** "padj < 0.05" — what does this mean, in one sentence? Why not use the plain p-value?

<details>
<summary>Answer</summary>

Among the genes we call significant, we expect about 5% to be false discoveries. We test thousands of genes; with plain p < 0.05, about 5% of them (hundreds) would look significant by chance even if nothing changed. The adjusted p-value (Benjamini–Hochberg) corrects for the number of tests.

</details>

**Question 8.** With 3 vs 3 cultures of one cell line, which results would you trust most: a gene with log2 fold change 0.3 and padj 0.04, or a gene with log2 fold change 3 and padj 10⁻²⁰? What can this experiment not show?

<details>
<summary>Answer</summary>

The second: a large change (8×) that is very clear. The first is a small change (1.2×) just under the cut-off; with 3 replicates it may not repeat. Report effect size and padj together. The experiment cannot show that the same genes change in patients or in other cell lines: all samples come from one cell line.

</details>

---

## Part 5: Positive Controls

Before you run Part 7, **predict**: which of these genes should go up and which down in ENZ, from what you know of the paper? KLK3, KLK2, TMPRSS2, FKBP5, NKX3-1, CXXC5, ID1, ID3, PFN2.

Then run **Part 7** of the script: it prints a table of these genes with their log2 fold change, padj and direction (`../tables/s2_paper_genes_ENZ_vs_CON.csv`).

<details>
<summary>The instructor's result</summary>

*(The instructor's result will be added here before class.)*

</details>

**Question 9.** Did the positive controls go the expected way? If one gene does not, what would you check first?

<details>
<summary>Answer</summary>

If all the classic AR targets go down and CXXC5, ID1, ID3 and PFN2 go up, the analysis passed this check: the labels and the direction of the comparison are right, and the result agrees with the paper. If one gene does not agree, check (1) the direction of the contrast (ENZ vs CON, not CON vs ENZ), (2) the sample table, (3) the counts of that gene per sample (one odd sample?), and only then think about real biology. Our pipeline is also different from the paper's (GRCh38 + Salmon + DESeq2 vs hg19 + TopHat + edgeR), so small differences are expected; the direction should be the same.

</details>

Finally run **Part 8** of the script: it saves `../results/s2_dds.rds` and `../results/s2_gene_names.rds`, the starting point of Session 3. (Backup copies, if you fall behind: `/cluster/tufts/workshop/applied_bi/data/wk6_7_rnaseq/checkpoints/`.)

**Checkpoint 3.** You have the DE tables in `../tables/` and the two `.rds` files in `../results/`.

### Running it as a job instead

```bash
cd /cluster/tufts/c27sp1bio0196/$USER/wk6_7_rnaseq/scripts
sbatch s2_01_differential_expression_job.sh
cat ../logs/s2_01_<jobid>.out
```

---

## Takeaways

**Three things to carry forward:**

1. **Is the data good enough?** QC numbers, PCA and known genes come **before** the test; a test always gives an answer, even with a wrong table.
2. **Write the design before you test:** what is compared, the reference group, what "up" means.
3. **Positive controls:** genes you have a prediction for tell you whether the whole analysis worked.
