# Bulk RNA-seq: Visualization And Interpretation

Applied Bioinformatics - Tufts University Department of Biology

> Today you turn the DESeq2 result into figures and biology: which genes and pathways change in enzalutamide-resistant cells, does it agree with the paper, and what can this experiment not tell us?

> **Before, during, after.** This is the "after" part at the level of biology: judge the result, compare it with the paper, and record what you did. At the end you use the same checklist for a pipeline you did not write. Keep the [checklist](../../tutorials/pipeline-checklist.html) open.

### What you do today, and why

1. **Plots of the DE result** (Part 1): shrunken fold changes, the paper's genes, MA plot, volcano plot, heatmap.
2. **Pathway analysis** (Part 2): which groups of genes (Hallmark gene sets) move together.
3. **Compare with the paper** (Part 3): same direction? same genes? why do numbers differ?
4. **The checklist for a pipeline you did not write** (Part 4): nf-core/rnaseq, and the ChIP-seq sessions that start on Thursday.

**The R tutorial.** Every step of today's script is explained in the tutorial [Bulk RNA-seq In R: Visualization And Interpretation](../../tutorials/rnaseq-visualization-and-interpretation.html): why, the code, the figure, how to read it, and what to check. Today's page is the short version for class; read the tutorial for details.

---

## Before You Start

Start the **RStudio** app in OnDemand with **R version 4.6.2, 4 cores, 16 GB memory, 3 hours**.

```r
setwd("/cluster/tufts/c27sp1bio0196/<your_utln>/wk6_7_rnaseq/scripts")
```

Open `s3_01_visualize_and_interpret.R`. It starts from the Session 2 results in `../results/` (`s2_dds.rds`, `s2_gene_names.rds`). If you do not have them, set `INPUT_DDS` and `INPUT_GENE_NAMES` to the backup copies in `/cluster/tufts/workshop/applied_bi/data/wk6_7_rnaseq/checkpoints/`.

**Read the SETTINGS section first.** Before you run anything, write down what you expect to see (from the paper): which genes down, which up, and whether the androgen response gene set goes up or down in ENZ.

---

## Part 1: Plots Of The DE Result

Run **Parts 0–5** of the script, one part at a time. Tutorial: Parts 0–5.

| Part of the script | What you get | Look for |
|---|---|---|
| 0 | the DESeq2 result for ENZ vs CON | 6 samples (or 5), `design: ~condition` |
| 1 | `s3_lfcshrink_before_after_*.png` | genes with few reads are pulled towards 0; well-measured genes stay |
| 2 | `s3_paper_genes_counts.png` | replicates close together; the paper's genes go the expected way |
| 3 | `s3_ma_plot_*.png` | the cloud centred on 0; significant genes in red |
| 4 | `s3_volcano_*.png` | the paper's genes labelled; big and clear changes at the top corners |
| 5 | `s3_heatmap_top50_*.png` | the samples split into CON and ENZ; each gene consistent within a group |

**Question 1.** `lfcShrink` changes the log2 fold changes. Does it change which genes are significant? Why do we use the shrunken values for the plots?

<details>
<summary>Answer</summary>

No: it changes only the fold change, not the p-values. Genes with few reads can get a large fold change by chance (2 vs 8 reads is "4×"). In plots and in lists sorted by fold change, these noisy genes would push out the real, well-measured changes. Shrinking pulls uncertain fold changes towards 0 and leaves well-measured ones almost the same.

</details>

**Question 2.** In the heatmap (`scale = "row"`), a gene is dark red in all ENZ samples. Does that mean it is the most highly expressed gene in the heatmap?

<details>
<summary>Answer</summary>

No. Each row is scaled on its own (z-score): red means "above this gene's own mean", blue "below". The colours compare samples **within** a gene, not genes with each other. A gene with 10 reads and a gene with 10,000 reads can both be dark red.

</details>

**Question 3.** Look at the heatmap and the paper's genes again. Is the result carried by all three replicates, or by one sample? If you kept ENZ_rep2, does it look like the other ENZ samples?

<details>
<summary>Answer</summary>

A good result is consistent in every replicate of a group. If one sample looks different from its replicates in many genes, go back to the PCA of Session 2 and to your decision about that sample.

</details>

---

## Part 2: Pathway Analysis

Run **Part 6** of the script. Tutorial: Part 6.

The script ranks **all** tested genes from most up to most down in ENZ (by the DESeq2 test statistic) and asks, for each of the 50 **Hallmark** gene sets, whether its genes sit at the top or at the bottom of the list more than by chance (**fgsea**, pre-ranked GSEA, like the paper).

**Question 4.** Which Hallmark gene sets go up and which go down in ENZ? Does `HALLMARK_ANDROGEN_RESPONSE` go the way you predicted?

<details>
<summary>Answer</summary>

A negative NES for `HALLMARK_ANDROGEN_RESPONSE` means its genes are among the most down-regulated in ENZ: the classic androgen (AR) program is turned down in resistant cells, as the paper describes for KLK3 and other classic targets. The paper adds that AR is still needed, but turns on **other** genes (CXXC5, ID1, ...) — these are not in the Hallmark androgen set.

</details>

**Question 5.** Why do we rank all genes instead of taking only the significant genes and asking which pathways they belong to?

<details>
<summary>Answer</summary>

A cut-off throws information away: a pathway where 40 genes all go down a little (none significant alone) is missed by a list of significant genes, but shows up clearly in a ranked list. Pre-ranked GSEA uses every gene and does not depend on one arbitrary cut-off. (Over-representation analysis with a list of significant genes is also common; it answers a slightly different question.)

</details>

---

## Part 3: Compare With The Paper

| | The paper (He et al. 2021) | Our analysis |
|---|---|---|
| Genome | hg19 (GRCh37) | GRCh38 |
| Alignment / counting | TopHat 2.0.9, counts with RSeQC | STAR (for BAM files), **Salmon** for counts |
| Annotation | not stated | GENCODE v49 |
| DE | edgeR 3.6.8 | DESeq2 (+ lfcShrink) |
| Pathways | pre-ranked GSEA | pre-ranked fgsea, MSigDB Hallmark |

**Question 6.** Our numbers (genes up, genes down) will not be the same as the paper's. Which differences in the table can explain it? What **should** be the same?

<details>
<summary>Answer</summary>

Every row can change the numbers: a different genome version and annotation (different genes and gene models), a different counting method (Salmon assigns multi-mapping reads; TopHat/RSeQC did not), a different statistical method (DESeq2 vs edgeR), different filters and cut-offs, and our decision about ENZ_rep2. The **direction** of the main results should be the same: classic AR targets (KLK3) down, CXXC5, ID1, ID3, PFN2 up, the androgen response program down. "Replicating a paper" means the same biological conclusion, not the same numbers.

</details>

Run **Part 7** of the script: it saves `../tables/s3_de_for_chipseq_ENZ_vs_CON.csv`. On Thursday, in the ChIP-seq session, you ask where AR binds in CON and ENZ cells, and link the binding sites to these genes.

---

## Part 4: The Checklist For A Pipeline You Did Not Write (10 Minutes)

In this module you ran every tool yourself. In real projects you often use a pipeline written by someone else. The community pipeline [nf-core/rnaseq](https://nf-co.re/rnaseq) runs the steps of Session 1 (and more) with one command. We do not run it, but look at it with the checklist.

Open the nf-core/rnaseq documentation (**Usage** and **Output** pages) and, with your neighbour, find the answers to:

| Checklist point | In nf-core/rnaseq |
|---|---|
| 2. The data | Where do you give the FASTQ files and the strandedness? (the **samplesheet**: columns `sample`, `fastq_1`, `fastq_2`, `strandedness`) |
| 3. The reference | Which parameters give the genome and the annotation? Can it build the indexes for you? |
| 4. Each step | Which aligner and which quantifier does it use by default? Which did we use? |
| 7–8. During | Where are the logs of each step? What happens if one step fails? |
| 11–12. After | Which report puts all the QC together? Does it check strandedness for you? |

**Question 7.** The pipeline does the steps for you. Which points of the checklist does it **not** do for you?

<details>
<summary>Answer</summary>

It does not choose the question, the design, the replicates or the reference version for you (points 1–3, 6). It runs the tools, but you still have to watch the run (7–10) and judge the results (11–16): read the QC report, notice a sample like ENZ_rep2, check the positive controls, compare with what you expected, and record versions and settings. On Thursday you run nf-core/chipseq with exactly this checklist.

</details>

---

## Takeaways

**Three things to carry forward:**

1. **Read plots honestly:** size (fold change) and significance (padj) together; check that all replicates agree.
2. **Pathways turn gene lists into biology:** rank all genes; the androgen program goes down in resistant cells.
3. **Replication means the same conclusion, not the same numbers:** know which choices (genome, annotation, tools, filters, samples) change the numbers.
