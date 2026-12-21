# ChIP-seq: From Peaks To Biology

Applied Bioinformatics - Tufts University Department of Biology

> Last session you found AR peaks and checked their quality. Today you ask what they mean: where does AR binding change in the resistant cells, what kind of DNA are the new sites on, and do these changes explain the gene expression changes from the RNA-seq module?

> Today you work on the **instructor's full-depth results**. No pipeline run today.

### What you do today, and why

1. **Differential binding** (Part 1): which AR sites are gained, lost or unchanged in ENZ vs CON. The same DESeq2 steps as in RNA-seq, now with reads in peaks.
2. **Where are the sites?** (Part 2): promoter, intron or between genes.
3. **CpG islands** (Part 3): are the gained sites on CG-rich DNA?
4. **Heatmaps** (Part 4): does the active-chromatin mark H3K27ac follow AR?
5. **Link to RNA-seq** (Part 5): are genes near gained sites switched on?

These are the main results of the paper (He et al. 2021): in resistant cells, AR leaves many of its classic sites, and binds new sites at CpG-island promoters, where it switches on genes such as *ID1*. Today you test this with the data yourself.

---

## Before You Start

### Get a compute node

You need **R** (Parts 1, 2, 5) and a **terminal** (Parts 3, 4).

- **R:** OnDemand > **Interactive Apps** > **RStudio**, **R version 4.6.2, 2 cores, 8 GB memory, 3 hours**.
- **Terminal:** the RStudio **Terminal** tab works, or VS Code in OnDemand (2 cores, 8 GB), or `srun` as in Session 1.

### Set the paths (terminal)

```bash
export COURSE=/cluster/tufts/c27sp1bio0196
export PROJ=$COURSE/$USER/wk7_8_chipseq
export DATA=/cluster/tufts/workshop/applied_bi/data/wk7_8_chipseq
cd $PROJ/scripts
ls
```

In RStudio, set the working directory to your scripts folder (replace `<your_utln>`):

```r
setwd("/cluster/tufts/c27sp1bio0196/<your_utln>/wk7_8_chipseq/scripts")
```

You use the folder you copied in Session 1. Today's scripts start with `s2_`.

| Script | Part | Run |
|---|---|---|
| `s2_01_differential_binding.R` | 1, 2 | RStudio, part by part |
| `s2_02_cpg_islands.sh` | 3 | terminal: `bash s2_02_cpg_islands.sh` |
| `s2_03_heatmap_h3k27ac.sh` | 4 | terminal: `bash s2_03_heatmap_h3k27ac.sh` |
| `s2_04_link_to_rnaseq.R` | 5 | RStudio, part by part |

---

## Part 1: Which AR Sites Are Gained Or Lost?

### 1.1 The idea

nf-core/chipseq made a **consensus peak set** for AR: the peaks of all AR libraries merged into one list. Then it counted, for each library, how many reads fall in each consensus peak. That gives a table just like the RNA-seq count table, with **sites instead of genes**:

| | AR_CON_REP1 | AR_CON_REP2 | … | AR_ENZ_REP3 |
|---|---|---|---|---|
| Interval_1 (chr1:…) | 35 | 41 | … | 12 |
| Interval_2 | … | … | … | … |

DESeq2 tests each site: more reads in ENZ = **gained**, fewer = **lost** (padj < 0.05), otherwise **unchanged**.

### 1.2 Run Part 1

Open `s2_01_differential_binding.R` in RStudio. Read the SETTINGS section, then run Part 1 line by line.

- The count table comes from the instructor's run: `$DATA/nfcore_full/TF/bwa/merged_library/macs3/narrow_peak/consensus/AR/`.
- We keep only chr1–22, X and Y (the table also has small unplaced pieces of the genome, such as `GL000008.2`).
- The table also has AR after knock-down of TET2 or CXXC5. The sample table `metadata/s2_AR_samples.tsv` picks only CON and ENZ.

**Question 1.** Look at `figures/s2_pca_libraries.png`. Do CON and ENZ separate? Which library is far from its replicates? (You saw it in Session 1, Question 7b.)

<details>
<summary>Answer</summary>

_[To be added after the instructor's run.]_ Expected: CON and ENZ separate on PC1; AR_ENZ_REP1 is far from AR_ENZ_REP2 and REP3.

</details>

**Question 2.** How many sites are gained, lost and unchanged (`tables/s2_site_classes_ENZ_vs_CON.csv`)? Compare with the paper: 6,908 gained, 12,652 lost, 40,220 unchanged (59,780 sites).

<details>
<summary>Answer</summary>

_[To be added after the instructor's run.]_ Expect the same pattern, not the same numbers: we use another genome version (GRCh38, the paper used hg19), other tools (BWA + MACS3; the paper used Bowtie2 + MACS2) and another way to call a site gained or lost.

</details>

**Question 3.** DESeq2 normalizes each library by its total reads in peaks. What does this assume? When could it be wrong for ChIP-seq?

<details>
<summary>Answer</summary>

It assumes that most sites do not change, so differences in total reads are technical. If one condition has much less binding overall (AR in ENZ has fewer peaks and a lower FRiP), normalization can hide part of this global loss, or make unchanged sites look gained. This is a known problem of differential binding; methods with spike-in controls or other normalizations exist.

</details>

### 1.3 Try: without AR_ENZ_REP1

1. Rename your result so it is not overwritten: in the Files pane, rename `tables/s2_site_classes_ENZ_vs_CON.csv` to `s2_site_classes_ENZ_vs_CON_all_reps.csv`.
2. In SETTINGS, change `EXCLUDE_SAMPLES <- c()` to `EXCLUDE_SAMPLES <- c("AR_ENZ_REP1")`.
3. Run SETTINGS and Part 1 again.

**Question 4.** How do the numbers of gained and lost sites change without AR_ENZ_REP1? Which result would you report, and how?

<details>
<summary>Answer</summary>

_[To be added after the instructor's run.]_ There is no single right answer. Good practice: report the main analysis with all replicates, and say how the result changes without the outlier. If a conclusion holds both ways, it is robust; if it depends on one library, say so.

</details>

**Before Part 2:** set `EXCLUDE_SAMPLES <- c()` again and run Part 1 once more, so the next parts use all replicates.

**Checkpoint 1.** You have `tables/s2_site_classes_ENZ_vs_CON.csv`, the PCA and the MA plot.

---

## Part 2: Where Are The Sites?

nf-core also annotated every consensus peak with **HOMER**: the nearest gene, the distance to its start (TSS), and the type of region (promoter, intron, exon, intergenic …). Run Part 2 of the same script.

**Question 5.** What % of gained, lost and unchanged sites are at promoters (`tables/s2_site_regions_ENZ_vs_CON.csv`, `figures/s2_site_regions_ENZ_vs_CON.png`)? Paper: 12.2% of gained, 1.3% of lost, 3.4% of unchanged.

<details>
<summary>Answer</summary>

_[To be added after the instructor's run.]_ Expected: gained sites are much more often at promoters than lost and unchanged sites. Most classic AR sites (lost and unchanged) are far from genes, in introns and between genes: these are enhancers.

</details>

**Checkpoint 2.** The region bar plot and the distance plot are in `figures/`.

---

## Part 3: Are The Gained Sites At CpG Islands?

A **CpG island** is a stretch of DNA (about 0.5–2 kb) with many C-G pairs. Many promoters sit in CpG islands, and their DNA is usually not methylated. The paper found that CXXC5, a protein that binds unmethylated CpG DNA, brings AR to its new sites.

In the terminal:

```bash
bash s2_02_cpg_islands.sh
```

The script uses `bedtools intersect -u`: it writes each AR site once if it overlaps at least one CpG island, and `wc -l` counts them.

**Question 6.** What % of gained, lost and unchanged sites overlap a CpG island? Paper: about 20% of gained sites.

<details>
<summary>Answer</summary>

_[To be added after the instructor's run.]_ Expected: gained sites overlap CpG islands much more often than lost and unchanged sites.

</details>

**Checkpoint 3.** `tables/s2_cpg_island_overlap.tsv` is filled in.

---

## Part 4: Does H3K27ac Follow AR?

H3K27ac marks **active** enhancers and promoters. If AR really switches on its new sites, H3K27ac should go up there in ENZ, and go down at the lost sites.

deepTools has no module on the cluster, so the script runs it from the container that nf-core used (`singularity exec <image> <command>`, as in Week 2):

```bash
bash s2_03_heatmap_h3k27ac.sh
```

It takes a few minutes. It makes:

- `figures/s2_heatmap_gained_lost.png`: one row per site, ±2 kb around its centre; four blocks: AR CON, AR ENZ, H3K27ac CON, H3K27ac ENZ.
- `figures/s2_profile_gained_lost.png`: the average of each block (easier to compare).

**Question 7.** At gained sites, is H3K27ac higher in ENZ than in CON? At lost sites?

<details>
<summary>Answer</summary>

_[To be added after the instructor's run.]_ Expected from the paper: at gained sites, AR and H3K27ac are both higher in ENZ; at lost sites both are lower. The site becomes active or inactive together with AR binding.

</details>

**Checkpoint 4.** Heatmap and profile are in `figures/`.

---

## Part 5: Do The Genes Near Gained Sites Change Expression?

Now connect the two modules. Open `s2_04_link_to_rnaseq.R`.

- It reads your RNA-seq table from Week 7 (`s3_de_for_chipseq_ENZ_vs_CON.csv`). If you do not have it, use the instructor's copy (second `RNASEQ_TABLE` line in SETTINGS).
- For each AR site within 10 kb of a gene's start, it takes the nearest gene (from HOMER) and that gene's RNA-seq result: up, down or not significant.

**Question 8.** Among genes near **gained** sites, what % are up in ENZ? Compare with genes near unchanged sites. What does the Fisher's exact test say?

<details>
<summary>Answer</summary>

_[To be added after the instructor's run.]_ Expected: genes near gained sites are more often up in ENZ than genes near unchanged sites. The paper found 226 up-regulated genes with gained CpG-island AR sites.

</details>

**Question 9.** Look at `tables/s2_paper_genes_sites.csv`. Which site classes are near *KLK3*, *ID1*, *ID3* and *PFN2*, and how did their expression change?

<details>
<summary>Answer</summary>

_[To be added after the instructor's run.]_ Expected: lost (or unchanged) AR sites near *KLK3* (down in ENZ); gained sites near *ID1*, *ID3*, *PFN2* (up in ENZ).

</details>

**Question 10.** The nearest gene is not always the gene a site controls. Name one reason, and one kind of data that could test which gene a site controls.

<details>
<summary>Answer</summary>

Enhancers can control genes far away (tens or hundreds of kb), skipping the nearest gene, through DNA loops. Data that show which DNA regions touch each other (Hi-C, HiChIP, ChIA-PET), or experiments that delete the site (CRISPR) and measure gene expression, can test it.

</details>

**Checkpoint 5.** `tables/s2_sites_vs_rnaseq.csv` and `figures/s2_sites_vs_rnaseq.png`.

---

## Takeaways

**Three things to carry forward:**

1. Differential binding uses the same idea as differential expression: count reads per region, normalize, test. The regions are consensus peaks instead of genes.
2. Where a site is (promoter or enhancer, CpG island or not) and what happens to the chromatin there (H3K27ac) tell you more than the peak itself.
3. Linking binding to expression needs care: the nearest gene is a guess, and one different replicate can change the numbers.
