# scRNA-seq: From Cells To Cell Types

Applied Bioinformatics - Tufts University Department of Biology

> Last session you turned reads into counts and looked at quality. Today you decide which samples and cells to keep, group similar cells into clusters, and give each cluster a cell-type name.

### What you do today, and why

1. **Remove low-quality cells, then samples with too few cells** (Part 1): bad cells form fake clusters and hide real ones.
2. **Normalize and reduce the data** (Part 2): 20,000+ genes per cell are too many to compare directly; PCA keeps the main patterns.
3. **Correct for sample differences with Harmony** (Part 3): without it, cells may group by sample instead of by cell type.
4. **Find clusters and their marker genes** (Part 4), and **name the cell types** (Part 5) using genes we already know.

Cell types are the base of everything in Session 3: we count cells per type, and we compare lupus and healthy skin **within** one cell type.

---

## Before You Start

Start the **RStudio** app in OnDemand (**Interactive Apps** > **RStudio**) with **R version 4.6.2, 8 cores, 40 GB memory, 3 hours**. Today R holds all cells and runs PCA, Harmony, UMAP and marker tests, so it needs more memory than last time. We use **R 4.6.2** with **Seurat 5.5.0** (in the RStudio app, choose R version 4.6.2; in a terminal or a job, use `module load r/4.6.2`).

In RStudio:

```r
setwd("/cluster/tufts/c27sp1bio0196/<your_utln>/wk8_9_scrnaseq/scripts")
file.exists("../results/s1_merged_raw.rds")    # should be TRUE
```

If it is `FALSE` (you did not finish Session 1), use the instructor's copy: in the SETTINGS section of the script, set `INPUT_RDS` to the backup path written in the comment below it (`/cluster/tufts/workshop/applied_bi/data/wk8_9_scrnaseq/checkpoints/s1_merged_raw.rds`).

Open `s2_01_cells_to_cell_types.R`. The script is general (it works for other projects too): everything that depends on this project, such as thresholds, number of PCs, resolution and the marker list, is in the **SETTINGS** section at the top, and the data object is called `seurat_obj`. A step-by-step explanation of every line, with the plot each step makes, is in the tutorial [Single-Cell RNA-seq In R: From Cells To Cell Types](../../tutorials/scrnaseq-cells-to-cell-types.html); keep it open while you work.

**Read the script first (5 minutes).** Be ready to explain:

- Which file does it read, and which files does it write (where)?
- Which lines remove cells or samples? Which numbers (`MIN_UMI`, `MIN_GENES`, `MAX_MT`, `MIN_CELLS`) decide that?
- In which part does Harmony appear, and what is different in the UMAP before and after it?
- What does the script ask **you** to fill in by hand in Part 5?

Write down any line you do not understand; we go through these together. Then run the script **one part at a time** and look at every result.

### The Seurat object in 5 minutes

Seurat is the R package we use for the whole analysis. It keeps everything in **one object** (`seurat_obj`): the counts, a table with information about each cell, and every result we add (PCA, UMAP, clusters, cell types). Most lines of the script look like `seurat_obj <- SomeFunction(seurat_obj)`: the function adds something to the object and gives the whole object back.

| Part of the object | What it holds | Look at it with |
|---|---|---|
| layers `counts`, `data`, `scale.data` | genes × cells tables: raw counts, normalized, scaled | `Layers(seurat_obj)` |
| `meta.data` | one row per cell: sample, condition, QC numbers, later cluster and cell type | `head(seurat_obj@meta.data)`, `seurat_obj$sample` |
| reductions | PCA, Harmony and UMAP coordinates of each cell | `Reductions(seurat_obj)` |
| identities | the group of each cell used by marker tests (the cluster, after Part 4) | `table(Idents(seurat_obj))` |

In Seurat, **columns are cells and rows are genes**: `ncol(seurat_obj)` = number of cells. The tutorial section [Background: The Seurat Package](../../tutorials/scrnaseq-cells-to-cell-types.html) shows the whole object and which step adds what.

Run the first lines of Part 1 (up to `head(seurat_obj@meta.data)`).

**Warm-up question.** How many cells and genes does the object have? How many layers, and why that many? Which columns does `meta.data` have, and which of them did we add ourselves in Session 1?

<details>
<summary>Answer</summary>

68,125 cells (our analysis). There is one `counts` layer per sample (28), because Session 1 merged 28 separate samples; `JoinLayers` makes it one table. `orig.ident`, `nCount_RNA` and `nFeature_RNA` are made by Seurat; `sample`, `condition`, `patient` and `percent.mt` were added by our Session 1 script.

</details>

---

## Part 1: Filter Cells, Then Remove Samples With Too Few Cells

### 1.1 Filter cells with your thresholds

Put **your** thresholds from the homework into `MIN_UMI`, `MIN_GENES` and `MAX_MT` in the SETTINGS section (the script starts with the paper's values: 500, 100, 10).

| Rule | QC number | A cell fails if | Why |
|---|---|---|---|
| `MIN_UMI` | `nCount_RNA`: RNA molecules (UMIs) in the cell | too few UMIs | empty droplet with only free-floating RNA, or a broken cell |
| `MIN_GENES` | `nFeature_RNA`: genes detected | too few genes | too little information to place the cell |
| `MAX_MT` | `percent.mt`: % of UMIs from mitochondrial genes | too high | damaged or dying cell: its cytoplasmic RNA leaked out, mitochondrial RNA stayed |

The script does this in four small steps, so you can see what each rule does:

- **(a) Look:** `../figures/s2_qc_thresholds.png`: a histogram of each QC number with your threshold as a red line.
- **(b) Count:** how many cells fail each rule.
- **(c) Apply one rule at a time:** cells left after each rule (`../tables/s2_cell_filter_steps.csv`). The result is the same as applying all three rules together.
- **(d) Per sample:** cells before and after (`../tables/s2_cells_before_after_filter.csv`).

The [tutorial](../../tutorials/scrnaseq-cells-to-cell-types.html) (Step 2) explains each rule in detail, including when a threshold is too strict.

**Question 1.** Look at `s2_qc_thresholds.png`. Does each red line cut off a small tail of poor cells, or does it cut into the main group of cells? Which rule removed the most cells in `s2_cell_filter_steps.csv`?

<details>
<summary>Answer</summary>

A good threshold sits in a valley or at the start of a long tail. In skin, the mitochondrial rule often removes many cells, because dissociating skin damages cells; check which rule it is in your table. In our analysis, the mitochondrial rule removed by far the most: 7,989 cells (11.7%) have more than 10% mitochondrial UMIs, against 15 with too few UMIs and 11 with too few genes. Applied one at a time: 15, 11, then 7,982 cells (68,125 → 60,117). The gene rule removes very few, because cells with fewer than 100 genes were already dropped when the object was made in Session 1 (the few left fell just under 100 when rare genes were dropped).

</details>

**Question 2.** Which samples lost the most cells (`s2_cells_before_after_filter.csv`)? What does that tell you about those samples?

<details>
<summary>Answer</summary>

In our analysis (paper's thresholds) all samples kept 75–97% of their cells (68,125 → 60,117 cells, 88%). The lupus samples lost the most: `Lupus-Les_D4` kept 75%, `Lupus-Les_D2` 79%, `Lupus-NonLes_D3` 79%, `Lupus-NonLes_D2` 80%; several healthy samples kept more than 95%. Samples that lose many cells had many low-UMI or high-mitochondrial cells: damaged or dying cells, often from a hard dissociation. Compare with their `percent.mt` violins from Session 1.

</details>

### 1.2 Which samples would you remove?

**Discussion (5 minutes).** Look at your Session 1 homework (`s1_qc_violin.png`, `s1_cells_per_sample.csv`) and Question 8 of Session 1. Which samples would you remove, and why?

We use a **rule with a number**, not a sample name: remove samples with fewer than `MIN_CELLS <- 200` cells (SETTINGS) after cell filtering. A sample with very few cells gives unreliable cell-type proportions and weak pseudobulk counts (Session 3). The rule removes **`Healthy_D13`**. Its Cell Ranger report shows why it is a failed library and not just a small sample: 111 cells, sequencing saturation 98.4%, and few UMIs per cell although it had the most reads of all samples (see the [tutorial](../../tutorials/scrnaseq-cells-to-cell-types.html), Step 3, for what saturation means).

**Write the rule, the removed sample and the reason in your progress report.** Removing data is fine when there is a clear reason; removing it without saying so is not.

**Question 3.** After removing `Healthy_D13` we have 13 healthy, 7 lesional and 7 non-lesional samples. Does this change our main comparison (lesional vs non-lesional skin of the same patients)?

<details>
<summary>Answer</summary>

No. The paired comparison uses only the 7 patients' lesional and non-lesional samples. Healthy samples are a reference for "normal skin"; 13 are still plenty.

</details>

**Checkpoint 1.** You know how many cells are left (`ncol(seurat_obj)`), and your thresholds are written in your report.

---

## Part 2: Normalize, PCA, UMAP (No Correction)

| Step | Function | What it does |
|---|---|---|
| Normalize | `NormalizeData` | divides each cell's counts by its total, multiplies by 10,000, takes log: cells with more UMIs become comparable to cells with fewer |
| Variable genes | `FindVariableFeatures` | picks 2,000 genes that differ most between cells; these carry the cell-type signal |
| Scale | `ScaleData` | each gene gets mean 0 and variance 1, so highly expressed genes do not dominate |
| PCA | `RunPCA` | summarizes the 2,000 genes into 50 principal components |
| UMAP | `RunUMAP` | draws the cells in 2D from the first 30 PCs; nearby cells have similar expression |

Look at `../figures/s2_elbow.png`: after how many PCs does the curve become flat? The paper used 30; we use 30 too.

Look at `../figures/s2_umap_before_harmony.png` (left: colored by sample; right: by condition).

**Question 4.** Do some groups of cells contain mostly one sample? Is that biology or a technical effect?

<details>
<summary>Answer</summary>

In our analysis the main cell groups are separate already, and most groups contain cells from many samples, but inside the large keratinocyte group cells partly form sample-specific patches. If one cell type (for example keratinocytes) splits into separate groups that each come mostly from one sample, that is usually a technical **batch effect**: each sample was processed and sequenced separately. Some separation by condition can be real biology (for example interferon-activated keratinocytes in lupus), which is why we look at both colorings.

</details>

---

## Part 3: Harmony

Harmony adjusts the PCA so that cells of the same type from different samples come together, while different cell types stay apart. It uses the `sample` of each cell (the counts are split by sample in Part 2).

Look at `../figures/s2_umap_after_harmony.png` and compare it with the plot before Harmony. Then look at `../figures/s2_umap_split_by_condition.png` (one panel per condition): is every cell group found in healthy, lesional and non-lesional skin?

In the colored plots, cells are drawn in random order (`shuffle = TRUE`); otherwise the last samples are drawn on top and hide the others.

**Question 5.** What changed after Harmony? Does Harmony change the counts?

<details>
<summary>Answer</summary>

In our analysis, the sample-specific patches in the keratinocyte group became much smaller. Samples now mix within each group of cells. Harmony only changes the PCA coordinates (a new reduction called `harmony`) that we use for clusters and UMAP. **The counts are not changed.** That is why later, for differential expression (Session 3), we use the original counts.

</details>

**Question 6.** Can batch correction also remove real biology? Give an example from this study.

<details>
<summary>Answer</summary>

Yes. If a real difference is strongly linked to sample (for example, a cell state found only in lupus samples), a strong correction can pull those cells into the healthy cells' group. Always compare before and after, and check that known biology (here: interferon-high keratinocytes in lupus) is still visible.

</details>

**Checkpoint 3.** You have both UMAP plots and can describe the difference in one sentence.

---

## Part 4: Clusters And Marker Genes

`FindNeighbors` + `FindClusters` (`RESOLUTION <- 0.5` in SETTINGS, as in the paper) group cells with similar expression. `FindAllMarkers` finds genes that are higher in one cluster than in all others.

Look at `../figures/s2_umap_clusters.png` and `../tables/s2_cluster_markers_top10.csv`.

**Question 7.** How many clusters did you get? What would happen with resolution 0.2 or 1.0?

<details>
<summary>Answer</summary>

Our analysis gave 26 clusters (0–25) with resolution 0.5, the same number as the paper. A lower resolution gives fewer, bigger clusters; a higher resolution splits them into more, smaller ones. There is no single right number: choose a resolution where clusters match clear differences in marker genes. A cluster is not automatically a cell type: several clusters can be one cell type (for example several keratinocyte clusters).

</details>

---

## Part 5: Name The Cell Types

### 5.1 Known marker genes

Open `../figures/s2_dotplot_known_markers.png`. Each column is a known marker gene, each row a cluster. **Dot size** = % of cells in the cluster that express the gene; **color** = average expression.

| Cell type | Marker genes |
|---|---|
| Basal keratinocytes | KRT5, KRT14, KRT15 |
| Spinous keratinocytes | KRT1, KRT10 |
| Granular keratinocytes (top layer) | FLG, LORICRIN |
| Follicular keratinocytes (hair follicle) | SOX9, GJB6 |
| Cycling cells | MKI67, TOP2A |
| Fibroblasts | COL1A1, COL1A2, DCN, LUM |
| Endothelial cells (blood vessels) | PECAM1, VWF, CDH5 |
| Lymphatic endothelial cells | LYVE1, PROX1, CCL21 |
| Pericytes | RGS5, KCNJ8 |
| Smooth muscle cells | MYH11, ACTG2 |
| T / NK cells | CD3D, CD2, NKG7 |
| Myeloid cells (incl. Langerhans cells: CD207) | LYZ, CD74, HLA-DRA, CD207 |
| Mast cells | TPSAB1, CPA3 |
| B / plasma cells | MS4A1, JCHAIN |
| Melanocytes | PMEL, TYRP1, MLANA |
| Schwann cells (nerves) | MPZ, PMP2 |
| Eccrine (sweat) gland | DCD, SCGB2A2 |
| Red blood cells (contamination) | HBB, HBA1 |

Also look at `../tables/s2_cluster_markers_top10.csv` and `../figures/s2_dotplot_top3_markers.png`: the top genes of each cluster, chosen among genes expressed in at least half of the cluster's cells (`TOP_MIN_PCT` in SETTINGS).

### 5.2 Clusters that are hard to name (group work, 15 minutes)

Most clusters match one cell type clearly. A few do not; this happens in every real dataset, and there may be no single right answer. Your job is to collect evidence, choose a careful name, and write down why.

A cluster can be hard to name because it is:

- a **state** of a known cell type (for example stressed or interferon-activated cells),
- **doublets** (two cells in one droplet: markers of two cell types, more genes and UMIs),
- **low-quality cells** (weak markers, few genes, high mitochondrial or ribosomal genes), or
- a cell type **missing from the marker list** (search its top genes, for example in the [Human Protein Atlas](https://www.proteinatlas.org/humanproteome/single+cell)).

Write your unclear clusters into `CHECK_CLUSTERS` and the genes you want to see into `CHECK_GENES` (SETTINGS), then run Part 5.2. It gives you:

| Output | What to look for |
|---|---|
| top-10 genes of the unclear clusters (printed) | genes of one cell type, of two cell types, or stress/ribosomal genes? |
| `../figures/s2_qc_violin_by_cluster.png` | genes, UMIs and mito % compared with similar clusters |
| `top_sample_percent` (printed), `../tables/s2_cells_per_cluster_and_sample.csv` | does most of the cluster come from one sample? |
| `cluster_by_condition` (printed), `../tables/s2_condition_percent_per_cluster.csv` | is the cluster found mostly in one condition? |
| `../figures/s2_featureplot_check_genes.png` | is a gene in the whole cluster, or only in some cells? |

Each group takes one unclear cluster and reports in 1 minute: the evidence, the name, and one of three decisions:

1. **name it with a question mark** (for example `Follicular KC?`) and keep it,
2. **merge** it into its closest cell type, or
3. **remove** it (`doublet`, `low quality`), only with clear evidence.

### 5.3 Name the clusters

1. Open `../tables/s2_cluster_annotation_TEMPLATE.csv` (one row per cluster; the `cells` column shows the cluster size).
2. Fill in `cell_type` for every cluster, using the dot plot and the top-10 marker table.
3. Save it as `../metadata/cluster_annotation.csv`.
4. Run the rest of Part 5.3: it adds `cell_type` to every cell and draws `../figures/s2_umap_cell_types.png`.

**Question 8.** Pick one cluster you could not name easily. Which evidence did you check, what is your best guess, and which of the three decisions did you choose?

<details>
<summary>Answer</summary>

Answers vary; a careful name with evidence is a good answer. In our analysis three clusters were unclear:

- **Cluster 9:** keratinocyte genes with some SOX9 and GJB6 (hair follicle), but also ABCA12 and CERS3 (upper layers). Best guess: `Follicular KC?`.
- **Cluster 18:** weaker KRT5/KRT14 than the other basal clusters; top genes MT1X and ribosomal genes, which are high in most other cells too. Its cells have far fewer genes (median about 870) than the other basal keratinocytes (about 3,000). Best guess: `Low-quality KC?`; removing it is defensible.
- **Cluster 25** (194 cells): fibroblast genes plus interferon genes (IFIT1, IFIT3), and some keratinocyte genes. Its cells have about twice the genes and UMIs of the other fibroblasts (median about 4,800 genes and 19,000 UMIs vs 3,000–3,700 genes and 7,000–10,600 UMIs). That fits fibroblast–keratinocyte **doublets** better than a real interferon-high state. Best guess: `doublet?` (our annotation kept the careful name `Fibroblast (IFN-high?)`).

Compare with **cluster 14** (KRT6, KRT16, S100A8/9): 64% of its cells are from lesional skin, while only 23.5% of all cells are lesional. That is a disease-related keratinocyte state: an unusual cluster that is real biology, not an error. No cluster in our analysis came mostly from one sample (at most 38%).

Label clusters honestly ("doublet?", "low quality?") instead of forcing a name, and write the reason in your report.

</details>

**Question 9.** The paper found 10 major cell types. Compare your UMAP with theirs (Billi et al. 2022, Figure 1). Which cell types do you find, and which are the biggest?

<details>
<summary>Answer</summary>

In our analysis we could name these types: keratinocytes (basal, spinous, granular, cycling, activated, follicular?), fibroblasts, endothelial cells, lymphatic endothelial cells, pericytes, smooth muscle cells, T cells, myeloid cells, mast cells, melanocytes, Schwann cells, eccrine gland cells, and red blood cells (contamination). B / plasma cells did not form their own cluster. The biggest groups in our analysis (60,024 cells): keratinocytes about 28,400 (all keratinocyte groups together; spinous 13,897, basal 7,431), fibroblasts about 10,700, T cells 7,433, endothelial cells 3,506, pericytes 2,577, melanocytes 2,139, myeloid cells 1,796. In the paper, keratinocytes were also the largest group (about 25,000 cells), then fibroblasts (about 8,600). Our numbers differ a little because our Cell Ranger version counts intronic reads and our QC choices differ.

</details>

**Checkpoint 5.** You have `s2_umap_cell_types.png`, your `cluster_annotation.csv`, and `../results/s2_annotated.rds`.

---

## Part 6: What You Share When You Publish

When you publish single-cell data, GEO and journals ask for the raw reads (FASTQ) and the **processed data**. For processed data, share the **raw counts** (UMI counts, before normalization), not only normalized values: normalized values can always be made again from raw counts, but not the other way round, and other people may want to normalize differently.

| What | Before or after your QC? | Share? | In this course |
|---|---|---|---|
| FASTQ files | before everything | yes (SRA) | already in SRA |
| Per-sample count matrices from Cell Ranger (`filtered_feature_bc_matrix`) | after Cell Ranger's cell calling, **before** your QC filter | yes, the usual "processed data" | `$DATA/cellranger_full/<sample>/outs/` (these are in GEO for this study) |
| A table of every cell you kept: sample, condition, QC numbers, cluster, cell type, UMAP coordinates | **after** your QC | yes: it lets others repeat your analysis exactly | `../tables/s2_cell_metadata.csv` |
| Raw count matrix of only the cells you kept | after your QC | often (or the full object, e.g. `.rds`) | Part 6.2, optional |
| Normalized or Harmony-corrected values | after | optional; can be remade from raw counts | not exported |

Run Part 6.1: it writes `../tables/s2_cell_metadata.csv` (small). Part 6.2 writes the raw counts of the analysed cells in the same 3-file format as Cell Ranger (`matrix.mtx.gz`, `features.tsv.gz`, `barcodes.tsv.gz`). It can be about 1 GB, and the course storage is small, so it only runs if you set `EXPORT_MATRIX <- TRUE`; you do not need it for this course.

**Question 10.** Why share the per-sample matrices from **before** your QC filter, together with the list of cells you kept, instead of only the filtered data?

<details>
<summary>Answer</summary>

Others can then see what you removed and why, try their own QC thresholds, and still repeat your exact analysis with your list of kept cells. If you share only filtered data, the removed cells are gone and nobody can check your QC decisions.

</details>

### Running it as a job instead

As in Session 1, you can run the whole script as a job with `sbatch s2_01_cells_to_cell_types_job.sh`, but only **after** you filled in `cluster_annotation.csv` (the script needs it in Part 5). Today, run it in RStudio: you need to look at the plots before you can name the clusters.

---

## Takeaways

**Three things to carry forward:**

1. Remove samples and cells for a clear, written reason; never silently.
2. Harmony corrects the low-dimensional picture (PCA), not the counts: use it for clusters and UMAP, use raw counts for differential expression.
3. A cluster is a group of similar cells; a cell type is a name you give it from marker genes, and you must be able to justify it.

## Homework (before Session 3)

- Finish Parts 1–6: save `../results/s2_annotated.rds` and `../tables/s2_cell_metadata.csv`.
- In your progress report: your sample rule (`MIN_CELLS`), the samples it removed and why; your cell QC thresholds; number of cells before and after; number of PCs; resolution; your cluster → cell type table with the marker genes that support each name.
- Bonus: try resolution 0.3 and 1.0. How do the clusters change? Does your cell-type annotation change?
