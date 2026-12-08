# scRNA-seq: From Reads To Counts

Applied Bioinformatics - Tufts University Department of Biology

> Today you turn raw 10x Genomics reads from human skin into a table of genes × cells. The skin comes from people with cutaneous lupus and from healthy people.

> **Read Part 1 first and submit Cell Ranger early.** It runs for about 15 minutes while you do Parts 2 and 3.

### What you do today, and why

1. **Look at the raw reads** (Part 1) to see how a 10x read pair records which cell and which molecule it came from.
2. **Run Cell Ranger** (Part 1) on a small part of one sample: it turns reads into a count table of genes × cells.
3. **Read a Cell Ranger report** (Part 2) for the full sample, to judge whether a sample is good.
4. **Load all 28 samples into R** (Part 3) and look at quality numbers per cell and per sample.

Every single-cell RNA-seq analysis starts like this. If a sample has few cells, damaged cells or too little sequencing, every later result (clusters, cell types, differential expression) is affected. Checking the counts and the quality first is how you know the later results can be trusted.

---

## Before You Start

### Get a compute node

Do not work on a login node: it is shared by everyone and is not for analysis. Today you need a **terminal** (Parts 1, 2, 4) and **R** (Part 3).

**For the terminal, choose one:**

- **VS Code in OnDemand:** <https://ondemand-prod.pax.tufts.edu/> > **Interactive Apps** > **VS Code**; ask for **4 cores, 16 GB memory, 3 hours**, partition `batch`; **Launch**, then **Connect to VS Code**, then **Terminal > New Terminal**.
- **Interactive terminal (srun)**, from a terminal on the login node:

```bash
srun --partition=batch --nodes=1 --ntasks=1 --cpus-per-task=4 \
  --mem=16G --time=03:00:00 --pty bash
```

Check where you are:

```bash
hostname                      # must NOT say login-p0x
```

**For R (Part 3):** start the **RStudio** app in OnDemand (**Interactive Apps** > **RStudio**) with **R version 4.6.2, 4 cores, 16 GB memory, 3 hours**. In Part 3, R loads about 70,000 cells from 28 samples (about 8 GB of memory). You can start RStudio now so it is ready when you reach Part 3. (Part 3 explains another way to run R.) We use **R 4.6.2** with **Seurat 5.5.0** (in the RStudio app, choose R version 4.6.2; in a terminal or a job, use `module load r/4.6.2`).

Your Cell Ranger run in Part 1 is a separate job (`sbatch`) with its own cores and memory, so it does not use these sessions.

### Set the paths

```bash
export COURSE=/cluster/tufts/c27sp1bio0196
export MYWORK=$COURSE/$USER
export SHARED=$COURSE/shared/wk8_9_scrnaseq
export DATA=/cluster/tufts/workshop/applied_bi/data/wk8_9_scrnaseq
export REF=/cluster/tufts/workshop/applied_bi/reference/cellranger/refdata-gex-GRCh38-2024-A
export PROJ=$MYWORK/wk8_9_scrnaseq
```

What these lines do: `export NAME=path` saves a long path under a short name. After this, `$DATA` means `/cluster/tufts/workshop/applied_bi/data/wk8_9_scrnaseq`, so you type less and make fewer typing mistakes, and everyone in class uses exactly the same paths.

| Name | Where | What is there | You can |
|---|---|---|---|
| `COURSE` | course storage | the course folder | — |
| `MYWORK` | `$COURSE/<your_utln>` | your own folder | read and write |
| `SHARED` | course storage | the module template (scripts, sample sheet) | read, copy once |
| `DATA` | workshop storage | the large files: full FASTQs of 3 samples (`raw_fastq/`), the 10-million-read subsample (`student_fastq/`), Cell Ranger results of all 28 samples (`cellranger_full/`) | read only |
| `REF` | workshop storage | the Cell Ranger human reference | read only |
| `PROJ` | `$MYWORK/wk8_9_scrnaseq` | your copy of the module folder; all your work for Weeks 8–9 | read and write |

The names last only in this terminal. If you open a new terminal or a new session, run the `export` lines again.

### Copy the module folder (first time only)

```bash
cp -r $SHARED/student_template $PROJ
cd $PROJ/scripts
ls ..
```

Your folder `$PROJ` has `scripts/`, `logs/`, `results/`, `figures/`, `tables/`, `metadata/` and `genesets/`. The scripts for today are already written; you read them, run them and look at the results. This folder becomes your GitHub repository for this module.

**The large data are already on the cluster.** The FASTQ files, the Cell Ranger reference and the Cell Ranger results are in shared folders (`$DATA`, `$REF`). One sample is tens of GB, so do not download or copy them; your scripts read them from these paths.

---

## The Study

We use the data of Billi et al. 2022, *Sci Transl Med* ([paper](https://doi.org/10.1126/scitranslmed.abn2263), GEO [GSE186476](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE186476)).

| Group | People | Samples |
|---|---|---|
| Healthy skin | 14 healthy people | 14 |
| Lupus, lesional skin (the rash) | 7 patients | 7 |
| Lupus, non-lesional skin (normal-looking skin, buttock) | the same 7 patients | 7 |

Each sample is one 10x Chromium 3′ v3 library, sequenced on an Illumina NovaSeq (150 bp paired-end).

**What is a 10x Chromium 3′ v3 library?** The Chromium instrument puts single cells into tiny oil droplets, each with one gel bead. Every bead carries millions of short DNA primers with the same **cell barcode** (unique to that bead), a random **UMI** for each molecule, and a poly(dT) tail that catches the poly(A) end of mRNA. Inside the droplet, the RNA of one cell is copied into cDNA that carries the cell's barcode, so after all droplets are pooled and sequenced, each read can be traced back to its cell. "3′" means the reads come from the 3′ end of each mRNA, and "v3" is the version of the chemistry. Details: [10x Chromium Single Cell 3′ v3 User Guide (CG000183)](https://assets.ctfassets.net/an68im79xiti/4tjk4KvXzTWgTs8f3tvUjq/2259891d68c53693e753e1b45e42de2d/CG000183_ChromiumSingleCell3__v3_UG_Rev_C.pdf).

```bash
column -s, -t ../metadata/samples.csv | head
```

**Question 1.** Why is "lesional vs non-lesional skin from the same patient" a stronger comparison than "lupus skin vs healthy skin"?

<details>
<summary>Answer</summary>

Lesional and non-lesional skin come from the same person, so age, sex, genetics and treatment are the same in both. The difference between them is mostly the disease in the skin. Lupus and healthy samples come from different people (and here also from different body sites), so many other things differ too.

</details>

---

## Part 1: Look At 10x Reads, Then Submit Cell Ranger

### 1.1 Two Reads, Two Jobs

In 10x 3′ v3 data each DNA fragment gives two reads:

| Read | Length here | Contains |
|---|---|---|
| R1 | 150 bp | **cell barcode** (bases 1–16) + **UMI** (bases 17–28), then the poly(dT) tail and a bit of the mRNA end (bases 29–150, ignored) |
| R2 | 150 bp | the **cDNA**: the part of the RNA that tells us the gene |

Why is R1 150 bp if only 28 bases matter? 10x recommends sequencing R1 for only 28 cycles. This lab sequenced both reads for 150 cycles. After base 28, R1 reads into the poly(dT) part of the bead primer (a long run of T) and then into the very end of the mRNA. These bases carry no cell or molecule information and are low quality after the T run, so Cell Ranger uses only bases 1–28 of R1 and ignores the rest.

```bash
bash s1_01_look_at_reads.sh
```

The script shows the size of the full FASTQ files for the 3 samples we kept (one healthy, one lesional, one non-lesional: `$DATA/raw_fastq/Healthy_D02`, `Lupus-Les_D6`, `Lupus-NonLes_D6`), then for today's subsample: `seqkit stats`, the first read of R1 and R2, and R1 cut into barcode | UMI | rest.

**Question 2.** Which read tells you which cell a molecule came from, and which read tells you the gene?

<details>
<summary>Answer</summary>

R1: its first 16 bases are the cell barcode (the same for all molecules from one cell). R2 is mapped to the genome to find the gene.

</details>

**Question 3.** Two reads in one cell have the same barcode, the same UMI and map to the same gene. How many RNA molecules do they count as, and why?

<details>
<summary>Answer</summary>

One. The UMI is a random tag added to each RNA molecule before PCR. Reads with the same barcode, UMI and gene are PCR copies of one molecule, so Cell Ranger counts them once.

</details>

### 1.2 The File Names Cell Ranger Expects

Cell Ranger finds a sample's FASTQ files by their names. Each name has fixed parts, separated by `_`:

```text
Lupus-NonLes_D6_S1_L001_R1_001.fastq.gz
```

| Part | In this file | Meaning |
|---|---|---|
| sample name | `Lupus-NonLes_D6` | the name you choose for the sample |
| `S1` | sample number | from the sequencer's sample sheet |
| `L001` | lane 1 | which lane of the flow cell |
| `R1` / `R2` | read 1 / read 2 | barcode + UMI / cDNA |
| `001` | file part | always `001` here |

In the Cell Ranger command:

- `--fastqs=<folder>` says **where** the files are.
- `--sample=Lupus-NonLes_D6` says **which** files to use: all files in that folder whose name **starts with** `Lupus-NonLes_D6_`. Here that is the R1 and the R2 file of this sample.

**Do the names have to follow this pattern?** For Cell Ranger, yes. It looks for files named `<sample>_S<number>_L<lane>_R1_001.fastq.gz` (and `R2`). Names like `sample1_R1.fq` / `sample1_R2.fq` or `sample1_1.fq` / `sample1_2.fq` do **not** work: Cell Ranger stops with an error that it found no FASTQ files. The pattern comes from Illumina's software, which writes files this way, so data straight from a sequencing core usually has the right names.

Data downloaded from SRA has other names (for example `SRR16553237_1.fastq`), so you rename the files to the pattern first; the instructor did that for you. If you do not want to rename or copy large files, a link with the right name also works (`ln -s SRR16553237_1.fastq.gz Lupus-NonLes_D6_S1_L001_R1_001.fastq.gz`). Other single-cell tools (for example STARsolo or alevin-fry) accept any file names, because you give them the R1 and R2 files directly.

> **The reference.** It is already downloaded for you in a shared folder. Cell Ranger needs two things to know which gene a read comes from: the genome sequence, and a map of where the genes are on the genome. 10x Genomics makes this package for human and shares it for free. We use `refdata-gex-GRCh38-2024-A`: the human genome GRCh38 with GENCODE v44 genes. 10x kept protein-coding genes, long non-coding RNAs, and immune receptor genes, and removed most pseudogenes, because pseudogenes look almost the same as real genes and make reads hard to place. Everyone uses the same folder (`$REF`); you only give its path to Cell Ranger with `--transcriptome`.

**Question 4.** Why must all 28 samples be counted with the same reference?

<details>
<summary>Answer</summary>

The reference decides which genes exist and which reads count for each gene. With different references, a gene could have a different name, ID or length in each sample, and differences between samples could come from the reference, not from biology.

</details>

### 1.3 Read The Script, Then Submit Cell Ranger On 10 Million Read Pairs

We use **Lupus-NonLes_D6** (non-lesional skin of patient 6). The full sample has 39 million read pairs. **In class we use only the first 10 million, to save time**: the run finishes in about 15 minutes instead of several hours. You will run Cell Ranger on the **full** sample in the homework.

**Read the script first (5 minutes).**

```bash
cat s1_02_cellranger_subsample.sh
```

Read it line by line. Then be ready to explain to your neighbour (or to the class):

- What do the `#SBATCH` lines ask for (cores, memory, time), and where do the log files go?
- Which paths are **shared** (read only) and which are **your own**?
- What does each Cell Ranger option do (`--id`, `--transcriptome`, `--fastqs`, `--sample`, `--create-bam`)?
- What do the lines after `cellranger count` do, and why delete `SC_RNA_COUNTER_CS`?

Write down any line you do not understand; we go through these together before you submit.

**Submit:**

```bash
sbatch s1_02_cellranger_subsample.sh
squeue -u $USER
```

**Checkpoint 1.** Your Cell Ranger job is running (`squeue` shows `R`).

---

## Part 2: Read A Full-Depth web_summary

While your job runs, look at the result of the **full** sample (all 39 million read pairs), made by the instructor:

```text
$DATA/cellranger_full/Lupus-NonLes_D6/outs/web_summary.html
```

OnDemand cannot show this report correctly, so **download it and open it in your web browser**:

1. In OnDemand, open **Files**, click **Go To…**, and paste `/cluster/tufts/workshop/applied_bi/data/wk8_9_scrnaseq/cellranger_full/Lupus-NonLes_D6/outs`.
2. Select `web_summary.html` and click **Download**.
3. Open the downloaded file on your computer with a web browser (Chrome, Firefox, Safari). It is one file and works offline.

Write down: estimated number of cells, mean reads per cell, median genes per cell, median UMI counts per cell, fraction of reads in cells, sequencing saturation. Look at the top of the report too: Cell Ranger shows warnings there if something looks wrong.

<details>
<summary>Check your numbers</summary>

| Metric | Lupus-NonLes_D6, full run |
|---|---|
| Number of reads (read pairs) | 39,205,904 |
| Estimated number of cells | 1,276 |
| Mean reads per cell | 30,726 |
| Median UMI counts per cell | 7,611 |
| Median genes per cell | 2,794 |
| Total genes detected | 27,537 |
| Fraction reads in cells | 85.1% |
| Sequencing saturation | 48.6% |
| Valid barcodes | 97.5% |
| Reads mapped confidently to genome | 89.4% |
| … to exonic / intronic / intergenic regions | 48.3% / 28.2% / 12.9% |
| Reads mapped confidently to transcriptome | 67.7% |
| Chemistry (detected) | Single Cell 3′ v3 |
| Include introns | True |
| Warnings | none |

Cell Ranger 9.0.0, reference GRCh38-2024-A.

</details>

**Where the reads go.** About 89% of reads map confidently to the genome. Reads in **exons** (48%) and, because "Include introns" is on, reads in **introns** (28%) of a gene on the correct strand are counted for that gene. Reads in **intergenic** regions (13%, between genes) are not counted. In total about two thirds of all reads (68%, "mapped confidently to transcriptome") become UMI counts. Without introns, much less would be counted: introns hold more than a quarter of the reads here.

**Question 5.** Look at the barcode rank plot. What is on the left part of the curve, and what is on the right part?

<details>
<summary>Answer</summary>

Each point is a barcode, sorted by number of UMIs. On the left are barcodes with many UMIs: droplets with a cell. After the steep drop are barcodes with few UMIs: empty droplets that caught only free-floating RNA ("ambient RNA"). Cell Ranger calls the barcodes before the drop as cells.

</details>

**Question 6.** Sequencing saturation is 48.6%. What does that mean, and would more sequencing find many new molecules?

<details>
<summary>Answer</summary>

Sequencing saturation is the fraction of reads that came from a molecule (barcode + UMI + gene) that was already seen, that is, PCR copies. Here about half of the reads (49%) were copies and the other half found a new molecule. More sequencing would still find many new molecules, but fewer per extra read: doubling the reads would add less than double the UMIs. At very high saturation (90% or more), extra sequencing is mostly wasted.

</details>

**Question 7.** This sample has 1,276 cells and 30,726 reads per cell. The lesional skin of the same patient (Lupus-Les_D6) was sequenced to a similar total (47 million read pairs) but has only 336 cells and 139,848 reads per cell. Why are the reads per cell so different, and which sample is more useful for the analysis?

<details>
<summary>Answer</summary>

Mean reads per cell = all reads ÷ number of cells. Both libraries got a similar number of reads, but the lesional sample captured about four times fewer cells, so each of its cells got about four times more reads. Lupus-NonLes_D6 is closer to what 10x recommends (at least about 20,000 reads per cell) and gives more cells, so it adds more to cell types and proportions. The lesional sample's few cells are measured very deeply, but 336 cells may miss rare cell types. Skin is hard to dissociate into single cells, so cell numbers vary a lot between skin samples; in this study most have 700–7,900 cells.

</details>

---

## Part 3: Load All 28 Samples Into R

**Two ways to run R on the cluster:**

| | **RStudio app in OnDemand (recommended for beginners)** | **R job from the terminal (VS Code or srun)** |
|---|---|---|
| How | open the script in RStudio, run it line by line (Ctrl+Enter / Cmd+Enter) | `sbatch` a job that runs `Rscript s1_03_load_and_qc.R` |
| You see | each result, table and plot right after each line | nothing until the job ends; only the log file |
| Errors | you see the line that failed and can fix it and rerun that line | the job stops; you read the log, fix, and run everything again |
| Good for | learning, checking, debugging | long scripts that already work |

Use RStudio today. Running R as a job is useful later, once your script works and takes a long time.

**Why two files: an R script and a "submit" script?** The R script (`s1_03_load_and_qc.R`) says *what to analyse*. But on the cluster, heavy work must run on a compute node, and you get one for a job that runs on its own by giving SLURM a job script (`sbatch`). The submit script (`s1_03_load_and_qc_job.sh`) says *how to run it*:

- **which resources to reserve:** the `#SBATCH` lines ask for cores, memory and time; without them you get the small default, which is too little for 70,000 cells;
- **where messages go:** `--output` and `--error` save what R prints, so you can read it after the job ends;
- **which software to load:** `module load r/4.6.2` makes sure R is available in the job, so it works the same no matter what was loaded in your terminal;
- **what to run:** `Rscript s1_03_load_and_qc.R`.

`sbatch` is made for shell scripts like this one; the usual way to run R in a job is a small shell script that calls `Rscript`. Keeping the two apart also means the same R script works in both ways: line by line in RStudio, or as a job. This is the same pattern as the Cell Ranger script: SLURM lines on top, then the command.

How to run it as a job (from a terminal, in your scripts folder):

```bash
cat s1_03_load_and_qc_job.sh          # loads R (module load r/4.6.2) and runs: Rscript s1_03_load_and_qc.R
sbatch s1_03_load_and_qc_job.sh
squeue -u $USER
# when the job is finished:
cat ../logs/s1_qc_R_<jobid>.out       # what R printed
cat ../logs/s1_qc_R_<jobid>.err       # errors and warnings
ls ../figures ../tables ../results
```

`Rscript` runs the whole R script from top to bottom without RStudio. The job must be submitted from the `scripts` folder, because the R script finds its files with paths like `../metadata`.

Open RStudio (OnDemand), set the working directory to your scripts folder, and open `s1_03_load_and_qc.R`.

**Read the script first (5 minutes),** as you did for the Cell Ranger script. Be ready to explain:

- Where does the script read the data from, and where does it write its outputs?
- What happens inside the `for` loop for each sample?
- Why do we add `sample`, `condition` and `patient` to every cell?
- What does `merge(..., add.cell.ids = ...)` do, and why are cell IDs needed?

Write down any line you do not understand; we go through these together. Then run the script **step by step** (one section at a time) and look at each result.

```r
setwd("/cluster/tufts/c27sp1bio0196/<your_utln>/wk8_9_scrnaseq/scripts")
```

The script reads each sample's `filtered_feature_bc_matrix` from the shared folder, adds the sample, condition and patient to every cell, merges all samples, and calculates three QC numbers per cell:

| QC number | Meaning | Problem if |
|---|---|---|
| `nCount_RNA` | UMIs (molecules) in the cell | very low: empty or broken cell; very high: maybe two cells (doublet) |
| `nFeature_RNA` | genes detected | very low: poor cell |
| `percent.mt` | % of UMIs from mitochondrial genes | high: damaged or dying cell |

Outputs: `../figures/s1_qc_violin.png`, `../tables/s1_cells_per_sample.csv`, `../results/s1_merged_raw.rds`.

**Question 8.** Healthy_D13 has only 111 cells, while most samples have 1,000–4,000. Download its report (`$DATA/cellranger_full/Healthy_D13/outs/web_summary.html`) and compare it with Lupus-NonLes_D6. What went wrong with this sample, and should we use it?

<details>
<summary>Answer</summary>

| Metric | Healthy_D13 | Lupus-NonLes_D6 |
|---|---|---|
| Read pairs | 183,534,093 | 39,205,904 |
| Estimated cells | 111 | 1,276 |
| Mean reads per cell | 1,653,460 | 30,726 |
| Median UMI counts per cell | 2,595 | 7,611 |
| Median genes per cell | 1,204 | 2,794 |
| Sequencing saturation | 98.4% | 48.6% |
| Reads mapped confidently to transcriptome | 55.2% | 67.7% |

The library was sequenced very deeply (184 million read pairs, the most of all samples), but it contained very few cells and very few different RNA molecules. Saturation is 98.4%: almost every read is a copy of a molecule already seen, so more sequencing would not help. Even with 1.6 million reads per cell, the median cell has only 2,595 UMIs and 1,204 genes, fewer than in Lupus-NonLes_D6 with 50 times fewer reads per cell. In the barcode rank plot there is no clear group of many high-UMI barcodes: only about 60 barcodes have more than 2,000 UMIs.

The problem happened before sequencing: few cells were captured (for example poor dissociation of the skin, few or many dead cells loaded) and/or little RNA per cell. Cell Ranger shows no warning, so you must look at the numbers yourself. A sample like this adds very few cells and can distort per-sample results (for example, proportions computed from 111 cells are not reliable). It is reasonable to flag it and decide in QC whether to keep or remove it, and to report that decision.

</details>

**Checkpoint 3.** You have `s1_qc_violin.png` and `s1_merged_raw.rds`.

---

## Part 4: Your Run vs The Full-Depth Run

When your job is finished:

```bash
cat ../logs/cellranger_<jobid>.out | tail -5
cat ../results/cellranger_subsample/Lupus-NonLes_D6/outs/metrics_summary.csv
```

Compare with the full run in Part 2.

| | 10 M read pairs (you) | 39 M read pairs (full) |
|---|---|---|
| Estimated cells | 1,177 | 1,276 |
| Mean reads per cell | 8,496 | 30,726 |
| Median UMI counts per cell | 3,156 | 7,611 |
| Median genes per cell | 1,616 | 2,794 |
| Sequencing saturation | 20.3% | 48.6% |
| Fraction reads in cells | 84.4% | 85.1% |
| Total genes detected | 24,723 | 27,537 |

(Your numbers should be the same or very close: everyone ran the same reads.)

**Question 9.** Which numbers changed most with less sequencing, and which changed little? Why?

<details>
<summary>Answer</summary>

With about a quarter of the reads (10 M instead of 39 M):

- **Changed little:** estimated cells (1,177 vs 1,276, −8%), fraction of reads in cells (84% vs 85%) and total genes detected (24,723 vs 27,537). The same droplets contain cells, so Cell Ranger finds almost the same cells; a few cells with little RNA fall below the cell-calling cut-off.
- **Changed a lot:** reads per cell (8,496 vs 30,726), median UMIs per cell (3,156 vs 7,611, −59%) and median genes per cell (1,616 vs 2,794, −42%). Fewer reads means fewer molecules are sampled from each cell, so lowly expressed genes are missed.
- **Saturation** dropped from 48.6% to 20.3%: with fewer reads, most reads still find a new molecule.

UMIs went down less than reads (−59% vs −74%), because at higher depth more reads are copies. Sequencing depth mostly changes how well each cell is measured, not how many cells there are.

</details>

> **Why we did not all run the full data.** One sample of this study is 40–160 GB as uncompressed FASTQ; all 28 samples are about 0.9 TB even when compressed. The instructor counted every sample once with Cell Ranger, and the whole class uses those results. Keep large data compressed, do not copy it, and delete what you can download again.

---

## Takeaways

**Three things to carry forward:**

1. R1 tells you the cell (barcode) and the molecule (UMI); R2 tells you the gene.
2. Cell Ranger turns reads into a genes × cells count table; the reference decides which genes exist.
3. Check QC per sample before analysis: cells, genes per cell, and mitochondrial %.

## Homework (before Session 2)

- **Run Cell Ranger on one full sample.** Full FASTQs are kept for 3 samples in `$DATA/raw_fastq/`. Choose one and write its name in `SAMPLE=` in the script:

  | Sample | Condition | Read pairs | Note |
  |---|---|---|---|
  | `Lupus-NonLes_D6` | non-lesional | 39 million | same sample as in class; shortest run |
  | `Lupus-Les_D6` | lesional | 47 million | same patient as Lupus-NonLes_D6; only 336 cells |
  | `Healthy_D02` | healthy | 118 million | longest run |


```bash
cat s1_04_cellranger_full.sh      # read it: what is different from s1_02?
sbatch s1_04_cellranger_full.sh
```

  It takes several hours, so submit it early. **Always start early and plan ahead:** if the whole class submits large jobs at the same time, jobs wait in the queue, and cores, memory and cluster availability (for example maintenance) may limit when your job runs. A job submitted the night before the deadline may not finish in time. When it is done, compare your `metrics_summary.csv` with the instructor's full run of the same sample (`$DATA/cellranger_full/<sample>/outs/`): do your numbers match? If you chose Lupus-NonLes_D6, also compare with your 10-million-read run from class.

- Finish Part 3 and look at `s1_qc_violin.png` for all 28 samples.
- Choose QC thresholds (minimum genes, minimum UMIs, maximum `percent.mt`) and explain your choice. The paper used: at least 500 UMIs, at least 100 genes, at most 10% mitochondrial. Note: our Cell Ranger also counts intronic reads, so our numbers per cell are higher than in the paper.
- Write the paths of your figures in your progress report.
