# ChIP-seq: From Reads To Peaks

Applied Bioinformatics - Tufts University Department of Biology

> Today you find where the androgen receptor (AR) binds DNA in prostate cancer cells, before and after the cells became resistant to the drug enzalutamide. You use a ready-made pipeline, nf-core/chipseq, and spend most of the time judging and reading its results.

> **Do Parts 1–3 first and submit the pipeline early.** It runs while you do Parts 4 and 5 (run time: _[to be added]_).

### What you do today, and why

1. **Look at the study design** (Part 1): which proteins were pulled down, which controls exist.
2. **Write a samplesheet** (Part 2): the table that tells the pipeline which file is which sample, and which control belongs to which sample.
3. **Learn what nf-core/chipseq does, and run it** (Part 3) on a small part of 8 libraries.
4. **Judge the quality** of the full-depth run (Part 4): can we trust each sample?
5. **Look at peaks and signal in IGV** (Part 5) at genes from the RNA-seq module.
6. **Compare your small run with the full run** (Part 6).

In the RNA-seq module you saw that classic AR target genes (such as *KLK3*/PSA) go **down** in the resistant cells, while other genes (*ID1*, *ID3*, *PFN2*) go **up**. AR is a transcription factor: it switches genes on by binding DNA near them. ChIP-seq shows **where** AR binds. Today's question: does AR bind at different places in the resistant cells?

In this module you do not run each tool yourself. You use a **pipeline**: a tested chain of tools that runs in the right order with good default settings. Your job is to give it the right input, choose the few settings that matter, and check the results critically.

---

## Before You Start

### Get a compute node

Do not work on a login node. Today you need a **terminal** only.

- **VS Code in OnDemand:** <https://ondemand-prod.pax.tufts.edu/> > **Interactive Apps** > **VS Code**; ask for **2 cores, 8 GB memory, 3 hours**, partition `batch`; **Launch**, then **Connect to VS Code**, then **Terminal > New Terminal**.
- **Interactive terminal (srun)**, from a terminal on the login node:

```bash
srun --partition=batch --nodes=1 --ntasks=1 --cpus-per-task=2 \
  --mem=8G --time=03:00:00 --pty bash
```

```bash
hostname                      # must NOT say login-p0x
```

Your pipeline run in Part 3 is a separate job (`sbatch`) with its own 8 cores and 32 GB, so this session can stay small.

### Set the paths

```bash
export COURSE=/cluster/tufts/c27sp1bio0196
export MYWORK=$COURSE/$USER
export SHARED=$COURSE/shared/wk7_8_chipseq
export DATA=/cluster/tufts/workshop/applied_bi/data/wk7_8_chipseq
export REF=/cluster/tufts/biocontainers/datasets/references/gencodes/human
export GR=/cluster/tufts/biocontainers/datasets/genome_resources/human/GRCh38
export PROJ=$MYWORK/wk7_8_chipseq
```

| Name | Where | What is there | You can |
|---|---|---|---|
| `MYWORK` | `$COURSE/<your_utln>` | your own folder | read and write |
| `SHARED` | course storage | the module template (scripts, samplesheets, settings) | read, copy once |
| `DATA` | workshop storage | small FASTQs for today (`student_fastq/`), full FASTQs (`raw_fastq/`), the instructor's full results (`nfcore_full/`), files for IGV (`igv_files/`) | read only |
| `REF` | shared reference folder (all cluster users) | genome FASTA, GENCODE v49 genes | read only |
| `GR` | shared genome resources (all cluster users) | BWA index (`index/`), gene BED (`annotation/`), blacklist and CpG islands (`regions/`) | read only |
| `PROJ` | `$MYWORK/wk7_8_chipseq` | your copy of the module folder; all your work for both sessions | read and write |

The names last only in this terminal. In a new terminal, run the `export` lines again.

### Copy the module folder (first time only)

```bash
cp -r $SHARED/student_template $PROJ
cd $PROJ/scripts
ls ..
```

Your folder has `scripts/`, `config/`, `metadata/`, `logs/`, `results/`, `figures/`, `tables/` and `igv/`. This folder becomes your GitHub repository for this module. The FASTQ files, the reference and the full results stay in `$DATA`, `$REF` and `$GR`; do not copy them.

---

## The Study

He et al. 2021, *Nat Commun* ([paper](https://doi.org/10.1038/s41467-021-21860-7)), GEO [GSE136128](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136128). The same cells as the RNA-seq module: C4-2 prostate cancer cells, **CON** (control, DMSO) vs **ENZ** (resistant to enzalutamide after months of treatment).

| Antibody (what was pulled down) | What it is | Replicates per condition |
|---|---|---|
| AR | androgen receptor, a transcription factor (the main actor) | 3 |
| FOXA1 | a "pioneer" factor that opens DNA for AR at its classic sites | 3 |
| H3K27ac | a histone mark of **active** enhancers and promoters | 3 |
| CXXC5, TET2 | proteins that bind unmethylated CpG-rich DNA (bonus) | 2 |
| AR after knock-down of TET2 or CXXC5 (ENZ only) | does AR need them? (bonus) | 2 |
| IgG | **control**: an antibody that binds nothing in particular | 2 |

**How ChIP-seq works, in one line:** fix proteins to DNA → cut DNA into small pieces → pull down the pieces bound by one protein with an antibody → sequence them. Where many reads pile up, the protein was bound: a **peak**.

**Why IgG?** Some DNA comes down even without a real binding event (open chromatin, sticky or repeated regions, regions with many copies). The IgG pull-down shows this background. A peak is real only if the IP has many more reads there than the IgG.

---

## Part 1: Look At The Design And The Reads

```bash
bash s1_01_look_at_data.sh
```

The script shows the design table, counts libraries per antibody and condition, and shows the first read of R1 and R2.

**Question 1.** How many IP replicates and how many IgG replicates are there per condition for AR? Why is that a problem when we pair each IP with one control?

<details>
<summary>Answer</summary>

3 AR replicates but only 2 IgG replicates per condition. Every IP needs one control, so one IgG replicate has to be used twice. We pair AR rep 3 with IgG rep 1 (any choice is fine if you write it down and use the same rule for every antibody).

</details>

**Question 2.** How long are the reads? Are they single-end or paired-end?

<details>
<summary>Answer</summary>

51 bp, paired-end: two files per library (R1 and R2) with the same read names, one read from each end of the same DNA fragment.

</details>

**Checkpoint 1.** You know the antibodies, conditions and replicates, and that reads are 51 bp paired-end.

---

## Part 2: Write The Samplesheet

nf-core/chipseq reads one table, the **samplesheet**, to know what each FASTQ file is. Getting it right is the most important thing you do with a pipeline: the pipeline cannot know that you paired the wrong control.

Today's run has 8 libraries: AR and IgG, CON and ENZ, replicates 1 and 2 (3 million read pairs each, to make it fast).

### 2.1 The columns (nf-core/chipseq 2.1.0)

| Column | What to write | Example |
|---|---|---|
| `sample` | group name; the **same** for all replicates of one group | `AR_CON` |
| `fastq_1` | full path to R1 | `.../AR_CON_rep1_R1.fastq.gz` |
| `fastq_2` | full path to R2 (empty for single-end) | `.../AR_CON_rep1_R2.fastq.gz` |
| `replicate` | 1, 2, 3 … within the group | `1` |
| `antibody` | the protein; keeps peaks of different antibodies apart | `AR` |
| `control` | the `sample` name of the control | `IgG_CON` |
| `control_replicate` | which replicate of the control | `1` |

Rules:

- **One row = one pair of FASTQ files**, not one sample. If one library was sequenced on two lanes, it gets two rows with the same `sample` and `replicate`.
- **Control rows** (IgG) leave `antibody`, `control` and `control_replicate` empty.
- Names: letters, numbers, `_`, `-`, `.` only; no spaces.
- Each release of a pipeline can change the columns. Always read the usage page **for the release you run** ([2.1.0 usage](https://nf-co.re/chipseq/2.1.0/docs/usage/)).

### 2.2 Fill it in

```bash
cp ../metadata/samplesheet_class_to_fill.csv ../metadata/samplesheet_class_mine.csv
```

Open `metadata/samplesheet_class_mine.csv` in VS Code (or `nano`). Two rows are done for you (an IP row and a control row). Replace every `FILL_IN`. Then check:

```bash
bash s1_02_check_samplesheet.sh
```

The script counts `FILL_IN` cells left, checks every row has 7 columns, checks that the FASTQ paths exist, and compares your file with `samplesheet_class_given.csv`. Fix your file until it says **No differences**.

**Question 3.** What would happen if you wrote `IgG_ENZ` as the control of `AR_CON`?

<details>
<summary>Answer</summary>

The pipeline would run without any error: it cannot know that this is wrong. MACS3 would compare CON AR reads with ENZ background, so some peaks would be gained or lost because of the control, not because of AR. Mistakes in the samplesheet give wrong results quietly; this is why you check it by eye.

</details>

**Checkpoint 2.** `s1_02_check_samplesheet.sh` says "No differences". (If you run out of time, use the given file: the run script uses it by default.)

---

## Part 3: What nf-core/chipseq Does, Then Submit It

### 3.1 The steps

| Step | Tool (inside the pipeline) | What it does | Output you will look at |
|---|---|---|---|
| 1. Read QC | FastQC | base quality, adapters | MultiQC |
| 2. Trimming | Trim Galore | remove adapters and low-quality ends | MultiQC |
| 3. Alignment | BWA-MEM | place each read pair on GRCh38 | % aligned (MultiQC) |
| 4. Merge + mark duplicates | Picard | merge lanes of one library; mark PCR copies | % duplicates |
| 5. Filter | SAMtools, BAMTools | **remove** duplicates, reads mapping to many places, reads in blacklist regions, badly paired reads | final BAM (`*.mLb.clN.sorted.bam`) |
| 6. Signal track | BEDTools, bedGraphToBigWig | reads per position, scaled to 1 million reads (`mLb` = merged library, `clN` = after filtering) | `bigwig/*.mLb.clN.bigWig` (IGV) |
| 7. ChIP QC | deepTools, phantompeakqualtools, Preseq | is the IP enriched? is the library complex enough? | fingerprint, NSC/RSC, MultiQC |
| 8. Peak calling | MACS3, IP vs its control | places where IP ≫ IgG | `macs3/narrow_peak/*_peaks.narrowPeak`, FRiP |
| 9. Annotation | HOMER | nearest gene, promoter or distal | `*.annotatePeaks.txt` |
| 10. Consensus peaks | BEDTools, featureCounts, DESeq2 | merge peaks of all samples of one antibody; count reads in them; sample PCA | `consensus/AR/` (used in Session 2) |
| 11. Report | MultiQC, IGV session | one HTML report with everything | `multiqc/narrow_peak/multiqc_report.html` |

Pipeline overview and outputs: [nf-core/chipseq 2.1.0](https://nf-co.re/chipseq/2.1.0), [output docs](https://nf-co.re/chipseq/2.1.0/docs/output/).

### 3.2 What matters when you run a pipeline

A pipeline makes running easy, but **you** are still responsible for the analysis. These are the things to decide and check every time:

| What | Why it matters | Today |
|---|---|---|
| **Release** (`-r`) | the steps and defaults change between releases; the same release = the same result | `-r 2.1.0` |
| **Samplesheet** | it is your experimental design; mistakes give quiet errors | Part 2 |
| **Reference** | genome FASTA, GTF, blacklist and index must be the **same genome build** with the **same chromosome names** | GRCh38, GENCODE v49, ENCODE hg38 blacklist, ready-made BWA index |
| **Peak type** | transcription factors give narrow peaks, broad histone marks give broad peaks; run them separately | `narrow_peak: true` for AR |
| **Genome size** | MACS3 uses it to estimate background | `macs_gsize` for 50 bp reads |
| **Defaults you accept** | e.g. duplicates and multi-mapping reads are removed; a consensus peak needs 1 replicate | write them in your methods |
| **Where it runs** (profile, config) | containers, cores, memory | `-profile singularity` + `local.config` |
| **Logs and `-resume`** | if a step fails, fix it and resubmit: finished steps are reused | `logs/`, `results/.nextflow.log` |
| **Record of the run** | for your methods section and your repository | `pipeline_info/params.json`, `software_versions.yml` |

### 3.3 Read the settings and the script (5 minutes)

```bash
cat ../config/params_class.yaml
cat ../config/local.config
cat s1_03_run_nfcore_chipseq.sh
```

- `params_class.yaml`: settings that are the same for everyone (reference files, peak type, limits). It also skips two slow QC steps (`skip_plot_profile`, `skip_preseq`) to save time in class; you see their plots in the instructor's full run.
- `local.config`: run every step **inside this one job** (8 cores, 32 GB). The other way, `-profile tufts`, sends every step to the queue as its own job; it is better for large runs, but with the whole class it would fill the queue. Both ways are explained in the [nf-core guide](../../tutorials/nf-core-guide.md), section 3.
- In the script: **one dash** for Nextflow options (`-r`, `-profile`, `-c`, `-params-file`, `-resume`), **two dashes** for pipeline settings (`--input`, `--outdir`).

**Question 4.** Why do we give a ready-made BWA index (`bwa_index`) instead of letting the pipeline build it?

<details>
<summary>Answer</summary>

Building a BWA index for the human genome takes hours and a lot of memory. It is the same for everyone, so it is built once and shared. The pipeline builds it only if no index is given.

</details>

### 3.4 Submit

```bash
sbatch s1_03_run_nfcore_chipseq.sh
squeue -u $USER
tail -f ../logs/chipseq_class_*.err          # Ctrl+C to stop watching (the job keeps running)
```

Two log files: `.out` has the settings the pipeline used (the parameter summary); `.err` has the **progress**: each step and how many of its tasks are done, e.g. `[5b/dcb977] NFC…3_CALLPEAK (AR_CON_REP1) | 4 of 4 ✔`.

At the start you will see some `WARN:` lines. These are normal and do not stop the run:

| Warning | Why |
|---|---|
| `Nextflow 26.10.x is available` | a newer Nextflow exists; we keep the version we tested |
| `Multi-revision strategy … single-revision legacy strategy` | the pipeline (2024) is older than this Nextflow |
| `Access to undefined parameter monochromeLogs` | small issue in the pipeline's code |
| `The following invalid input values have been detected: --config_profile_contact…, --partition…` | settings from the Tufts cluster profile that this pipeline does not know; ignored |

**If it fails:** read the first `ERROR` in `../logs/chipseq_class_<jobid>.err`. The error message names the failed step and its `work/` folder; `.command.err` in that folder has the tool's own message. Fix the problem and run `sbatch` again: `-resume` skips the steps that already finished.

**Checkpoint 3.** Your job is running (`squeue` shows `R`) and the log shows steps starting.

---

## Part 4: Judge The Quality Of The Full Run

While your job runs, look at the instructor's run of **all** libraries at full depth (same pipeline, same settings, `-profile tufts`).

Download the MultiQC report and open it in your browser (OnDemand cannot show it): OnDemand **Files** > go to the path below > select the file > **Download**.

```text
/cluster/tufts/workshop/applied_bi/data/wk7_8_chipseq/nfcore_full/TF/multiqc/narrow_peak/multiqc_report.html
/cluster/tufts/workshop/applied_bi/data/wk7_8_chipseq/nfcore_full/histone/multiqc/broad_peak/multiqc_report.html
```

Also print the main numbers in the terminal:

```bash
bash s1_04_look_at_results.sh full
```

Fill in this table for the AR and IgG libraries (the numbers are in MultiQC's **General Statistics** table and in the sections named below):

| Library | Read pairs | % aligned | % duplicates | NSC | RSC | FRiP | Peaks |
|---|---|---|---|---|---|---|---|
| AR_CON_REP1 (example) | 14.6 M | 98.5 | 10.5 | 1.70 | 2.16 | 0.116 | 36,893 |
| AR_CON_REP2 | | | | | | | |
| … | | | | | | | |
| IgG_CON_REP1 | | | | | | | (no peaks: control) |

What the QC numbers mean:

| Metric | Section in MultiQC | Good sign |
|---|---|---|
| % duplicates | Picard | low; high = few unique DNA pieces (low complexity) |
| Fingerprint | deepTools: Fingerprint | IP curve bends away from the diagonal; IgG stays near it |
| NSC / RSC | phantompeakqualtools | NSC > 1.05, RSC > 0.8 (ENCODE guide). Read them together: a sample with almost no signal (NSC close to 1, e.g. IgG) can still get a large RSC |
| FRiP | MACS3: FRiP score | fraction of reads inside peaks; > 1% is acceptable for a TF (ENCODE), higher is better |
| Peak count | MACS3: peak count | similar between replicates |
| PCA of samples | DESeq2 PCA (consensus peaks) | replicates close together; CON and ENZ apart |

**Question 5.** Which antibody has the highest FRiP, and which the lowest? What does a low FRiP mean?

<details>
<summary>Answer</summary>

FOXA1 has the highest FRiP (about 0.18–0.24, 45,000–78,000 peaks). AR is next in CON (about 0.08–0.13), and lower in ENZ (0.03–0.05), with fewer peaks (12,000–20,000 vs 27,000–37,000). CXXC5 and TET2 in CON are the lowest (about 0.001–0.002, fewer than 200 peaks): almost no binding is found; in ENZ they have thousands of peaks.

A low FRiP means most reads are background, not in peaks: the pull-down was weak (antibody, few binding sites, or low depth). Peaks from such a sample are less reliable. A low FRiP can also be real biology: CXXC5 and TET2 bind much more in ENZ cells (the paper's point), so in CON there is little to find.

</details>

**Question 6.** In the fingerprint plot, how do the IgG curves differ from the AR curves? Why?

<details>
<summary>Answer</summary>

IgG reads are spread evenly over the genome, so its curve stays close to the diagonal. AR reads are concentrated in a small part of the genome (the peaks), so its curve stays low and then rises sharply at the end.

</details>

**Question 7.** Compare H3K27ac (histone report) with AR. Why does H3K27ac use broad peaks?

<details>
<summary>Answer</summary>

H3K27ac marks histones over whole active enhancers and promoters, often several kb wide. AR binds a short DNA motif, so its peaks are a few hundred bp. MACS3's broad mode joins nearby enriched regions into one wide peak.

In the reports: H3K27ac has a much higher FRiP (about 0.53–0.70, vs about 0.1 for AR in CON) and many more regions (62,000–106,000 per library; 143,509 consensus regions), because a large part of the genome near active genes carries this mark. Its NSC is also high (1.6–3.0).

</details>

**Question 7b.** Look at the AR rows of your table and at the **DESeq2 PCA** for AR (consensus peaks). Which AR library is different from its replicates? Name two numbers that show it.

<details>
<summary>Answer</summary>

AR_ENZ_REP1. It has about half the reads of the others (6.0 M read pairs vs 12–15 M), the highest duplicate rate of the AR libraries (14%), and on the PCA it sits far from AR_ENZ_REP2 and REP3. Its peaks are also different: about 47% are at promoters, compared with about 10% in every other AR library. A different replicate is not automatically "bad": it may have the strongest ENZ effect, or a technical problem. You report it, look at it in IGV, and test whether your conclusions change with and without it.

</details>

**Checkpoint 4.** Your QC table is filled in, and you can say which libraries you trust.

---

## Part 5: Look At AR Binding In IGV

A peak file is a list of coordinates; to understand it, look at the signal. Use **IGV desktop** on your laptop ([download IGV](https://igv.org/doc/desktop/#DownloadPage/), free).

### 5.1 Download the files

In OnDemand **Files**, go to:

```text
/cluster/tufts/workshop/applied_bi/data/wk7_8_chipseq/igv_files/
```

Download all files (about 1.2 GB in total) to one folder on your laptop.

| File | What it is |
|---|---|
| `*.mLb.clN.bigWig` | signal: reads per position, scaled to 1 million reads (so samples can be compared); replicate 2 of each group, plus `AR_ENZ_REP1` (the different replicate from Question 7b) |
| `*_peaks.narrowPeak` | AR peaks called by MACS3 for one sample |
| `AR.consensus_peaks.bed` | AR peaks merged across all AR samples (used in Session 2) |
| `*_peaks.broadPeak` | H3K27ac regions |
| `cpg_islands_hg38.bed` | CpG islands (UCSC): CG-rich DNA, often at promoters |

### 5.2 Load them

1. In IGV, choose the genome **Human (GRCh38/hg38)** at the top left.
2. **File > Load from File…**, select all the files.
3. Put the tracks in a clear order (drag): AR_CON_REP2, AR_ENZ_REP2, AR_ENZ_REP1, FOXA1_CON, FOXA1_ENZ, H3K27ac_CON, H3K27ac_ENZ, IgG_CON, IgG_ENZ, then the peak files and the CpG islands.
4. To compare heights, select the AR and IgG bigWig tracks together, right-click > **Group Autoscale**.

### 5.3 Look at genes from the RNA-seq module

Type a gene name in the search box and press Enter. Zoom out until you see the region around the gene (about 50–100 kb).

| Gene | RNA-seq (ENZ vs CON) | What to look for |
|---|---|---|
| *KLK3* (PSA) | down | AR peaks upstream of *KLK3* in CON; weaker in ENZ? |
| *TMPRSS2* | down | the same |
| *ID1* | up | an AR peak at the promoter in ENZ, not in CON? |
| *PFN2*, *ID3* | up | the same |

Compare AR_ENZ_REP1 with AR_ENZ_REP2 at each gene: do the two ENZ replicates agree?

Save one screenshot for *KLK3* and one for *ID1* (**File > Save PNG Image**) to `figures/` in your repository (upload in OnDemand Files, or `scp`). In your report, write which tracks are shown and the region.

**Question 8.** At *KLK3*, is AR lost in ENZ? Is FOXA1 lost too? What happens to H3K27ac?

<details>
<summary>Answer</summary>

_[To be added after the instructor's run.]_ Expected from the paper: AR binding at the classic *KLK3* enhancer is weaker in ENZ, together with lower expression.

</details>

**Question 9.** At *ID1*, where is the new AR peak: at the promoter or far away? What kind of DNA is around it (look at the `cpg_islands_hg38.bed` track)? Do AR_ENZ_REP1 and AR_ENZ_REP2 agree here?

<details>
<summary>Answer</summary>

_[To be added after the instructor's run.]_ Expected from the paper: the gained AR sites are often at promoters with CpG islands. In Session 2 you will test this for all peaks, not only one gene.

</details>

**Checkpoint 5.** Two IGV screenshots in `figures/`.

---

## Part 6: Your Run vs The Full Run

When your job has finished (`squeue -u $USER` shows nothing; the `.err` log ends with `Pipeline completed successfully`):

```bash
bash s1_04_look_at_results.sh class
ls ../results/nfcore_class
```

Compare `../tables/s1_results_summary_class.txt` with `../tables/s1_results_summary_full.txt`.

**Question 10.** You used 3 million read pairs per library; the full run used about 12–15 million for most AR and IgG libraries. How do the number of peaks and FRiP change? Why?

<details>
<summary>Answer</summary>

With fewer reads there are fewer peaks: weak binding sites no longer have enough reads to stand out from the background. FRiP changes less, because it is a fraction. Depth matters most for weak peaks.

</details>

**Checkpoint 6.** Both summaries are in `tables/`.

---

## Takeaways

**Three things to carry forward:**

1. A pipeline runs the tools for you, but you choose the input and the settings: the **samplesheet**, the **release**, the **reference** and the **peak type**.
2. Judge quality before biology: IP vs control (fingerprint), complexity (duplicates), and enrichment (FRiP, NSC/RSC).
3. Peaks are a list; look at the signal in IGV to understand them.
