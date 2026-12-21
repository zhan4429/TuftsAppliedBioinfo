# Bulk RNA-seq: From Reads To Counts

Applied Bioinformatics - Tufts University Department of Biology

> Today you turn raw RNA-seq reads from prostate cancer cells into counts per gene: the table that every expression analysis starts from. You run each tool yourself, one step at a time, and look at what it makes.

> **This module is also about how to work with any pipeline:** what to decide *before* a run, what to check *during* it, and how to judge the results *after*. Keep the [Before, During, After checklist](../../tutorials/pipeline-checklist.html) open; we use it in all three sessions.

### What you do today, and why

1. **Plan the run** (Part 1), before running anything: what is compared, what the data look like, which reference, what you expect to see.
2. **Run one sample, one step at a time** (Part 2): FastQC → fastp → STAR → Salmon. After each step you open the output and check it before you go on.
3. **Run the other samples as one job** (Part 3), and learn how to watch a job and read its messages.
4. **Look at the reads in IGV** (Part 4), while the job runs.
5. **Look at all samples together** (Part 5): one summary table and one MultiQC report.

Most mistakes in an analysis do not stop the run. The tools finish, the files look fine, and the answer is wrong (wrong reference, wrong strand setting, swapped sample labels). Checking each step is how you catch these before they reach your results.

---

## Before You Start

### Get a compute node

Do not work on a login node: it is shared by everyone and is not for analysis. Today you need a **terminal** with **8 cores and 40 GB of memory**: the aligner STAR loads the whole human genome index into memory (about 30 GB).

**Choose one:**

- **VS Code in OnDemand:** <https://ondemand-prod.pax.tufts.edu/> > **Interactive Apps** > **VS Code**; ask for **8 cores, 40 GB memory, 3 hours**, partition `batch`; **Launch**, then **Connect to VS Code**, then **Terminal > New Terminal**.
- **Interactive terminal (srun)**, from a terminal on the login node:

```bash
srun --partition=batch --nodes=1 --ntasks=1 --cpus-per-task=8 \
  --mem=40G --time=03:00:00 --pty bash
```

Check where you are:

```bash
hostname                      # must NOT say login-p0x
```

You also need **IGV desktop** on your own computer (Part 4): <https://igv.org/doc/desktop/#DownloadPage/>. Install it before class if you can.

### Set the paths

```bash
export COURSE=/cluster/tufts/c27sp1bio0196
export MYWORK=$COURSE/$USER
export SHARED=$COURSE/shared/wk6_7_rnaseq
export DATA=/cluster/tufts/workshop/applied_bi/data/wk6_7_rnaseq
export REFS=/cluster/tufts/biocontainers/datasets/references/gencodes/human
export PROJ=$MYWORK/wk6_7_rnaseq
```

What these lines do: `export NAME=path` saves a long path under a short name. After this, `$DATA` means `/cluster/tufts/workshop/applied_bi/data/wk6_7_rnaseq`, so you type less and make fewer typing mistakes, and everyone in class uses exactly the same paths.

| Name | Where | What is there | You can |
|---|---|---|---|
| `COURSE` | course storage | the course folder | — |
| `MYWORK` | `$COURSE/<your_utln>` | your own folder | read and write |
| `SHARED` | course storage | the module template (scripts, sample table) | read, copy once |
| `DATA` | workshop storage | the large files: full FASTQs (`raw_fastq/`), small FASTQs for class (`student_fastq/`), the instructor's results for all 6 samples (`full_run/`), small BAM files for IGV (`igv_files/`) | read only |
| `REFS` | shared reference folder | human genome GRCh38, GENCODE v49 genes, STAR and Salmon indexes (`index/`) | read only |
| `PROJ` | `$MYWORK/wk6_7_rnaseq` | your copy of the module folder; all your work for Weeks 6–7 | read and write |

The names last only in this terminal. If you open a new terminal or a new session, run the `export` lines again.

### Copy the module folder (first time only)

```bash
cp -r $SHARED/student_template $PROJ
cd $PROJ/scripts
ls ..
```

Your folder `$PROJ` has `scripts/`, `logs/`, `results/`, `figures/`, `tables/`, `metadata/` and `genesets/`. The scripts are already written; you read them, run them and look at the results. This folder becomes your GitHub repository for this module.

**The large data are already on the cluster.** The FASTQ files, the reference and the indexes are in shared folders (`$DATA`, `$REFS`). Do not download or copy them; your scripts read them from these paths.

---

## The Study

We use the RNA-seq data of He et al. 2021, *Nat Commun* ([paper](https://doi.org/10.1038/s41467-021-21860-7), GEO [GSE136129](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136129)). In Week 7 you will analyse the ChIP-seq data of the same paper.

**The biology in short.** Prostate cancer cells grow on male hormones (androgens) through the **androgen receptor (AR)**, a transcription factor. The drug **enzalutamide (ENZ)** blocks AR. Tumours often become resistant to it. The authors grew C4-2 prostate cancer cells with ENZ for months until they were resistant, and compared them with control cells grown with DMSO (CON). The resistant cells still need AR, but AR turns on **different genes**: classic AR target genes such as **KLK3** (the PSA gene, used in the clinic) go down, and new genes such as **ID1**, **ID3**, **PFN2** and the AR partner **CXXC5** go up.

| Group | What | Samples |
|---|---|---|
| CON | C4-2 cells with DMSO (control) | 3 |
| ENZ | C4-2 cells resistant to enzalutamide | 3 |

Library: Illumina TruSeq; sequenced on an Illumina HiSeq 2500, paired-end 51 bp, 151–209 million read pairs per sample. The paper's Methods name the kit ("TruSeq RNA") but do not say whether the library is **stranded**. You will find out from the data in Part 2.

```bash
column -t -s$'\t' ../metadata/samples.tsv
```

**Question 1.** The 3 CON samples come from the same cell line. What is one "replicate" here? What can 3 vs 3 cell cultures show, and what not?

<details>
<summary>Answer</summary>

One replicate is one separately grown culture (with its own RNA and library). The 3 cultures show how much the result varies between repeats of the same experiment. They can show that ENZ-resistant C4-2 cells differ from control C4-2 cells. They cannot show that the same is true in patients or in other cell lines: all samples come from one cell line, so there is no person-to-person variation.

</details>

---

## Part 1: Plan The Run (Before)

Before you run any tool, write down what you know and what you expect. You will compare it with the results at the end of today.

```bash
cp ../metadata/run_plan_TEMPLATE.md ../metadata/run_plan.md
```

Open `run_plan.md` (in VS Code) and fill sections 1–5 together with your neighbour. Get the facts from the files, not from memory:

```bash
bash s1_01_look_at_data.sh
```

The script prints the sample table, the number of samples per condition, the small FASTQ files for class, the number of reads and the read length (`seqkit stats`), and the first read of R1 and R2.

Then fill section 6, **What I expect**, in the "I expect" column only. A guess is fine; the point is to write it down **before** you see the results.

**Question 2.** The first read of R1 and the first read of R2 have the same name. Why?

<details>
<summary>Answer</summary>

They are the two ends of the same cDNA fragment (paired-end sequencing). R1 is read from one end, R2 from the other end. Tools need the pairs to stay together: read number *n* in the R1 file belongs to read number *n* in the R2 file.

</details>

**Question 3.** The STAR index, the Salmon index and the transcript-to-gene table must all be made from the same genome and annotation version. What could go wrong if they were not?

<details>
<summary>Answer</summary>

Genes and transcripts change between annotation versions: IDs get new version numbers, transcripts are added or removed, gene names change. If Salmon's transcripts are not in the transcript-to-gene table, reads are lost or the import stops with an error. If STAR and Salmon use different annotations, their results cannot be compared. Here everything is GRCh38 + GENCODE v49.

</details>

**Checkpoint 1.** Your `run_plan.md` has sections 1–6 filled (section 6: only the "I expect" column).

---

## Part 2: One Sample, One Step At A Time (During)

We use **CON_rep1** and the small class files (the first 2 million read pairs instead of all 170 million), so each step takes a few minutes. Every step has its own short script that takes the sample name. **Read each script before you run it** (`cat s1_02_fastqc.sh`): what goes in, what comes out, which settings are used.

**Two ways to run each step script.** In class we use `bash`, so you see the messages on screen right away. The same script also works as a job:

| | `bash s1_02_fastqc.sh CON_rep1` | `sbatch s1_02_fastqc.sh CON_rep1` |
|---|---|---|
| Runs on | the compute node you are on now (your VS Code or srun session) | a new compute node, with the cores, memory and time in the script's `#SBATCH` lines |
| Messages | on your screen | in `../logs/s1_02_fastqc_<jobid>.out` and `.err` |
| You can | watch it, and stop it with Ctrl+C | close your session; check with `squeue -u $USER` |

`bash` reads the `#SBATCH` lines as comments, so one script works both ways. If you use `sbatch`, wait until one step's job is finished (`squeue -u $USER` shows nothing) before you submit the next step: each step needs the output of the one before.

```text
raw reads ──FastQC──> quality report
    │
    └──fastp──> trimmed reads ──STAR────> BAM (alignments) + reads per gene
                     │
                     └──────────Salmon──> reads per transcript (quant.sf)  ──> Session 2
```

### 2.1 FastQC: are the raw reads good?

FastQC makes a report of the raw reads: base quality along the read, base composition, duplication, adapters. You saw it in Week 3.

```bash
cat s1_02_fastqc.sh
bash s1_02_fastqc.sh CON_rep1
```

Download `../results/CON_rep1/fastqc/CON_rep1_R1_fastqc.html` (in VS Code: right-click > **Download**) and open it in your web browser. Look at **Per base sequence quality**, **Per base sequence content**, **Sequence Duplication Levels** and **Adapter Content**.

**Question 4.** FastQC marks **Per base sequence content** as failed: the first ~10 bases of the reads do not have even amounts of A, C, G and T. Is this a problem for RNA-seq?

<details>
<summary>Answer</summary>

No, this is normal for RNA-seq. During library preparation, RNA is copied into cDNA with random primers (random hexamers). They do not bind completely at random, so the first bases of the reads have a typical uneven composition. FastQC was designed for DNA sequencing, where this would be unusual. Know the expected "fails" for your data type before you worry.

</details>

**Question 5.** FastQC also shows many duplicated reads. In DNA sequencing this often means a PCR problem. Why is it expected in RNA-seq?

<details>
<summary>Answer</summary>

A few genes are expressed very highly (thousands of mRNA copies per cell). Many reads from these genes start at exactly the same position by chance, so they look like duplicates. Removing them would remove real signal from highly expressed genes, so we do not remove duplicates in bulk RNA-seq.

</details>

### 2.2 fastp: trim adapters and low-quality ends

fastp removes adapter sequence and low-quality bases from the read ends, and drops reads that become too short. R1 and R2 are kept in pairs.

```bash
cat s1_03_fastp.sh
bash s1_03_fastp.sh CON_rep1
```

Open `../results/CON_rep1/fastp/CON_rep1_fastp.html` in your browser (download it first). Look at the **Summary**: reads before and after filtering, % of reads with adapters, duplication rate.

**Question 6.** How many reads did fastp remove? Why so few?

<details>
<summary>Answer</summary>

Very few. In the instructor's full-depth run of CON_rep1, fastp kept 98.1% of the reads (333.7 of 340.2 million; it counts R1 and R2 separately). Almost all removed reads failed for low quality; only 0.2% of reads had adapter sequence. Your class numbers should be similar. The reads are short (51 bp) and the cDNA fragments are usually 150–300 bp long, so most reads end before they reach the adapter, and the base quality of this library is high. Trimming changes little here, but it is cheap and protects against the cases where it matters (short fragments, long reads, poor quality).

</details>

### 2.3 STAR: align the reads to the genome

STAR finds where each read pair comes from in the genome. RNA-seq reads can span two exons, so the aligner must be able to split a read across an intron ("spliced alignment"); STAR uses the gene annotation to know the known exon junctions. Its outputs: a **BAM file** (each read and where it aligned), a **mapping summary**, and **reads per gene**.

```bash
cat s1_04_star.sh
bash s1_04_star.sh CON_rep1
```

STAR first loads the genome index (about 30 GB) into memory; this takes 1–3 minutes before anything else happens. If it fails with a message about memory, your session has less than 40 GB.

**The mapping summary.** The script prints `CON_rep1_Log.final.out`. Find these lines:

| Line | Meaning | CON_rep1, your run | CON_rep1, full depth |
|---|---|---|---|
| `Number of input reads` | read pairs that went in | *your number* | 166,831,690 |
| `Uniquely mapped reads %` | pairs with one best place in the genome | *your number* | 75.5% |
| `% of reads mapped to multiple loci` | pairs that fit equally well in several places | *your number* | 17.8% |
| `% of reads unmapped: too short` | pairs that could not be aligned over enough of their length | *your number* | 6.4% |
| `Number of splices: Total` | reads split across an intron | *your number* | 37,831,026 |

For human RNA-seq, unique mapping is often 70–90%. Here about 18% of the read pairs map to many places, more than usual; Part 5 shows one reason.

**Question 7.** What are multi-mapped reads, and where in the genome do they come from?

<details>
<summary>Answer</summary>

Reads that match two or more places equally well: repeated sequences, gene families with almost identical copies, and pseudogenes (copies of genes). STAR cannot tell which place is right. STAR's gene counts ignore them; Salmon shares them out between transcripts with a statistical model.

</details>

**Reads per gene: a first look at strandedness.** Open the first lines of the gene table:

```bash
head -8 ../results/CON_rep1/star/CON_rep1_ReadsPerGene.out.tab
```

The first 4 lines are summaries (`N_unmapped`, `N_multimapping`, `N_noFeature`, `N_ambiguous`), then one line per gene. The three number columns count the same reads in three ways:

| Column | Counts reads as if the library is … |
|---|---|
| 2 | **unstranded**: a read counts for a gene on either DNA strand |
| 3 | **stranded, forward**: read 1 lies on the same strand as the gene |
| 4 | **stranded, reverse**: read 1 lies on the opposite strand of the gene |

```bash
# total reads assigned to genes in each column (skip the 4 summary lines)
tail -n +5 ../results/CON_rep1/star/CON_rep1_ReadsPerGene.out.tab | awk '{c2 += $2; c3 += $3; c4 += $4} END {print "unstranded:", c2, " forward:", c3, " reverse:", c4}'
```

**Question 8.** Which stranded column (3 or 4) is much larger than the other? What does that tell you about the library?

<details>
<summary>Answer</summary>

Column 4. In the full-depth CON_rep1 run, column 3 puts 117 million read pairs in `N_noFeature` (no gene on that strand), column 4 only 10.6 million. So reads match genes only when we assume read 1 lies on the **opposite** strand: the library is **stranded, reverse**. This is what Illumina's TruSeq **Stranded** kits (dUTP method) make. If columns 3 and 4 were about equal, the library would be unstranded. Strandedness matters because genes on opposite strands can overlap: with the wrong setting, reads are counted for the wrong gene or lost.

</details>

`samtools flagstat` (also printed by the script) counts records in the BAM file: one read pair gives at least two records, so its numbers are larger than the number of read pairs.

### 2.4 Salmon: count reads per transcript

Salmon does not align reads base by base to the genome. It finds which **transcripts** each read fits (selective alignment) and then estimates how many reads come from each transcript. It is fast and handles reads that fit several transcripts of the same gene. **We use Salmon's counts for the differential expression in Session 2**, and STAR for the BAM files (IGV) and as a second opinion.

```bash
cat s1_05_salmon.sh
bash s1_05_salmon.sh CON_rep1
```

The script prints the mapping rate, the library type and the first lines of `quant.sf`:

| Column of `quant.sf` | Meaning |
|---|---|
| `Name` | transcript ID (GENCODE) |
| `Length` | transcript length |
| `EffectiveLength` | length corrected for fragment size (the positions where a fragment can start) |
| `TPM` | transcripts per million: relative abundance, corrected for length and depth |
| `NumReads` | estimated number of reads from this transcript |

**Library type.** `-l A` asked Salmon to find the strandedness by itself; the result is in `lib_format_counts.json` (`expected_format`). For paired-end reads Salmon writes a code like `ISR`: **I** = the two reads face each other (inward), **S** = stranded, **R** = read 1 comes from the reverse strand. `IU` would mean unstranded.

**Question 9.** What library type did Salmon find? Does it agree with what you found from STAR's reads per gene (Question 8)?

<details>
<summary>Answer</summary>

`ISR` (in all 6 samples). It agrees with STAR's column 4: both say "stranded, read 1 on the reverse strand". Two tools that work in different ways give the same answer, so we can trust it. When they disagree, stop and find out why before you go on.

Note what this taught us: the paper says only "TruSeq RNA" and does not say "stranded". The data answered the question. Check facts like this in the data; do not guess from the kit name.

</details>

> **Good to know: other ways to get counts.** We run STAR and Salmon side by side, so you see what each one gives: Salmon the counts, STAR the alignments. This is a standard setup, but not the only one.
>
> | Setup | How it works | Used by / when |
> |---|---|---|
> | **Salmon on the reads** (ours) | Salmon matches the reads to the transcripts itself ("selective alignment") | fast; common when the question is differential expression |
> | **STAR, then Salmon on STAR's alignments** | STAR aligns to the genome and also writes the alignments in transcript coordinates (`--quantMode TranscriptomeSAM`); Salmon counts from that file | the default of nf-core/rnaseq: one alignment gives both the BAM files and the counts |
> | **Salmon with a "decoy-aware" index** | the Salmon index also contains the whole genome as a "decoy", so reads from outside genes (introns, repeats, unannotated regions) are not forced onto a transcript | in a comparison on real human data, the most accurate setup; the index is much larger |
> | **STAR gene counts** (`ReadsPerGene`) or featureCounts on the BAM | count reads per gene directly from the genome alignments | simple; reads that fit several genes are dropped |
>
> Our Salmon index has no decoys. For gene-level differential expression with clear changes like in this study, these setups give the same conclusions; the differences matter most for genes with near-identical copies (gene families, pseudogenes) and for transcript-level analysis. If you are curious: Srivastava et al. 2020, *Genome Biology* 21:239, [Alignment and mapping methodology influence transcript abundance estimation](https://doi.org/10.1186/s13059-020-02151-8). You will meet these choices again when you choose tools for your mini-project.

**Question 10.** For differential expression in Session 2, should we use `TPM` or `NumReads`?

<details>
<summary>Answer</summary>

`NumReads` (counts). DESeq2 models counts: it needs to know how many reads were seen, because 5 reads are much less certain than 5,000. TPM hides this. In Session 2, `tximport` reads Salmon's counts and adds up the transcripts of each gene.

</details>

**Checkpoint 2.** `../results/CON_rep1/` has `fastqc/`, `fastp/`, `star/` and `salmon/`, and you wrote the results into the "I got" column of your run plan.

---

## Part 3: Run The Other Samples As One Job (During)

You checked every step on one sample. Now run the same steps for all other samples, without typing them five more times. The job script calls **the same four step scripts** in a `for` loop, one sample after the other, and skips CON_rep1 because it already has Salmon results.

```bash
cat s1_06_run_other_samples.sh
sbatch s1_06_run_other_samples.sh
```

**Watch the job:**

```bash
squeue -u $USER                       # ST = PD (waiting) or R (running)
tail ../logs/s1_06_<jobid>.out        # what the job printed so far
ls ../results                         # sample folders appear one by one
```

**Read messages like a detective.** Not every message is an error.

| Message type | What it means | Example | What to do |
|---|---|---|---|
| **Error** | the step failed; the job stops (`set -e`) | `EXITING because of FATAL ERROR: could not open genome file .../index/stra/genomeParameters.txt` | read the line, fix the cause (here: a typo in the path), run again |
| **Warning** | the tool finished but tells you something | Salmon: a warning about a low mapping rate | look at the numbers; decide if it is a problem |
| **Harmless** | noise you can ignore, if you know why | `gzip: stdout: Broken pipe` after `zcat file.gz \| head` | nothing: `head` stopped reading early on purpose |
| **Stopped by the cluster** | not enough memory or time | `OUT_OF_MEMORY` or `TIMEOUT` in `sacct`; `oom_kill` or `DUE TO TIME LIMIT` in the `.err` file | ask for more memory or time in the `#SBATCH` lines |

**After the job** (if it is still running at the end of class, check it later):

```bash
sacct -j <jobid> --format=JobID,Elapsed,MaxRSS,State
```

`Elapsed` is the run time, `MaxRSS` the most memory used. Compare with what the script asked for (`#SBATCH --mem=40G`, `--time=02:00:00`). Next time you can ask for a better amount.

**Question 11.** Why did we run one sample by hand before submitting the job for all samples?

<details>
<summary>Answer</summary>

To find mistakes cheaply. A wrong path, a missing module or a wrong setting shows up in minutes on one sample, and you can look at every output. A job for all samples may wait in the queue and run for a long time; if it fails at the end, or finishes with a wrong setting, all that time is lost. "Test small, then scale up" holds for every pipeline.

</details>

---

## Part 4: Look At The Reads In IGV (While The Job Runs)

Numbers summarise; IGV lets you see the reads. The instructor saved small BAM files of all 6 full-depth samples, with only the reads around two genes: **KLK3** (classic AR target) and **ID1** (new AR target in resistant cells).

1. In OnDemand, open **Files**, **Go To…** `/cluster/tufts/workshop/applied_bi/data/wk6_7_rnaseq/igv_files`, and download the `.bam` **and** `.bam.bai` files of CON_rep1 and ENZ_rep1 (or all 6).
2. Open IGV desktop. Top left, choose the genome **Human (GRCh38/hg38)**.
3. **File > Load from File…** and select the `.bam` files (the `.bai` files must be in the same folder).
4. Type `KLK3` in the search box and press **Go**. Then `ID1`.

**Question 12.** Compare CON and ENZ at KLK3 and at ID1. What do you see? Does it agree with the paper?

<details>
<summary>Answer</summary>

At KLK3, the CON samples have a huge stack of reads on the exons and the ENZ samples far fewer: the classic AR target is turned down in resistant cells (you can even see it in the file sizes: the CON files are 11–17 MB, the ENZ files 0.5–1.6 MB, because most reads in these regions are KLK3 reads). At ID1 it is the other way around: more reads in ENZ. Note: the samples have different total numbers of reads, so "more reads" in IGV is only a rough guide; Session 2 corrects for this (normalization).

</details>

**Question 13.** Why do the reads stack up in blocks with gaps between them, and what are the thin lines that connect some reads?

<details>
<summary>Answer</summary>

RNA-seq reads come from mature mRNA, which has lost its introns. Reads cover the exons (blocks) and not the introns (gaps). A read that spans an exon–exon junction is split across the intron: IGV draws the two parts joined by a thin line. These are the spliced alignments that STAR can make and a DNA aligner (like the one in Week 4) cannot.

</details>

---

## Part 5: All Samples Together (After)

When the job is finished:

```bash
bash s1_07_look_at_results.sh
```

It writes one table with the main numbers of every sample (`../tables/s1_run_summary_class.tsv`) and one **MultiQC** report of FastQC, fastp, STAR and Salmon for all 6 samples (`../results/multiqc/multiqc_report.html`; download it and open it in a browser). The same table for the instructor's full-depth run:

```bash
bash s1_07_look_at_results.sh full
```

<details>
<summary>The instructor's full-depth run</summary>

| Sample | Reads before fastp | Reads after fastp | STAR unique % | STAR multi % | Salmon mapping rate | Library type |
|---|---|---|---|---|---|---|
| CON_rep1 | 340,154,092 | 333,663,380 | 75.5% | 17.8% | 84.6% | ISR |
| CON_rep2 | 342,732,754 | 334,872,196 | 74.0% | 21.8% | 83.4% | ISR |
| CON_rep3 | 417,310,360 | 402,682,870 | 75.6% | 21.0% | 83.3% | ISR |
| ENZ_rep1 | 307,196,504 | 301,353,088 | 80.9% | 15.9% | 87.8% | ISR |
| ENZ_rep2 | 413,777,880 | 380,917,052 | 26.2% | 72.4% | 35.3% | ISR |
| ENZ_rep3 | 361,208,222 | 350,936,292 | 75.6% | 21.5% | 83.1% | ISR |

(fastp counts reads, not pairs: R1 + R2.)

</details>

**Question 14.** Do the 6 samples look alike? Is there a sample you would worry about, and why?

<details>
<summary>Answer</summary>

**ENZ_rep2.** It differs from the other five in several numbers at once: only 26% of its read pairs map to one place (others 74–81%), 72% map to many places (others 16–22%), and Salmon assigns only 35% of its reads (others 83–88%). fastp also removed more of its reads (8% vs 2–4%). The library type is the same. Something is different about this library. Part 5.2 finds out what.

</details>

### 5.2 What is wrong with ENZ_rep2?

When one sample looks different, do not delete it and do not ignore it. Find out **what** is different, then decide. Compare ENZ_rep2 with a normal sample of the same group:

```bash
bash s1_08_compare_samples.sh ENZ_rep2 ENZ_rep1 full
```

The script prints, for both samples, the STAR and Salmon numbers and two things from FastQC:

- **Total Deduplicated Percentage**: how much of the data would be left if every duplicated read were removed. Low = a few sequences are read again and again.
- **Overrepresented sequences**: read sequences that make up more than 0.1% of all reads. FastQC only knows adapters and primers, so for anything else it writes `No Hit`.

It also saves ENZ_rep2's top 5 sequences in a FASTA file: `../tables/s1_overrepresented_ENZ_rep2.fasta`. (Add `full` at the end to use the instructor's full-depth run; without it, the script uses your class run. Try both: do the first 2 million reads already show the problem?)

**Find out what the sequences are with BLAST.**

1. Show the file and copy all of it (the `>` lines too): `cat ../tables/s1_overrepresented_ENZ_rep2.fasta`
2. Open NCBI BLAST: <https://blast.ncbi.nlm.nih.gov/Blast.cgi> > **Nucleotide BLAST**.
3. Paste the sequences in the big box. Under **Choose Search Set**, choose **Standard databases**, database **Nucleotide collection (nr/nt)**, organism **Homo sapiens (taxid:9606)**.
4. Click **BLAST** (it takes about a minute). In the results, switch between the 5 queries with the **Results for** menu, and read the description of the top hits.

**Question 15.** What are the top sequences of ENZ_rep2? Are they the same as the top sequences of ENZ_rep1?

<details>
<summary>Answer</summary>

Most likely **ribosomal RNA** (pieces of the 28S and 18S rRNA): check what BLAST says for each sequence. ENZ_rep1 (and the other four samples) have different top sequences, each at about 0.4–1% of the reads. ENZ_rep2 also has a much lower deduplicated percentage (7% vs 17–22%): a large part of its reads are copies of the same few rRNA sequences.

</details>

**Question 16.** Ribosomal RNA is 80–90% of all RNA in a cell, so library kits remove it (poly-A selection keeps only mRNA, or rRNA depletion removes rRNA). What happened in ENZ_rep2, and how does it explain all the numbers in the table above?

<details>
<summary>Answer</summary>

The rRNA removal did not work well for this library, so many reads come from rRNA. This explains everything at once:

- **Many multi-mapped reads (72%):** the rRNA genes exist in many nearly identical copies in the genome, so rRNA reads map to many places.
- **Low Salmon mapping rate (35%):** the transcripts in our Salmon index are mostly genes, and few of these reads match them.
- **Low deduplicated percentage and more reads removed by fastp:** the same rRNA sequences are read again and again.

</details>

**Question 17.** Should we remove ENZ_rep2 from the analysis? What do you need to know before you decide? (The paper does not mention any problem with this sample.)

<details>
<summary>Answer</summary>

Not yet; first look at what matters for the question. ENZ_rep2 still has about 50 million read pairs that map to one place in the genome (26% of 190 million), more than many whole RNA-seq experiments. The rRNA reads are wasted, but they are not counted for genes, so the gene counts may still be fine. The real test is in Session 2: does ENZ_rep2 group with the other ENZ samples on the PCA, and do the known genes behave like in the other ENZ samples? If yes, keep it and report the problem. If not, remove it and say why. Either way, write the decision and the reason in your report.

</details>

Now fill the **"I got"** and **"Same?"** columns of your run plan. Where your expectation was wrong, write one sentence on why.

**Checkpoint 3.** You have the summary table, the MultiQC report, the BLAST result for ENZ_rep2, and a complete run plan.

---

## Takeaways

**Three things to carry forward:**

1. **Before:** write the design, the data facts, the reference and your expectations down before you run anything.
2. **During:** test on one sample, check each output before the next step, then scale up with a script; tell errors, warnings and harmless messages apart.
3. **After:** cross-check (STAR and Salmon agree on the strandedness), compare samples, compare with what you expected. When one sample looks different, find out **what** is different before you decide (ENZ_rep2: ribosomal RNA).

> **What about nf-core/rnaseq?** Today you ran each tool yourself to see what it does. The community pipeline [nf-core/rnaseq](https://nf-co.re/rnaseq) runs the same kinds of steps (FastQC, trimming, STAR, Salmon, MultiQC and more) with one command; by default it gives Salmon STAR's alignments instead of the reads (see "Good to know" in Part 2.4). A pipeline saves time, but it does not think for you: you still plan the run, watch it and judge the results, with the same checklist. You will run an nf-core pipeline in Week 7 (ChIP-seq).
