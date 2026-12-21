# Week 10 Session 2: Shotgun Profiles with nf-core/taxprofiler

Applied Bioinformatics - Tufts University Department of Biology

> You will run nf-core/taxprofiler from Open OnDemand to find out who is in six stool metagenomes. In class you prepare the inputs and launch the run. After class you read what it produced, then look at the same results for the whole cohort.

---

## Before You Start

Start VS Code on a compute node, as in Week 1. In [OnDemand](https://ondemand-prod.pax.tufts.edu/), open **Interactive Apps** > **VS Code**, request partition `batch`, **2 cores, 8 GB memory, 3 hours**, and click **Launch**. When the session is running, click **Connect to VS Code** and open a terminal from the menu (**☰** > **Terminal** > **New Terminal**). Run every command in this lab in that terminal.

```bash
hostname
```

When `hostname` shows a compute node, not a login node, continue in that terminal:

```bash
export COURSE=/cluster/tufts/c27sp1bio0196
export MYWORK="$COURSE/$USER"
export SHARED=$COURSE/shared/wk10
export D=$SHARED/shotgun
export REF=$COURSE/shared/reference
export W=$MYWORK/week-10/session-02

mkdir -p $W && cd $W
ls $D
```

`$COURSE` is the shared course allocation, `$MYWORK` is your own directory in it, `$SHARED` holds this week's staged data, and `$REF` holds the course's reference databases, including the Kraken2 database you profile against today. You read both but do not change them. `$W` is today's working directory.

The data are 55 stool metagenomes, 27 from people with colorectal cancer and 28 controls, recruited at four clinical sites (Hannigan et al. 2018, *mBio*, PMID 30459201). They were sequenced as 2 × 125 bp Illumina reads and downloaded for you in advance with nf-core/fetchngs. In `$D` you will find:

- `reads/`: each sample's two read files, from `s01_R1.fastq.gz` to `s55_R2.fastq.gz`
- `metadata.tsv`: each sample's group (`CRC` or `control`) and recruitment site
- `cohort/`: the results of the same pipeline run on all 55 samples, for Part 4

You will launch the pipeline from an Open OnDemand app. The app turns the pipeline's parameters into a form and submits the run as a job for you. Use the terminal only to write the input files and, after class, to read the results.

---

## nf-core/taxprofiler: Who Is There, And How Much?

A shotgun metagenome is the DNA of a whole sample, broken at random and sequenced: millions of short reads from hundreds of species, mixed together, with nothing to say which genome each read came from. [nf-core/taxprofiler](https://nf-co.re/taxprofiler/2.0.1/) names the organisms in each sample and estimates their shares by comparing every read with a database built from reference genomes. It never joins reads together: each read is judged on its own.

![The nf-core/taxprofiler 2.0 metro map. FASTQ reads enter on the left: short reads follow a blue line through adapter trimming and merging (fastp or AdapterRemoval, then FastQC), coverage estimation, complexity filtering and host removal (Bowtie2, samtools stats); long reads follow a yellow line through their own trimming, length filtering and host removal. The lines merge, run merging joins runs of one sample, and the reads enter a block of 13 taxonomic classifiers, among them Kraken2 followed by Bracken and Krona. Each classifier can use several databases, and Taxpasta can standardise their outputs into TSV tables, while MultiQC summarises the log files into an HTML report. Open circles mark steps you switch on; filled circles mark steps that run unless switched off.](assets/shotgun/taxprofiler-metro-map.png)

*Figure 1. Everything nf-core/taxprofiler 2.0 can do, drawn as a metro map. Today's run follows the blue short-read line through fastp and FastQC, then host removal with Bowtie2 and samtools stats, and enters the classification block on the Kraken2 row, through Bracken and Krona; MultiQC collects the logs at the end. Open circles are steps you must switch on in the form, such as host removal (`perform_shortread_hostremoval`), Kraken2 (`run_kraken2`), Bracken (`run_bracken`) and Krona (`run_krona`); the trimming step also needs `perform_shortread_qc`. Map from the [nf-core/taxprofiler](https://github.com/nf-core/taxprofiler) documentation, MIT License. [Enlarge the map](assets/shotgun/taxprofiler-metro-map.png).*

You have met nf-core twice already: nf-core/fetchngs in Week 1 and nf-core/genomeassembler in Week 3. taxprofiler works the same way: a pinned release, a fixed container for every tool, a samplesheet as input, and a record in `pipeline_info/` of what ran. What changes is how you launch it: a form in Open OnDemand instead of a `nextflow run` command.

The classifier today is Kraken2. It cuts each read into short overlapping words, called k-mers, and looks each one up in the database, which records the genomes that contain it. The read goes to the most specific taxon that its matching genomes share: a species if only one species has those k-mers, a genus or a family if several do. This is fast enough for millions of reads, but Kraken2 can name only what the database holds. A read from an organism with no relative in the database stays unclassified.

In Lab 10A you classified copies of one gene, 16S rRNA. Here the reads come from every part of every genome, so the database must hold whole genomes, and close relatives share many of the same k-mers.

The full pipeline can do much more than today's run:

- **Read cleaning**: adapter and quality trimming, low-complexity filtering, and removal of host reads, for short and long reads.
- **Profiling** with any of 13 tools, among them Kraken2, MetaPhlAn, Centrifuge, Kaiju, mOTUs and sylph, each against as many databases as you list.
- **Post-processing**: Bracken abundance estimates, tables in one standard format from every profiler (Taxpasta), Krona charts, and a MultiQC report.

Two things decide what runs. The database sheet you write in Part 1 lists one profiling run per row: the tool, the database and the settings. A row runs only if its tool is switched on in the form (`run_kraken2`, `run_bracken`), and the cleaning steps run only if you switch them on too (`perform_shortread_qc`, `perform_shortread_hostremoval`).

Today's run, and where each result lands in its `results` folder:

| Step | Tool | Folder in `results/` |
|---|---|---|
| Check read quality, before and after cleaning | FastQC | `fastqc/raw/`, `fastqc/processed/` |
| Trim adapters; drop short or low-quality reads | fastp | `fastp/` |
| Remove reads that align to the human genome | Bowtie2, then samtools stats | `bowtie2/align/`, `samtools/stats/` |
| Classify every read, at two confidence settings | Kraken2 | `kraken2/conf0/`, `kraken2/conf01/` |
| Re-estimate abundance at genus level | Bracken | `bracken/` |
| Browse each profile as a chart | Krona | `krona/` |
| One report for every sample and step | MultiQC | `multiqc/` |
| What ran, with which versions | Nextflow | `pipeline_info/` |

---

## Part 1: Prepare The Inputs

An nf-core pipeline reads its samples from a samplesheet: a CSV file with one row per sample. nf-core/taxprofiler also reads a second sheet listing the databases to profile against, and with which settings.

### 1.1 The Samplesheet

```bash
printf "sample,run_accession,instrument_platform,fastq_1,fastq_2,fasta\n" > samplesheet.csv
for s in s01 s02 s03 s04 s05 s06; do
  printf "%s,%s,ILLUMINA,%s,%s,\n" $s $s $D/reads/${s}_R1.fastq.gz $D/reads/${s}_R2.fastq.gz >> samplesheet.csv
done
cat samplesheet.csv
```

`run_accession` names the sequencing run; each sample here has one run, so it repeats the sample name. The empty `fasta` column is for samples supplied as assembled sequences instead of reads.

### 1.2 The Database Sheet

```bash
cat > databases.csv <<EOF
tool,db_name,db_params,db_type,db_path
kraken2,conf0,--confidence 0,short,$REF/k2_standard_08gb
kraken2,conf01,--confidence 0.1,short,$REF/k2_standard_08gb
bracken,genus,--confidence 0.1;-r 100 -l G,short,$REF/k2_standard_08gb
EOF
cat databases.csv
```

Each row is one profiling run, all against the same Kraken2 Standard-8 database:

- `conf0`: Kraken2 at confidence 0, its default
- `conf01`: Kraken2 at confidence 0.1, which requires part of each read's k-mers to agree with its assignment
- `genus`: Kraken2 at confidence 0.1 again, then Bracken, which re-estimates abundance at genus level (`-l G`). Options before the `;` go to Kraken2 and options after it to Bracken.

`-r` is the read length Bracken's files were built for. These reads are 125 bp, and the database has Bracken files for 100 and 150 bp but not 125, so use the closest length that is not longer than the reads: `-r 100`. Listing one database under three names lets a single pipeline run compare the settings side by side.

### 1.3 The Paths For The Form

The form needs full paths, so print them:

```bash
cat <<EOF
working directory:            $W/taxprofiler
input:                        $W/samplesheet.csv
databases:                    $W/databases.csv
outdir:                       $W/taxprofiler/results
hostremoval_reference:        $REF/GRCh38.primary_assembly.genome.fa
shortread_hostremoval_index:  $REF/GRCh38_bowtie2
EOF
```

Keep this output open: you will copy from it into the form.

taxprofiler removes human reads by aligning every read to the human genome, GRCh38 from GENCODE, and keeping only the reads that do not align. Bowtie2 needs an index of the genome to align against. Building one for a whole human genome is slow, so it was built once for the class: the genome is `$REF/GRCh38.primary_assembly.genome.fa` and its index is in `$REF/GRCh38_bowtie2`. Without the index, every run would build its own.

**Checkpoint 1.** Everyone has `samplesheet.csv`, `databases.csv` and the list of paths.

---

## Part 2: Launch nf-core/taxprofiler From OnDemand

Open <https://ondemand-prod.pax.tufts.edu/>, open **Interactive Apps**, and choose **taxprofiler 2.0.1**, listed with the metagenomics apps.

The fields at the top of the form set up the job that runs Nextflow. Below them, each group of pipeline parameters has a checkbox: tick a group to show its fields. Fill in:

| Field | Set it to |
|---|---|
| Number of hours | `8` |
| Nextflow version | leave the default, the newest |
| Which Nextflow executor should be used? | `slurm` |
| Working directory | `working directory` from your list |
| **Input/output options** (tick) | `input`, `databases` and `outdir` from your list |
| **Preprocessing short-read QC options** (tick) | `perform_shortread_qc`: `true` |
| **Preprocessing host removal options** (tick) | `perform_shortread_hostremoval`: `true`; `hostremoval_reference` and `shortread_hostremoval_index` from your list |
| **Profiling options** (tick) | `run_kraken2`: `true`; `run_bracken`: `true` |
| **Postprocessing and visualisation options** (tick) | `run_krona`: `true` |

Leave everything else at its default, with **Resume previous run** unticked, and click **Launch**.

With the `slurm` executor, the job you launched only runs Nextflow; every step in the table above becomes its own Slurm job, sized by the Tufts nf-core profile, for each sample and each row of your database sheet.

Once the session is running, its card shows **Open Pipeline Monitor**, for live task progress, and a link to `output.log`, the run's own log. If the run stops with an error, read the end of `output.log`, fix the cause, and launch again with **Resume previous run** ticked: finished steps are reused.

**Checkpoint 2.** Everyone has a taxprofiler session queued or running. That is all for class time.

---

## After Class: Check The Run

Start a VS Code session and set your paths again, as in **Before You Start**. A session card saying **Completed** does not prove the pipeline succeeded; Nextflow's own record does:

```bash
module load nextflow
cd $W/taxprofiler && nextflow log
cd $W
```

`STATUS` should read `OK` for your latest run. `ERR` means the run failed: open its `output.log` from the session card, as in Part 2.

---

## Part 3: Read Your Profiles

```bash
T=$W/taxprofiler/results
ls $T
```

### 3.1 What QC And Host Removal Took Away

Open `$T/multiqc/multiqc_report.html` through OnDemand (**Files**). Look at the **General Statistics** table, then the **fastp** and **Bowtie 2** sections: Bowtie 2 is the aligner that matched reads to the human genome.

**Question 1.** What share of each sample's reads did fastp remove, and what share of the rest aligned to the human genome? Why remove human reads before profiling, when the Kraken2 database contains the human genome and would simply call them human?

::: Answer
fastp usually removes a small share: reads that were too short after adapter trimming, or of low quality. The human share of stool is usually small too, but it varies between samples.

Removing human reads matters for two reasons. They are personal genetic data: a study shares its microbial reads, not its participants' genomes. And left in, they become a "taxon" in every profile: *Homo sapiens* would take a share of each sample that has nothing to do with its microbes, and shift every other taxon's relative abundance with it.
:::

### 3.2 One Sample, Two Confidence Settings

```bash
for c in conf0 conf01; do
  awk -F'\t' -v c=$c '$4=="U" {u=$2} $4=="R" {r=$2}
    $4=="S" {n++; if ($2>=10) m++}
    END {printf "%-7s classified %5.1f%%   species %4d   with 10+ reads %4d\n", c, 100*r/(u+r), n, m}' \
    $T/kraken2/$c/s01_*report.txt
done
```

A Kraken2 report's columns are: percentage of reads, reads in the clade, reads assigned to this exact node, rank code (`U` unclassified, `R` root, `S` species), NCBI taxonomy ID, and the indented name. With paired reads, each pair counts once.

Now look at the tail of the default run:

```bash
awk -F'\t' '$4=="S" && $2<10 {sub(/^ +/, "", $6); print $2"\t"$6}' \
  $T/kraken2/conf0/s01_*report.txt | sort -n | tail -15
```

**Question 2.** How many species does the default run report, and how many have ten or more reads? What happened to the rest at confidence 0.1?

::: Answer
Most of the default species list sits at single-digit read counts: species whose k-mers a few reads happened to match. Confidence 0.1 requires part of each read's k-mers to agree with the assignment, and the tail shrinks sharply.

Read the tail you printed. If it contains a famous pathogen with a handful of reads, you have not found it: that is k-mer sharing between relatives, and it is how clinical metagenomics has embarrassed itself before. Neither threshold is "correct"; state the one you used, and apply an abundance floor as well.
:::

**Question 3.** The classified percentage also fell. Is that a loss?

::: Answer
Only on paper. Raising the confidence moves reads with weak, ambiguous evidence to unclassified instead of forcing them onto a guess. The reads you lost were the least trustworthy ones.

Report the classified fraction with the database and the threshold beside it. A number like "62% classified" means nothing without both.
:::

Krona plots of each profile are in `$T/krona/`: open one through OnDemand to browse a sample from domain down to species.

### 3.3 What Bracken Adds

Bracken's combined table has, for each genus, a `_num` (reads) and a `_frac` (fraction) column per sample. List s01's ten most abundant genera:

```bash
awk -F'\t' -v s=s01 'NR==1 {for (i=1; i<=NF; i++) if (index($i, s "_") == 1 && $i ~ /_frac$/) c=i; next}
  {printf "%6.2f%%  %s\n", 100*$c, $1}' $T/bracken/bracken_genus_combined_reports.txt \
  | sort -rn | sed -n '1,10p'
```

**Question 4.** Kraken2 assigns each read to the lowest taxon all its matching genomes share, so a read that fits two genera equally well stops at their family. Why does that make Bracken's genus abundances more useful than counting the reads Kraken2 assigned to each genus?

::: Answer
In a Kraken2 report, genera with close relatives in the database lose many of their reads to higher ranks, while genera without relatives keep theirs, so raw genus counts are biased against crowded parts of the tree. Bracken uses the database's own record of how reads from each genome tend to be classified, built for one read length, to hand the reads stuck at higher ranks back to the genera they most likely came from.

The result is an estimate, not an observation: Bracken cannot recover genera missing from the database, and by default it drops genera with fewer than 10 reads. That is also why `-r` must suit the reads.
:::

**Checkpoint 3.** Everyone has compared the two confidence settings for s01 and listed its main genera.

---

## Part 4: The Whole Cohort

The same taxprofiler settings were run on all 55 samples. Record the numbers for every sample before any comparison: the read pairs left after QC and host removal, and the share Kraken2 classified at confidence 0.1.

```bash
C=$D/cohort/taxprofiler
printf "%-6s %-8s %-9s %10s %11s\n" sample group site pairs classified
for f in $C/kraken2/conf01/*report.txt; do
  s=$(basename $f); s=${s%%_*}
  awk -F'\t' -v s=$s -v m=$D/metadata.tsv '
    BEGIN {while ((getline l < m) > 0) {split(l, a, "\t"); g[a[1]] = a[2]; b[a[1]] = a[3]}}
    $4=="U" {u=$2} $4=="R" {r=$2}
    END {printf "%-6s %-8s %-9s %10d %10.1f%%\n", s, g[s], b[s], u+r, 100*r/(u+r)}' $f
done | sort -k4,4n
```

The table is sorted by read pairs, fewest first.

**Question 5.** Which samples stand out, and what could explain them? What would you do before using them in a comparison between groups?

::: Answer
At the top of the table sit samples with far fewer read pairs than the rest. One, s50, has only about 9,000 read pairs, against a median of about 3 million: a library that largely failed. Its profile rests on so few reads that its rare taxa are noise, and its classified share can also be off.

Also look for a sample whose classified share is far below the others. Possible causes: reads from organisms the database does not hold, contamination, or a library problem.

Investigate before including them, and say in your methods what you did: exclude a failed library, or keep it and flag it. Neither sample looks wrong in its own report; only the table across samples shows them. That is the Week 2 habit, and if such a sample sat in one group only, it could create a difference between groups on its own.
:::

**Checkpoint 4.** Everyone has the per-sample table for the cohort, with its outliers identified.

---

## Takeaways

| Task | How |
|---|---|
| Profile reads | nf-core/taxprofiler: a samplesheet, plus a database sheet whose `db_params` hold each tool's settings |
| Compare settings in one run | list the same database under different `db_name`s, for example two Kraken2 confidence values |
| Re-estimate abundance | a Bracken row: `--confidence 0.1;-r <read length> -l G` |
| Remove human reads | `perform_shortread_hostremoval` with the human genome and its Bowtie2 index |
| Read a Kraken2 report | rank code in column 4: `U`, `R`, `S`; clade reads in column 2 |
| Check that a run succeeded | `nextflow log` in its working directory |

**Three things to carry forward:**

1. A profile is a statement about a database and its settings. Report both, with the classified fraction.
2. Look across samples before trusting any one of them: a failed library is obvious in a table and invisible in its own report.
3. A profile gives each taxon's share of the sample, not its amount: as in Lab 10A, a share can rise because everything else fell.
