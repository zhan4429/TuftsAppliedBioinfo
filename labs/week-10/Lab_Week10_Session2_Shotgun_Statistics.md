# Week 10 Session 2: Shotgun Profiles and Genomes with nf-core Pipelines

Applied Bioinformatics - Tufts University Department of Biology

> You will run two nf-core pipelines from Open OnDemand: nf-core/taxprofiler, to find out who is in six stool metagenomes, and nf-core/mag, to recover genomes from two of them. In class you prepare the inputs and launch both runs. After class you read what they produced, then look at the same results for the whole cohort.

---

## Before You Start

```bash
srun --partition=batch --nodes=1 --ntasks=1 --cpus-per-task=2 \
  --mem=8G --time=03:00:00 --pty bash
hostname
```

When `hostname` shows a compute node, not a login node, continue in that shell:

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
- `cohort/`: the results of the same two pipelines run on all 55 samples, for Parts 5 and 6

You will launch the pipelines from Open OnDemand apps. Each app turns a pipeline's parameters into a form and submits the run as a job for you. Use the shell only to write the input files and, after class, to read the results.

---

## The Two Pipelines

A shotgun metagenome is the DNA of a whole sample, broken at random and sequenced: millions of short reads from hundreds of species, mixed together, with nothing to say which genome each read came from. There are two ways to make sense of them, and today you use one nf-core pipeline for each.

![Two pipelines start from the same Illumina stool reads. nf-core/taxprofiler cleans the reads, classifies each read with Kraken2, re-estimates genus abundance with Bracken, and produces a profile of taxa per sample. nf-core/mag cleans the reads, assembles them into contigs with MEGAHIT, groups the contigs into bins with MetaBAT2 and MaxBin2, and scores each bin with CheckM2.](assets/shotgun/two-pipelines.png)

*Figure 1. The same reads answer two different questions. taxprofiler judges each read on its own against a reference database; mag puts reads together into genomes without one. [Enlarge the diagram](assets/shotgun/two-pipelines.svg).*

You have met nf-core twice already: nf-core/fetchngs in Week 1 and nf-core/genomeassembler in Week 3. Today's pipelines work the same way: a pinned release, a fixed container for every tool, a samplesheet as input, and a record in `pipeline_info/` of what ran. What changes is how you launch them: a form in Open OnDemand instead of a `nextflow run` command.

### nf-core/taxprofiler: Who Is There, And How Much?

[nf-core/taxprofiler](https://nf-co.re/taxprofiler/2.0.1/) names the organisms in each sample and estimates their shares by comparing every read with a database built from reference genomes. It never joins reads together: each read is judged on its own.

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

### nf-core/mag: What Are Their Genomes?

[nf-core/mag](https://nf-co.re/mag/5.5.0/) builds genomes from the reads themselves, so it can recover organisms that no database holds. Its results are MAGs: metagenome-assembled genomes. It works in three stages.

1. **Assemble.** MEGAHIT joins overlapping reads into contigs, as hifiasm did for one yeast genome in Week 3. Here the contigs come from hundreds of genomes at once, and because short reads cannot span repeats, they are far shorter than Week 3's.
2. **Bin.** Binning sorts the contigs into groups, called bins, each meant to be one genome. It uses two signals. *Composition*: each genome has its own GC content and its own frequencies of short words such as `ACGT`, so contigs from one genome look alike. *Coverage*: the pipeline maps the reads back to the contigs, and contigs from one genome have similar read depth, which rises and falls together across samples. This is why both samples share group 0 in Part 1. MetaBAT2 and MaxBin2 each make their own set of bins from these signals.
3. **Score.** CheckM2 estimates each bin's completeness (how much of the genome is there) and contamination (how much of it comes from other genomes), using a model trained on thousands of known genomes. QUAST measures contiguity, as in Week 3.

The full pipeline can also assemble long reads or long and short reads together, run a second assembler (SPAdes), bin with six tools and merge their results (DAS Tool), check bins with BUSCO, CheckM and GUNC, name each bin's taxon (GTDB-Tk, CAT), annotate genes (Prokka) and find viruses (geNomad). Most of these run by default, so the form in Part 3 switches off the ones this lab does not need.

Today's run:

| Step | Tool | Folder in `results/` |
|---|---|---|
| Check read quality | FastQC | `QC_shortreads/fastqc/` |
| Trim adapters; drop low-quality reads | fastp | `QC_shortreads/fastp/` |
| Remove PhiX, Illumina's control DNA, and human reads | Bowtie2 | `QC_shortreads/remove_phix/`, `QC_shortreads/remove_host/` |
| Assemble each sample | MEGAHIT | `Assembly/MEGAHIT/` |
| Check each assembly | QUAST, ALE | `Assembly/MEGAHIT/QC/` |
| Predict genes on the contigs | Prodigal | `Annotation/Prodigal/` |
| Measure each contig's depth in each sample | Bowtie2, then MetaBAT2's depth tool | `GenomeBinning/depths/contigs/` |
| Group contigs into bins | MetaBAT2, MaxBin2 | `GenomeBinning/MetaBAT2/`, `GenomeBinning/MaxBin2/` |
| Score each bin | CheckM2, QUAST | `GenomeBinning/QC/` |
| One row per bin, with all its scores | the pipeline | `GenomeBinning/bin_summary.tsv` |
| One report for every sample and step | MultiQC | `multiqc/` |

The two answers do not replace each other. A profile counts reads, so it estimates how much of each taxon is present, but it says nothing about genomes the database lacks. A bin is a draft genome of one organism, but it says nothing reliable about abundance. Part 6 comes back to this.

---

## Part 1: Prepare The Inputs

An nf-core pipeline reads its samples from a samplesheet: a CSV file with one row per sample. nf-core/taxprofiler also reads a second sheet listing the databases to profile against, and with which settings.

### 1.1 The taxprofiler Samplesheet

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

### 1.3 The mag Samplesheet

```bash
printf "sample,group,short_reads_1,short_reads_2,long_reads,short_reads_platform\n" > mag_samplesheet.csv
for s in s01 s02; do
  printf "%s,0,%s,%s,,ILLUMINA\n" $s $D/reads/${s}_R1.fastq.gz $D/reads/${s}_R2.fastq.gz >> mag_samplesheet.csv
done
cat mag_samplesheet.csv
```

`group` gathers samples for binning: with both samples in group 0, nf-core/mag maps the reads of both samples to each sample's assembly, and contigs whose coverage rises and falls together across samples are more likely to come from one genome.

### 1.4 The Paths For The Forms

The forms need full paths, so print them:

```bash
HUMAN=$REF/GRCh38.primary_assembly.genome.fa
cat <<EOF
taxprofiler  working directory:            $W/taxprofiler
             input:                        $W/samplesheet.csv
             databases:                    $W/databases.csv
             outdir:                       $W/taxprofiler/results
             hostremoval_reference:        $HUMAN
             shortread_hostremoval_index:  $REF/GRCh38_bowtie2
mag          working directory:            $W/mag
             input:                        $W/mag_samplesheet.csv
             outdir:                       $W/mag/results
             host_fasta:                   $HUMAN
             host_fasta_bowtie2index:      $REF/GRCh38_bowtie2
             checkm2_db:                   $(ls $SHARED/checkm2/CheckM2_database/*.dmnd)
EOF
```

Keep this output open: you will copy from it into the forms.

Both pipelines remove human reads the same way: they align every read to the human genome, GRCh38 from GENCODE, and keep only the reads that do not align. Bowtie2 needs an index of the genome to align against. Building one for a whole human genome is slow, so it was built once for the class: the genome is `$REF/GRCh38.primary_assembly.genome.fa` and its index is in `$REF/GRCh38_bowtie2`. Without the index, every run would build its own.

**Checkpoint 1.** Everyone has `samplesheet.csv`, `databases.csv`, `mag_samplesheet.csv` and the list of paths.

---

## Part 2: Launch nf-core/taxprofiler From OnDemand

Open <https://ondemand-prod.pax.tufts.edu/>, open **Interactive Apps**, and choose **taxprofiler 2.0.1**, listed with the metagenomics apps.

The fields at the top of the form set up the job that runs Nextflow. Below them, each group of pipeline parameters has a checkbox: tick a group to show its fields. Fill in:

| Field | Set it to |
|---|---|
| Number of hours | `8` |
| Nextflow version | leave the default, the newest |
| Which Nextflow executor should be used? | `slurm` |
| Working directory | taxprofiler's `working directory` from your list |
| **Input/output options** (tick) | `input`, `databases` and `outdir` from your list |
| **Preprocessing short-read QC options** (tick) | `perform_shortread_qc`: `true` |
| **Preprocessing host removal options** (tick) | `perform_shortread_hostremoval`: `true`; `hostremoval_reference` and `shortread_hostremoval_index` from your list |
| **Profiling options** (tick) | `run_kraken2`: `true`; `run_bracken`: `true` |
| **Postprocessing and visualisation options** (tick) | `run_krona`: `true` |

Leave everything else at its default, with **Resume previous run** unticked, and click **Launch**.

With the `slurm` executor, the job you launched only runs Nextflow; every step in the taxprofiler table above becomes its own Slurm job, sized by the Tufts nf-core profile, for each sample and each row of your database sheet.

Once the session is running, its card shows **Open Pipeline Monitor**, for live task progress, and a link to `output.log`, the run's own log. If the run stops with an error, read the end of `output.log`, fix the cause, and launch again with **Resume previous run** ticked: finished steps are reused.

**Checkpoint 2.** Everyone has a taxprofiler session queued or running.

---

## Part 3: Launch nf-core/mag From OnDemand

Back in **Interactive Apps**, choose **mag 5.5.0**. Fill in:

| Field | Set it to |
|---|---|
| Number of hours | `24` |
| Nextflow version | leave the default, the newest; mag 5.5.0 needs 26.04 or later |
| Which Nextflow executor should be used? | `slurm` |
| Working directory | mag's `working directory` from your list |
| **Input/output options** (tick) | `input` and `outdir` from your list |
| **Quality control for short reads options** (tick) | `host_fasta` and `host_fasta_bowtie2index` from your list |
| **Taxonomic profiling options** (tick) | `skip_gtdbtk`: `true` |
| **Assembly options** (tick) | `skip_spades`: `true`; `skip_spadeshybrid`: `true` |
| **Gene prediction and annotation options** (tick) | `skip_prokka`: `true` |
| **Binning options** (tick) | `skip_concoct`, `skip_comebin`, `skip_metabinner` and `skip_semibin`: all `true` |
| **Bin quality check options** (tick) | `run_busco`: `false`; `run_checkm2`: `true`; `checkm2_db` from your list. Leave `checkm_db`, the field for the older CheckM, empty |

Leave everything else at its default and click **Launch**.

The `.dmnd` file goes in `checkm2_db`, with a **2**. If it lands in `checkm_db` instead, the run stops at once with `--checkm_db (...): '...uniref100.KO.1.dmnd' is not a directory, but a file`: move the path to `checkm2_db` and launch again.

`host_fasta` and its index are the same human genome taxprofiler uses. Leave **Reference genome options** unticked: with `host_fasta` set, the pipeline never reads `igenomes_base`. The skipped steps are the slow or unneeded ones: the SPAdes assembler, GTDB-Tk's taxonomy (its database is over 100 GB), Prokka's gene annotation, and four of the six binners. Each binner runs separately on every assembly, and two are enough to compare. CheckM2 replaces BUSCO as the bin check.

What remains is the mag table in **The Two Pipelines**. It runs for hours, so you will read it after class.

**Checkpoint 3.** Everyone has a taxprofiler session and a mag session queued or running. That is all for class time.

---

## After Class: Check The Runs

Get a compute node and set your paths again, as in **Before You Start**. A session card saying **Completed** does not prove the pipeline succeeded; Nextflow's own record does:

```bash
module load nextflow
cd $W/taxprofiler && nextflow log
cd $W/mag && nextflow log
cd $W
```

`STATUS` should read `OK` for your latest run in each. `ERR` means the run failed: open its `output.log` from the session card, as in Part 2.

---

## Part 4: Read Your Profiles

```bash
T=$W/taxprofiler/results
ls $T
```

### 4.1 What QC And Host Removal Took Away

Open `$T/multiqc/multiqc_report.html` through OnDemand (**Files**). Look at the **General Statistics** table, then the **fastp** and **Bowtie 2** sections: Bowtie 2 is the aligner that matched reads to the human genome.

**Question 1.** What share of each sample's reads did fastp remove, and what share of the rest aligned to the human genome? Why remove human reads before profiling, when the Kraken2 database contains the human genome and would simply call them human?

::: Answer
fastp usually removes a small share: reads that were too short after adapter trimming, or of low quality. The human share of stool is usually small too, but it varies between samples.

Removing human reads matters for two reasons. They are personal genetic data: a study shares its microbial reads, not its participants' genomes. And left in, they become a "taxon" in every profile: *Homo sapiens* would take a share of each sample that has nothing to do with its microbes, and shift every other taxon's relative abundance with it.
:::

### 4.2 One Sample, Two Confidence Settings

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

### 4.3 What Bracken Adds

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

**Checkpoint 4.** Everyone has compared the two confidence settings for s01 and listed its main genera.

---

## Part 5: The Whole Cohort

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
At the top of the table sit samples with far fewer read pairs than the rest. One, s50, was deposited with only about 17,000 reads, against a median of about 6 million: a library that largely failed. Its profile rests on so few reads that its rare taxa are noise, and its classified share can also be off.

Also look for a sample whose classified share is far below the others. Possible causes: reads from organisms the database does not hold, contamination, or a library problem.

Investigate before including them, and say in your methods what you did: exclude a failed library, or keep it and flag it. Neither sample looks wrong in its own report; only the table across samples shows them. That is the Week 2 habit, and if such a sample sat in one group only, it could create a difference between groups on its own.
:::

**Checkpoint 5.** Everyone has the per-sample table for the cohort, with its outliers identified.

---

## Part 6: How Good Are The Genomes?

nf-core/mag's bins, scored by CheckM2, placed in the MIMAG tiers: first for your two samples, then for the whole cohort.

```bash
for f in $W/mag/results/GenomeBinning/QC/checkm2_summary.tsv $D/cohort/checkm2_summary.tsv; do
  echo "== $f"
  awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) h[$i]=i; next}
    {c=$h["Completeness"]; x=$h["Contamination"]
     if (x >= 10)              t["not a genome (contamination 10%+)"]++
     else if (c > 90 && x < 5) t["high-quality candidate"]++
     else if (c >= 50)         t["medium-quality draft"]++
     else                      t["low-quality draft"]++}
    END {for (k in t) printf "%-36s %d\n", k, t[k]}' $f
done
```

And the cohort's best bins, with the numbers that answer Week 3's questions:

```bash
printf "bin\tcompleteness\tcontamination\tN50\tsize\n"
awk -F'\t' 'NR==1 {for (i=1;i<=NF;i++) h[$i]=i; next}
  $h["Contamination"] < 5 {print $h["Name"]"\t"$h["Completeness"]"\t"$h["Contamination"]"\t"$h["Contig_N50"]"\t"$h["Genome_Size"]}' \
  $D/cohort/checkm2_summary.tsv | sort -t "$(printf '\t')" -k2,2nr | sed -n '1,8p'
```

**Question 6.** Why are the best bins only high-quality *candidates*, and which of Week 3's three questions has no column in this table at all?

::: Answer
MIMAG's high-quality tier also requires the 23S, 16S and 5S rRNA genes and at least 18 tRNAs. CheckM2 does not check those, and short-read assemblies usually lose the rRNA operons, because they are repetitive and shared between organisms. Long-read MAGs keep them, which is one reason they reach this tier far more often.

The missing question is correctness. You have contiguity (N50, and in the full table the contig count), completeness, and contamination, which is new. There is no base-level quality, because there is no clean set of reads from one organism to measure it against.
:::

**Question 7.** The profile in Part 4 lists far more genera than there are good bins. Why, and could you use each bin's read coverage as its abundance?

::: Answer
Recovery favours abundant, simple, strain-poor organisms. Rare members, and species with several co-occurring strains, do not assemble into good bins, so a set of MAGs is not a census.

And no: a MAG's coverage is not its abundance in the community, and forty MAGs do not mean forty organisms. Use the profile from taxprofiler for abundance and the bins for genomes, and keep the two answers separate.
:::

**Checkpoint 6.** Everyone can place a bin in a MIMAG tier and say what the tier cannot tell you.

---

## Takeaways

| Task | How |
|---|---|
| Profile reads | nf-core/taxprofiler: a samplesheet, plus a database sheet whose `db_params` hold each tool's settings |
| Compare settings in one run | list the same database under different `db_name`s, for example two Kraken2 confidence values |
| Re-estimate abundance | a Bracken row: `--confidence 0.1;-r <read length> -l G` |
| Remove human reads | `perform_shortread_hostremoval` with the human genome and its Bowtie2 index |
| Read a Kraken2 report | rank code in column 4: `U`, `R`, `S`; clade reads in column 2 |
| Recover genomes | nf-core/mag: MEGAHIT, MetaBAT2 and MaxBin2, scored by CheckM2 |
| Check that a run succeeded | `nextflow log` in its working directory |

**Three things to carry forward:**

1. A profile is a statement about a database and its settings. Report both, with the classified fraction.
2. Look across samples before trusting any one of them: a failed library is obvious in a table and invisible in its own report.
3. A MAG is an assembly: contiguity, completeness and contamination can be measured, correctness largely cannot, and coverage is not abundance.
