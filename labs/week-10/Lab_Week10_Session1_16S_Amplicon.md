# Week 10 Session 1: From Amplicon Reads to an ASV Table

Applied Bioinformatics - Tufts University Department of Biology

> A ZymoBIOMICS mock community of eight bacteria, diluted threefold eight times, from undiluted (D0) to 1:6,561 (D8), plus an extraction blank. Because you know what every sample should contain, every unexpected read is an error or a contaminant. You will denoise the reads, name what you find, watch contamination take over as the starting DNA falls, and then ask what the numbers on your barplot actually are.

> **Work through Part 1, then submit the denoising job as soon as you have chosen your truncation lengths.** It runs while you answer the questions.

---

## Before You Start

Start VS Code on a compute node, as in Week 1. In [OnDemand](https://ondemand-prod.pax.tufts.edu/), open **Interactive Apps** > **VS Code**, request partition `batch`, **8 cores, 32 GB memory, 3 hours**, and click **Launch**. When the session is running, click **Connect to VS Code** and open a terminal from the menu (**☰** > **Terminal** > **New Terminal**). Run every command in this lab in that terminal.

```bash
hostname                      # must NOT say login-p0x
```

When `hostname` shows a compute node, not a login node, continue in that terminal:

```bash
export COURSE=/cluster/tufts/c27sp1bio0196
export MYWORK="$COURSE/$USER"
export SHARED=$COURSE/shared/wk10
export AMP=$SHARED/amplicon
export REF=$COURSE/shared/reference

mkdir -p $MYWORK/week-10/session-01/logs && cd $MYWORK/week-10/session-01
export TMPDIR=$MYWORK/week-10/session-01/tmp && mkdir -p $TMPDIR
```

`$COURSE` is the shared course allocation, `$MYWORK` is your own directory in it, `$SHARED` holds this week's staged data, and `$REF` holds the course's reference databases. You read both but do not change them. QIIME 2 writes large temporary files, so `TMPDIR` points them at a folder of your own rather than the compute node's small `/tmp`.

Load QIIME 2, this exact release: the classifier you will use in Part 4 was trained with it, and works only with the release it was trained with.

```bash
module load qiime2/2026.10
export PYTHONNOUSERSITE=1
qiime info | head -4
```

`PYTHONNOUSERSITE=1` stops Python from loading packages you may have installed yourself with `pip install --user`. A newer copy of one of them can break QIIME 2's command line with a long Python error.

The module also provides `biom`, which you will use at the end. Every QIIME 2 output is either a `.qza` (data) or a `.qzv` (a visualization). To open a `.qzv`, download it through OnDemand (**Files**) and drag it onto [view.qiime2.org](https://view.qiime2.org): nothing is installed, and the file never leaves your computer.

```bash
head -4 $AMP/metadata.tsv
```

Note the columns: `sample_type` (`mock` for D0 to D8, `blank` for the extraction blank), `dilution` (how many times the mock was diluted) and `dna_ng_ul`, the DNA concentration measured before library preparation. You will come back to all three.

The data are real: Karstens et al. (2019, *mSystems* 4:e00290-19), SRA study SRP155048, the V4 region sequenced on an Illumina MiSeq as 2 × 251 bp read pairs. They were downloaded for you in advance with nf-core/fetchngs, the pipeline you used in Week 1, and staged in `$AMP`, so you start directly from the reads.

---

## Part 1: Import, Check The Primers, And Look Before You Denoise

### 1.1 Import

```bash
qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path $AMP/manifest.tsv \
  --input-format PairedEndFastqManifestPhred33V2 \
  --output-path demux.qza
```

### 1.2 Check For Primers Before Removing Them

Primer sequence is not biology: left in the reads, it distorts the error model that DADA2 learns. But public data are deposited both with and without their primers, so look before you trim. These reads were amplified with the Earth Microbiome Project primers for V4, 515F `GTGYCAGCMGCCGCGGTAA` and 806R `GGACTACNVGGGTWTCTAAT`:

```bash
# of the first 1,000 forward reads in each sample, how many start with 515F?
for f in $AMP/fastq/*_R1.fastq.gz; do
  printf "%-6s " "$(basename $f _R1.fastq.gz)"
  zcat "$f" | awk 'NR % 4 == 2 && NR <= 4000' | grep -c -E '^GTG[CT]CAGC[AC]GCCGCGGTAA'
done
```

The pattern spells out the primer's ambiguous bases: `Y` is C or T, and `M` is A or C.

**Question 1.** How many reads start with the primer? What would `qiime cutadapt trim-paired --p-discard-untrimmed`, which keeps only the reads in which it finds the primer, have done to these data?

::: Answer
Close to none: these reads were deposited with their primers already removed, by the sequencer's own software, as the paper's methods state. Trimming with `--p-discard-untrimmed` would have discarded nearly every read, and nothing would have errored: you would only have found out when the samples came back almost empty.

In this lab's test run, none of the first 1,000 forward reads in any sample started with 515F, and cutadapt with `--p-discard-untrimmed` kept between 0 and 9 read pairs per sample, out of 62,505 to 453,139.

So for these data there is nothing to trim, and the next steps use `demux.qza` directly. For reads that do start with their primers, this is the command that removes them:

```bash
qiime cutadapt trim-paired \
  --i-demultiplexed-sequences demux.qza \
  --p-front-f GTGYCAGCMGCCGCGGTAA \
  --p-front-r GGACTACNVGGGTWTCTAAT \
  --p-discard-untrimmed --p-cores 8 \
  --o-trimmed-sequences trimmed.qza \
  --o-stats trim-stats.qza
```
:::

### 1.3 Look At The Reads

```bash
qiime demux summarize --i-data demux.qza --o-visualization demux.qzv
qiime tools export --input-path demux.qzv --output-path demux_summary

# reads per sample, fewest first
awk -F'\t' 'NR>1 {print $2"\t"$1}' demux_summary/per-sample-fastq-counts.tsv | sort -n | head -6
```

Now open `demux.qzv` and look at the **Interactive Quality Plot**: download the file through OnDemand (**Files**) and drag it onto [view.qiime2.org](https://view.qiime2.org). It is FastQC's per-base quality panel from Week 2, with one difference: the numbers you read off it go straight into the next command.

The same numbers are in the exported summary, so you can read them as a table too. Every tenth base, this prints the median quality and the lower quartile, the 25th percentile:

```bash
for dir in forward reverse; do
  echo "== $dir   base: median / lower quartile"
  awk -F'\t' '$1 == "50%" {for (i = 2; i <= NF; i++) m[i] = $i}
              $1 == "25%" {for (i = 2; i <= NF; i++) q[i] = $i; n = NF}
              END {for (i = 2; i <= n; i += 10) printf "%d: %s / %s\n", i - 1, m[i], q[i]}' \
    demux_summary/${dir}-seven-number-summaries.tsv
done
```

The quality summary is drawn from 10,000 reads chosen at random, so a few values may differ by a point from a neighbour's, or from your own next run. A quality of 30 means one error in 1,000 bases, and 20 means one in 100. Look for where the median falls and stays down, not for a brief dip: the first few bases of amplicon reads are often lower, because every read starts with almost the same sequence, which is hard for the sequencer to call.

**Question 2.** Do the read counts fall as the mock is diluted? Does the blank have the fewest reads?

::: Answer
Not in proportion. The mock was diluted 6,561-fold from D0 to D8, but the read counts differ only about seven-fold, from about 63,000 read pairs (D7) to 453,000 (D2). The two most diluted samples do have the fewest, but nowhere near 6,561 times fewer. And the blank has almost as many reads as the undiluted mock: about 416,000 read pairs against 427,000.

Before sequencing, every PCR product was diluted to the same concentration and pooled in equal volumes, so each library, the blank included, was given a similar share of the run. So read depth says nothing about how much DNA a sample started with: that is what the `dna_ng_ul` column measured, and Part 5 uses it.
:::

**Question 3.** Pick a forward truncation length `F` and a reverse length `R` from the quality plot. Then check them: what do `F` and `R` have to satisfy for the pairs to merge?

::: Answer
The V4 region between these primers is about 253 bp, and DADA2 needs at least 12 bp of overlap to merge a pair. So:

`F + R − 253 ≥ 12`, plus a margin of 20 or so for length variation, so `F + R` should be at least about 285.

The reads are 251 bases and carry no primer, so neither number can be more than 251. Within those limits, truncate where the median quality falls and stays down.

In these data the forward median stays at 30 or above to about base 225, and the reverse median to about base 195, apart from brief dips at bases 151 and 171; as usual, the reverse reads fall first. Truncating there, for example `F = 220, R = 190`, leaves plenty of overlap (220 + 190 = 410) and is close to the 230 and 210 the authors of this dataset used.

Shorter also works, as long as `F + R` stays above about 285. This lab's test run used `F = 180, R = 110` (290, about 37 bases of overlap), and 78–89% of each sample's reads merged (Part 3). Truncation does not change what you end up with: a merged pair always spans the whole amplicon of about 253 bases. It only decides how much the two reads overlap, and how many low-quality tail bases DADA2's quality filter has to judge.

Truncating both reads hard because the plot "looks bad" is the classic mistake: the reads stop overlapping, and most of them are lost at merging. Part 3 shows whether your choice worked: a low merged percentage means too little overlap.
:::

> **CHECKPOINT 1** — You have `demux.qza`, and two truncation lengths written down that you can defend.

---

## Part 2: Denoise, As A Job

```bash
cat > denoise.sh <<'EOF'
#!/bin/bash
#SBATCH --job-name=dada2
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
: "${TRUNC_F:?set TRUNC_F before submitting}"
: "${TRUNC_R:?set TRUNC_R before submitting}"

module load qiime2/2026.10
export PYTHONNOUSERSITE=1
export COURSE=/cluster/tufts/c27sp1bio0196
export MYWORK="$COURSE/$USER"
export TMPDIR=$MYWORK/week-10/session-01/tmp && mkdir -p $TMPDIR
cd $MYWORK/week-10/session-01

qiime dada2 denoise-paired \
    --i-demultiplexed-seqs demux.qza \
    --p-trunc-len-f $TRUNC_F --p-trunc-len-r $TRUNC_R \
    --p-n-threads ${SLURM_CPUS_PER_TASK} \
    --o-table table.qza \
    --o-representative-sequences rep-seqs.qza \
    --o-denoising-stats stats.qza \
    --o-base-transition-stats base-transition-stats.qza
EOF
```

Besides the table, the sequences and the statistics, DADA2 writes `base-transition-stats.qza`, a record of the error model it learned from your reads. You will not need it today.

Fill in your two numbers, then submit:

```bash
export TRUNC_F=      # your forward truncation length
export TRUNC_R=      # your reverse truncation length

bash -n denoise.sh
DADA2_JOB=$(sbatch --parsable --export=ALL,TRUNC_F=$TRUNC_F,TRUNC_R=$TRUNC_R denoise.sh)
printf '%s\n' "$DADA2_JOB" > dada2_job_id.txt
squeue -j "$DADA2_JOB"
```

The script refuses to run if either number is empty, so a forgotten value fails immediately instead of after the job has queued.

**Question 4.** Your neighbour read the same quality plot and chose different numbers. Whose reads will merge better, and how could you tell without rerunning?

::: Answer
You can tell from the arithmetic in Question 3. If either pair of numbers leaves less than about 30 bp of overlap, that pair will lose reads at merging. If both leave plenty of overlap, the one that cut more of the low-quality tail will usually keep slightly more reads through denoising.

The general point: this choice can be checked before you run anything, and should be.
:::

**Question 5.** Why must samples from different sequencing runs be denoised separately?

::: Answer
DADA2 learns an error model from the data, and every run has its own error profile. Pooling runs would fit one model to two different error processes, which fits neither well. Denoise each run separately with the same settings, then merge the feature tables.
:::

> **CHECKPOINT 2** — Your denoising job is queued, and its ID is saved.

---

## Part 3: Where The Reads Went

```bash
squeue -j "$(cat dada2_job_id.txt)"
ls -lh table.qza rep-seqs.qza stats.qza
```

If the job failed, read `logs/dada2_*.err` and fix it. If time is short, use the staged results: `cp $SHARED/fallback/{table,rep-seqs,stats}.qza .`

```bash
qiime tools export --input-path stats.qza --output-path stats
awk -F'\t' 'NR>2 {printf "%-12s %7d  merged %5.1f%%  kept %5.1f%%%s\n", $1, $2, $7, $9, ($9 < 50 ? "   <-- check" : "")}' stats/stats.tsv
```

**Question 6.** Look at the merged column first. What fraction of input reads survived to the end, and if any sample is flagged, what went wrong?

::: Answer
A healthy run keeps roughly 60–80% of input reads through to non-chimeric. With `F = 180, R = 110`, this run merges 78–89% of each sample's reads and keeps 72–86% to the end, so no sample is flagged. The gap between the merged and kept percentages, up to about 11 points, is the reads removed as chimeras.

A large drop between the denoised and merged columns means the truncation left too little overlap: change `TRUNC_F` and `TRUNC_R` and resubmit, which is the only fix.

Here even D7, D8 and the blank keep more than 70%. If, in another run, the blank or the most diluted samples are flagged while D0 is not, look at the denoised and chimera columns as well as merging: libraries made from very little DNA carry more noise and more chimeras. That is not a truncation problem.

Note what did not happen: nothing errored. A failed merge produces a perfectly good-looking ASV table with fewer reads in it, and this table is the only evidence.
:::

> **CHECKPOINT 3** — Everyone has a feature table and has checked where the reads went.

---

## Part 4: Name The ASVs

```bash
qiime feature-classifier classify-sklearn \
  --i-classifier $REF/silva-v4-classifier.qza \
  --i-reads rep-seqs.qza \
  --o-classification taxonomy.qza

qiime taxa barplot --i-table table.qza --i-taxonomy taxonomy.qza \
  --m-metadata-file $AMP/metadata.tsv --o-visualization barplot.qzv
```

This uses one job on purpose: each parallel job loads its own copy of the classifier, and several copies can exhaust a node's memory.

How far down did the names go?

```bash
qiime tools export --input-path taxonomy.qza --output-path taxonomy
awk -F'\t' 'NR>1 {n++; if ($2 ~ /g__[^;]+/) g++; if ($2 ~ /s__[^;]+/) sp++}
  END {printf "%d ASVs: %.0f%% named to genus, %.0f%% to species\n", n, 100*g/n, 100*sp/n}' taxonomy/taxonomy.tsv
```

**Question 7.** Why is the species figure what it is, and why is "named to genus" still generous?

::: Answer
The classifier is trained on SILVA's V4 region without species labels, so the species figure is zero by design. Many species share an identical V4 sequence, and SILVA's own standard classifiers now leave species out. Genus is the working limit for 253 bp. In this lab's test run, 84% of 2,283 ASVs were named to genus and none to species. That is also a lot of ASVs for a mock of eight species: most of them must come from somewhere other than the mock, which is Part 5's subject.

"Named to genus" is generous because some genus labels are placeholders, such as `g__uncultured`, which name a database entry rather than an organism. Unassigned and placeholder names are honest results about the reference database. Draw your figures at genus level.
:::

> **CHECKPOINT 4** — Everyone has `taxonomy.qza` and `barplot.qzv`.

---

## Part 5: The Blank, The Mock, And The Dilution Series

Open `barplot.qzv`, set the level to 6 (genus), and sort the samples by `dilution`. Then collapse the table to genus and export it, so you can check what you see:

```bash
qiime taxa collapse --i-table table.qza --i-taxonomy taxonomy.qza \
  --p-level 6 --o-collapsed-table genus.qza
qiime tools export --input-path genus.qza --output-path genus
biom convert -i genus/feature-table.biom -o genus.tsv --to-tsv
```

### 5.1 What Is In The Blank?

```bash
# reads in the blank, how many of the nine mock samples contain the taxon, taxon
awk -F'\t' 'function name(s,  n, t, j, x) {n = split(s, t, ";"); for (j = n; j > 1 && t[j] ~ /^[a-z]*__$/; j--); x = t[j]; sub(/^[a-z]+__/, "", x); return (j < n ? x " (genus unresolved)" : x)}
  NR==2 {for (i=2;i<=NF;i++) if ($i == "blank") b=i; next}
  NR>2 && $b>0 {n=0; for (i=2;i<=NF;i++) if (i!=b && $i>0) n++
                printf "%8d  %d of 9  %s\n", $b, n, name($1)}' genus.tsv | sort -k1,1nr | sed -n '1,12p'
```

The columns are the taxon's reads in the blank, how many of the nine mock samples (D0 to D8) also contain it, and its name. When the classifier could not name a genus, the taxon is labelled by the deepest rank it could name, such as "Enterobacteriaceae (genus unresolved)".

**Question 8.** Which taxa dominate the blank, and what kind of organisms are they? Where could their DNA have come from, given that the blank never held a sample? What does the second column add?

::: Answer
In this lab's test run, the top of the blank is not the reagent bacteria you might expect. It is human gut bacteria: *Bacteroides*, *Faecalibacterium*, *Blautia*, *Roseburia*, *Agathobacter* and groups of Prevotellaceae and Lachnospiraceae. These are strict anaerobes that cannot grow in a reagent bottle, so their DNA most likely came from other samples, probably stool, handled or sequenced alongside this experiment: cross-contamination between wells, tubes or barcodes. `Incertae_Sedis`, Latin for "of uncertain placement", is a placeholder like `uncultured` (Question 7), not a genus.

The second column shows that the same taxa are in 7 to 9 of the 9 mock samples too: contamination did not enter the blank alone, it entered almost every sample. Section 5.3 measures how much it matters. One taxon could be either kind: Lactobacillaceae (genus unresolved) is the family of the mock's *L. fermentum*, but also of gut lactobacilli.

So contamination comes from other samples as well as from reagents, and a list of known reagent genera is a starting point, not a checklist. In a real study you do not know the true composition, so you cannot sort taxa this way: a taxon in your blanks cannot be called a finding until something independent supports it.
:::

### 5.2 Does The Mock Look Like The Mock?

D0 is the undiluted mock. List what it is made of, then the eight species Zymo put in it, with the share of 16S copies each should contribute:

```bash
# what D0, the undiluted mock, is made of: every taxon with at least 0.5% of its reads
awk -F'\t' 'function name(s,  n, t, j, x) {n = split(s, t, ";"); for (j = n; j > 1 && t[j] ~ /^[a-z]*__$/; j--); x = t[j]; sub(/^[a-z]+__/, "", x); return (j < n ? x " (genus unresolved)" : x)}
  NR==2 {for (i=2;i<=NF;i++) if ($i == "D0") c=i; next}
  NR>2 {tot += $c; v[name($1)] += $c}
  END {for (x in v) if (v[x] >= 0.005*tot) printf "%6.1f%%  %s\n", 100*v[x]/tot, x}' genus.tsv | sort -rn

awk -F'\t' 'NR==1 {printf "%-32s %8s  %s\n", "species", "expected", "family"; next}
  {printf "%-32s %7.1f%%  %s\n", $1, 100*$2, $3}' $AMP/mock_expected.tsv
```

The classifier names a genus only when it is confident; otherwise it stops at the deepest rank it can name. SILVA 138.2 also uses some names you may not know: *Lactobacillus fermentum* is now *Limosilactobacillus fermentum*, and the phyla Firmicutes and Proteobacteria are now Bacillota and Pseudomonadota.

**Question 9.** Match each line of D0's list to a species in the mock. Which members are over-represented, which under-represented, and what could cause it?

::: Answer
Together, D0's lines account for almost all of its reads, so the undiluted mock is nearly pure mock. Matched to the species (from one run of this lab):

| D0's taxon | Share | Mock member | Expected |
|---|---|---|---|
| *Escherichia-Shigella* and Enterobacteriaceae (genus unresolved) | 26.1% + 25.3% | *E. coli* and *S. enterica* | 20.5% together |
| *Limosilactobacillus* | 24.4% | *L. fermentum* | 18.4% |
| *Pseudomonas* | 9.6% | *P. aeruginosa* | 4.2% |
| Bacillaceae (genus unresolved) | 6.3% | *B. subtilis* | 17.4% |
| *Listeria* | 4.6% | *L. monocytogenes* | 14.1% |
| Lactobacillales (genus unresolved) | 2.5% | most likely *E. faecalis* | 9.9% |
| *Staphylococcus* | 1.2% | *S. aureus* | 15.5% |

Two things are going on.

- **Naming limits.** *Escherichia* and *Salmonella* have nearly identical V4 sequences, so the classifier names some reads *Escherichia-Shigella* and stops at the family for the rest; *Bacillus* and *Enterococcus* reads stop at the family or the order the same way. A classifier that stops early is being honest about what a short V4 sequence can tell apart.
- **Real bias.** Zymo's expected values already account for 16S copy number, so the remaining differences come from the workflow. The Gram-negative members, *E. coli*, *Salmonella* and *Pseudomonas*, are over-represented about 2.5-fold. Four of the five tough-walled Gram-positive members are under-represented, *Staphylococcus* more than tenfold, because their cells break open less easily during extraction; PCR and primer bias add to it. *L. fermentum* is the exception.

None of this is a bug in your pipeline. It is the size of the bias your workflow has, measured. That is why a mock belongs on every run.
:::

### 5.3 Watch The Contamination Grow

Each sample from D1 on was diluted threefold from the one before, so D8 started with 6,561 times less mock DNA than D0. What share of each sample's reads comes from outside the mock? Here the undiluted mock defines the mock: every taxon that makes up at least 0.5% of D0 counts as mock, and everything else is outside it.

```bash
echo "sample  dilution  DNA(ng/uL)  reads outside the mock"
awk -F'\t' 'FNR==1 {f++}
  f==1 {if (FNR>1) {dil[$1]=$3; dna[$1]=$4}; next}
  f==2 && FNR==2 {for (i=2;i<=NF;i++) if ($i == "D0") c=i; next}
  f==2 && FNR>2 {d0[FNR]=$c; t0+=$c; next}
  f==3 && FNR==2 {for (i=2;i<=NF;i++) id[i]=$i; n=NF; next}
  f==3 && FNR>2 {mock = (d0[FNR] >= 0.005*t0)
                 for (i=2;i<=n;i++) {tot[i]+=$i; if (!mock) out[i]+=$i}}
  END {for (i=2;i<=n;i++) printf "%-6s  %8s  %10s  %6.2f%%\n", id[i], dil[id[i]], dna[id[i]], 100*out[i]/tot[i]}' \
  $AMP/metadata.tsv genus.tsv genus.tsv
```

**Question 10.** How does that share change down the series, and why? What does it mean for real samples that start with little DNA?

::: Answer
It climbs steadily down the series. In this lab's test run, taxa outside the mock made up 0.1% of D0, 2.3% of D2, 12.8% of D4, 29% of D5, 55–64% of D6 and D7, 81% of D8 and 98% of the blank. Until it dominates, each threefold dilution raises it two- to four-fold.

Contaminating DNA enters each sample in roughly the same small amount, while the mock's own DNA shrinks threefold at every step. So the contaminants' share grows as the real DNA falls, and the blank, with no sample DNA at all, is where the series ends. The amount is only roughly the same, because cross-contamination depends on what was handled nearby, which is why D6 can come out higher than D7.

Read counts cannot show this, because every library was pooled at the same concentration; only the shares and the starting DNA can. That inverse relationship between a genus's share and the starting DNA is exactly what decontam's frequency method tests. NanoDrop readings this low are imprecise, which is why D8 can read slightly higher than D7.

Real low-biomass samples, such as urine, skin, air or tissue, sit at the D7 and D8 end. Without blanks, you would read their contaminants as their microbiome. Defining the mock by D0 avoids name matching, but it is not perfect: a contaminant from the same genus as a mock member counts as mock, and a mock member too rare in D0 to reach 0.5% counts as outside it.
:::

### 5.4 What Is On The Y-Axis?

Take D0, and imagine its most abundant taxon quadrupled while nothing else changed at all:

```bash
awk -F'\t' 'function name(s,  n, t, j, x) {n = split(s, t, ";"); for (j = n; j > 1 && t[j] ~ /^[a-z]*__$/; j--); x = t[j]; sub(/^[a-z]+__/, "", x); return (j < n ? x " (genus unresolved)" : x)}
  NR==2 {for (i=2;i<=NF;i++) if ($i == "D0") c=i; next}
  NR>2 {g[NR]=name($1); x[NR]=$c; tot+=$c; if ($c>max) {max=$c; top=NR}}
  END {print "D0: share of reads, before and after its top taxon quadruples"
       nt = tot + 3*max
       for (r in x) if (x[r] >= 0.03*tot)
         printf "  %-40s %5.1f%%  ->  %5.1f%%\n", g[r], 100*x[r]/tot, 100*(r==top ? 4*x[r] : x[r])/nt}' genus.tsv
```

**Question 11.** Only one genus changed. What happened to every other genus's share, and what does that mean for a barplot that seems to show a genus "decreasing"?

::: Answer
Every other genus's share fell, though their counts did not change at all. Everything on the barplot sums to one, so one real increase produces an apparent decrease in everything else.

So a genus that looks lower in one sample than another may have decreased, or something else may have increased, and sequencing alone cannot tell you which. The same happens down the dilution series: the mock genera's shares fall not because the mock changed, but because contaminants take up more of the total. That is the compositional problem from the lecture, and it applies just as much to the shotgun profiles in Session 2, which are shares too.
:::

> **CHECKPOINT 5** — Everyone can say what their blank contains, how far the mock is off, how the contamination grows down the series, and what is on the y-axis.

---

## Takeaways

| Task | Command |
|---|---|
| Import paired reads | `qiime tools import --type 'SampleData[PairedEndSequencesWithQuality]'` |
| Check for primers | count reads that start with the primer; trim with `qiime cutadapt trim-paired` only if they are there |
| Choose truncation | `qiime demux summarize`, then F + R − 253 ≥ 12 plus a margin |
| Denoise | `qiime dada2 denoise-paired`, as a batch job |
| Check where reads went | export `stats.qza`; read the merged column first |
| Name and plot | `qiime feature-classifier classify-sklearn`, `qiime taxa barplot` |
| Get a plain table | `qiime taxa collapse`, export, `biom convert --to-tsv` |

**Four things to carry forward:**

1. Truncation length is the decision that matters, and it can be checked with arithmetic before you run anything.
2. Look at what your reads contain before you trim them. These were deposited without their primers, and trimming would have discarded nearly every read without an error.
3. Contaminating DNA arrives in roughly the same amount in every sample, so its share grows as the sample's own DNA falls. A genus in your blanks cannot be a finding until something independent supports it.
4. Everything on a barplot sums to one. One genus increasing makes every other genus look as if it decreased.
