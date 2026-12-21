# Week 4 Session 2: Variant Calling

Applied Bioinformatics - Tufts University Department of Biology

> Today you use a haploid model for the S288C nuclear genome and investigate places where the BGISEQ reads disagree with your HiFi assembly. The model is an analysis assumption; read support and sample identity still matter.

> **Read Part 1 first and submit the caller immediately.** It runs while you do the rest of the lab.

---

## Before You Start

Start VS Code on a compute node, as in Week 1. In [OnDemand](https://ondemand-prod.pax.tufts.edu/), open **Interactive Apps** > **VS Code**, request partition `batch`, **8 cores, 32 GB memory, 3 hours**, and click **Launch**. When the session is running, click **Connect to VS Code** and open a terminal from the menu (**☰** > **Terminal** > **New Terminal**). Run every command in this lab in that terminal.

```bash
hostname
```

When `hostname` shows a compute node, not a login node, continue in that terminal:

```bash
export COURSE=/cluster/tufts/c27sp1bio0196
export MYWORK="$COURSE/$USER"
export SHARED=$COURSE/shared/wk4

mkdir -p $MYWORK/week-04/session-02/logs && cd $MYWORK/week-04/session-02

# Tuesday's reference and alignment
S1=$MYWORK/week-04/session-01
cp $S1/asm.fa .
ln -sf $S1/sample.bam sample.bam
ln -sf $S1/sample.bam.bai sample.bam.bai
ls -lhL asm.fa sample.bam sample.bam.bai

module load samtools bcftools htslib gatk mosdepth
module list
```

If Tuesday's alignment is missing, use the staged set. Its files belong together, so take all of them:

```bash
cp $SHARED/fallback/asm.fa .
ln -sf $SHARED/fallback/sample.bam sample.bam
ln -sf $SHARED/fallback/sample.bam.bai sample.bam.bai
```

---

### Dataset Identity Matters

The [BGISEQ BioSample](https://www.ebi.ac.uk/ena/browser/api/xml/SAMN24477750) and
[HiFi BioSample](https://www.ebi.ac.uk/ena/browser/api/xml/SAMN24477612) both identify
**S288C**, but they are separate samples, collected almost a year apart. A difference
between the reads and the assembly could be an assembly error, a real difference
between the two cultures, or a mapping artifact. Treat every call as a candidate to
investigate, not as a correction to make. Section 3.4 shows how different the two samples turn out to be.

## Part 1: Submit The Caller, Now

### 1.1 The Files Every Caller Expects

```bash
samtools faidx asm.fa
gatk CreateSequenceDictionary -R asm.fa -O asm.dict 2> logs/dict.log
ls asm.fa.fai asm.dict
```

`asm.fa.fai` lets tools jump to any position in the assembly; `asm.dict` lists each contig's name and length for GATK.

### 1.2 GATK HaplotypeCaller, Haploid

`--sample-ploidy 1` tells HaplotypeCaller that the genome has one copy of each chromosome. Without it, GATK assumes two copies, as in a human.

```bash
cat > gatk.sh <<'EOF'
#!/bin/bash
#SBATCH --job-name=gatk_hc
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

export COURSE=/cluster/tufts/c27sp1bio0196
export MYWORK="$COURSE/$USER"
module load gatk
set -euo pipefail
cd $MYWORK/week-04/session-02
mkdir -p "tmp/gatk_$SLURM_JOB_ID"

gatk --java-options "-Xmx12g -Djava.io.tmpdir=$PWD/tmp/gatk_$SLURM_JOB_ID" HaplotypeCaller \
  -R asm.fa -I sample.bam -O calls.vcf.gz \
  --sample-ploidy 1 \
  --native-pair-hmm-threads ${SLURM_CPUS_PER_TASK}
EOF

bash -n gatk.sh
GATK_JOB=$(sbatch --parsable gatk.sh)
echo "$GATK_JOB" > caller_job_id.txt
squeue -j "$GATK_JOB"
```

> Check back at Part 3.

**Question 1.** What does `--sample-ploidy 1` change about how HaplotypeCaller reports a site, and what does it not change?

<details>
<summary>Answer</summary>

A haploid genotype has one allele number: `0` means reference, `1` the first alternative, and `2` a second alternative if the record has one. In this lab we select sites with exactly one alternative allele, so a non-reference genotype is `1`. Ploidy changes the genotype model and can change call confidence and which variants are reported. It does not change the reads: disagreement among them remains visible in the allele depths.

</details>

**Checkpoint 1.** The job is queued and its ID saved.

---

## Part 2: Read A VCF While It Runs

Call 500 kb of the largest contig interactively, with the same haploid setting:

```bash
LARGEST=$(sort -k2,2nr asm.fa.fai | head -1 | cut -f1)
echo "$LARGEST"
gatk HaplotypeCaller -R asm.fa -I sample.bam -L ${LARGEST}:1-500000 \
  --sample-ploidy 1 -O peek.vcf.gz 2> logs/peek.log

bcftools view -m 2 -M 2 -v snps peek.vcf.gz -Oz -o peek.snps.vcf.gz
```

We focus on **biallelic SNPs**: one reference base and one alternative base.
`-m 2 -M 2` keeps records with exactly two alleles in total; `-v snps` keeps SNPs.
This makes the two-number allele-depth calculation below unambiguous.

If this interval has no SNPs, use the worked allele-depth examples below and
return to the whole-genome calls in Part 3. An empty interval alone does not mean
the caller failed. An instructor-prepared peek file from the same reference and
haploid model can also be used to save class time.

### 2.1 Header And Records

```bash
bcftools view -h peek.snps.vcf.gz | grep -E '^##(contig|FORMAT)' | cut -c1-80 | sed -n '1,8p'
bcftools view -H peek.snps.vcf.gz | sed -n '1,3p' | cut -c1-150
```

As in Lab 4A, `sed -n '1,8p'` prints the first lines without stopping early, so no command reports a `Broken pipe`.

The `##contig` lines list the assembly's contig names and lengths, like a BAM's `@SQ`. These help check compatibility, but matching names and lengths do not prove that two FASTA files contain identical sequences. Keep the actual reference used for calling.

### 2.2 Genotypes And Read Support

```bash
bcftools query -f '[%GT]\n' peek.snps.vcf.gz | sort | uniq -c
bcftools query -f '%POS\t%REF\t%ALT\t%QUAL\t[%AD]\t%INFO/DP\t%INFO/MQ\n' peek.snps.vcf.gz | head
```

Columns: position, reference allele, alternative allele, QUAL, allele depths (reads supporting the reference, then the alternative), total depth, mapping quality.

The **alternative allele fraction** is the share of reads that support the alternative allele: alternative reads / (reference reads + alternative reads). For example, `AD` of `2,38` gives 38 / 40 = 0.95. This prints it for every SNP in the biallelic subset:

```bash
bcftools query -f '%POS\t[%AD]\n' peek.snps.vcf.gz \
  | awk -F'[\t,]' '$2+$3 > 0 {printf "%s\t%.2f\n", $1, $3/($2+$3)}'
```

**Question 2.** In a haploid genome, what alternative allele fraction do you expect at a real difference between the reads and the assembly? What could a call with a fraction of only 0.3 to 0.6 mean? Look at its depth and MQ too.

<details>
<summary>Answer</summary>

Close to 1 at a single-copy nuclear locus in a homogeneous haploid sample: almost all informative reads should support the same allele, apart from sequencing errors.

A fraction of 0.3 to 0.6 shows mixed read support. One possible explanation is
mismapping: reads from different repeat copies were placed at the same locus.
Elevated depth can support that explanation. MQ may be low where several similar
copies remain in the assembly, but can stay high when the assembly has collapsed
them into one apparent location; it is not guaranteed to be 60.

Contamination, a mixed culture, or an incorrect ploidy assumption are other
possibilities. Organelle contigs also need separate interpretation. Haploid calling
may omit mixed sites or report an alternative allele; the genotype alone does not
describe the mixture.

</details>

Figure 1 shows the three situations behind an alternative allele fraction in a haploid genome.

![Three pileups at one site in a haploid genome. Real difference: all 10 reads carry the new base, AD 0,10, fraction 1.0, normal depth, a clean call. Sequencing error: 1 of 10 reads carries a wrong base, AD 9,1, fraction 0.1, usually not called. Reads from a repeat: 20 reads, half of them from another copy carrying a different base, AD 10,10, fraction 0.5 at double depth, a mixed call.](assets/variant-calling/allele-fraction-pileups.png)

*Figure 1. In a haploid genome, a real difference is carried by nearly every read. A fraction near 0.5, especially at unusually high depth, points to reads from more than one copy of a sequence piling onto one place.*

**Checkpoint 2.** Everyone can read a VCF record and calculate an alternative allele fraction.

---

## Part 3: What The Whole Genome Says About Your Assembly

```bash
sacct -j "$(cat caller_job_id.txt)" --format=JobID,State,ExitCode
ls -lh calls.vcf.gz calls.vcf.gz.tbi
```

Use your own output only after the job reports `COMPLETED` with exit code `0:0`.
A file can exist while it is still being written.

If the job is still queued, running, or failed, use the matched staged example in a
**separate directory**. The staged VCF must have been generated with the same
haploid setting. These commands preserve your running job's reference and outputs:

```bash
mkdir -p "$MYWORK/week-04/session-02/example"
cd "$MYWORK/week-04/session-02/example"
cp "$SHARED/fallback/asm.fa" .
ln -sf "$SHARED/fallback/sample.bam" sample.bam
ln -sf "$SHARED/fallback/sample.bam.bai" sample.bam.bai
cp "$SHARED/fallback/calls.vcf.gz" .
```

Continue the remaining commands in whichever directory you selected. The BAM,
FASTA, and VCF must come from the same analysis. Record whether you used your own
results or the staged example.

### 3.1 Filter

HaplotypeCaller already uses a calling-confidence threshold. Its `FILTER` value
`.` means that site filters have not been applied, not that every candidate passed.

First select biallelic SNPs from the full callset:

```bash
bcftools view -m 2 -M 2 -v snps calls.vcf.gz -Oz -o calls.snps.vcf.gz
```

The following are **illustrative SNP hard filters** for this exercise, not validated
yeast-specific cutoffs. Indels need separate assessment and are outside the core
exercise. A passing SNP still needs interpretation.

| Filter | Removes calls with |
|---|---|
| `QD<2` | low quality for the number of reads covering the site |
| `FS>60`, `SOR>3` | evidence that comes mostly from reads on one strand |
| `MQ<40` | reads that the aligner could not place confidently |

```bash
bcftools filter -s hardfail -e 'QD<2 || FS>60 || MQ<40 || SOR>3' calls.snps.vcf.gz \
  | bcftools view -f PASS -Oz -o calls.pass.snps.vcf.gz
bcftools index -f calls.pass.snps.vcf.gz
```

### 3.2 Count

```bash
for f in calls.snps.vcf.gz calls.pass.snps.vcf.gz; do
  echo "$f"
  bcftools view -H "$f" | wc -l
done
```

### 3.3 Clean And Mixed Calls

For this summary, label SNPs with alternative allele fraction **0.8 or more**
"clean" and the rest "mixed" (Figure 1). These are teaching labels for read support; "clean"
does not prove that a call is true or that the assembly is wrong.

Save the group for each SNP so the depth and contig summaries use the same groups:

```bash
bcftools query -f '%CHROM\t%POS\t%INFO/DP\t[%AD]\n' calls.pass.snps.vcf.gz \
  | awk -F'[\t,]' 'BEGIN {OFS="\t"; print "contig", "position", "depth", "group"}
    $4+$5 > 0 {
      g = ($5/($4+$5) >= 0.8) ? "clean" : "mixed"
      print $1, $2, $3, g
    }' > call_groups.tsv
head call_groups.tsv

awk -F'\t' 'BEGIN {n["clean"]=0; n["mixed"]=0}
  NR>1 {n[$4]++; d[$4]+=$3}
  END {for (g in n) {
    if (n[g]>0) printf "%s calls: %d, mean depth %.0f\n", g, n[g], d[g]/n[g]
    else printf "%s calls: 0, mean depth not available\n", g
  }}' call_groups.tsv
```

Calculate a coverage baseline from the **matching BAM in your current directory**.
This also works when you switched to the staged example:

```bash
mosdepth -t 4 --fast-mode call_depth sample.bam
awk '$1=="total" {print "genome-wide mean depth:", $4}' call_depth.mosdepth.summary.txt
```

VCF depth and mosdepth use different read-selection rules, so treat this as context,
not an exact numerical equality. Also consider the typical depth of the relevant
nuclear contig rather than comparing every contig with one genome-wide mean.

Now count **only mixed SNPs** by contig:

```bash
awk -F'\t' 'NR>1 && $4=="mixed" {print $1}' call_groups.tsv \
  | sort | uniq -c | sort -rn | head
```

If there are no mixed SNPs, the last command prints nothing. Record zero; do not
infer a depth or a clustering pattern for a group that is absent.

**Question 3.** If mixed SNPs are present, how does their mean depth compare with the clean SNPs and the coverage baseline? Are the mixed SNPs concentrated on a few contigs? What explanations fit those observations? If there are none, what can you conclude?

<details>
<summary>Answer</summary>

High depth and concentration in repeat-rich regions would support reads from
multiple copies piling onto one assembled locus. High-copy organelle or plasmid
contigs need their own baseline. Mixed support at ordinary nuclear depth could
instead motivate checks of sample mixture, ploidy, or alignment problems.

Report the pattern you actually observe. If the mixed group is absent, say that no
SNPs in this filtered subset met that definition. Haploid calling and filtering can
remove sites with mixed evidence, so zero does not prove that the genome has no
repeats, mixtures, or mapping problems.

</details>

**Question 4.** A clean call has normal depth, good MQ and nearly all reads supporting the alternative allele. Give two explanations, and say what evidence would tell them apart.

<details>
<summary>Answer</summary>

It may be an error in the HiFi assembly, or a real difference between the two separately collected S288C cultures. Consistent, well-mapped original HiFi support for the alternative allele would favor an assembly error; HiFi support for the reference would favor a difference between cultures. Check for mapping artifacts and mixed evidence before treating either pattern as proof. Do not change the assembly on the BGISEQ evidence alone.

</details>

**Checkpoint 3.** Counts before and after SNP filtering are recorded, with an interpretation of the observed support groups, including an absent group if applicable.

### 3.4 See The SNPs

A picture shows patterns that counts hide: where the SNPs sit, how mixed they are, and what the filters removed. First write one table of every biallelic SNP, this time labelling the calls that fail the Section 3.1 filters instead of removing them:

```bash
bcftools filter -s hardfail -e 'QD<2 || FS>60 || MQ<40 || SOR>3' calls.snps.vcf.gz \
  | bcftools query -f '%CHROM\t%POS\t%FILTER\t%INFO/DP\t%INFO/QD\t%INFO/MQ\t[%AD]\n' \
  > snps_for_plots.tsv
head -3 snps_for_plots.tsv
[ -s asm.fa.fai ] || samtools faidx asm.fa     # contig lengths for the map
```

Column 3 is `PASS` for calls that pass and `hardfail` for the rest. Now draw three images from it with R:

```bash
cat > plot_snps.R <<'EOF'
# Three pictures of the SNP calls: where they are, how mixed they are, and what the filters removed
if (capabilities("cairo")) options(bitmapType = "cairo")   # draw PNGs without a display

snps <- read.delim("snps_for_plots.tsv", header = FALSE, na.strings = ".",
                   col.names = c("contig", "pos", "filter", "dp", "qd", "mq", "ad"))
fai <- read.delim("asm.fa.fai", header = FALSE)[, 1:2]
names(fai) <- c("contig", "length")
depth <- read.delim("call_depth.mosdepth.summary.txt")
mean_depth <- depth$mean[depth$chrom == "total"]

# fraction of reads with the new base, and the same groups as Section 3.3
ad <- do.call(rbind, strsplit(snps$ad, ","))
snps$af <- as.numeric(ad[, 2]) / (as.numeric(ad[, 1]) + as.numeric(ad[, 2]))
snps$group <- ifelse(snps$filter != "PASS", "filtered out",
                     ifelse(snps$af >= 0.8, "clean", "mixed"))
col <- c(clean = "#1f77b4", mixed = "#e6550d", "filtered out" = "grey65")

# 1. where the SNPs are, on every contig of 100 kb or more
big <- fai[fai$length >= 1e5, ]
big <- big[order(big$length), ]
y <- match(snps$contig, big$contig)
png("snp_map.png", width = 1600, height = 1000, res = 150)
par(mar = c(4, 8, 4, 1))
plot(NA, xlim = c(0, max(big$length) / 1e6), ylim = c(0.5, nrow(big) + 0.5), yaxt = "n",
     xlab = "Position (Mb)", ylab = "", main = "Where the SNPs are")
axis(2, at = seq_len(nrow(big)), labels = big$contig, las = 1, cex.axis = 0.7)
segments(0, seq_len(nrow(big)), big$length / 1e6, seq_len(nrow(big)), col = "grey85", lwd = 4)
for (g in names(col)) {
  k <- snps$group == g & !is.na(y)
  segments(snps$pos[k] / 1e6, y[k] - 0.35, snps$pos[k] / 1e6, y[k] + 0.35, col = col[g], lwd = 1.5)
}
legend("bottomright", legend = names(col), col = col, lwd = 3, bty = "n", cex = 0.8)
mtext(sprintf("%d of %d SNPs are on contigs shorter than 100 kb and not shown",
              sum(is.na(y)), nrow(snps)), side = 3, line = 0.3, cex = 0.75)
invisible(dev.off())

# 2. how mixed each SNP is, against its depth
k <- !is.na(snps$dp) & snps$dp > 0 & !is.na(snps$af)
png("snp_af_depth.png", width = 1600, height = 1000, res = 150)
par(mar = c(5, 4, 4, 12))   # room for the legend on the right
plot(snps$dp[k], snps$af[k], log = "x", col = col[snps$group[k]], pch = 19, cex = 0.8, ylim = c(0, 1),
     xlab = "Depth at the SNP (DP, log scale)", ylab = "Fraction of reads with the new base",
     main = "How mixed each SNP is")
abline(h = 0.8, lty = 2, col = "grey30")
abline(v = mean_depth, lty = 3, col = "grey30")
legend("topleft", inset = c(1.02, 0), xpd = TRUE,
       legend = c(names(col), "clean cut-off (0.8)", "genome-wide mean depth"),
       col = c(col, "grey30", "grey30"), pch = c(19, 19, 19, NA, NA), lty = c(NA, NA, NA, 2, 3),
       bty = "n", cex = 0.8)
invisible(dev.off())

# 3. what the filters removed: calls left of each red line failed
png("snp_filters.png", width = 1600, height = 750, res = 150)
par(mfrow = c(1, 2))
hist(snps$qd, breaks = 40, col = "grey75", border = "white", xlab = "QD",
     main = "Quality per read (QD); red: filter cut-off")
abline(v = 2, col = "red", lwd = 2)
hist(snps$mq, breaks = 40, col = "grey75", border = "white", xlab = "MQ",
     main = "Mapping quality (MQ); red: filter cut-off")
abline(v = 40, col = "red", lwd = 2)
invisible(dev.off())

print(table(snps$group))
EOF

module load r
Rscript plot_snps.R
ls -lh snp_map.png snp_af_depth.png snp_filters.png
```

The script uses the same groups as Section 3.3, clean for an alternative allele fraction of 0.8 or more and mixed below it, plus a third group for the calls the filters removed. Open the images through OnDemand (**Files**), or copy them to your computer:

| Image | What it shows |
|---|---|
| `snp_map.png` | Each SNP's position along every contig of 100 kb or more |
| `snp_af_depth.png` | Each SNP's fraction of reads with the new base, against its depth, with the genome-wide mean depth from Section 3.3 |
| `snp_filters.png` | QD and MQ for every SNP, with the filter cut-offs in red |

Figures 2 to 4 show these three images from one run of this lab, made with the class assembly and two million read pairs. Yours should look very similar; compare them with your own before answering.

![SNP positions along the 25 contigs of 100 kb or more, from one run of this lab with 63,707 SNPs. Every chromosome-scale contig is almost solid blue with clean SNPs. Grey filtered calls gather at contig ends and cover two short contigs. Orange mixed calls are few and scattered. A few short contigs carry no SNPs.](assets/variant-calling/snp-map.png)

*Figure 2. Where the SNPs are. Clean SNPs (blue) cover every chromosome-scale contig, so densely that the ticks merge into bars. Filtered calls (grey) gather at contig ends.*

![Fraction of reads with the new base against depth, on a log scale. Clean SNPs lie along the top near 1 at every depth, with curved bands just below 1. Mixed SNPs form a cloud at fractions of 0.5 to 0.75 and depths of 50 to 150, to the right of the genome-wide mean depth of about 35. Filtered calls are spread below 0.8, mostly at lower depth.](assets/variant-calling/snp-allele-fraction-depth.png)

*Figure 3. How mixed each SNP is. Clean SNPs sit near 1 at every depth; mixed SNPs gather at fractions of about 0.5 to 0.7, two to four times the genome-wide mean depth (dotted line).*

![Histograms of QD and MQ for every SNP, with the filter cut-offs in red. QD peaks near 30 with a small tail near zero; nearly every SNP has an MQ of 60.](assets/variant-calling/snp-filters.png)

*Figure 4. What the filters removed. Most SNPs lie far from both cut-offs, so the filters remove only a small tail.*

**Question 5.** In the map, where do the filtered calls gather? In the second image, where do the mixed SNPs sit relative to the mean-depth line, and what are the curved bands just below 1? What did the filters remove?

<details>
<summary>Answer</summary>

**The map.** SNPs cover every chromosome-scale contig, so densely that the ticks merge into solid bars; Question 6 asks what that means. Filtered calls gather at contig ends, where repeats near the telomeres leave reads with low mapping quality, and they dominate two short contigs that are probably repeat-rich. A few short contigs carry no SNPs at all. Check their depth in Lab 4A's per-contig table: a contig that reads barely reach cannot show SNPs.

**Allele fraction against depth.** Clean SNPs lie along the top, near 1 at every depth. The curved bands just below 1 are SNPs with exactly one, two or three reads carrying the reference base: their fraction is 1 − 1/DP, 1 − 2/DP and so on, which rises toward 1 as depth grows. Mixed SNPs form a cloud at fractions of 0.5 to 0.7 and depths of 50 to 150, two to four times the mean depth. That is the signature of a duplicated region collapsed into one assembled copy: reads from a slightly different second copy pile onto the first, as in Figure 1.

Some clean calls rest on one to five reads. None of the filters tests depth, so a single read can pass as a clean SNP. Adding `INFO/DP<10` to the filter expression would remove them.

**The filters.** QD peaks near 30, and nearly every SNP has an MQ of 60: most calls are well supported by uniquely placed reads. So the filters remove only a small tail, mostly calls with low QD and the few in repeats with low MQ.

</details>

**Question 6.** Your run found tens of thousands of SNPs. Estimate the SNPs per kilobase: number of SNPs ÷ (12,100,000 ÷ 1,000), using the count before filtering from Section 3.2. A good HiFi assembly makes fewer than one error per 100 kb, and two cultures of one strain differ by at most a few dozen mutations. What do most of your SNPs measure?

<details>
<summary>Answer</summary>

For the run in Figure 2: 63,707 ÷ 12,100 ≈ 5.3 SNPs per kilobase, about one base in 190. That is hundreds of times more than assembly errors could explain: at one error per 100 kb, the whole 12.1 Mb assembly would hold about 120. It is also far more than two cultures of one strain accumulate. Clean SNPs spread evenly along every chromosome are what two genetically different strains look like.

So although both BioSamples are labelled S288C, the BGISEQ reads and the HiFi assembly almost certainly come from different strain backgrounds. Most of these SNPs measure differences between the two samples, not errors in your assembly. To measure assembly errors, you would need reads from the same DNA, such as the HiFi reads the assembly was built from.

The general lesson goes back to Week 1: a metadata label is a claim, and the data can contradict it. Check that two datasets come from the same organism before you interpret their differences.

</details>

**Checkpoint 4.** Everyone has three images of their SNPs, can explain where the mixed calls sit, and has estimated SNPs per kilobase.

---

## Takeaways

| Task | Command |
|---|---|
| Reference files for callers | `samtools faidx`, `gatk CreateSequenceDictionary` |
| Call variants, haploid | `gatk HaplotypeCaller --sample-ploidy 1` |
| Read genotypes and allele depths | `bcftools query -f '[%GT]\t[%AD]\n'` |
| Apply SNP filters | `bcftools filter`, then `bcftools view -f PASS` |
| Select biallelic SNPs | `bcftools view -m 2 -M 2 -v snps` |
| Picture the SNPs | `bcftools query` into a table, then `Rscript plot_snps.R` |

**Four things to carry forward:**

1. A genotype is a model's interpretation of the reads. Set the ploidy to match the organism.
2. A real difference at a single-copy haploid nuclear locus should have alternative support close to 1. Mixed support needs investigation; its absence from a filtered callset does not rule out mapping problems.
3. A clean call is a candidate: it can be an assembly error or a real difference between samples, and additional evidence, such as well-mapped original HiFi reads, helps distinguish those explanations.
4. A metadata label is a claim. Tens of thousands of evenly spread differences mean two genetically different samples, whatever the records say.

## Software Reference

- [GATK HaplotypeCaller](https://gatk.broadinstitute.org/hc/en-us/articles/5358864757787-HaplotypeCaller)
- [GATK hard-filtering guidance](https://gatk.broadinstitute.org/hc/en-us/articles/360035531112--How-to-Filter-variants-either-with-VQSR-or-by-hard-filtering)
