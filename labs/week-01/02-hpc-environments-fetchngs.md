# Week 1 Session 2: HPC, Environments, and Fetching Public Data

Applied Bioinformatics - Tufts University Department of Biology

In this lab you will request a compute node, load software modules, and submit **one
fetchngs batch job** to download public sequencing data. You do not need to wait for the
download to finish during class.


## Before You Start

Start VS Code on a compute node, as in Session 1:

1. In OnDemand, <https://ondemand-prod.pax.tufts.edu/>, open **Interactive Apps** > **VS Code**.
2. Request partition `batch`, **2 cores, 8 GB memory, 2 hours**, and click **Launch**.
3. When the session card says **Running**, click **Connect to VS Code**, then open a
   terminal from the menu (**☰**): **Terminal** > **New Terminal**.

Run every command in this lab in that terminal. Check where it runs:

```bash
hostname
```

When `hostname` shows a compute node, not a login node, set the course paths and make
your work directory:

```bash
export COURSE=/cluster/tufts/c27sp1bio0196
export MYWORK="$COURSE/$USER"

mkdir -p "$MYWORK/week-01/session-02/fetch/logs"
cd "$MYWORK/week-01/session-02/fetch"
pwd
```

`$COURSE` is the shared course allocation. `$MYWORK` is your own directory, named after
your UTLN. Keep the downloaded reads and results there. Ask for help if you cannot create
your directory. These definitions last only in this terminal: if you open a new terminal
or start a new VS Code session later, repeat them.

## Part 1: Check Your Compute Node

```bash
sinfo -s
squeue --me
```

Pax has two kinds of machines. Login nodes, with names beginning with `login`, are shared
by everyone who connects and are meant only for light work. Compute nodes do the real
work, and the scheduler, SLURM, hands them out as jobs. `sinfo -s` shows the cluster
partitions, which are groups of compute nodes, and their availability. We will use the CPU
partition `batch`.

`squeue --me` lists your jobs. The one running now is your VS Code session: OnDemand
submitted it to SLURM for you, with the partition, cores, memory and time you entered in
the form. A session can wait in the queue before it starts, shown as **Queued** on its
card. Your terminal runs inside that job, on the node named in the `NODELIST(REASON)`
column, the same name `hostname` printed. In Part 3 you will write the same kinds of
requests yourself, as `#SBATCH` lines.

**Keep this terminal open for Parts 2 and 3.** We will use it to check software and prepare
and submit the batch script. The download will run in its own batch allocation with the
resources requested in that script.

**Checkpoint 1.** Your terminal is on a compute node. One VS Code session is enough for the
whole class; there is no need to start another.

## Part 2: Load the Software

```bash
module load nextflow singularity
nextflow -version
singularity --version
module list
```

`module load` makes installed software available in your current shell. `module list`
shows the modules you have loaded. Nextflow coordinates the steps of the pipeline;
Singularity provides the containers containing the tools used by those steps.

This lab uses **nf-core/fetchngs 1.13.0**, which requires **Nextflow 25.10.4 or later**.


## Part 3: Submit the Fetchngs Download

### 3.1 Choose the Data

We will download these four runs from BioProject `PRJNA792930`:

| Run | Platform | Library |
| --- | --- | --- |
| SRR27956204 | Illumina | Paired-end RNA-seq |
| SRR18210286 | PacBio HiFi | Single-end genomic sequencing |
| SRR17374239 | BGISEQ | Paired-end genomic sequencing |
| SRR17374240 | Oxford Nanopore | Single-end genomic sequencing |

These data support Week 2 QC, PacBio HiFi assembly in Week 3, and RNA-seq evidence for Week 3 annotation.
**The Illumina run is RNA-seq, while the other three are genomic sequencing.** Their QC
reports can differ because of library type as well as platform.

Create the input file:

```bash
cd "$MYWORK/week-01/session-02/fetch"

cat > ids.csv <<'EOF'
SRR27956204
SRR18210286
SRR17374239
SRR17374240
EOF

cat ids.csv
```

Despite its `.csv` extension, this input file has **one run accession per line, with no
header or commas**. Using explicit run IDs controls which data we download.

ENA advertised about 22 GB of compressed FASTQ for these runs when checked on
2026-11-03. SRA conversion and intermediate files require additional space. 

### 3.2 Write the Job Script

Write the batch script below. The pipeline will use its default configuration, and its
tasks will run inside the batch allocation. We will not run the pipeline directly in
the smaller allocation of our VS Code session.

```bash
mkdir -p logs

cat > fetch_job.sh <<'EOF'
#!/bin/bash
#SBATCH --job-name=fetchngs
#SBATCH --partition=batch
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

module load nextflow singularity

export COURSE=/cluster/tufts/c27sp1bio0196
export MYWORK="$COURSE/$USER"
cd "$MYWORK/week-01/session-02/fetch"

export NXF_SINGULARITY_CACHEDIR="$MYWORK/.singularity_cache"
mkdir -p "$NXF_SINGULARITY_CACHEDIR"

nextflow run nf-core/fetchngs \
  -r 1.13.0 \
  -profile singularity \
  --input ids.csv \
  --outdir results \
  --download_method sratools \
  -resume
EOF
```

Read the script from top to bottom:

- `#SBATCH` lines request resources and name the log files. `--partition`,
  `--cpus-per-task`, `--mem` and `--time` are the same kinds of requests you made in the
  VS Code form, sized here for the download, and `--ntasks=1` runs one task, which gets
  all the CPUs. `%x` becomes the job name; `%j` becomes the job ID. Create `logs/` before
  submitting.
- `module load` loads software inside the batch job, and `cd` selects the work directory.
- `NXF_SINGULARITY_CACHEDIR` keeps downloaded container images in your own course
  directory so Nextflow can reuse them. Nextflow otherwise uses its default home and
  Java settings.
- `-r` selects the pipeline version and `-profile singularity` selects containers.
- `--input` names the accession list and `--outdir` names the results directory.
  `--download_method sratools` downloads and converts the SRA data to FASTQ. We use this
  method because ENA lists only one FASTQ URL for the paired BGISEQ run.
- `-resume` allows completed pipeline steps to be reused if the job needs restarting.

The quoted `<<'EOF'` writes the script literally, so variables inside it are evaluated
when the batch job runs. If your course directory differs, change the `COURSE` line in
both the setup and the script.

### 3.3 Submit Once and Copy the Job ID

From your VS Code terminal:

```bash
bash -n fetch_job.sh
cat fetch_job.sh
sbatch fetch_job.sh
squeue --me
```

`bash -n` checks the script's shell syntax; `cat` lets you review it. `sbatch` submits the
job and prints a message such as:

```text
Submitted batch job 123456
```

Your job ID will be different. `squeue --me` lists your pending and running jobs. The
equivalent command is:

```bash
squeue -u "$USER"
```

Find the row whose `NAME` is **`fetchngs`** and copy its `JOBID` into your notes.
You will also see the job running your VS Code session; that is a different allocation.
`PD` means pending and `R` means running. A pending job has already been submitted;
do not submit another copy just because it has not started yet.

**In-class checkpoint.** You have `ids.csv`, `fetch_job.sh`, and the job ID
for your fetchngs batch job. You are done with the in-class work.

### 3.4 End the VS Code Session

In OnDemand, open **My Interactive Sessions** and click **Delete** on the VS Code card.
This ends that job and releases its cores and memory. Closing the VS Code tab is not
enough: the session keeps running until you delete it or its time runs out. The fetchngs
batch job has its own allocation and keeps running after the VS Code session ends or you
log out of OnDemand.

## After Class: Check the Download

Start a VS Code session as in **Before You Start**, but request **6 cores, 18 GB memory,
and 2 hours**, because the FASTQ checks below use six cores. Use this one session for all
the after-class steps, and delete it in OnDemand when you finish. In its terminal, repeat
the path definitions in **Before You Start**.

### Check the Job and Its Logs

Return to the download directory. **Replace `123456` below with your fetchngs job ID.**

```bash
cd "$MYWORK/week-01/session-02/fetch"
squeue --me
sacct -j 123456 --format=JobID,JobName,State,ExitCode,Elapsed,MaxRSS
tail -n 30 logs/fetchngs_123456.out
tail -n 30 logs/fetchngs_123456.err
```

A job disappearing from `squeue` does not prove success. Check `sacct` for `COMPLETED`
and exit code `0:0`; accounting information can take a short time to appear.
Once it finishes successfully:

```bash
seff 123456
ls -lh results/fastq/
head -n 5 results/samplesheet/samplesheet.csv
```

`seff` reports resource use. `results/fastq/` contains the reads, `samplesheet/` connects
files to samples, and `metadata/` and `pipeline_info/` contain metadata and run reports.
Expect six FASTQ files: two mates each for Illumina and BGISEQ, and one file each for
PacBio and Nanopore. Use the samplesheet to identify them; filenames may use experiment
identifiers rather than the run IDs in `ids.csv`.

### Verify the FASTQ Files on a Compute Node

Do this after the download has completed, in the same six-core session. These checks
read every FASTQ file in full:

```bash
cd "$MYWORK/week-01/session-02/fetch"
module load seqkit

ls results/fastq/*.fastq.gz | wc -l
gzip -t results/fastq/*.fastq.gz
seqkit stats -T -j 6 results/fastq/*.fastq.gz > fastq_stats.tsv
cat fastq_stats.tsv
```

The file count should be six. `gzip -t` prints nothing when all files pass; stop and ask
for help if it reports an error. SeqKit should also finish without a parsing error.
`num_seqs` counts reads and `sum_len` counts bases. The two mate files of each paired-end
library should have equal read counts. Long-read files can have fewer reads while still
containing many bases because each read is longer.

Keep the reads and `fastq_stats.tsv` for Week 2. The actual input path is
`$MYWORK/week-01/session-02/fetch/results/fastq/`; use that path when a later handout asks
where your data are.

### Clean Up Temporary Work Files After Success

Nextflow stores temporary files and intermediate results in `work/`. These can take
much more space than the final FASTQ files. Clean them up **only after the job reports
`COMPLETED` with exit code `0:0`, all six FASTQ files pass the checks above, and you no
longer need to restart or troubleshoot the run**. No job should still be using this
download directory.

First, check the storage use and list your Nextflow runs:

```bash
cd "$MYWORK/week-01/session-02/fetch"
du -sh work results
module load nextflow
nextflow log
```

`nextflow log` lists every run started in this folder, with its **run name** and its
status. Your successful run is marked `OK`. If you resubmitted after a failure, the
earlier run is listed too, marked `ERR`. Run names are Nextflow names, not SLURM job IDs.

Preview the cleanup first:

```bash
nextflow clean -n -keep-logs $(nextflow log -quiet)
```

`nextflow log -quiet` prints just the run names, and `$( )` passes all of them to
`nextflow clean`. Name every run, not only the successful one: a run resubmitted with
`-resume` reuses the finished steps of the earlier run, so the two runs share those
steps' folders, and Nextflow removes a shared folder only when every run that uses it is
named. `-n` lists what would be removed without deleting anything. Check that the listed
folders are inside `work/`. Then remove those temporary files:

```bash
nextflow clean -f -keep-logs $(nextflow log -quiet)
du -sh work results
```

`-f` performs the cleanup; `-keep-logs` retains task logs and execution records. The
pipeline used in this lab copies its published outputs into `results/`, so keep that
directory, including the FASTQ files, samplesheet, metadata, and reports. Also keep
`ids.csv`, `fetch_job.sh`, `fastq_stats.tsv`, and your SLURM logs. Small log files may
remain in `work/` after cleanup.

Once temporary outputs are removed, `-resume` cannot reuse them: those steps would need
to run again. Keep the work files if the download failed or its results are not yet
verified.

## If Your Job Fails

- **Pending:** read the reason in `squeue --me` and wait or ask for help. Do not submit
  duplicate copies.
- **Failed or timed out:** read the job's `.err` and `.out` logs and `.nextflow.log` in
  the download directory. Give the instructor the job ID and exact error message.
- **Disk or cache errors:** check the allocation quota and your container-cache directory with
  the instructor. Conversion needs more space than the final compressed FASTQ files.

After fixing the problem, resubmit `fetch_job.sh` from the same download directory with
`sbatch fetch_job.sh`, and record the new job ID. Keep `work/` and `.nextflow/` so that
`-resume` can reuse completed steps. Keep these directories until your results are
verified; cleanup is not part of this class session.

## What to Keep

- `ids.csv` and `fetch_job.sh`.
- Your fetchngs job ID and its `.out` and `.err` logs.
- The downloaded results and, after verification, `fastq_stats.tsv`.

Keep scripts and notes in your coursework repository. Keep large reads, caches, and
results on cluster storage.

## References

- [Tufts HPC: VS Code on OnDemand](https://rtguides.it.tufts.edu/hpc/application/40-vscode.html)
- [Tufts HPC: running software with SLURM](https://rtguides.it.tufts.edu/hpc/access/60-brief-slurm.html)
- [nf-core/fetchngs usage](https://nf-co.re/fetchngs/usage)
- [nf-core/fetchngs 1.13.0 runtime requirement](https://github.com/nf-core/fetchngs/blob/1.13.0/nextflow.config)
- [Nextflow cleanup options](https://docs.seqera.io/nextflow/reference/cli/clean/)
- [SeqKit usage and FASTQ statistics](https://bioinf.shenwei.me/seqkit/usage/)
