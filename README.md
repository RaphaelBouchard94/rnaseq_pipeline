# RNA-seq pipeline: FASTQ -> quality control -> salmon -> DESeq2

Short scripts, run one after the other. Each one does a single step, reads from one
folder and writes to the next. Every script starts with a comment block that says what
it does, what it reads and what it writes.

## Folder layout

```
analysis_folder/
├── README.md
├── 00_archive/          log files from every step (look here when something fails)
├── 01_scripts/          the scripts
├── 02_raw_data/         YOUR INPUT: FASTQ files and the sample sheet (see below)
├── 03_reference/        genome, transcripts, annotation (step 3a) and salmon index (step 3b)
├── 04_fastqc_raw/       quality reports, raw reads
├── 05_trimmed/          trimmed reads + fastp reports
├── 06_fastqc_trimmed/   quality reports, trimmed reads
├── 07_salmon/           salmon results, one folder per sample
├── 08_multiqc/          one report with all the QC
└── 09_deseq2/           differential expression results, tables and plots
```

Each script is numbered like the folder it writes to (`05_fastp.sh` writes to `05_trimmed/`),
so the scripts start at 03. Two scripts write to `03_reference/`, so they are 03a and 03b.

| Script | What it does | Writes to |
|---|---|---|
| `03a_download_reference.sh` | Downloads genome, transcripts and annotation from NCBI (once per species) | `03_reference/` |
| `03b_salmon_index.sh` | Builds the salmon index from them (once per species) | `03_reference/` |
| `04_fastqc_raw.sh` | Quality report for each raw FASTQ file | `04_fastqc_raw/` |
| `05_fastp.sh` | Cuts adapters, removes bad and very short reads | `05_trimmed/` |
| `06_fastqc_trimmed.sh` | Quality report for each trimmed file | `06_fastqc_trimmed/` |
| `07_salmon_quant.sh` | Counts reads per transcript for each sample | `07_salmon/` |
| `08_multiqc.sh` | Puts all QC reports into one page | `08_multiqc/` |
| `09_deseq2.R` | Finds genes expressed differently between infected and control fish (R) | `09_deseq2/` |

## Before you start

**1. Software.** FastQC, fastp, MultiQC and salmon must be installed and on your PATH
(check with `fastqc --version`, `fastp --version`, `multiqc --version`, `salmon --version`).
For step 9 you need R with three packages, installed once from R:

```r
install.packages("BiocManager")
BiocManager::install(c("DESeq2", "tximport", "apeglm"))
```

Tested with FastQC 0.13.0, fastp 1.4.0, MultiQC 1.35, salmon 2.12.0, R 4.5.3, DESeq2 1.50.2,
tximport 1.38.2 and apeglm 1.32.0.

**2. FASTQ files** go in `02_raw_data/`, named like this:

```
SAMPLE_R1.fastq.gz                         single-end: one file per sample
SAMPLE_R1.fastq.gz + SAMPLE_R2.fastq.gz    paired-end: two files per sample
```

The sample name is everything before `_R1`, and it is used for every output file, so pick
clear names (e.g. `WCT_exp_01`) without spaces. Files from a sequencing centre usually have
longer names; rename them, or link to them so the originals stay where they are:

```bash
# a link: 02_raw_data/WCT01_R1.fastq.gz points to the original file (no copy is made)
ln -s /full/path/to/WCT01_S1_L001_R1_001.fastq.gz 02_raw_data/WCT01_R1.fastq.gz

# a sample sequenced on two lanes: join the lanes into one file
cat WCT01_S1_L001_R1_001.fastq.gz WCT01_S1_L002_R1_001.fastq.gz > 02_raw_data/WCT01_R1.fastq.gz
```

**3. Sample sheet** (needed for step 9): `02_raw_data/samples.tsv`, a tab-separated table
with one row per sample (e.g. saved from Excel as "Text (Tab delimited)"). It needs a column
`sample` with the same names as the FASTQ files and a column `group` (`infected` or
`control`). Add any other columns you like (fish ID, tank, time point...).

```
sample      group      tank   timepoint
WCT_exp_01  infected   A      day14
WCT_ctl_01  control    B      day14
```

**4. Species.** Use one analysis folder per species. Open `01_scripts/03a_download_reference.sh`
and set `NCBI_URL` to the species you are working on; the comments at the top list the
NCBI links for westslope cutthroat trout, rainbow trout, brown trout (test data) and, since no
bull trout genome is published yet, three other chars to use for bull trout. The script
downloads from NCBI (RefSeq) because it has annotated genomes for all of these species.

## Running it

Run every script from the analysis folder (the one containing `01_scripts/`), inside `tmux`
so it keeps running if your connection drops:

```bash
cd /path/to/analysis_folder
tmux new -s rnaseq

bash 01_scripts/03a_download_reference.sh   # once per species
bash 01_scripts/03b_salmon_index.sh         # once per species
bash 01_scripts/04_fastqc_raw.sh
bash 01_scripts/05_fastp.sh
bash 01_scripts/06_fastqc_trimmed.sh
bash 01_scripts/07_salmon_quant.sh
bash 01_scripts/08_multiqc.sh
Rscript 01_scripts/09_deseq2.R
```

`08_multiqc.sh` reports whatever is finished, so you can also run it right after step 6 to
check the QC before running salmon. Step 9 can also be run line by line in RStudio, after
`setwd("/path/to/analysis_folder")`.

Each script redoes its step for all samples and overwrites the previous output. Settings
you might change (number of CPU cores `THREADS`, folder names, the groups to compare) are
at the top of each script.

If a script stops with an error, read its log in `00_archive/`. For salmon, the end of
`00_archive/07_salmon_SAMPLE.log` usually says what went wrong.

## What to look at

**QC:** `08_multiqc/multiqc_report.html`. Sample names in it: `SAMPLE_R1` = raw reads,
`SAMPLE_trimmed_R1` = trimmed reads, `SAMPLE` = fastp and salmon.

- **Adapter Content** (FastQC): rises toward the read end in the raw reads, flat at zero after trimming.
- **fastp: Filtered Reads**: most reads should pass (typically over 90%).
- **Per Base Sequence Quality** and **Sequence Counts**: look for a sample unlike the others.
- **Per Sequence GC Content**: a second peak can mean contamination (rRNA, bacteria, parasite).
- **Salmon**: mapping rates should be similar across samples, and the library type
  (`lib_format_counts.json` in each sample folder) the same for all samples.
- Normal for RNA-seq, not a problem: FastQC fails for "Per Base Sequence Content" (bias in
  the first ~12 bases from random priming) and "Sequence Duplication Levels" (highly
  expressed genes give many identical reads).

**Differential expression:** `09_deseq2/`

- `PCA.pdf` first: infected and control samples should form separate groups if infection
  changes expression a lot. A sample far from all others may be an outlier (check its QC).
- `results_infected_vs_control.tsv`: every gene tested, most significant first.
  `log2FoldChange` is infected relative to control: 1 = twice as high in infected,
  -1 = half as high. `padj` is the p-value corrected for testing thousands of genes; genes
  with `padj` below 0.05 are in `significant_infected_vs_control.tsv`. A `padj` of `NA` means
  DESeq2 did not test the gene (too few reads, or one sample with extreme counts).
  `log2FoldChange_shrunk` is a more cautious fold change, better for ranking genes.
- `volcano.pdf` and `MA_plot.pdf`: the significant genes in red / blue.
- `normalized_counts.tsv`: counts corrected for sequencing depth, to plot single genes.

## Other comparisons and time points

The settings at the top of `09_deseq2.R` choose what is compared:

- **Other groups:** change `TREATED` and `CONTROL` to any two values of the `group` column.
  Samples from other groups are ignored.
- **One time point at a time:** add a `timepoint` column to the sheet and remove the `#` in
  front of the line `samples <- samples[samples$timepoint == "day14", ]`, with your time
  point name. Run the script once per time point, changing `OUTPUT_DIR` each time
  (e.g. `"09_deseq2_day14"`) so the results don't overwrite each other.
- **Tank or batch effects:** if fish come from different tanks or were sequenced in different
  batches, add that column to the sheet and change the design to `design = ~ tank + group`.

## Reading the scripts

The bash you need:

| In the script | Meaning |
|---|---|
| `set -euo pipefail` | Stop at the first error (`-e`), treat a misspelled variable as an error (`-u`), and notice errors inside a pipe `\|` (`-o pipefail`). Without it, a script carries on after a failure. |
| `THREADS=8` | Make a variable (no spaces around `=`). |
| `"$THREADS"`, `"${SAMPLE}_R2"` | Use a variable. The braces mark where the name ends; the quotes keep paths with spaces in one piece. |
| `mkdir -p DIR` | Create a folder (no error if it already exists). |
| `for R1 in DIR/*_R1.fastq.gz; do ... done` | Repeat the block once per file matching the pattern; `$R1` holds the current file. |
| `$(basename "$R1" _R1.fastq.gz)` | Run a command and use its output: `basename` strips the folder and the ending, so `02_raw_data/WCT01_R1.fastq.gz` becomes `WCT01`. |
| `if [ -f "$R2" ]; then ... else ... fi` | `[ -f FILE ]` is true if FILE exists; used to tell paired-end from single-end samples. |
| `\` at the end of a line | The command continues on the next line (one option per line is easier to read). |
| `> file.log 2>&1` | Send the program's messages to a log file instead of the screen (`2>` alone sends only error messages). |
| `A \| B` | Pipe: the output of A becomes the input of B. |
| `zcat`, `grep "^>"`, `cut`, `sed`, `awk`, `sort` | Used in steps 3a and 3b to read the FASTA and GTF files; each line is explained in the script. |
| `wget -O FILE URL` | Download URL and save it as FILE. |

The R you need for `09_deseq2.R`:

| In the script | Meaning |
|---|---|
| `FDR <- 0.05` | Store a value in a variable. |
| `samples$group` | The `group` column of the table `samples`. |
| `samples[rows, ]` | Keep some rows of a table (all columns), e.g. `samples[samples$group == "control", ]`. |
| `%in%` | Is the value in this list? `samples$group %in% c("infected", "control")`. |
| `factor(x, levels = c(...))` | A categorical variable; the first level is the reference. |
| `paste0()`, `file.path()` | Glue text together; build a file path such as `07_salmon/WCT01/quant.sf`. |
| `pdf(...)` ... `dev.off()` | Open a PDF file, draw into it, close it. |

## Test dataset

Brown trout posterior kidney, PKD-infected vs control (Sudhagar et al. 2019, BioProject
PRJNA542491): 6 + 6 single-end 100 bp libraries, listed in `02_raw_data/samples_PRJNA542491.tsv`.
Set `NCBI_URL` in step 3a to the brown trout link, use that file as the sample sheet
(`cp 02_raw_data/samples_PRJNA542491.tsv 02_raw_data/samples.tsv`), and download the reads
with pipeline names:

```bash
# skip the header line, keep column 1 (sample) and 4 (download link), download each file
tail -n +2 02_raw_data/samples_PRJNA542491.tsv | cut -f 1,4 | while read -r SAMPLE URL; do
    wget -O "02_raw_data/${SAMPLE}_R1.fastq.gz" "$URL"
done
```

How the pipeline was tested: end to end on simulated single- and paired-end reads with
adapters (fastp removed all adapter sequence, and every step ran without errors). The
download step was tested on mock files in NCBI's format, not on the real NCBI site. Step 9
was tested on 3 simulated control and 3 simulated infected samples in which 20 genes were
made 4 times higher and 20 genes 4 times lower: DESeq2 found exactly those 40 genes, with
no false positives, and an average fold change of 3.9 (log2 1.98).
