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
