#!/bin/bash
# Step 3a: download the reference genome, transcripts and gene annotation from NCBI.
# Do this once per species (use one analysis folder per species).
#
# Run from the analysis folder:   bash 01_scripts/03a_download_reference.sh
#
# Output: 03_reference/genome.fa.gz        the genome
#         03_reference/transcripts.fa.gz   all annotated transcripts (salmon counts reads on these)
#         03_reference/annotation.gtf.gz   gene annotation (which transcript belongs to which gene)
#         03_reference/tx2gene.tsv         transcript ID -> gene ID table, needed in R (tximport)
#         03_reference/SOURCE.txt          where and when the files were downloaded
#
# Choosing the species: set NCBI_URL below to the NCBI folder of the genome assembly.
# For another species: search it on https://www.ncbi.nlm.nih.gov/datasets/genome/, pick an
# assembly whose accession starts with GCF_ (RefSeq) and that is annotated, and copy its
# "FTP" link.
#
# Assemblies for the species in the whirling disease project:
#   westslope cutthroat trout   GCF_045791955.1  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/045/791/955/GCF_045791955.1_UVic_Ocla_1.0
#   rainbow trout               GCF_013265735.2  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/013/265/735/GCF_013265735.2_USDA_OmykA_1.1
#   brown trout (test data)     GCF_901001165.1  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/901/001/165/GCF_901001165.2_fSalTru1.2
#   bull trout: no bull trout genome is published yet; use another char (Salvelinus), e.g.
#     lake trout                GCF_016432855.1  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/016/432/855/GCF_016432855.1_SaNama_1.0
#     Arctic charr              GCF_002910315.2  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/002/910/315/GCF_002910315.2_ASM291031v2
#     brook trout               GCF_029448725.1  (copy the FTP link from its NCBI page)

set -euo pipefail    # stop at the first error (explained in the README)

NCBI_URL="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/901/001/165/GCF_901001165.2_fSalTru1.2"
REF_DIR="03_reference"

mkdir -p "$REF_DIR"

# Every file in an NCBI assembly folder starts with the folder's name,
# e.g. GCF_045791955.1_UVic_Ocla_1.0_genomic.fna.gz. basename gives that name.
PREFIX=$(basename "$NCBI_URL")

# 1. Download the three files and give them the names the other scripts expect.
echo "Downloading the genome"
wget -O "$REF_DIR/genome.fa.gz" "$NCBI_URL/${PREFIX}_genomic.fna.gz"
echo "Downloading the transcripts"
wget -O "$REF_DIR/transcripts.fa.gz" "$NCBI_URL/${PREFIX}_rna.fna.gz"
echo "Downloading the annotation"
wget -O "$REF_DIR/annotation.gtf.gz" "$NCBI_URL/${PREFIX}_genomic.gtf.gz"

# 2. Check that no file was cut short during the download
#    (gzip -t tests a .gz file without unpacking it, and fails if it is incomplete).
echo "Checking the files"
gzip -t "$REF_DIR/genome.fa.gz" "$REF_DIR/transcripts.fa.gz" "$REF_DIR/annotation.gtf.gz"

# 3. Transcript-to-gene table, made from the annotation.
#    The GTF is a table; column 3 says what each line describes. Keep the "transcript"
#    lines and print their last column (9), which looks like:
#        gene_id "LOC110528890"; transcript_id "XM_021558876.2"; ...
#    Then cut that at the quote marks ("): piece 2 is the gene ID, piece 4 the transcript ID.
#    sort -u removes duplicate lines.
echo "Writing tx2gene.tsv"
zcat "$REF_DIR/annotation.gtf.gz" \
    | awk -F '\t' '$3 == "transcript" {print $9}' \
    | awk -F '"' '{print $4 "\t" $2}' \
    | sort -u \
    > "$REF_DIR/tx2gene.tsv"

# Quick check: these two numbers should be similar.
echo "Transcripts in transcripts.fa.gz: $(zcat "$REF_DIR/transcripts.fa.gz" | grep -c "^>")"
echo "Transcripts in tx2gene.tsv:       $(wc -l < "$REF_DIR/tx2gene.tsv")"

# 4. Write down where the files came from.
echo "Downloaded from $NCBI_URL on $(date)" > "$REF_DIR/SOURCE.txt"

echo "Done. Next: bash 01_scripts/03b_salmon_index.sh"
