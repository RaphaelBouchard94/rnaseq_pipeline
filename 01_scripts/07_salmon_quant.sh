#!/bin/bash
# Step 7: count how many reads come from each transcript, with salmon.
#
# Run from the analysis folder:   bash 01_scripts/07_salmon_quant.sh
#
# Input : 05_trimmed/SAMPLE_trimmed_R1.fastq.gz  (plus _R2 if paired-end)
#         03_reference/salmon_index              (built by step 3b)
# Output: 07_salmon/SAMPLE/quant.sf   one folder per sample; quant.sf has one row per
#                                     transcript (Name, Length, EffectiveLength, TPM, NumReads)
# Logs  : 00_archive/07_salmon_SAMPLE.log, and 07_salmon/SAMPLE/logs/salmon_quant.log
#
# Options used:
#   --libType A   detect the library type (stranded or not, which strand) automatically.
#                 What salmon found is in SAMPLE/lib_format_counts.json; it should be the
#                 same for every sample.
#   --seqBias     correct for the bias of the random primers used in library preparation.
#   --gcBias      correct for GC-content bias of fragments. Paired-end only, because salmon
#                 needs both ends of a fragment to know its GC content.

set -euo pipefail

INPUT_DIR="05_trimmed"
INDEX="03_reference/salmon_index"
OUTPUT_DIR="07_salmon"
THREADS=8

mkdir -p "$OUTPUT_DIR" 00_archive

if ! ls "$INPUT_DIR"/*_trimmed_R1.fastq.gz > /dev/null 2>&1; then
    echo "No files named *_trimmed_R1.fastq.gz in $INPUT_DIR (run step 5 first)"
    exit 1
fi

for R1 in "$INPUT_DIR"/*_trimmed_R1.fastq.gz; do
    SAMPLE=$(basename "$R1" _trimmed_R1.fastq.gz)
    R2="$INPUT_DIR/${SAMPLE}_trimmed_R2.fastq.gz"

    if [ -f "$R2" ]; then
        echo "Quantifying $SAMPLE (paired-end)"
        salmon quant \
            --index "$INDEX" \
            --libType A \
            --mates1 "$R1" \
            --mates2 "$R2" \
            --seqBias \
            --gcBias \
            --threads "$THREADS" \
            --output "$OUTPUT_DIR/$SAMPLE" \
            > "00_archive/07_salmon_${SAMPLE}.log" 2>&1
    else
        echo "Quantifying $SAMPLE (single-end)"
        salmon quant \
            --index "$INDEX" \
            --libType A \
            --unmatedReads "$R1" \
            --seqBias \
            --threads "$THREADS" \
            --output "$OUTPUT_DIR/$SAMPLE" \
            > "00_archive/07_salmon_${SAMPLE}.log" 2>&1
    fi

    # Show the percentage of reads salmon could place (it is also in the MultiQC report).
    grep "percent_mapped" "$OUTPUT_DIR/$SAMPLE/aux_info/meta_info.json"
done

echo "Done. Results are in $OUTPUT_DIR"
