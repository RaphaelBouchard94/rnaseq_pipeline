#!/bin/bash
# Step 3b: build the salmon index. Do this once per reference genome, not once per sample.
# (Steps 4-6 don't need it, so it can also run at the same time as them.)
#
# Run from the analysis folder:   bash 01_scripts/03b_salmon_index.sh
#
# Input : 03_reference/transcripts.fa.gz   all transcript sequences  (downloaded by step 3a)
#         03_reference/genome.fa.gz        the genome sequence       (downloaded by step 3a)
# Output: 03_reference/salmon_index/       the salmon index
#         03_reference/decoys.txt          names of the genome sequences used as decoys
# Log   : 00_archive/03b_salmon_index.log
#
# Why add the genome? Salmon only knows the transcripts. A read from somewhere else in
# the genome (an intron, an unannotated gene) can then be wrongly given to a transcript
# that looks similar. With the genome added as "decoys", such reads match the decoy
# better and are thrown out instead. This needs much more memory (tens of GB for a
# trout genome). If the server runs out of memory, see the note at the end.

set -euo pipefail    # stop at the first error (explained in the README)

REF_DIR="03_reference"
TRANSCRIPTS="$REF_DIR/transcripts.fa.gz"
GENOME="$REF_DIR/genome.fa.gz"
THREADS=8            # number of CPU cores to use

mkdir -p 00_archive

# 1. Decoy list: the name of every sequence in the genome.
#    Take the FASTA header lines (they start with ">"), keep the first word, remove the ">".
echo "Writing the decoy list"
zcat "$GENOME" | grep "^>" | cut -d " " -f 1 | sed "s/^>//" > "$REF_DIR/decoys.txt"

# 2. Put transcripts and genome in one file. The order matters: transcripts first,
#    decoys (genome) last. Joining two .gz files with cat gives a valid .gz file.
echo "Joining transcripts and genome"
cat "$TRANSCRIPTS" "$GENOME" > "$REF_DIR/gentrome.fa.gz"

# 3. Build the index. --kmerLen 31 is the k-mer (word) length; 31 is the standard for reads >= 75 bp.
echo "Building the index (slow: can take 10 min)"
salmon index \
    --transcripts "$REF_DIR/gentrome.fa.gz" \
    --decoys "$REF_DIR/decoys.txt" \
    --index "$REF_DIR/salmon_index" \
    --kmerLen 31 \
    --threads "$THREADS" \
    > 00_archive/03b_salmon_index.log 2>&1

# 4. The joined file was only needed to build the index.
rm "$REF_DIR/gentrome.fa.gz"

echo "Done. Index in $REF_DIR/salmon_index"

# Not enough memory? Build an index of the transcripts only (less accurate, much smaller):
# delete steps 1, 2 and 4, and in step 3 use  --transcripts "$TRANSCRIPTS"  and remove the --decoys line.
