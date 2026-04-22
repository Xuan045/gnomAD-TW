#!/bin/bash

DIR="/staging/reserve/jacobhsu/TWB/TWB_1492_MEI/gnomad/hg38_interval_list"
cd $DIR
# Input interval list file
INTERVAL_LIST="wgs_calling_regions.hg38.handcurated.noCentromeres.noTelomeres.interval_list"

# Output directory
OUTPUT_DIR="split_intervals"
mkdir -p $OUTPUT_DIR

# Extract header lines (starting with '@')
grep '^@' $INTERVAL_LIST > header.txt

# Loop through chromosomes chr1 - chr22, chrX, chrY
for chr in $(seq 1 22) X Y; do
    CHR="chr$chr"
    OUTPUT_FILE="$OUTPUT_DIR/wgs_calling_regions.hg38.handcurated.noCentromeres.noTelomeres_${CHR}.interval_list"

    # Add header to the output file
    cat header.txt > $OUTPUT_FILE

    # Extract intervals for the specific chromosome
    grep -w "$CHR" $INTERVAL_LIST >> $OUTPUT_FILE

    echo "Created $OUTPUT_FILE"
done

# Clean up
rm header.txt

echo "All chromosome intervals have been split and saved to $OUTPUT_DIR."