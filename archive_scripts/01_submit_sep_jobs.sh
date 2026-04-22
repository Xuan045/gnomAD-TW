#!/usr/bin/sh

# Get current date in YYYYMMDD format
DATE=$(date +"%Y%m%d")
LOG_FILE="${DATE}_01_submit_jobs.txt"

# Define chromosome list
chrom_list=("chr10" "chr15" "chr16" "chr17")
# chrom_list=("chr3" "chr4" "chr5" "chr6" "chr7" "chr8" "chr9" "chr10" \
#             "chr11" "chr12" "chr13" "chr14" "chr15" "chr16" "chr17" "chr19" "chr20" \
#             "chr21" "chr22")

vcf_file="/staging/biology/u4432941/twb_gnomad_qc/file.list"
run_script="/staging/biology/u4432941/twb_gnomad_qc/01_run_combine.sh"

# Clear log file before appending
echo "Job submission log - $(date)" > $LOG_FILE
echo "----------------------------------" >> $LOG_FILE

# Loop through chromosomes and submit SLURM jobs
for chrom in "${chrom_list[@]}"; do
    interval_list="/staging/biology/u4432941/twb_gnomad_qc/resources/interval_list/$chrom.txt"

    echo "Submitting job for chromosome: $chrom" | tee -a $LOG_FILE

    # Submit job and capture the output
    job_id=$(sbatch ${run_script} $chrom $vcf_file $interval_list | awk '{print $4}')

    echo "Submitted batch job $job_id" | tee -a $LOG_FILE
done

echo "All jobs submitted. Log saved to $LOG_FILE" | tee -a $LOG_FILE
