#!/usr/bin/sh
#SBATCH -A MST109178        # Account name/project number
#SBATCH -J TWB1492_vds_batch        # Job name
#SBATCH -p ngs2T_28          # Partition Name (Queue name)
#SBATCH -c 28               # Number of cores
#SBATCH --mem=2000G          # Memory allocation
#SBATCH -o logs/TWB1492_vds_batch_%j_%a.out.log          # Path to the standard output file
#SBATCH -e logs/TWB1492_vds_batch_%j_%a.err.log          # Path to the standard error ouput file
#SBATCH --mail-user=xuanchou60@gmail.com
#SBATCH --mail-type=FAIL,END
#SBATCH --array=21-22       # 1-22 for autosomes, 23 for chrX, 24 for chrY

module load old-module
# Hail 0.2.132
module load biology/OpenJDK/22.0.1
module load biology/Anaconda/Anaconda3

################################################################
# # Set up the environment 
# env="/staging/biology/u4432941/twb_gnomad_qc/environment.yml"
# conda create -f $env
# conda activate hail_qc_env
################################################################
conda activate ~/.conda/envs/hail_env/


# Define chromosome mapping
if [[ $SLURM_ARRAY_TASK_ID -le 22 ]]; then
    chrom="chr${SLURM_ARRAY_TASK_ID}"
elif [[ $SLURM_ARRAY_TASK_ID -eq 23 ]]; then
    chrom="chrX"
elif [[ $SLURM_ARRAY_TASK_ID -eq 24 ]]; then
    chrom="chrY"
else
    echo "Invalid SLURM_ARRAY_TASK_ID: $SLURM_ARRAY_TASK_ID"
    exit 1
fi

interval_list="/staging/biology/u4432941/twb_gnomad_qc/resources/interval_list/$chrom.txt"
vcf_file="/staging/biology/u4432941/twb_gnomad_qc/file.list"
# vcf_file="/staging/biology/u4432941/twb_gnomad_qc/hq164.file_list"

echo "Running for chromosome: $chrom"
echo "GVCF file: ${vcf_file}"
echo "Interval list: ${interval_list}"

python3 01_create_vds.py \
    --partition "ngs372G" \
    --gvcfs ${vcf_file} \
    --batch-size 50 \
    --intervals ${interval_list}
