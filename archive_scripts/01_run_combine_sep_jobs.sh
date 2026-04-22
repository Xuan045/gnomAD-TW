#!/usr/bin/sh
#SBATCH -A MST109178        # Account name/project number
#SBATCH -J TWB1492_vds_batch        # Job name
#SBATCH -p ngs186G          # Partition Name (Queue name)
#SBATCH -c 28               # Number of cores
#SBATCH --mem=186G          # Memory allocation
#SBATCH -o logs/TWB1492_vds_batch.out.log          # Path to the standard output file
#SBATCH -e logs/TWB1492_vds_batch.err.log          # Path to the standard error ouput file
#SBATCH --mail-user=xuanchou60@gmail.com
#SBATCH --mail-type=FAIL,END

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

chrom=$1
vcf_file=$2
interval_list=$3

echo "Running for chromosome: $chrom"
echo "GVCF file: $vcf_file"
echo "Interval list: $interval_list"

python3 01_create_vds.py --gvcfs $vcf_file \
    --batch-size 100 \
    --intervals $interval_list
