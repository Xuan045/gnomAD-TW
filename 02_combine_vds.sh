#!/usr/bin/sh
#SBATCH -A MST109178        # Account name/project number
#SBATCH -J TWB1492_vds_batch_wgs        # Job name
#SBATCH -p ngs1T_18          # Partition Name (Queue name)
#SBATCH -c 18               # Number of cores
#SBATCH --mem=1000G          # Memory allocation
#SBATCH -o logs/TWB1492_vds_batch_wgs.out.log          # Path to the standard output file
#SBATCH -e logs/TWB1492_vds_batch_wgs.err.log          # Path to the standard error ouput file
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

python3 01_create_vds.py \
    --partition "ngs1T_18" \
    --combine-chr \
    --batch-size 100