#!/usr/bin/sh
#SBATCH -A MST109178        # Account name/project number
#SBATCH -J TWB1492_LD_pruning        # Job name
#SBATCH -p ngs372G          # Partition Name (Queue name)
#SBATCH -c 56               # Number of cores
#SBATCH --mem=372G          # Memory allocation
#SBATCH -o logs/TWB1492_LD_pruning_%j_%a.out.log          # Path to the standard output file
#SBATCH -e logs/TWB1492_LD_pruning_%j_%a.err.log          # Path to the standard error ouput file
#SBATCH --mail-user=xuanchou60@gmail.com
#SBATCH --mail-type=FAIL,END
#SBATCH --array=22       # 1-22 for autosomes, 23 for chrX, 24 for chrY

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
else
    echo "Invalid SLURM_ARRAY_TASK_ID: $SLURM_ARRAY_TASK_ID"
    exit 1
fi

echo "Running for chromosome: $chrom"

python3 05_ld_pruning_by_chr.py \
    --partition "ngs1T_18" \
    --chrom ${chrom} \
    --overwrite
