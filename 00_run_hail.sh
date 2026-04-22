#!/usr/bin/sh
#SBATCH -A MST109178        # Account name/project number
#SBATCH -J TWB1492_king  # Job name
#SBATCH -p ngs2T_36          # Partition Name (Queue name)
#SBATCH -c 36               # Number of cores
#SBATCH --mem=2000G          # Memory allocation
#SBATCH -o logs/TWB1492_king.out.log          # Path to the standard output file
#SBATCH -e logs/TWB1492_king.err.log          # Path to the standard error ouput file
#SBATCH --mail-user=xuanchou60@gmail.com
#SBATCH --mail-type=FAIL,END

##SBATCH -n 4

module load old-module
# Hail 0.2.132
module load biology/OpenJDK/22.0.1
# Hail 0.2.130
# module load biology/OpenJDK/8
module load biology/Anaconda/Anaconda3

n_partitions=$((SLURM_CPUS_ON_NODE * 2))
ulimit -n 65535
ulimit -u 16384

################################################################
# # Set up the environment 
# env="/staging/biology/u4432941/twb_gnomad_qc/environment.yml"
# conda create -f $env
# conda activate hail_qc_env
################################################################
conda activate ~/.conda/envs/hail_env/

# python3 vds_count.py

# # Step 2: sex inference
# python3 02_sex_infer.py \
#     --partition "ngs3T_56" \
#     --overwrite \
#     --compute_varqc \
#     --compute_cov \
#     --reformat_haploid_calls

# Step 3: sample hard filtering
# Plotting to visualize the sample QC metrics
# python3 03_sample_hard_filtering.py \
#     --partition "ngs3T_56" \
#     --sample_qc_plot \
#     --overwrite

# # Perform hard filtering on the samples
# python3 03_sample_hard_filtering.py \
#     --partition "ngs1T_18" \
#     --overwrite

# Step 4: generate mt qc
# Generate high quality gnomad sites
# python3 generate_gnomad.py

# python3 04_generate_mt_qc.py \
#     --partition "ngs1T_18" \
#     --overwrite

# python3 05_relatedness_pca.py --overwrite

# python3 06_relatedness_inference.py \
#     --n_partitions ${n_partitions} \
#     --partition "ngs2T_28" \
#     --relatedness-method "plink_king" \
#     --overwrite

# python3 06_relatedness_inference.py \
#     --n_partitions ${n_partitions} \
#     --partition "ngs2T_28" \
#     --relatedness-method "king" \
#     --overwrite


python3 07_plot_pca.py \
    --partition "ngs2T_36" \
    --n-partitions ${n_partitions} \
    --overwrite

# python3 08_gen_anc_rf.py --overwrite

# python3 09_outlier_filtering.py --overwrite

# python 10_generate_final_table.py --overwrite

conda deactivate

