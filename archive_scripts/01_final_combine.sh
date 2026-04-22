#!/usr/bin/sh
#SBATCH -A MST109178
#SBATCH -J final_combine
#SBATCH -p ngs186G
#SBATCH -c 28
#SBATCH --mem=186g
#SBATCH -o final_combine.out.log
#SBATCH -e final_combine.err.log
#SBATCH --mail-user=xuanchou60@gmail.com
#SBATCH --mail-type=END,FAIL

module load old-module
module load biology/OpenJDK/22.0.1
module load biology/Anaconda/Anaconda3

conda activate ~/.conda/envs/hail_env/

python3 <<EOF
import hail as hl

OUTDIR = "/staging/reserve/jacobhsu/TWB/TWBR11106-05/Phenotypes_TX/twb_hail_qc"
num_batches = 15  # specify the number of batches

hl.init(
    master='local[*]',
    spark_conf={
        'spark.driver.memory': '183g',
        'spark.executor.memory': '183g'
    },
    log="combine_final.log"
)

input_vds_paths = [f"{OUTDIR}/batch_{i}.vds" for i in range(num_batches)]

combiner = hl.vds.new_combiner(
    output_path=f"{OUTDIR}/final.vds",
    temp_path=f"{OUTDIR}/temp/final",
    input_vds_paths=input_vds_paths,
    use_genome_default_intervals=True
)

combiner.run()
EOF