#!/usr/bin/sh
#SBATCH -A MST109178        # Account name/project number
#SBATCH -J TWB1492_plink_pca        # Job name
#SBATCH -p ngs3T_56          # Partition Name (Queue name)
#SBATCH -c 56               # Number of cores
#SBATCH --mem=3000G          # Memory allocation
#SBATCH -o logs/TWB1492_plink_pca.out.log          # Path to the standard output file
#SBATCH -e logs/TWB1492_plink_pca.err.log          # Path to the standard error ouput file
#SBATCH --mail-user=
#SBATCH --mail-type=FAIL,END

PLINK=/work/opt/ohpc/Taiwania3/pkg/biology/PLINK2/PLINK_v2.00a5/bin/plink2
FILEDIR=/staging/reserve/jacobhsu/TWB/TWBR11106-05/Phenotypes_TX/twb_hail_qc/TWB1492/07_pca
$PLINK \
    --bfile $FILEDIR/TWB1492_HGDP_TGP_af0.05 \
    --pca 20 \
    --out $FILEDIR/TWB1492_HGDP_TGP_af0.05_pca \
