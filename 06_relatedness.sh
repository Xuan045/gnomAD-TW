#!/usr/bin/bash
#SBATCH -A MST109178        # Account name/project number
#SBATCH -J TWB1492_KING         # Job name
#SBATCH -p ngs2T_28           # Partition Name 等同PBS裡面的 -q Queue name
#SBATCH -c 28               # 使用的core數 請參考Queue資源設定
#SBATCH --mem=2000g           # 使用的記憶體量 請參考Queue資源設定
#SBATCH -o logs/TWB1492_KING.out.log          # Path to the standard output file
#SBATCH -e logs/TWB1492_KING.err.log          # Path to the standard error ouput file
#SBATCH --mail-type=END              # 指定送出email時機 可為NONE, BEGIN, END, FAIL, REQUEUE, ALL

WKDIR="/staging/reserve/jacobhsu/TWB/TWBR11106-05/Phenotypes_TX/twb_hail_qc/TWB1492/06_relatedness"
FILE="${WKDIR}/TWB1492_qc.vcf.bgz"
PARA="TWB1492"

PLINK2=/work/opt/ohpc/Taiwania3/pkg/biology/PLINK2/PLINK_v2.00a5/bin/plink2
BCFTOOLS="/opt/ohpc/Taiwania3/pkg/biology/BCFtools/bcftools_v1.13/bin/bcftools"
KING="/opt/ohpc/Taiwania3/pkg/biology/KING/KING_v2.2.7/king"

cd ${WKDIR}

# Convert VCF to PLINK
# $PLINK2 --vcf $FILE --make-bed --out ${PARA}

# # Kingship estimation using KING
# $KING \
#     -b ${PARA}.bed \
#     --related --degree 2 \
#     --cpus 14 \
#     --prefix ${WKDIR}/${PARA}_king

# Kingship estimation
$PLINK2 \
    --bfile ${PARA} \
    --make-king-table \
    --out ${PARA}.king_table
$PLINK2 \
    --bfile ${PARA} \
    --make-king-table \
    --king-table-filter 0.0884 \
    --out ${PARA}.2degree
$PLINK2 \
    --bfile ${PARA} \
    --king-cutoff 0.0884 \
    --out ${PARA}.2degree
