#!/usr/bin/sh
#SBATCH -A MST109178        # Account name/project number
#SBATCH -J TWB1492_AS_VQSR          # Job name
#SBATCH -p ngs186G          # Partition Name (Queue name)
#SBATCH -c 28               # Number of cores
#SBATCH --mem=186G          # Memory allocation
#SBATCH -o logs/TWB1492_AS_VQSR.out.log          # Path to the standard output file
#SBATCH -e logs/TWB1492_AS_VQSR.err.log          # Path to the standard error ouput file
#SBATCH --mail-user=
#SBATCH --mail-type=FAIL,END

set -euo pipefail

# ========== CONFIG ==========

REF_DIR="/staging/reserve/jacobhsu/TWB/TWBR11106-05/Phenotypes_TX/twb_hail_qc/resources"
CALLSET_NAME="TWB1492"
GVCF="/path/to/combined.g.vcf.gz"
GVCF_INDEX="${GVCF}.tbi"
DBSNP="/path/to/dbsnp.vcf.gz"
INTERVAL_LIST="/staging/reserve/paylong_ntu/AI_SHARE/reference/GATK_bundle/2.8/hg38/wgs_calling_regions.hg38.interval_list"
REF="/staging/reserve/paylong_ntu/AI_SHARE/reference/GATK_bundle/2.8/hg38/Homo_sapiens_assembly38.fasta"
SITES_ONLY_VCF="/path/to/sites_only.vcf.gz"
INTERVAL_OUT="/staging/reserve/jacobhsu/TWB/TWBR11106-05/Phenotypes_TX/twb_hail_qc/TWB1492/vqsr/intervals"

EXCESS_HET=54.69
SNP_FILTER_LEVEL=99.0
INDEL_FILTER_LEVEL=99.0

# Amount of padding (in bp) to add to each interval you are including.
INTERVAL_PADDING=150
# number of output interval files to split into
INTERVAL_SCATTERS=20

SNP_ANNOTATIONS="QD MQ MQRankSum ReadPosRankSum FS SOR"
INDEL_ANNOTATIONS="QD FS ReadPosRankSum MQRankSum SOR"

THREADS=${SLURM_CPUS_ON_NODE:-4}
MEM_GB=$(echo "${SLURM_MEM_PER_NODE:-160000} / 1024 - 2" | bc)  # 2G buffer
MEM="${MEM_GB}G"

# Load GATK
ml biology
ml OpenJDK/22.0.1
GATK="/work/opt/ohpc/Taiwania3/pkg/biology/GATK/gatk_v4.3.0.0/gatk"

# ========== INTERVAL SPLIT ==========
$GATK --java-options "-Xmx${MEM}" SplitIntervals \
    -R "$REF" \
    -L "$INTERVAL_LIST" \
    --interval-padding ${INTERVAL_PADDING} \
    -O ${INTERVAL_OUT} \
    -scatter ${INTERVAL_SCATTERS} \
    -mode INTERVAL_SUBDIVISION

# # ========== GNARLY GENOTYPER ==========
# # Perform "quick and dirty" joint genotyping
# mkdir -p vcfs

# for i in intervals_scattered/*.list; do
#   NAME=$(basename "$i" .list)
#   gatk GnarlyGenotyper \
#       -R "$REF" \
#       -V "$GVCF" \
#       -L "$i" \
#       --only-output-calls-starting-in-intervals \
#       --keep-all-sites \
#       -D "$DBSNP" \
#       -O vcfs/${CALLSET_NAME}.${NAME}.vcf.gz
# done

# # ========== VARIANT FILTRATION + SITES-ONLY ==========
# mkdir -p sites_only

# for vcf in vcfs/*.vcf.gz; do
#   base=$(basename "$vcf" .vcf.gz)
#   gatk VariantFiltration \
#       -V "$vcf" \
#       --filter-expression "ExcessHet > ${EXCESS_HET}" \
#       --filter-name "ExcessHet" \
#       -O filtered/${base}.filtered.vcf.gz

#   gatk MakeSitesOnlyVcf \
#       -I filtered/${base}.filtered.vcf.gz \
#       -O sites_only/${base}.sites_only.vcf.gz
# done

# # ========== SNP VQSR MODEL TRAINING ==========
# gatk VariantRecalibrator \
#     -V "$SITES_ONLY_VCF" \
#     --resource:hapmap,known=false,training=true,truth=true,prior=15.0 /path/to/hapmap.vcf.gz \
#     --resource:omni,known=false,training=true,truth=true,prior=12.0 /path/to/omni.vcf.gz \
#     --resource:1000G,known=false,training=true,truth=false,prior=10.0 /path/to/1000G.vcf.gz \
#     --resource:dbsnp,known=true,training=false,truth=false,prior=2.0 "$DBSNP" \
#     -an QD -an MQ -an MQRankSum -an ReadPosRankSum -an FS -an SOR \
#     -AS \
#     -mode SNP \
#     --tranches-file snps.tranches \
#     --recal-file snps.recal \
#     --output-model snps.model.report

# # ========== INDEL VQSR MODEL TRAINING ==========
# gatk VariantRecalibrator \
#     -V "$SITES_ONLY_VCF" \
#     --resource:mills,known=false,training=true,truth=true,prior=12.0 /path/to/mills.vcf.gz \
#     --resource:axiomPoly,known=false,training=true,truth=false,prior=10.0 /path/to/axiomPoly.vcf.gz \
#     --resource:dbsnp,known=true,training=false,truth=false,prior=2.0 "$DBSNP" \
#     -an QD -an FS -an ReadPosRankSum -an MQRankSum -an SOR \
#     -AS \
#     -mode INDEL \
#     --tranches-file indels.tranches \
#     --recal-file indels.recal \
#     --output-model indels.model.report

# # ========== APPLY VQSR TO EACH VCF ==========
# mkdir -p recalibrated

# for vcf in filtered/*.filtered.vcf.gz; do
#   base=$(basename "$vcf" .filtered.vcf.gz)

#   gatk ApplyVQSR \
#       -V "$vcf" \
#       -AS \
#       --recal-file indels.recal \
#       --tranches-file indels.tranches \
#       --truth-sensitivity-filter-level $INDEL_FILTER_LEVEL \
#       -mode INDEL \
#       -O tmp.indel.recalibrated.vcf.gz

#   gatk ApplyVQSR \
#       -V tmp.indel.recalibrated.vcf.gz \
#       -AS \
#       --recal-file snps.recal \
#       --tranches-file snps.tranches \
#       --truth-sensitivity-filter-level $SNP_FILTER_LEVEL \
#       -mode SNP \
#       -O recalibrated/${base}.recalibrated.vcf.gz
# done

# # ========== GATHER VCFs (Optional) ==========
# gatk GatherVcfs \
#     --input $(ls recalibrated/*.vcf.gz | sed 's/^/--input /') \
#     --output ${CALLSET_NAME}.gathered.vcf.gz

# tabix ${CALLSET_NAME}.gathered.vcf.gz
