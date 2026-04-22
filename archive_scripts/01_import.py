import hail as hl
import math

OUTDIR = "/staging/reserve/jacobhsu/TWB/TWBR11106-05/Phenotypes_TX/twb_hail_qc"
BATCH_SIZE = 100

# Set up hail
hl.init(master='local[*]',
        spark_conf={
            'spark.driver.memory': '183g', 
            'spark.executor.memory': '183g'
            },
        log="import_hail.log")

# Load the reference genome from local file
rg = hl.get_reference('GRCh38')
rg.add_sequence('/work/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/Homo_sapiens_assembly38.fasta',
                '/work/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/Homo_sapiens_assembly38.fasta.fai') 
hl.default_reference("GRCh38")

with open("/staging/biology/u4432941/twb_gnomad_qc/file.list", "r") as VCF_FILE:
    VCF = [line.strip() for line in VCF_FILE]

# Generate VDS
# get paths of all vcf files
gvcfs = [vcf for vcf in VCF]
print(f"info: Found {len(gvcfs)} gVCFs")

# # TODO For testing, use only 2 VCFs
# gvcfs = gvcfs[:2]

combiner = hl.vds.new_combiner(
    output_path=f'{OUTDIR}/twb1492.vds',
    temp_path=f'{OUTDIR}/temp',
    gvcf_paths=gvcfs,
    use_genome_default_intervals=True,
)
combiner.run()


# def load_vcfs_to_vds_mt(OUTDIR: str, TEMPDIR: str):
#     """
#     load VCFs and save as hail mt.

#     """
#     # Generate VDS
#     # get paths of all vcf files
#     gvcfs = [vcf for vcf in VCF]
#     print(f"info: Found {len(gvcfs)} gVCFs")
    
#     # TODO For testing, use only 2 VCFs
#     gvcfs = gvcfs[:2]
    
#     combiner = hl.vds.new_combiner(
#         output_path=OUTDIR,
#         temp_path=TEMPDIR,
#         gvcf_paths=gvcfs,
#         use_genome_default_intervals=True,
#     )
#     combiner.run()

#     # Load VDS
#     vds = hl.vds.read_vds(OUTDIR)
#     # Save as hail mt
#     mt = hl.vds.to_dense_mt(vds)
#     mt.write("twb1492_input.mt", overwrite=True)


# def main():
#     # = STEP SETUP = #
#     outdir = "twb1492_input.vds"
#     tmpdir = "twb1492_temp"

#     # = STEP LOGIC = #
#     _ = hail_utils.init_hl(tmpdir)

#     # load VCFs
#     load_vcfs_to_vds_mt(outdir, tmpdir)

# if __name__ == "__main__":
#     main()

