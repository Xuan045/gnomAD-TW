import hail as hl
from hail.methods import sample_qc
import pandas as pd
import matplotlib.pyplot as plt

# Output directory
outdir = "/staging/biology/u4432941/twb_gnomad_qc/03_sample_hard_filtering"
os.makedirs(outdir, exist_ok=True)
os.chdir(outdir)

hl.init(master='local[*]',
        spark_conf={
            'spark.driver.memory': '183g', 
            'spark.executor.memory': '183g'
            },
        log="hard_filtering.log")

# Load the reference genome from local file
rg = hl.get_reference('GRCh38')
rg.add_sequence('/work/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/Homo_sapiens_assembly38.fasta',
                '/work/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/Homo_sapiens_assembly38.fasta.fai') 
hl.default_reference("GRCh38")

# Load VDS
vds = hl.vds.read_vds("/staging/biology/u4432941/twb_gnomad_qc/02_sex_infer/test50_split.vds")
autosome_vds = hl.vds.filter_chromosomes(vds, keep_autosomes=True)

# Compute per-sample metrics
test50_qc = hl.vds.sample_qc(autosome_vds)
test50_qc.export("sample_qc.tsv")

# Plot
test50_qc_df = test50_qc.to_pandas()

qc_metrics = [
    "n_het", "n_hom_var", "n_non_ref", "n_singleton", "n_singleton_ti", "n_singleton_tv",
    "n_snp", "n_insertion", "n_deletion", "n_transition", "n_transversion",
    "n_star", "r_ti_tv", "r_ti_tv_singleton", "r_het_hom_var", "r_insertion_deletion"
]

# Iterate through each QC metric and plot its histogram
for metric in qc_metrics:
    data = test50_qc_df[metric]
    
    # Plot histogram
    plt.figure(figsize=(8, 6))
    plt.hist(data, bins=50, color='#2980b9', alpha=0.7, edgecolor='black')
    plt.title(metric, loc='left')
    plt.xlabel(metric)
    plt.ylabel('Frequency')
    plt.grid(axis='y', alpha=0.75)
    plt.savefig(f"{metric}.png", dpi=300, bbox_inches='tight')

