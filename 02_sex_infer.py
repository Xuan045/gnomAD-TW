import argparse
import pandas as pd
import matplotlib.pyplot as plt
import logging
import os

import hail as hl
from gnomad.sample_qc.pipeline import annotate_sex

from resources.utils import get_data, initialize_hail
from resources.twb_versioned_resources import (
    CURRENT_VERSION,
    get_sample_qc_root,
    twb_vds,
    reformatted_sparse_mt,
    varqc,
    sex,
)

logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("sex_infer")
logger.setLevel(logging.INFO)
# BATCH_SIZE = 30

def reformat_dragen_haploid_calls():
    """
    Reformat haploid calls on chrX and chrY and drop LPL field.
    
    :return: Modified VDS
    """
    logger.info("Reformatting VDS: Handling haploid calls and dropping LPL field...")
    
    # Load VDS and filter to sex chromosomes
    vds = twb_vds.vds()
    vds = hl.vds.filter_chromosomes(
        vds, 
        keep=["chrX", "chrY"]
    )
    
    vd = vds.variant_data
    modified_vd = vd.annotate_entries(
        LGT=hl.if_else(
            vd.LGT.ploidy == 1,
            hl.call(vd.LGT[0], vd.LGT[0]),
            vd.LGT
        )
    )
    
    modified_vd = modified_vd.drop('LPL')
    return modified_vd

def load_wgs_intervals():
    """Load WGS intervals and filter for sex chromosomes."""
    wgs_intervals = hl.import_locus_intervals(get_data("wgs_interval"))
    chr_to_keep = {"chrX", "chrY", "chr20"}
    return wgs_intervals.filter(hl.literal(chr_to_keep).contains(wgs_intervals.interval.start.contig))
    
    
def sex_infer(
    vds,
    aaf_threshold: float = 0.01, 
    f_stat_cutoff: float = 0.5
) -> hl.Table: 
    """
    Impute sample sex based on X-chromosome heterozygosity and sex chromosome ploidy.
    
    :param aaf_threshold: Minimum alternate allele frequency to be used in f-stat calculations.:param aaf_threshold: Minimum alternate allele frequency to be used in f-stat calculations.
    :param vds: Input raw VDS
    :return: Table containing sex infer metrics
    :rtype: hl.Table
    """
    # Filter to AF using varqc table
    logger.info(f"Filtering variants based on AF ({aaf_threshold})...")
    varqc_ht = varqc.ht()    
    varqc_ht = varqc_ht.filter(
        varqc_ht.variant_qc.AF[1] > aaf_threshold
    )
    varqc_ht = varqc_ht.select(AF=varqc_ht.variant_qc.AF[1])
    varqc_ht.checkpoint(f"temp/{CURRENT_VERSION}_af0.01_sites.ht", overwrite=args.overwrite)
    
    # # Split multi-allelic sites
    # vds = hl.vds.split_multi(vds)
    # # Extract common variants (AF > 0.01)
    # mt = vds.variant_data
    # mt = mt.annotate_rows(call_stats = hl.agg.call_stats(mt.GT, mt.alleles))
    # mt = mt.filter_rows(
    #     (mt.call_stats.AF[1] > 0.01) &
    #     (mt.was_split == False)
    # )
    # vds = hl.vds.filter_variants(vds, mt.rows(), keep = True)
    
    # Filter on intervals
    vds = hl.vds.filter_intervals(
        vds, 
        hl.import_bed(get_data("telomere_bed")),
        keep = False
    )
    # Drop existing AF entry
    vd = vds.variant_data.drop("AF")
    vds = hl.vds.VariantDataset(vds.reference_data, vd)
    
    # Annotate sex
    sex_table = annotate_sex(
        vds,
        included_intervals=hl.import_locus_intervals(get_data("wgs_interval")),
        aaf_threshold=aaf_threshold,
        f_stat_cutoff=f_stat_cutoff,
        sites_ht=varqc_ht,
        aaf_expr="AF",
        gt_expr="LGT",
    )
    
    return sex_table
    
def sex_infer_plot(
    sex_table: hl.Table,
    out_dir: str
):
    """
    Plot f-stat frequency chart and chrX_ploidy vs chrY_ploidy scatter plot
    
    :param sex_table: Table containing metrics generated from sex inference
    :param out_dir: Output directory
    """
    sex_table = sex_table.to_pandas()

    # Frequency chart of f-stat
    plt.figure(figsize=(8, 6))
    plt.hist(sex_table['f_stat'], bins=20, color='#2980b9', alpha=0.7, edgecolor='black')
    plt.title('f-stat', loc='left')
    plt.ylabel('Frequency')
    plt.grid(axis='y', alpha=0.75)
    plt.savefig(f"{out_dir}/f_stat_frequency_chart.png", dpi=300, bbox_inches='tight')

    # chrX_ploidy and chrY_ploidy dot plot colored by sex_karyotype
    plt.figure(figsize=(8, 6))
    for sex_karyotype, group_data in sex_table.groupby('sex_karyotype'):
        plt.scatter(group_data['chrX_ploidy'], group_data['chrY_ploidy'], label=sex_karyotype, alpha=0.7)

    plt.title('chrX_ploidy vs chrY_ploidy')
    plt.xlabel('chrX_ploidy')
    plt.ylabel('chrY_ploidy')
    plt.legend(title='Sex Karyotype')
    plt.grid(alpha=0.5)
    plt.savefig(f"{out_dir}/chrX_chrY_ploidy_scatter.png", dpi=300, bbox_inches='tight')
    
    
def main(args):
    # Output directory
    outdir = f"{get_sample_qc_root(CURRENT_VERSION)}/02_sex_infer"
    logger.info(f"Output directory: {outdir}")
    os.makedirs(outdir, exist_ok=True)
    
    # Initialize Hail
    logger.info("Initializing Hail...")
    initialize_hail(
        log_file=f"{outdir}/{CURRENT_VERSION}_sex_infer.log",
        partition=args.partition,
        logger=logger,
    )
    
    # Reformat haploid calls on chrX and chrY
    if args.reformat_haploid_calls:
        logger.info("Reformatting VDS before processing...")
        vd = reformat_dragen_haploid_calls()
        
        logger.info("Writing reformatted sparse MT...")
        vd.checkpoint(reformatted_sparse_mt.path, overwrite=args.overwrite)
    else:
        logger.info("Skipping reformatting and using modified MT...")
        vd = reformatted_sparse_mt.mt()
    
    # Replace sex chromosomes with reformatted MT
    vds = twb_vds.vds()
    chr20_vd = hl.vds.filter_chromosomes(
        vds, keep=['chr20']
    ).variant_data
    chr20_vd = chr20_vd.drop('LPL')
    combined_vd = chr20_vd.union_rows(vd)
    vds = hl.vds.VariantDataset(vds.reference_data, combined_vd)

    # Extract chrX, chrY and chr20
    logger.info("Filtering to chrX, chrY and chr20...")
    chr_to_keep = ['chrX', 'chrY', 'chr20']
    vds = hl.vds.filter_chromosomes(vds, keep=chr_to_keep)
    
    # Calculate variant QC
    if args.compute_varqc:
        logger.info("Calculating variant QC...")
        vd = vds.variant_data
        vd = vd.filter_rows(
            (hl.len(vd.alleles) == 2) &
            (hl.is_snp(vd.alleles[0], vd.alleles[1]))
        )
        vd = vd.transmute_entries(GT = hl.vds.lgt_to_gt(vd.LGT, vd.LA))
        
        mt = hl.vds.to_dense_mt(hl.vds.VariantDataset(vds.reference_data, vd))
        varqc_mt = hl.variant_qc(mt)
        varqc_ht = varqc_mt.rows()
        varqc_ht.checkpoint(varqc.path, overwrite=args.overwrite)
    else:
        logger.info("Skipping variant QC computation and using existing HT...")
        
    # Sex infer
    logger.info("Sex inferring...")
    sex_ht = sex_infer(
        vds, 
        aaf_threshold=args.aaf_threshold, 
        f_stat_cutoff=args.f_stat_cutoff
    )
    sex_ht.checkpoint(sex.path, overwrite=args.overwrite)
    sex_ht.export(f"{outdir}/{CURRENT_VERSION}_sex.csv", delimiter=',')
    
    # Plot
    logger.info("Plotting...")
    sex_infer_plot(sex_ht, outdir)
    
    logger.info("Done.")
    
if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--overwrite",
        help="Overwrite all data from this subset (default: False)",
        action="store_true",
    )
    parser.add_argument(
        "--partition",
        help="Partition to process (default: ngs1T_18)",
        type=str,
        default="ngs1T_18",
    )
    parser.add_argument(
        "--reformat_haploid_calls",
        help="Reformat haploid calls and drop LPL before running analysis (default: False)",
        action="store_true",
    )
    parser.add_argument(
        "--compute_cov",
        help="Compute coverage (default: False)",
        action="store_true",
    )
    parser.add_argument(
        "--compute_varqc",
        help="Compute variant QC (default: False)",
        action="store_true",
    )
    parser.add_argument(
        "--aaf_threshold",
        help="Minimum allele frequency threshold (default: 0.01)",
        type=float,
        default=0.01,
    )
    parser.add_argument(
        "--f_stat_cutoff",
        help="F-stat cutoff (default: 0.5)",
        type=float,
        default=0.5,
    )

    args = parser.parse_args()
    main(args)
