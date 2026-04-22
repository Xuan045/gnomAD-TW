"""
This script generates the QC MT to be used in downstream sample QC.

Pipeline Steps:
1. Loads VDS (autosomes and removes hard-filtered samples)
2. Retains bi-allelic SNVs, high-confidence region variants, 
    and overlaps with gnomAD high-quality sites.
3. Converts VDS to dense MT, applies genotype filters
4. Retains variants with inbreeding coefficient >-0.8, 
    HWE p >1e-8, minor allele frequency >0.001, and call rate >0.99.
5. LD Pruning (r2=0.1)
"""

import argparse
import logging
import os 

import hail as hl
from gnomad.utils.annotations import (
    bi_allelic_site_inbreeding_expr
)
from gnomad.utils.filtering import filter_to_adj
from resources.utils import (
    initialize_hail,
    filter_low_conf_regions,
    get_data,
)
from resources.twb_versioned_resources import (
    qc,
    get_sample_qc_root,
    CURRENT_VERSION,
    get_twb_vds,
    hc_sites_preld,
    hc_sites_postld,
)

logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("generate_mt_qc")
logger.setLevel(logging.INFO)
    

def filter_and_track_variants(vds, logger):
    """
    Filter variants and track the number retained at each step.
    
    Args:
        vds: Hail VDS
        logger: Logger instance
    Returns:
        Filtered Hail VDS
    """
    ht = vds.variant_data.rows()
    
    # Filter to SNVs
    variant_filter_expr = hl.is_snp(ht.alleles[0], ht.alleles[1])
    ht = ht.filter(variant_filter_expr)
    count = ht.count()
    logger.info(f"After SNV filter: {count:,} variants")
    
    # Filter to bi-allelic sites
    variant_filter_expr = ht.was_split == False
    ht = ht.filter(variant_filter_expr)
    count = ht.count()
    logger.info(f"After biallelic filter: {count:,} variants")
    
    # Filter to high confidence regions
    conf_ht = hl.read_table(get_data("high_conf"))
    ht = ht.filter(hl.is_defined(conf_ht[ht.locus]))
    count = ht.count()
    logger.info(f"After high confidence region filter: {count:,} variants")
    
    # Filter to variants overlapping gnomAD high quality sites
    gnomad_ht = hl.read_table(get_data("gnomad_v312_high_qual_table"))
    ht = ht.filter(hl.is_defined(gnomad_ht[ht.key]))
    count = ht.count()
    logger.info(f"After gnomAD overlap filter: {count:,} variants")
    
    # Export filtered variants
    # ht.write("temp/gen_mt_qc.bi_snv_conf_gnomad.ht", overwrite=True)
    
    return hl.vds.filter_variants(vds, ht, keep=True)

def main(args):
    # Output directory
    outdir = get_sample_qc_root(CURRENT_VERSION)
    logger.info(f"Output directory: {outdir}")
    os.makedirs(outdir, exist_ok=True)
    
    # Initialize Hail
    initialize_hail(
        log_file=f"{outdir}/{CURRENT_VERSION}_generate_mt_qc.log", 
        partition=args.partition,
    )
    
    # Load data
    logger.info("Loading vds removing hard-filtered samples and autosomes only")
    vds = get_twb_vds(
        remove_hard_filtered_samples=True, 
        autosomes_only=True
    )
    logger.info(f"Number of autosomal variants: {vds.variant_data.count_rows():,}")
    
    # Split multi-allelic sites
    vds = hl.vds.split_multi(vds)
    logger.info(f"Number of autosomal split variants: {vds.variant_data.count_rows():,}")
    
    # Apply filtering with tracking
    vds = filter_and_track_variants(vds, logger)
    
    # Convert VDS to dense MT
    logger.info("Converting VDS to dense MT")
    mt = hl.vds.to_dense_mt(vds)
    mt = mt.select_entries("GT", "GQ", "DP", "AD")
    
    # Filter genotypes to adj criteria.
    # adj_gq=20, adj_dp=10, adj_ab=0.2, haploid_adj_dp=5
    logger.info("Filtering genotypes to adj criteria")
    mt = filter_to_adj(mt)
    
    # Annotate variants
    logger.info("Annotating variants with adjusted genotypes")
    annotation_expr = {
        "was_split": mt.was_split,
        "AC": hl.agg.sum(mt.GT.n_alt_alleles()),
        "AN": hl.agg.count_where(hl.is_defined(mt.GT)) * 2,
        "site_callrate": hl.agg.fraction(hl.is_defined(mt.GT)),
        "site_inbreeding_coeff": bi_allelic_site_inbreeding_expr(mt.GT),
        "hwe": hl.agg.hardy_weinberg_test(mt.GT),
    }
    mt = mt.annotate_rows(**annotation_expr)
    
    # Apply further filtering
    ht = mt.rows()
    ht = ht.filter(
        (ht.site_inbreeding_coeff > -0.8) & 
        (ht.hwe.p_value > 1e-8) & 
        ((ht.AC / ht.AN) > 0.001) &
        ((ht.AC / ht.AN) < 0.999) &
        (ht.site_callrate > 0.99)
    )
    logger.info(f"After further filtering: {ht.count():,} variants")
    
    # Filter low confidence regions
    ht = filter_low_conf_regions(
        ht,
        filter_telomeres_and_centromeres=True,
        filter_lcr=True,
        filter_segdup=True,
    )
    logger.info(f"After excluding low confidence regions: {ht.count():,} variants")
    
    # Annotate global fields
    annot_fields = {
        "autosomes_only": True,
        "bi_allelic_only": True,
        "snv_only": True,
        "adj_only": True,
        "filter_high_conf_regions": True,
        "filter_high_conf_dataset": f"{get_data('high_conf')}",
        "filter_gnomad_hc_sites": True,
        "min_gnomad_v3_maf": 0.001,
        "min_af": 0.001,
        "min_callrate": 0.99,
        "min_inbreeding_coeff_threshold": -0.8,
        "min_hardy_weinberg_threshold": 1e-8,
        "filter_lcr": True,
        "filter_segdup": True,
        "filter_telomeres_and_centromeres": True,
    }
    ht = ht.annotate_globals(
        **annot_fields
    )
    
    # Checkpoint before LD pruning
    logger.info("Checkpointing before LD pruning")
    # mt.checkpoint(
    #     f"temp/{CURRENT_VERSION}_gen_mt_qc_preld",
    #     overwrite=args.overwrite,
    # )
    ht.checkpoint(
        hc_sites_preld.path,
        overwrite=args.overwrite,
    )
        
    # LD pruning
    logger.info("LD pruning")
    mt = mt.filter_rows(hl.is_defined(ht[mt.row_key]))
    pruned_ht = hl.ld_prune(mt.GT, r2=0.1)
    logger.info(f"Number of variants after LD pruning: {pruned_ht.count():,}")
    
    # Checkpoint after LD pruning
    logger.info("Checkpointing after LD pruning")
    ht = ht.annotate_globals(
        ld_r2=0.1,
    )
    pruned_ht.write(
        hc_sites_postld.path,
        overwrite=args.overwrite,
    )

    pruned_mt = mt.filter_rows(hl.is_defined(pruned_ht[mt.row_key]))
    pruned_mt = pruned_mt.annotate_globals(
        **annot_fields,
        ld_r2=0.1,
    )
    pruned_mt.write(qc.path, overwrite=args.overwrite)
    
    logger.info("Variant QC pipeline complete.")
    
if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--overwrite",
        help="Overwrite all data from this subset (default: False)",
        action="store_true",
    )
    parser.add_argument(
        "--partition",
        help="Partition size for Spark configuration.",
        type=str,
        default="ngs186G",
    )
    args = parser.parse_args()
    main(args)
    