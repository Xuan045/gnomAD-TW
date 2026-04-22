import sys
import argparse
import logging
import os
from typing import Union

# Add the correct path to Python's module search paths
sys.path.append("/staging/biology/u4432941/twb_gnomad_qc/")

import hail as hl
from gnomad.utils.filtering import filter_to_adj

from resources.utils import (
    get_data,
    initialize_hail,
)
from resources.twb_versioned_resources import (
    CURRENT_VERSION,
    get_sample_qc_root,
    hc_sites_preld,
    get_twb_vds,
)


logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("LD pruning")
logger.setLevel(logging.INFO)

def create_filtered_dense_mt(
    mtds: Union[hl.vds.VariantDataset, hl.MatrixTable],
    pre_determined_sites: hl.Table,
    split: bool = False,
) -> hl.MatrixTable:
    """
    Filter a sparse MatrixTable or VariantDataset to a set of predetermined QC sites and return a dense MatrixTable.

    :param mtds: Input MatrixTable or VariantDataset.
    :param split: Whether `mtds` should have multi-allelics split before filtering
        variants.
    :return: Filtered and densified MatrixTable.
    """
    is_vds = isinstance(mtds, hl.vds.VariantDataset)

    if is_vds:
        vds = mtds
    else:
        logger.info("Converting MatrixTable to VariantDataset...")
        mtds = mtds.select_entries("END", "LA", "LGT", "GQ", "DP", "LAD")
        vds = hl.vds.VariantDataset.from_merged_representation(mtds)

    if split:
        logger.info("Performing split-multi...")
        vds = hl.vds.split_multi(vds, filter_changed_loci=True)

    logger.info("Filtering variants to predetermined QC variants...")
    vds = hl.vds.filter_variants(vds, pre_determined_sites)

    logger.info("Densifying data...")
    mt = hl.vds.to_dense_mt(vds)

    mt = mt.select_entries("GT", "GQ", "DP", "AD")

    return mt

def main(args):
    # Output directory
    # outdir = f"{get_sample_qc_root(CURRENT_VERSION)}/06_ancestry_inference"
    outdir = "/staging/biology/u4432941/twb_gnomad_qc/TWB1492/06_ancestry_inference"
    logger.info(f"Output directory: {outdir}")
    os.makedirs(outdir, exist_ok=True)
    
    chr = args.chromosome if args.chromosome else None
    overwrite = args.overwrite
    
    logger.info("Initializing Hail...")
    initialize_hail(
        log_file=f"{CURRENT_VERSION}_hgdp_tgp.ld_pruning.{chr}.log",
        partition=args.partition,
    )

    # Load files
    hgdp_mt = hl.read_matrix_table(get_data("gnomad_v312_hgdp_1kg_subset_mt"))
    vds = get_twb_vds(remove_hard_filtered_samples=True, autosomes_only=True)

    # Keep high quality samples of the HGDP and 1KG subset
    hgdp_mt = hgdp_mt.filter_cols(
        (hgdp_mt.high_quality) &
        (hgdp_mt.gnomad_release)
    )
    logger.info(f"Number of high quality HGDP samples: {hgdp_mt.count_cols()}")
    
    # Filter to desired chromosomes
    logger.info(f"Filtering to desired chromosomes ({chr})...")
    if chr:
        vds = hl.vds.filter_chromosomes(vds, keep=chr)
        hgdp_mt = hl.filter_intervals(hgdp_mt, [hl.parse_locus_interval(chr)])
    
    # Filter to pre-defined sites
    logger.info("Filtering to pre-defined sites...")
    pre_ld_sites = hc_sites_preld.ht()
    dense_mt = create_filtered_dense_mt(
        vds, 
        pre_determined_sites=pre_ld_sites,
        split=True
    )
    hgdp_mt = hgdp_mt.filter_rows(hl.is_defined(pre_ld_sites[hgdp_mt.locus, hgdp_mt.alleles]))
    
    # Merge TWB and ref panel
    logger.info("Merging TWB and reference")
    hgdp_mt = hgdp_mt.select_entries(
        "GT", "GQ", "DP", "AD"
    ).select_globals().select_cols()
    mt = dense_mt.union_cols(hgdp_mt)
    logger.info(f"Number of samples after merging: {mt.count_cols()}")
    logger.info(f"Number of variants after merging: {mt.count_rows()}")
    
    # Filter to adj
    logger.info("Filtering to adj")
    mt = filter_to_adj(mt)
    logger.info(f"Number of variants after filtering to adj: {mt.count_rows()}")
    
    # Run Hail's common variant statistics (QC metrics) 
    mt = hl.variant_qc(mt) 

    # Filter to variants with AF between 0.05 & 0.95, and call rate greater than 0.999    
    mt = mt.filter_rows(((mt.variant_qc.AF[0] > 0.05) & (mt.variant_qc.AF[1] > 0.05)) &
                        ((mt.variant_qc.AF[0] < 0.95) & (mt.variant_qc.AF[1] < 0.95)) &
                        (mt.variant_qc.call_rate > 0.999))

    # Perform LD pruning
    logger.info(f"Performing LD pruning on {chr}...")
    pruned_ht = hl.ld_prune(mt.GT, r2=0.1)
    logger.info(f"Number of pruned variants on {chr}: {pruned_ht.count()}")

    # Write pruned HT
    pruned_ht.write(f"{outdir}/{chr}_pruned.ht", overwrite=overwrite)
    logger.info(f"Writing pruned variants to {outdir}/{chr}_pruned.ht")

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
    parser.add_argument(
        "--chromosome",
        help="Chromosome to include in LD pruning (e.g., chr21).",
        type=str,
        default=None,
    )
    args = parser.parse_args()
    main(args)