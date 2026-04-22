#!/usr/bin/env python3
import argparse
import logging
import pandas as pd
import matplotlib.pyplot as plt
import os

import hail as hl
from hail.methods import sample_qc
from gnomad.utils.annotations import bi_allelic_expr
from gnomad.utils.filtering import (
    add_filters_expr,
)
from gnomad.sample_qc.filtering import (
    compute_stratified_sample_qc,
)


from resources.utils import (
    get_data, 
    initialize_hail,
    filter_low_conf_regions
)
from resources.twb_versioned_resources import (
    CURRENT_VERSION, 
    twb_vds,
    get_sample_qc_root,
    get_sample_qc,
    sex,
    charr,
    hard_filtered_samples,
)


logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("hard_filters")
logger.setLevel(logging.INFO)

def compute_sample_qc() -> hl.Table:
    """
    Perform sample QC on the raw split matrix table using `compute_stratified_sample_qc`.

    :return: Table containing sample QC metrics
    :rtype: hl.Table
    """  
    logger.info("Filter to autosomal variants and removes variants within centromeres and telomeres")
    
    vds = twb_vds.vds()
    
    # Filter to autosomal chromosomes
    vds = hl.vds.filter_chromosomes(vds, keep_autosomes=True)
    
    # Remove centromeres and telomeres
    mt = vds.variant_data
    mt = filter_low_conf_regions(
        mt, 
        filter_telomeres_and_centromeres=True,
        filter_lcr=False,
        filter_segdup=False,
    )
    
    # Compute sample QC on stratified data (bi-allelic and multi-allelic)
    # Try to read the sample QC table if it exists
    if hl.utils.hadoop_exists(get_sample_qc().path):
        sample_qc_ht = get_sample_qc().ht()
        
        # Ensure the table is not empty
        if sample_qc_ht.count() == 0:
            logger.info("Sample QC table exists but is empty. Recomputing QC...")
            recompute_qc = True
        else:
            logger.info("Sample QC table loaded successfully.")
            recompute_qc = False
    else:
        logger.info("Sample QC table does not exist. Computing QC...")
        recompute_qc = True
    
    # If the QC table does not exist or is empty, compute it
    if recompute_qc:
        sample_qc_ht = compute_stratified_sample_qc(
            mt,
            strata={
                "bi_allelic": bi_allelic_expr(mt),
                "multi_allelic": ~bi_allelic_expr(mt),
            },
            tmp_ht_prefix=get_sample_qc("").path[:-4],
            gt_col="LGT",
        )
        
        # Remove annotations that cannot be computed from the sparse format
        sample_qc_ht = sample_qc_ht.annotate(
            **{
                x: sample_qc_ht[x].drop(
                    "n_called", "n_not_called", "n_filtered", "call_rate"
                )
                for x in sample_qc_ht.row_value
            }
        )
        
        sample_qc_ht.write(get_sample_qc().path, overwrite=args.overwrite)
        
    logger.info("Sample QC table is ready.")
    
    return mt, sample_qc_ht

def compute_charr(
    mt: hl.MatrixTable,
) -> hl.Table:     
    """
    Compute CHARR (Contamination and Heterozygosity Adjusted Reference allele Ratio) for each sample.
    
    :param mt: MatrixTable
    :return: Table containing CHARR metrics
    :rtype: hl.Table
    """
    # Try to read the CHARR table if it exists
    if hl.utils.hadoop_exists(charr.path):
        charr_result = charr.ht()
        
        # Ensure the table is not empty
        if charr_result.count() == 0:
            logger.info("CHARR table exists but is empty. Recomputing QC...")
            compute_charr = True
        else:
            logger.info("CHARR table loaded successfully.")
            compute_charr = False
    else:
        logger.info("CHARR table does not exist. Computing CHARR...")
        compute_charr = True
        
    
    if compute_charr:
        # Filter to high-quality, autosomal, bi-allelic homozygous SNVs and compute the mean of reference allele balances per sample
        mt = mt.filter_rows(
            bi_allelic_expr(mt) & # Filter for bi-allelic
            (hl.is_snp(mt.alleles[0], mt.alleles[1])) # Filter for SNPs
        )
        mt.checkpoint("temp/qc.mt", overwrite=True)
        
        # Filter for homozygous
        mt = mt.filter_entries(
            (mt.LGT.is_hom_ref() | mt.LGT.is_hom_var()) 
        )

        # with fewer than 10,000 samples, require a reference AF in 'reference_data_source'. -> load gnomAD
        gnomad_sites = hl.read_table(get_data("gnomad_v312_table"))
        charr_result = hl.compute_charr(mt, ref_AF=(1 - gnomad_sites[mt.row_key].freq[0].AF))
        
        logger.info("CHARR computed, writing to disk...")
        charr_result.write(charr.path, overwrite=args.overwrite)

    return charr_result

def gather_metadata() -> hl.Table:
    """
    Gather metadata from sample QC, sex QC and CHARR tables.
    
    :return: Table with metadata
    :rtype: hl.Table
    """    
    bam_metrics = hl.import_table(
        get_data("qc_metrics"), 
        delimiter="\t", key="s", 
        types={"median_insert_size": hl.tfloat64,
               "frac_chimeric_reads": hl.tfloat64,}
    )
    sex_metrics = sex.ht().rename({'autosomal_mean_dp': 'chr20_mean_dp'})
    charr_metrics = charr.ht()
    
    # Merge these tables
    merged_ht = sex_metrics.annotate(
        **bam_metrics[sex_metrics.key],
        **charr_metrics[sex_metrics.key],
    )
    merged_ht = merged_ht.key_by("s")
    
    return merged_ht

def plot_histogram(data, metric, outdir):
    """
    Plot histogram for a given QC metric.

    :param data: List or array of values for the metric
    :param metric: Metric name (used for title and filename)
    :param outdir: Output directory for saving plots
    """
    plt.figure(figsize=(8, 6))
    plt.hist(data, bins=50, color='#2980b9', alpha=0.7, edgecolor='black')
    plt.title(metric, loc='left')
    plt.xlabel(metric)
    plt.ylabel('Frequency')
    plt.grid(axis='y', alpha=0.75)
    
    # Save plot
    output_path = os.path.join(outdir, f"{metric}.png")
    plt.savefig(output_path, dpi=300, bbox_inches='tight')
    plt.close()
    
def plot_sample_qc(
    meta_ht: hl.Table,
    outdir: str
):
    """
    Plot sample QC metrics.
    
    :param meta_ht: Table containing bam QC, sex QC and CHARR metadata generated by `gather_metadata`
    """
    for strat_name in ["bi_allelic", "multi_allelic"]:
        sample_qc_ht = get_sample_qc(strat_name).ht()

        # Create output directory
        os.makedirs(f"{outdir}/{strat_name}_qc_metrics_plt", exist_ok=True)
        
        # Extract QC metrics
        qc_struct = sample_qc_ht.select(**sample_qc_ht.sample_qc).to_pandas()
        
        qc_metrics = [
            "n_het", "n_hom_var", "n_non_ref", "n_singleton", "n_singleton_ti", "n_singleton_tv",
            "n_snp", "n_insertion", "n_deletion", "n_transition", "n_transversion",
            "n_star", "r_ti_tv", "r_ti_tv_singleton", "r_het_hom_var", "r_insertion_deletion"
        ]
        
        # Iterate through each QC metric and plot
        for metric in qc_metrics:
            if metric in qc_struct.columns:
                data = qc_struct[metric]
                plot_histogram(data, metric, f"{outdir}/{strat_name}_qc_metrics_plt")
    
    # QC metrics from metadata
    os.makedirs(f"{outdir}/qc_metrics_plt", exist_ok=True)
    metadata_metrics = [
        "chr20_mean_dp", "median_insert_size", "charr", "frac_chimeric_reads"
    ]
    
    meta_ht = meta_ht.to_pandas()
    for metric in metadata_metrics:
        data = meta_ht[metric]
        plot_histogram(data, metric, f"{outdir}/qc_metrics_plt")
        
    
def compute_hard_filters(
    mt: hl.MatrixTable,
    meta_ht: hl.Table,
    sample_qc_ht: hl.Table,
    cov_threshold: int = 20,
    max_n_snp: float = 2e6,
    min_n_snp: float = 1.5e6,
    max_n_singleton: float = 1e5,
    max_r_het_hom_var: float = 3.3,
    max_pct_contamination: float = 3.00,
    max_pct_chimera: float = 1.00,
    min_median_insert_size: int = 250,
) -> hl.Table:
    """
    Apply hard filters to samples and return Table with samples and the reason for filtering.

    This function expects a sex table generated by `sex_infer.py`.

    :param mt: MatrixTable
    :param meta_ht: Table containing QC metadata generated by `gather_metadata`
    :param sample_qc_ht: Table containing sample QC metrics generated by `compute_sample_qc`
    :param cov_threshold: Filtering threshold to use for chr20 coverage
    :param max_n_snp: Filtering threshold to use for the max number of SNPs
    :param min_n_snp: Filtering threshold to use for the min number of SNPs
    :param max_n_singleton: Filtering threshold to use for the max number of singletons
    :param max_r_het_hom_var: Filtering threshold to use for the max ratio of heterozygotes to alternate homozygotes
    :param max_pct_contamination: Filtering threshold to use for max percent contamination (this is a percent not a
        proportion, e.g. 5% == 5.00, %5 != 0.05)
    :param max_pct_chimera: Filtering threshold to use for max percent chimera (this is a percent not a proportion,
        e.g. 5% == 5.00, %5 != 0.05)
    :param min_median_insert_size: Filtering threshold to use for min median insert size
    :param charr_table: Path to the table generated by `compute_charr`
    :return: Table of hard filtered samples
    :rtype: hl.Table
    """
    ht = mt.cols()
    logger.info(f"Initial number of samples: {ht.count()}")

    hard_filters = dict()

    # Remove low-coverage samples
    # chrom 20 coverage is computed to infer sex and used here
    hard_filters["low_coverage"] = meta_ht[ht.key].chr20_mean_dp < cov_threshold

    # Remove extreme raw bi-allelic sample QC outliers
    # These were determined by visual inspection of the metrics
    bi_allelic_qc_struct = sample_qc_ht.select(**sample_qc_ht.sample_qc)[ht.key]
    hard_filters["bad_qc_metrics"] = (
        (bi_allelic_qc_struct.n_snp > max_n_snp)
        | (bi_allelic_qc_struct.n_snp < min_n_snp)
        | (bi_allelic_qc_struct.n_singleton > max_n_singleton)
        | (bi_allelic_qc_struct.r_het_hom_var > max_r_het_hom_var)
    )

    # Remove samples that fail picard metric thresholds
    hard_filters["chimera"] = meta_ht[ht.key].frac_chimeric_reads > max_pct_chimera
    
    # Remove samples that fail contamination thresholds
    hard_filters["contamination"] = meta_ht[ht.key].charr > max_pct_contamination

    # Remove samples that fail insert size thresholds
    hard_filters["insert_size"] = (
        meta_ht[ht.key].median_insert_size < min_median_insert_size
    )

    # Remove samples with ambiguous sex assignments
    hard_filters["ambiguous_sex"] = meta_ht[ht.key].sex_karyotype == "ambiguous"
    hard_filters["sex_aneuploidy"] = ~hl.set({"ambiguous", "XX", "XY"}).contains(
        meta_ht[ht.key].sex_karyotype
    )

    # Add filters to the table
    ht = ht.annotate(
        hard_filters=add_filters_expr(filters=hard_filters),
    )
    
    ht = ht.annotate_globals(
        hard_filter_cutoffs=hl.struct(
            min_cov=cov_threshold,
            max_n_snp=max_n_snp,
            min_n_snp=min_n_snp,
            max_n_singleton=max_n_singleton,
            max_r_het_hom_var=max_r_het_hom_var,
            max_pct_contamination=max_pct_contamination,
            max_pct_chimera=max_pct_chimera,
            min_median_insert_size=min_median_insert_size,
        ),
    )
    ht.export(hard_filtered_samples.path.replace(".ht", ".tsv"))

    # Filter out samples that failed any of the hard filters
    ht = ht.filter(hl.len(ht.hard_filters) > 0)
    logger.info(f"Number of samples removed: {ht.count()}")

    return ht

def main(args):
    # Output directory
    outdir = f"{get_sample_qc_root(CURRENT_VERSION)}/03_sample_hard_filtering"
    logger.info(f"Output directory: {outdir}")
    os.makedirs(outdir, exist_ok=True)

    
    # If plot is true, after computing and plotting sample QC metrics, stop script
    if args.sample_qc_plot:
        # Initialize Hail
        logger.info("Initializing Hail...")
        initialize_hail(
            log_file=f"{outdir}/{CURRENT_VERSION}_hard_filters_plotting.log", 
            partition=args.partition
        )
        
        # Compute sample QC on raw variants
        logger.info("Computing sample QC...")
        mt, sample_qc_ht = compute_sample_qc()
        
        # Compute CHARR
        logger.info("Computing CHARR...")
        compute_charr(mt)
        
        # Gather metadata so far
        logger.info("Gathering metadata...")
        meta_ht = gather_metadata()
    
        logger.info("sample_qc_plot is set, plot QC metrics")
        plot_sample_qc(
            meta_ht=meta_ht,
            outdir=outdir
        )
        
        logger.info("Done.")
        return
    
    # If plot is not true, perform hard filtering
    if not args.sample_qc_plot:
        # Initialize Hail
        logger.info("Initializing Hail...")
        initialize_hail(
            log_file=f"{outdir}/{CURRENT_VERSION}_hard_filtering.log", 
            partition=args.partition
        )
        
        logger.info("Performing hard filters...")
        
        # Gather metadata
        logger.info("Gathering metadata...")
        meta_ht = gather_metadata()
        mt = hl.read_matrix_table("temp/qc.mt")
        
        # Compute hard filters
        logger.info("Performing hard filters...")
        sample_qc_ht = get_sample_qc("bi_allelic").ht()
        sample_qc_ht.export("temp/sample_qc.ht")
        hard_filters_ht = compute_hard_filters(mt, meta_ht=meta_ht, sample_qc_ht=sample_qc_ht)
        hard_filters_ht.write(hard_filtered_samples.path, overwrite=args.overwrite)
        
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
        help="Partition size for Spark configuration.",
        type=str,
        default="ngs186G",
    )
    parser.add_argument(
        "--sample_qc_plot",
        help="If true, plot sample QC metrics and stop script (default: False)",
        action="store_true"
    )
    args = parser.parse_args()
    main(args)
