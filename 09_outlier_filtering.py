import argparse
import logging
import os
import math

import hail as hl
from hail.methods import sample_qc

from gnomad.sample_qc.filtering import (
    compute_qc_metrics_residuals,
    compute_stratified_metrics_filter,
)
from gnomad.sample_qc.relatedness import (
    compute_related_samples_to_drop,
)

from resources.utils import *
from resources.twb_versioned_resources import *

logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("sample_outlier_filtering")
logger.setLevel(logging.INFO)

def apply_regressed_filters(
    sample_qc_ht: hl.Table,
    filtering_qc_metrics: List[str],
    include_unreleasable_samples: bool = False,
    n_pcs: int = 16,
) -> hl.Table:
    """
    Compute sample QC metrics residuals after regressing out population PCs and determine what samples are outliers that should be filtered.

    .. note::

        Default left and right MAD for `compute_stratified_metrics_filter` is 4. We modify this for n_singleton_residual
        to be (math.inf, 8.0) and for r_het_hom_var_residual to be (math.inf, 4.0). The math.inf is used to prevent a
        lower cutoff for these metrics.

    :param sample_qc_ht: Sample QC HT
    :param filtering_qc_metrics: Specific metrics to compute
    :param include_unreleasable_samples: Should unreleasable samples be included in the regression
    :param n_pcs: Number of population PCs to use in regression
    :return: Table with stratified metrics and filters
    :rtype: hl.Table
    """
    project_ht = project_meta.ht().key_by("s")
    scores_ht = ancestry_pca("scores").ht().key_by("s")
    sample_qc_ht = sample_qc_ht.select(
        **sample_qc_ht.sample_qc,
        **scores_ht[sample_qc_ht.key],
        releasable=project_ht[sample_qc_ht.key].releasable,
        exclude=project_ht[sample_qc_ht.key].exclude,
    )
    residuals_ht = compute_qc_metrics_residuals(
        ht=sample_qc_ht,
        pc_scores=sample_qc_ht.scores[:n_pcs],
        qc_metrics={metric: sample_qc_ht[metric] for metric in filtering_qc_metrics},
        regression_sample_inclusion_expr=sample_qc_ht.releasable
        & ~sample_qc_ht.exclude,
    )
    residuals_ht = residuals_ht.filter(
        hl.is_missing(hard_filtered_samples.ht()[residuals_ht.key])
    )
    stratified_metrics_ht = compute_stratified_metrics_filter(
        ht=residuals_ht,
        qc_metrics=dict(residuals_ht.row_value),
        metric_threshold={
            "n_singleton_residual": (math.inf, 8.0),
            "r_het_hom_var_residual": (math.inf, 4.0),
        },
    )

    residuals_ht = residuals_ht.annotate(**stratified_metrics_ht[residuals_ht.key])
    residuals_ht = residuals_ht.annotate_globals(
        **stratified_metrics_ht.index_globals(),
        n_pcs=n_pcs,
    )

    return residuals_ht

def compute_sample_rankings(use_qc_metrics_filters: bool) -> hl.Table:
    """
    Rank samples by sample filtering and chr20 mean coverage.

    Filtered samples are ranked lowest, followed by non-releasable samples, and then by coverage where higher coverage
    is a higher rank.

    :param use_qc_metrics_filters: Should sample QC metric filters be included or only hard filters
    :return: Table with sample rankings
    :rtype: hl.Table
    """
    project_ht = project_meta.ht()
    project_ht = project_ht.select(
        "releasable",
        "exclude",
        mean_wgs_dp=project_ht[project_ht.key].mean_wgs_cov,
        filtered=hl.or_else(
            hl.len(hard_filtered_samples.ht()[project_ht.key].hard_filters) > 0, False
        ),
    )

    if use_qc_metrics_filters:
        project_ht = project_ht.annotate(
            filtered=hl.cond(
                project_ht.filtered,
                True,
                hl.or_else(
                    hl.len(regressed_metrics.ht()[project_ht.key].qc_metrics_filters)
                    > 0,
                    False,
                ),
            )
        )

    project_ht = project_ht.order_by(
        project_ht.filtered,
        hl.desc(project_ht.releasable & ~project_ht.exclude),
        hl.desc(project_ht.mean_wgs_dp),
    ).add_index(name="rank")

    return project_ht.key_by("s").select("filtered", "rank")


def main(args):
    # Output directory
    outdir = f"{get_sample_qc_root(CURRENT_VERSION)}/09_sample_outlier_filtering/eight_pcs"
    logger.info(f"Output directory: {outdir}")
    os.makedirs(outdir, exist_ok=True)
    
    # Initialize Hail
    initialize_hail(
        log_file=os.path.join(outdir, f"{CURRENT_VERSION}_sample_outlier_filtering.log"),
        partition=args.partition,
    )
    
    # Define arguments
    overwrite = args.overwrite
    n_pcs = args.n_pcs

    # Load files
    sample_qc_ht = get_sample_qc("bi_allelic").ht().key_by("s")
    scores_ht = ancestry_pca("scores").ht().key_by("s")
    
    # Apply regressed filters
    logger.info("Applying regressed filters...")
    filtering_qc_metrics = [
        "n_snp",
        "n_singleton", 
        "r_ti_tv",
        "r_insertion_deletion", 
        "n_insertion", 
        "n_deletion", 
        "r_het_hom_var", 
        "n_transition", 
        "n_transversion"
    ]
    
    logger.info("Regressing out first %d PCs...", n_pcs)
    residuals_ht = apply_regressed_filters(
        sample_qc_ht=sample_qc_ht,
        filtering_qc_metrics=filtering_qc_metrics,
        n_pcs=n_pcs,
    )
    
    residuals_ht.write(regressed_metrics.path, overwrite=overwrite)
    residuals_ht.export(
        metrics_tsv_path(filter_method = "regressed"),
        delimiter="\t",
    )
    
    # Recalculate sample rankings with regressed metrics
    logger.info("Calculating sample rankings...")
    rank_ht = compute_sample_rankings(use_qc_metrics_filters=True)
    rank_ht.write(release_samples_rankings.path, overwrite=overwrite)
    
    filtered_samples = hl.literal(
        rank_ht.aggregate(
            hl.agg.filter(rank_ht.filtered, hl.agg.collect_as_set(rank_ht.s))
        )
    )

    relatedness_ht = relatedness.ht().key_by("i", "j")
    samples_to_drop = compute_related_samples_to_drop(
        relatedness_ht,
        rank_ht,
        args.second_degree_kin_cutoff,
        filtered_samples=filtered_samples,
    )
    samples_to_drop.write(
        release_related_samples_to_drop.path, overwrite=overwrite
    )
    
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
        "--n_pcs",
        help="Number of PCs to compute (default: 16)",
        type=int,
        default=8,
    )
    parser.add_argument(
        "--second-degree-kin-cutoff",
        help="Second degree kinship cutoff for relatedness filtering (default: 0.0884)",
        type=float,
        default=0.08838835,
    )
  
    args = parser.parse_args()
    main(args)
    