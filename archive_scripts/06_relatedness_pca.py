import argparse
import logging
import os
from typing import Tuple, List

import hail as hl
from hail.methods import sample_qc
import onnx
from gnomad.sample_qc.relatedness import (
    compute_related_samples_to_drop,
    get_relationship_expr,
)
from gnomad.sample_qc.ancestry import (
    run_pca_with_relateds,
    apply_onnx_classification_model,
    assign_population_pcs,
)
from gnomad.utils.filtering import filter_to_adj

from resources.utils import (
    initialize_hail,
    get_data,
)
from resources.twb_versioned_resources import (
    twb_vds,
    get_sample_qc_root,
    CURRENT_VERSION,
    sex,
    hard_filtered_samples,
    qc,
    pc_relate_pca_scores,
    relatedness,
    pca_samples_rankings,
    pca_related_samples_to_drop,
    ancestry_pca,
)

logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("relatedness_pca")
logger.setLevel(logging.INFO)

def compute_sample_rankings(use_qc_metrics_filters: bool) -> hl.Table:
    """
    Rank samples by sample filtering and chr20 mean coverage.

    Filtered samples are ranked lowest, followed by non-releasable samples, and then by coverage where higher coverage
    is a higher rank.

    :param use_qc_metrics_filters: Should sample QC metric filters be included or only hard filters
    :return: Table with sample rankings
    :rtype: hl.Table
    """
    project_ht = sex.ht()

    project_ht = project_ht.select(
        releasable=True,
        exclude=False,
        chr20_mean_dp=project_ht.autosomal_mean_dp,
        filtered=hl.or_else(
                hl.len(hard_filtered_samples.ht()[project_ht.key].hard_filters) > 0, False
        ),
    )

    project_ht = project_ht.order_by(
        project_ht.filtered,
        hl.desc(project_ht.releasable & ~project_ht.exclude),
        hl.desc(project_ht.chr20_mean_dp),
    ).add_index(name="rank")
    
    return project_ht.key_by("s").select("filtered", "rank")

def run_pca(
    n_pcs: int, related_samples_to_drop: hl.Table
) -> Tuple[List[float], hl.Table, hl.Table]:
    """
    Run population PCA using `run_pca_with_relateds`.

    :param n_pcs: Number of PCs to compute
    :param related_samples_to_drop: Table of related samples to drop from PCA run
    :return: eigenvalues, scores and loadings
    """
    logger.info("Running population PCA")
    qc_mt = qc.mt()
    samples_to_drop = related_samples_to_drop.select()

    return run_pca_with_relateds(qc_mt, related_samples_to_drop=samples_to_drop, n_pcs=n_pcs)

def assign_pops(
    n_pcs: int = 20,
    min_prob: float = 0.75,
    overwrite: bool = True,
) -> hl.Table:
    """
    Assign populations by projecting onto gnomAD v4 PCs.

    :return: Table with population assignments
    :rtype: hl.Table
    """
    # Load gnomAD v4 PCs
    with hl.hadoop_open(get_data("v4_omnx_rf"), "rb") as f:
        onx_fit = onnx.load(f)
    loading_ht = hl.read_table(get_data("v4_loadings"))
    
    # Test 1: mt from gen_mt_qc.py ========================
    # mt = qc.mt()
    
    # Filtered to variants in loadings
    # mt = mt.filter_rows(hl.is_defined(loading_ht[mt.locus, mt.alleles]))
    
    # Test 2: Raw VDS followed by simple QC steps in tutorial ======================== 
    vds = twb_vds.vds()
    
    # Reduce variant data to only annotations needed for split and densify.
    # This includes annotations needed for our standard genotype filter ('adj').
    vds = hl.vds.VariantDataset(
        vds.reference_data, vds.variant_data.select_entries("LA", "LGT", "GQ", "DP", "LAD")
    )

    # Split multiallelics.
    vds = hl.vds.split_multi(vds, filter_changed_loci=True)

    # Filter to variants in the loadings Table.
    vds = hl.vds.filter_variants(vds, loading_ht)

    # Densify VDS.
    mt = hl.vds.to_dense_mt(vds)
    mt = filter_to_adj(mt)
    logger.info(f"Number of variants used to project: {mt.count_rows():,}")
    
    # # Test 3: pre-LD mt from gen_mt_qc.py ========================
    # mt = hl.read_matrix_table(f"temp/{CURRENT_VERSION}_gen_mt_qc_preld")
    # mt = mt.filter_rows(hl.is_defined(loading_ht[mt.locus, mt.alleles]))
    # logger.info(f"Number of variants used to project: {mt.count_rows():,}")
    
    # # Test 4: pre-LD mt and not filter to loadings ========================
    # mt = hl.read_matrix_table(f"temp/{CURRENT_VERSION}_gen_mt_qc_preld")
    # logger.info(f"Number of variants used to project: {mt.count_rows():,}")
    
    # Project new genotypes onto loadings.
    pcs_ht = hl.experimental.pc_project(
        mt.GT,
        loading_ht.loadings,
        loading_ht.pca_af,
    )
    pcs_ht.write(
        f"temp/test2_pcs.ht",
        overwrite=overwrite,
    )
    
    # Assign population PCs
    ht, model = assign_population_pcs(
        pcs_ht,
        pc_cols=pcs_ht.scores[:n_pcs],
        fit=onx_fit,
        min_prob=min_prob,
        apply_model_func=apply_onnx_classification_model,
    )
    logger.info(f"Population assignments:\n{ht.aggregate(hl.agg.counter(ht.pop))}")
    
    return ht
    

def main(args):
    # Output directory
    outdir = get_sample_qc_root(CURRENT_VERSION)
    logger.info(f"Output directory: {outdir}")
    os.makedirs(outdir, exist_ok=True)
    
    # Initialize Hail
    initialize_hail(
        log_file=f"{outdir}/{CURRENT_VERSION}_relatedness_pca.log", 
        partition=args.partition,
    )

    # Run PC-Relate
    logger.info("Running PC-Relate")
    qc_mt = hc_sites_postld.mt()

    # Relatedness estimation
    eig, scores, _ = hl.hwe_normalized_pca(
        qc_mt.GT, k=10, compute_loadings=False
    )
    scores = scores.checkpoint(
        pc_relate_pca_scores.path,
        overwrite=args.overwrite,
    )
    relatedness_ht = hl.pc_relate(
        qc_mt.GT,
        min_individual_maf=0.01,
        scores_expr=scores[qc_mt.col_key].scores,
        block_size=4096,
        min_kinship=0.05,
        statistics="all",
    )

    relatedness_ht = relatedness_ht.annotate(
        relationship=get_relationship_expr(
            kin_expr=relatedness_ht.kin,
            ibd0_expr=relatedness_ht.ibd0,
            ibd1_expr=relatedness_ht.ibd1,
            ibd2_expr=relatedness_ht.ibd2,
            first_degree_kin_thresholds=tuple(args.first_degree_kin_thresholds),
            second_degree_min_kin=args.second_degree_kin_cutoff,
            ibd0_0_max=args.ibd0_0_max,
        )
    )

    # relatedness_ht = relatedness_ht.annotate_globals(
    #     min_individual_maf=0.01,
    #     min_emission_kinship=0.05,
    #     ibd0_0_max=args.ibd0_0_max,
    #     second_degree_kin_cutoff=args.second_degree_kin_cutoff,
    #     first_degree_kin_thresholds=tuple(args.first_degree_kin_thresholds),
    # )
    # relatedness_ht.write(relatedness.path, overwrite=args.overwrite)
    
    # # Run PCA
    # ## Rank samples by sample filtering and chr20 mean coverage
    # logger.info("Ranking samples")
    # rank_ht = compute_sample_rankings(
    #     use_qc_metrics_filters=False
    # )  # QC metrics filters do not exist at this point

    # rank_ht = rank_ht.checkpoint(
    #     pca_samples_rankings.path,
    #     overwrite=args.overwrite,
    # )

    # # Get set of samples to drop
    # filtered_samples = hl.literal(
    #     rank_ht.aggregate(
    #         hl.agg.filter(rank_ht.filtered, hl.agg.collect_as_set(hl.str(rank_ht.s)))  # Ensure it's a string
    #     ),
    #     hl.tset(hl.tstr)
    # )
    # relatedness_ht = relatedness.ht()
    # relatedness_ht = relatedness_ht.key_by(
    #     i=relatedness_ht.i.s, j=relatedness_ht.j.s
    # )

    # # Drop samples that are related to other samples (second degree related) that are being dropped
    # samples_to_drop = compute_related_samples_to_drop(
    #     relatedness_ht=relatedness_ht,
    #     rank_ht=rank_ht,
    #     kin_threshold=args.second_degree_kin_cutoff,
    #     filtered_samples=filtered_samples
    # ).key_by("s")
    # samples_to_drop.checkpoint(
    #     pca_related_samples_to_drop.path,
    #     overwrite=args.overwrite,
    # )

    # # Run PCA
    # pop_pca_eigenvalues, pop_pca_scores_ht, pop_pca_loadings_ht = run_pca(
    #     n_pcs = args.n_pcs, 
    #     related_samples_to_drop = samples_to_drop
    # )
    # pop_pca_scores_ht.write(
    #     ancestry_pca("scores").path,
    #     overwrite=args.overwrite,
    # )
    # pop_pca_loadings_ht.write(
    #     ancestry_pca("loadings").path,
    #     overwrite=args.overwrite,
    # )

    # pop_pca_eigenvalues_ht = hl.Table.parallelize(
    #     hl.literal(
    #         [
    #             {"PC": i + 1, "eigenvalue": x}
    #             for i, x in enumerate(pop_pca_eigenvalues)
    #         ],
    #         "array<struct{PC: int, eigenvalue: float}>",
    #     )
    # )
    # pop_pca_eigenvalues_ht.write(
    #     ancestry_pca("eigenvalues").path,
    #     overwrite=args.overwrite,
    # )
    
    # Assign populations
    logger.info("Assigning populations by projecting onto gnomAD v4 PCs")
    pop_ht = assign_pops()
    pop_ht.checkpoint(
        ancestry_pca("assign_pops").path,
        overwrite=args.overwrite,
    )
           
    logger.info("Relatedness PCA pipeline complete.")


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
        help="Number of PCs to compute (default: 20)",
        type=int,
        default=20,
    )
    # Arguments for relatedness estimation
    # first_degree_kin_thresholds = (0.1767767, 0.4)
    # second_degree_kin_cutoff = 0.1
    # ibd0_0_max = 0.05
    parser.add_argument(
        "--first_degree_kin_thresholds",
        help="First degree kinship thresholds (default: 0.1767767, 0.4)",
        nargs=2,
        type=float,
        default=(0.1767767, 0.4), # Defaults taken from Bycroft et al. (2018)
    )
    parser.add_argument(
        "--second_degree_kin_cutoff",
        help="Second degree kinship cutoff (default: 0.1)",
        type=float,
        default=0.1, # Defaults taken from Bycroft et al. (2018)
    )
    parser.add_argument(
        "--ibd0_0_max",
        help="IBD0=0 max (default: 0.05)",
        type=float,
        default=0.05,
    )
  
    args = parser.parse_args()
    main(args)