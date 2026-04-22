import argparse
import logging
import os
import importlib.util
import sys
from typing import Optional

import hail as hl
from gnomad.sample_qc.relatedness import (
    compute_related_samples_to_drop, 
    get_relationship_expr
)
from resources.utils import (
    get_data,
    initialize_hail,
)
from resources.twb_versioned_resources import (
    get_sample_qc_root,
    CURRENT_VERSION,
    get_twb_vds,
    hc_sites_postld,
    pc_relate_pca_scores,
    relatedness,
    king,
    related_samples_to_drop,
)

# Import external module
file_path = "/staging/biology/u4432941/twb_gnomad_qc/05_ld_pruning_by_chr.py"
module_name = "ld_pruning_by_chr"
spec = importlib.util.spec_from_file_location(module_name, file_path)
ld_module = importlib.util.module_from_spec(spec)
sys.modules[module_name] = ld_module
spec.loader.exec_module(ld_module)

logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("relatedness_inference")
logger.setLevel(logging.INFO)


def load_ld_sites() -> hl.Table:
    """
    Load LD sites.

    :return: Table with LD sites
    :rtype: hl.Table
    """
    if not hl.hadoop_exists(hc_sites_postld.path):
        logger.info("LD sites not found, loading LD sites from files.")
        
        # Load LD sites from files
        file_dir = os.path.join(get_sample_qc_root(CURRENT_VERSION), "05_ld_pruning")
        ht_paths = [f"{file_dir}/chr{i}_pruned.ht" for i in range(1, 23)]
        
        hts = []
        for path in ht_paths:
            try:
                ht = hl.read_table(path)
                logger.info(f"Successfully loaded: {path} ({ht.count()} rows)")
                hts.append(ht)
            except Exception as e:
                logger.error(f"Failed to load: {path} — {e}")
                raise #continue

        if not hts:
            raise ValueError("No LD site tables loaded successfully.")

        combined_ht = hts[0]
        for ht in hts[1:]:
            combined_ht = combined_ht.union(ht, unify=True)
    else:
        logger.info("LD sites found, loading LD sites from checkpoint.")
        combined_ht = hc_sites_postld.ht()

    logger.info(f"Total number of pruned variants: {combined_ht.count()}")
    return combined_ht.repartition(30)


def compute_rank_ht(ht: hl.Table, filter_ht: Optional[hl.Table] = None) -> hl.Table:
    """
    Add a rank to each sample for use when breaking maximal independent set ties.
    Rank by `releasable` and `mean_wgs_cov` in descending order.

    :param ht: Table to add rank to.
    :return: Table containing sample ID and rank.
    """
    ht = ht.select(
        "releasable",
        "mean_wgs_cov",
    )
    rank_order = []
    ht_select = ["rank"]

    rank_order.extend(
        [
            hl.desc(ht.releasable),
            hl.desc(ht.mean_wgs_cov),
        ]
    )
    ht = ht.order_by(*rank_order).add_index(name="rank")
    ht = ht.key_by(ht.s)

    return ht.select(*ht_select)

def drop_related_samples_using_rank(
    relatedness_ht: hl.Table,
    rank_ht: hl.Table,
    second_degree_min_kin: float,
    method: str,
) -> hl.Table:
    """
    Drop related samples using rank.

    :param relatedness_ht: Table containing relatedness information.
    :param rank_ht: Table containing sample ranks.
    :param kin_threshold: Kinship threshold for dropping samples.
    :return: Table with samples to drop.
    """
    samples_to_drop_ht = compute_related_samples_to_drop(
        relatedness_ht,
        rank_ht,
        kin_threshold=second_degree_min_kin
    )
            
    samples_to_drop_ht = samples_to_drop_ht.annotate_globals(
        second_degree_min_kin=second_degree_min_kin,
    )
    samples_to_drop_ht.write(
        related_samples_to_drop(method=method).path,
        overwrite=args.overwrite,
    )
    
    return samples_to_drop_ht


def main(args):
    # Output directory
    outdir = f"{get_sample_qc_root(CURRENT_VERSION)}/06_relatedness"
    logger.info(f"Output directory: {outdir}")
    os.makedirs(outdir, exist_ok=True)
    
    # Initialize Hail
    initialize_hail(
        log_file=os.path.join(outdir, f"{CURRENT_VERSION}_relatedness_king.log"),
        partition=args.partition,
    )
    
    # Define arguments
    second_degree_min_kin = args.second_degree_kin_cutoff
    
    # Load QC'ed MT
    # Check if the path exists
    qc_mt_path = os.path.join(outdir, f"{CURRENT_VERSION}_qc.mt")
    if hl.utils.hadoop_exists(qc_mt_path + "/_SUCCESS"):
        logger.info("Checkpointed MT already exists. Reading from disk...")
        qc_mt = hl.read_matrix_table(qc_mt_path)
        
    else:
        logger.info("Creating and checkpointing filtered MT...")
        vds = get_twb_vds(remove_hard_filtered_samples=True, autosomes_only=True)
        # Load LD files
        ld_sites = load_ld_sites()
        qc_mt = ld_module.create_filtered_dense_mt(vds, ld_sites, split=True)
        qc_mt = qc_mt.repartition(args.n_partitions)
        qc_mt = qc_mt.checkpoint(qc_mt_path, overwrite=args.overwrite)
        
    # Compute sample ranking for use in dropping related samples
    ht = hl.import_table(get_data("qc_metrics")).key_by("s")
    rank_ht = compute_rank_ht(ht).checkpoint(
        os.path.join(outdir, "rank.ht"),
        overwrite=args.overwrite
    )
    
    ########################################################
    # Run relatedness inference using KING or PC-Relate
    ########################################################
    if args.relatedness_method == "king":
        # Run KING
        logger.info("Running KING")
        relatedness_mt = hl.king(qc_mt.GT)
        relatedness_mt.write(
            king.path,
            overwrite=args.overwrite,
        )
        logger.info("KING results saved to: " + king.path)
        
        # Reformat the kinship mt into a table with three columns 
        # Exclude pairs of samples with kinship lower than second_degree_kin_cutoff (0.08838835)
        relatedness_ht = relatedness_mt.filter_entries(
            (relatedness_mt.s_1 != relatedness_mt.s) &
            (relatedness_mt.phi >= args.second_degree_kin_cutoff)
        ).entries()
        relatedness_ht = relatedness_ht.select(
            i=relatedness_ht.s_1,
            j=relatedness_ht.s,
            kin=relatedness_ht.phi,
        ).key_by("i", "j")    
        
        # Drop related samples using rank
        related_samples_to_drop_ht = drop_related_samples_using_rank(
            relatedness_ht,
            rank_ht,
            second_degree_min_kin=second_degree_min_kin,
            method=args.relatedness_method,
        )
        
    if args.relatedness_method == "pc_relate":
        # Run PC-Relate    
        # Check if the checkpoint file exists
        if hl.hadoop_exists(pc_relate_pca_scores.path) and hl.hadoop_exists(os.path.join(outdir, f"{CURRENT_VERSION}_eig.ht")):
            logger.info(f"PCA scores checkpoint exists at: {pc_relate_pca_scores.path}")
            # If it exists, load it instead of recomputing
            scores = hl.read_table(pc_relate_pca_scores.path)
        else:
            logger.info(f"PCA scores checkpoint not found, computing PCA...")
            eig, scores, _ = hl.hwe_normalized_pca(
                qc_mt.GT, k=10, compute_loadings=False
            )
            scores = scores.checkpoint(
                pc_relate_pca_scores.path,
                overwrite=args.overwrite,
            )
            eig_ht = hl.Table.parallelize(
                [hl.struct(PC=i+1, eigenvalue=val) for i, val in enumerate(eig)],
                key='PC'
            )
            eig_ht.write(
                os.path.join(outdir, f"{CURRENT_VERSION}_eig.ht"),
                overwrite=args.overwrite,
            )
            
        logger.info("Running PC-Relate")
        relatedness_ht = hl.pc_relate(
            qc_mt.GT,
            min_individual_maf=0.01,
            # scores_expr=scores[qc_mt.col_key].scores,
            k=1,
            block_size=4096,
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

        relatedness_ht = relatedness_ht.annotate_globals(
            min_individual_maf=0.01,
            n_pc=1,
            ibd0_0_max=args.ibd0_0_max,
            second_degree_kin_cutoff=args.second_degree_kin_cutoff,
            first_degree_kin_thresholds=tuple(args.first_degree_kin_thresholds),
        )
        relatedness_ht.write(relatedness.path, overwrite=args.overwrite)
        
        # Drop related samples using rank
        relatedness_ht = relatedness_ht.key_by() # unkey the table
        relatedness_ht = relatedness_ht.select(
            i=relatedness_ht.i.s,
            j=relatedness_ht.j.s,
            kin=relatedness_ht.kin,
        ).key_by("i", "j")

        related_samples_to_drop_ht = drop_related_samples_using_rank(
            relatedness_ht,
            rank_ht,
            second_degree_min_kin=second_degree_min_kin,
            method=args.relatedness_method,
        )

        
    # =========================================================================
    # Handle relatedness inference using PLINK KING output
    # -------------------------------------------------------------------------
    # If the relatedness method is set to "plink_king", this block will:
    #   1. Check if the KING .kin0 file exists.
    #   2. If not, export the QCed VCF for KING and exit.
    #   3. If the file exists:
    #       - Compute sample ranking.
    #       - Import the KING kinship table.
    #       - Compute related samples to drop using a specified kinship cutoff.
    #       - Write the resulting samples to drop table.
    # =========================================================================
    if args.relatedness_method == "plink_king":
        king_file_path = os.path.join(outdir, f"{CURRENT_VERSION}.king_table.kin0")
        
        if not os.path.exists(king_file_path):
            logger.warning(f"{king_file_path} not found — please run KING first.")
            
            # Export VCF and exit
            logger.info("Exporting VCF file...")
            hl.export_vcf(qc_mt, f'{outdir}/TWB1492_qc.vcf.bgz')
            logger.info("Exported VCF file.")
            exit(0)
        
        else:
            # Load KING relatedness table
            relatedness_ht = (
                hl.import_table(king_file_path, impute=True)
                .rename({"IID1": "i", "IID2": "j", "KINSHIP": "kin"})
                .key_by("i", "j")
                .drop("#FID1", "FID2", "NSNP")
            )
            relatedness_ht.write(
                relatedness.path, 
                overwrite=args.overwrite,
            )

            # Run sample drop computation
            related_samples_to_drop_ht = compute_related_samples_to_drop(
                relatedness_ht,
                rank_ht,
                kin_threshold=second_degree_min_kin,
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
        help="Number of PCs to compute (default: 20)",
        type=int,
        default=20,
    )
    parser.add_argument(
        "--n_partitions",
        help="Number of partitions for the MT (default: 30)",
        type=int,
        default=30,
    )
    # Arguments for relatedness estimation
    # first_degree_kin_thresholds = (0.1767767, 0.4)
    # second_degree_kin_cutoff = 0.08838835
    # ibd0_0_max = 0.05
    parser.add_argument(
        "--relatedness-method",
        help="Relatedness method to use (default: KING)",
        type=str,
        choices=["king", "pc_relate", "plink_king"],
    )
    parser.add_argument(
        "--first_degree_kin_thresholds",
        help="First degree kinship thresholds (default: 0.1767767, 0.4)",
        nargs=2,
        type=float,
        default=(0.1767767, 0.4), # Defaults taken from Bycroft et al. (2018)
    )
    parser.add_argument(
        "--second_degree_kin_cutoff",
        help="Second degree kinship cutoff (default: 0.08838835)",
        type=float,
        default=0.08838835,
    )
    parser.add_argument(
        "--ibd0_0_max",
        help="IBD0=0 max (default: 0.05)",
        type=float,
        default=0.05,
    )
  
    args = parser.parse_args()
    main(args)