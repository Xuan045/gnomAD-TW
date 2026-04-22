#!/usr/bin/env python3
import argparse
import logging
import os
import sys
from pathlib import Path
import importlib.util

import hail as hl
from hail.ggplot import *
from plotly.offline import init_notebook_mode
from bokeh.io import output_notebook
from gnomad.sample_qc.ancestry import run_pca_with_relateds

from resources.twb_versioned_resources import (
    CURRENT_VERSION, 
    get_twb_vds,
    get_sample_qc_root,
    pca_sites,
    hc_sites_postld,
    ancestry_pca,
    related_samples_to_drop,
)
from resources.utils import (
    get_data,
    initialize_hail,
)

init_notebook_mode(connected=True)
output_notebook()

# Import external module
def import_module_from_path(name: str, path: str):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module

# Import both modules using the helper function
ld_module = import_module_from_path(
    "ld_pruning_by_chr", 
    "/staging/biology/u4432941/twb_gnomad_qc/05_ld_pruning_by_chr.py"
)

related_module = import_module_from_path(
    "relatedness_inference", 
    "/staging/biology/u4432941/twb_gnomad_qc/06_relatedness_inference.py"
)

logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("plot_pca")
logger.setLevel(logging.INFO)
    

def run_pca(
    mt: hl.MatrixTable, 
    related_samples_to_drop: hl.Table = None,
    n_pcs: int = 20):
    """
    Run population PCA using `run_pca_with_relateds`.
    
    :param mt: dataset to run PCA on
    :return: eigenvalues, loadings and scores
    """
    # Prepare related samples to drop
    pca_evals, pca_scores, pca_loadings = run_pca_with_relateds(
        mt, 
        related_samples_to_drop=related_samples_to_drop.select(), 
        n_pcs=n_pcs,
    )
    # pca_evals, pca_scores, pca_loadings = hl.hwe_normalized_pca(mt.GT, k=20, compute_loadings=True)
    
    pca_scores = pca_scores.annotate(
        **{f'PC{i+1}': pca_scores.scores[i] for i in range(n_pcs)}
    )
    
    return pca_evals, pca_loadings, pca_scores

def plot_pca_pairs(score_ht: hl.Table, outdir: str, start_pc: int = 1, end_pc: int = 20, step: int = 2):
    """
    Plot PCA pairs from a Hail Table and export them as both PDF and interactive HTML files.

    :param score_ht: Hail Table with PCA scores and sample IDs.
    :param outdir: Output directory to save plots.
    :param start_pc: Starting PC index (default 1).
    :param end_pc: Ending PC index (default 20).
    :param step: Step size for PC pairs (default 2, e.g., PC1 vs PC2, PC3 vs PC4, ...).
    """
    logger = logging.getLogger("pca_plotter")
    logger.setLevel(logging.INFO)
    logger.info("Plotting PCA...")

    # Population color mapping
    cont_colors = {
        "afr": "#984EA3", 
        "amr": "#E41A1C",
        "eas": "#4DAF4A",
        "fin": "#1F386F",
        "mid": "#A65628",
        "nfe": "#8EACCD",
        "oth": "#999999",
        "sas": "#DEAF4D",
        "twb": "#008080",
    }

    # Read metadata
    hgdp_1kg_metadata = hl.read_table(get_data("hgdp_1kg_metadata"))

    # Annotate scores with metadata
    score_ht = score_ht.annotate(
        global_pop=hl.or_else(
            hgdp_1kg_metadata[score_ht.s].gnomad_population_inference.pop,
            hl.literal("twb")
        ),
        subpop=hl.or_else(
            hgdp_1kg_metadata[score_ht.s].hgdp_tgp_meta.population,
            hl.literal("TWB")
        ),
        project=hl.or_else(
            hgdp_1kg_metadata[score_ht.s].hgdp_tgp_meta.project,
            hl.literal("TWB")
        ),
    )

    # Output folder
    plt_outdir = f"{outdir}/pca_plots"
    os.makedirs(plt_outdir, exist_ok=True)

    # Loop through PC pairs
    for i in range(start_pc, end_pc, step):
        pc_x = f"PC{i}"
        pc_y = f"PC{i+1}"

        p = ggplot(score_ht, aes(x=score_ht[pc_x], y=score_ht[pc_y])) + \
            geom_point(aes(color=score_ht.global_pop, shape=score_ht.project), size=7, alpha=0.5) + \
            xlab(pc_x) + \
            ylab(pc_y) + \
            labs(shape="Project", color="Population") + \
            scale_color_manual(values=cont_colors)

        p.to_plotly().write_image(f"{plt_outdir}/pca_{pc_x}_vs_{pc_y}.pdf", width=800, height=650)
        p.to_plotly().write_html(f"{plt_outdir}/pca_{pc_x}_vs_{pc_y}_interactive.html")

    logger.info(f"Saved PCA plots to: {plt_outdir}")
    
def main(args):
    # Output directory
    outdir = f"{get_sample_qc_root(CURRENT_VERSION)}/07_pca"
    logger.info(f"Output directory: {outdir}")
    os.makedirs(outdir, exist_ok=True)
    
    # Initialize Hail
    logger.info("Initializing Hail...")
    initialize_hail(
        log_file=f"{outdir}/{CURRENT_VERSION}_plot_pca.log", 
        partition=args.partition
    )
    
    # Define arguments
    overwrite = args.overwrite 
    n_partitions = args.n_partitions
    
    # Combined QC'ed sites of TWB1492 + HGDP + 1KG
    if hl.utils.hadoop_exists(pca_sites.path + "/_SUCCESS"):
        logger.info("Loading combined QC'ed sites...")
        mt = pca_sites.mt()
        
    else:
        logger.info("Combined QC'ed sites not found...")
        
        # Load LD files
        logger.info("Loading combined QC'ed sites...")
        combined_ht = hc_sites_postld.ht().repartition(n_partitions)
    
        # Load HGDP and 1KG reference panel and filter
        hgdp_mt = hl.read_matrix_table(get_data("gnomad_v312_hgdp_1kg_subset_mt"))
        hgdp_mt = hgdp_mt.filter_cols((hgdp_mt.high_quality) & (hgdp_mt.gnomad_release))
        hgdp_mt = hgdp_mt.filter_rows(hl.is_defined(combined_ht[hgdp_mt.row_key]))   

        # Load TWB samples and filter
        vds = get_twb_vds(remove_hard_filtered_samples=True, autosomes_only=True)
        mt = ld_module.create_filtered_dense_mt(vds, combined_ht, split=True)

        # Merge TWB and ref panel
        hgdp_mt = hgdp_mt.select_entries(
            "GT", "GQ", "DP", "AD"
        ).select_globals().select_cols()
        mt = mt.union_cols(hgdp_mt).repartition(30)
        
        mt = mt.repartition(n_partitions)
        mt = mt.write(pca_sites.paht, overwrite=overwrite)
    
    # logger.info(f"Total number of samples: {mt.count_cols()}")
    # logger.info(f"Total number of variants: {mt.count_rows()}")

    # If save_plink is set, export the filtered data as PLINK format and exit
    if args.save_plink:
        # Export QCed data as PLINK format
        logger.info("Exporting QCed data as PLINK format...")
        hl.export_plink(mt, f'{outdir}/TWB1492_HGDP_TGP_af0.05')
        logger.info("PLINK export completed.")
        
    # Perform PCA
    logger.info("Running PCA...")
    # Load related samples to drop
    evals, loadings, score = run_pca(mt, 
                                     related_samples_to_drop=related_samples_to_drop(method="king").ht(), 
                                     n_pcs=20)
    logger.info("PCA completed.")
    
    # Save the results
    logger.info("Save PCA results...")
    score.write(ancestry_pca("scores").path, overwrite=overwrite)
    loadings.write(ancestry_pca("loadings").path, overwrite=overwrite)
    
    evals_ht = hl.Table.parallelize(
        [hl.struct(PC=i+1, eigenvalue=val) for i, val in enumerate(evals)],
        key='PC'
    )
    evals_ht.write(ancestry_pca("evals").path, overwrite=overwrite)
    logger.info("PCA results saved.")

    # Plot PCA
    plot_pca_pairs(ancestry_pca("scores").ht(), outdir=outdir)
    

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--overwrite",
        help="Overwrite all data from this subset (default: False)",
        action="store_true",
    )
    parser.add_argument(
        "--n-partitions",
        help="Number of partitions for the MatrixTable.",
        type=int,
        default=30,
    )
    parser.add_argument(
        "--partition",
        help="Partition size for Spark configuration.",
        type=str,
        default="ngs186G",
    )
    parser.add_argument(
        "--save-plink",
        help="Save the filtered data as PLINK format and exit.",
        action="store_true",
    )
    args = parser.parse_args()
    main(args)