import argparse
import logging
import os
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import hail as hl
from hail.methods import sample_qc

from gnomad.sample_qc.ancestry import assign_population_pcs
from resources.utils import *
from resources.twb_versioned_resources import *

# Constants
PCS = [f"PC{i}" for i in range(1, 21)]
MIN_PROBABILITY = 0.75
FIGURE_SIZE = (10, 6)

logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("gen_anc_rf")
logger.setLevel(logging.INFO)
    
def prep_ht_for_rf():
    """
    Prepare the PCA scores Hail Table for the random forest population assignment.
    Train the RF with HGDP and TGP.
    
    Returns:
        DataFrame: Pandas DataFrame with input for the random forest.
    """
    pop_pca_scores_ht = ancestry_pca("scores").ht()
    joint_meta_ht = hl.read_table(get_data("hgdp_1kg_metadata"))

    # Annotate scores with project and training population information
    pop_pca_scores_ht = pop_pca_scores_ht.annotate(
        project=hl.or_else(
            joint_meta_ht[pop_pca_scores_ht.s].hgdp_tgp_meta.project,
            "twb"
        ),
        training_gen_anc=hl.or_else(
            joint_meta_ht[pop_pca_scores_ht.s].gnomad_population_inference.pop,
            hl.null(hl.tstr)
        ),
    )

    return pop_pca_scores_ht.to_pandas()

def plot_population_counts(df, group_col, title, outdir):
    """
    Create a bar plot of population counts grouped by project.
    
    Args:
        df: DataFrame containing population data
        group_col: Column name for grouping (e.g., 'training_gen_anc' or 'gen_anc')
        title: Plot title
    """
    # Count data grouped by population and project
    count_df = (
        df
        .groupby([group_col, 'project'])
        .size()
        .reset_index(name='count')
    )
    max_count = count_df['count'].max()
    
    # Create plot
    plt.figure(figsize=FIGURE_SIZE)
    ax = sns.barplot(
        data=count_df,
        x=group_col,
        y='count',
        hue='project',
        palette='pastel',
        order=df[group_col].value_counts().index
    )

    # set new x-axis labels with total counts
    total_counts = df[group_col].value_counts()
    xtick_labels = [f"{gen_anc}\nn={total_counts[gen_anc]}" for gen_anc in total_counts.index]
    ax.set_xticklabels(xtick_labels)
    
    # Set y-axis limit with percentage padding
    plt.ylim(0, max_count*1.05)
    
    # Annotate each individual bar with its count
    for p in ax.patches:
        height = p.get_height()
        if height > 0:
            ax.annotate(
                f'{int(height)}',
                (p.get_x() + p.get_width() / 2., height),
                ha='center',
                va='bottom',
                fontsize=9,
                xytext=(0, 3),
                textcoords='offset points'
            )
    
    # Final plot formatting
    plt.title(title, fontsize=14)
    xlabel = "Training Genetic Ancestry" if group_col == "training_gen_anc" else "Genetic Ancestry"
    plt.xlabel(xlabel, fontsize=12)
    plt.ylabel('Count', fontsize=12)
    plt.legend(title='Project', loc='upper right')
    plt.tight_layout()
    plt.savefig(f"{outdir}/{title.replace(' ', '_').lower()}.pdf")

def create_confusion_matrix(df):
    """
    Create and display a confusion matrix between training populations and assigned populations.
    
    Args:
        df: DataFrame with both training_gen_anc and gen_anc columns
    
    Returns:
        DataFrame: Confusion matrix as a pandas DataFrame
    """
    # Fill missing values
    df_copy = df.copy()
    df_copy['training_gen_anc'] = df_copy['training_gen_anc'].fillna("twb")
    
    # Create the confusion matrix
    confusion_df = (
        df_copy
        .groupby(['training_gen_anc', 'gen_anc'])  # true vs predicted
        .size()
        .unstack(fill_value=0)             # convert to wide format
    )
    
    return confusion_df

def main():
    """Main function to execute the population analysis pipeline."""
    # Output directory
    outdir = f"{get_sample_qc_root(CURRENT_VERSION)}/08_gen_anc_rf"
    logger.info(f"Output directory: {outdir}")
    os.makedirs(outdir, exist_ok=True)
    
    # Initialize Hail
    logger.info("Initializing Hail...")
    initialize_hail(
        log_file=f"{outdir}/{CURRENT_VERSION}_plot_pca.log", 
        partition="ngs7G"
    )
    
    # Prepare data for random forest
    pop_pca_scores_df = prep_ht_for_rf()
    
    # Plot training population distribution
    plot_population_counts(
        pop_pca_scores_df, 
        'training_gen_anc', 
        'Composition of Training Genetic Ancestry',
        outdir
    )
    
    # Run the population random forest
    pop_df, pops_rf_model = assign_population_pcs(
        pop_pca_scores_df,
        pc_cols=PCS,
        known_col="training_gen_anc",
        output_col="gen_anc",
        min_prob=MIN_PROBABILITY,
        missing_label="oth",
    )
    
    # Save results
    pop_df.to_csv(f"{outdir}/pops_rf_results.csv", index=False)
    pop_ht = hl.import_table(
        f"{outdir}/pops_rf_results.csv",
        delimiter=',', 
        quote="\"", 
        impute=True,
        key='s'
    )
    pop_ht = pop_ht.annotate_globals(
        training_gen_anc_label="gnomad_population_inference.pop",
        min_prob=MIN_PROBABILITY,
    )
    pop_ht.write(f"{outdir}/pops_rf_results.ht", overwrite=True)

    pop_ht.filter(
        pop_ht.project == "twb"
    ).write(pop_rf.path, overwrite=True)
    
    # Plot assigned population distribution
    plot_population_counts(
        pop_df, 
        'gen_anc', 
        'Composition of Genetic Ancestry',
        outdir
    )
    
    # Create and display confusion matrix
    confusion_matrix = create_confusion_matrix(pop_df)
    confusion_matrix.to_csv(f"{outdir}/confusion_matrix.csv")
    print("Confusion Matrix (Training Genetic Ancestry vs. Assigned Genetic Ancestry):")
    print(confusion_matrix)
    
    return pop_df, pops_rf_model

if __name__ == "__main__":
    pop_df, pops_rf_model = main()