#!/usr/bin/env python3
import argparse
import logging
import os
import math

import hail as hl
from hail.methods import sample_qc

from gnomad.assessment.validity_checks import compare_row_counts

from resources.utils import *
from resources.twb_versioned_resources import *

logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("generate_final_table")
logger.setLevel(logging.INFO)
    
def join_tables(
    left_ht: hl.Table,
    left_key: str,
    right_ht: hl.Table,
    right_key: str,
    join_type: str,
    sample_count_match: bool = True,
) -> hl.Table:
    """
    Join left and right tables using specified keys and join types and returns result.

    Also logger.infos warning if sample counts are not the same.

    :param Table left_ht: Left Table to be joined
    :param str left_key: Key of left Table
    :param Table right_ht: Right Table to be joined
    :param str right_key: Key of right Table
    :param str join_type: Type of join
    :param bool sample_count_match: Are the sample counts expected to match in the tables
    :return: Table with annotations
    :rtype: Table
    """
    if sample_count_match and not compare_row_counts(left_ht, right_ht):
        logger.warning("Sample counts in left and right tables do not match!")

        in_left_not_right = left_ht.anti_join(right_ht)
        if in_left_not_right.count() != 0:
            logger.warning(
                f"The following {in_left_not_right.count()} samples are found in the"
                " left HT, but are not found in the right HT"
            )
            in_left_not_right.select().show(n=-1)

        in_right_not_left = right_ht.anti_join(left_ht)
        if in_right_not_left.count() != 0:
            logger.warning(
                f"The following {in_right_not_left.count()} samples are found in the"
                " right HT, but are not found in left HT"
            )
            in_right_not_left.select().show(n=-1)

        if join_type != "outer":
            logger.warning(
                "Join type is not an outer join so some samples will be filtered!"
            )
            logger.info(
                "Join type is not an outer join so some samples will be filtered!"
            )

    return left_ht.key_by(left_key).join(right_ht.key_by(right_key), how=join_type)

def load_csv(file_path: str) -> hl.Table:
    """
    Load a CSV file into a Hail Table.

    :param str file_path: Path to the CSV file
    :return: Hail Table
    :rtype: hl.Table
    """
    ht = (
        hl.import_table(file_path, impute=True, delimiter=",")
        .key_by("sample_id")
    )
    return ht


def main(args):
    # Initialize Hail
    logger.info("Initializing Hail...")
    initialize_hail(
        log_file=f"{get_sample_qc_root()}/{CURRENT_VERSION}_generate_final_table.log", 
        partition=args.partition
    )
    
    # Define arguments
    overwrite = args.overwrite
    
    logging_statement = "Reading in {} and joining with meta HT"
    
    logger.info(
        "Loading metadata file with subset, age, and releasable information to begin"
        " creation of the meta HT"
    ) 
    metadata_path = "/staging/reserve/jacobhsu/TWB/TWBR11106-05/Phenotypes_TX/twb_hail_qc/TWB1492/TWB1492_metadata"
    file_path = os.path.join(metadata_path, "gather_file_path/file_directory.csv")
    age_sex_path = os.path.join(metadata_path, "twb1492_sex_age.csv")
    bam_qc_path = os.path.join(metadata_path, "bam_qc_extract/mapping_ploidy_metrics.csv")
    
    left_ht = twb_vds.vds().variant_data.cols()

    # Combine file path and age table to be project metadata
    logger.info(logging_statement.format("project metadata"))
    file_ht = (
        load_csv(file_path)
        .drop("VCF_DRAGEN_v4.0.3")
    )
    sex_ht = load_csv(age_sex_path)
    right_ht = join_tables(file_ht, "sample_id", sex_ht, "sample_id", "outer", True)

    right_ht = right_ht.select(
        project_meta=hl.struct(**right_ht.row),
    )

    # Combine with left_ht
    left_ht = join_tables(left_ht, "s", right_ht, "sample_id", "left", True)

    # DRAGEN QC metrics ===========================
    logger.info(logging_statement.format("DRAGEN QC metrics"))
    bam_qc_ht = load_csv(bam_qc_path)
    bam_qc_ht = bam_qc_ht.select(
        dragen_qc_metrics=hl.struct(**bam_qc_ht.row.drop("sample_id")),
    )
    left_ht = join_tables(left_ht, "s", bam_qc_ht, "sample_id", "left", True)

    # Sex HT ===========================
    logger.info(logging_statement.format("sex HT"))
    sex_ht = sex.ht()
    sex_ht = sex_ht.select(
        sex_imputation=hl.struct(**sex_ht.row.drop("s")),
    )
    left_ht = join_tables(left_ht, "s", sex_ht, "s", "left", True)

    # Sample QC metrics ===========================
    logger.info(logging_statement.format("sample QC HT"))
    sample_qc_ht = get_sample_qc("all").ht()
    regressed_metrics_ht = regressed_metrics.ht()

    # Remove 'n_hom_ref' field from each sample QC struct
    sample_qc_ht = sample_qc_ht.annotate( 
        **{f: sample_qc_ht[f].drop('n_hom_ref') for f in ['bi_allelic_sample_qc', 'multi_allelic_sample_qc', 'sample_qc']}
    )
    # Restructure the table:
    # Pack the three original sample QC structs into a new single 'sample_qc' struct
    sample_qc_ht = sample_qc_ht.select(
        sample_qc = hl.struct(
            bi_allelic = sample_qc_ht.bi_allelic_sample_qc,
            multi_allelic = sample_qc_ht.multi_allelic_sample_qc,
            all = sample_qc_ht.sample_qc,
            regressed_metrics = regressed_metrics_ht[sample_qc_ht.s].drop(
                *[f for f in regressed_metrics_ht.row if f.startswith('fail_') or f == 'qc_metrics_filters'] # Remove all fail_ fields
            )
        )
    )
    left_ht = join_tables(left_ht, "s", sample_qc_ht, "s", "left", True)

    # Population inference ===========================
    logger.info(logging_statement.format("population PCA HT"))
    # pca_score_ht = ancestry_pca("scores").ht()
    pop_ht = pop_rf.ht()

    pop_ht = pop_ht.select(
        population_inference = hl.struct(
            # scores = pca_score_ht[pop_ht.s].scores,
            **pop_ht.row.drop("s"),
        )
    )

    left_ht = join_tables(left_ht, "s", pop_ht, "s", "left")

    # Relatedness inference ===========================
    logger.info(logging_statement.format("relatedness HT"))
    hard_filtered_samples_ht = hard_filtered_samples.ht()
    release_samples_rankings_ht = release_samples_rankings.ht()

    relatedness_ht = relatedness.ht()
    relatedness_ht = relatedness_ht.filter(
        relatedness_ht.kin > args.second_degree_kin_cutoff
    )

    # Collect all related samples
    i_ht = relatedness_ht.select(s = relatedness_ht.i)
    j_ht = relatedness_ht.select(s = relatedness_ht.j)
    all_related_ht = i_ht.union(j_ht).key_by("s")

    # Mark all as related = True
    all_related_ht = all_related_ht.annotate(
        related = True,
        release_related = hl.is_defined(release_related_samples_to_drop.ht()[all_related_ht.s])
    ).drop("i", "j")

    # Join with hard filtered samples
    left_ht = left_ht.annotate(
        sample_filters = hl.struct(
            hard_filters = hard_filtered_samples_ht[left_ht.s].hard_filters,
            hard_filtered = hl.if_else(
                hl.is_defined(hard_filtered_samples_ht[left_ht.s].hard_filters) & 
                (hl.len(hard_filtered_samples_ht[left_ht.s].hard_filters) > 0), 
                True, 
                False
            ),
            related = hl.or_else(all_related_ht[left_ht.s].related, False),
            release_related = hl.or_else(all_related_ht[left_ht.s].release_related, False),
            qc_metrics_filters = regressed_metrics_ht[left_ht.s].qc_metrics_filters,
        )
    )

    # Annotate sample filters
    left_ht = left_ht.annotate(
        high_quality = ~left_ht.sample_filters.hard_filtered & (hl.len(left_ht.sample_filters.qc_metrics_filters) == 0),
    )
    left_ht = left_ht.annotate(
        release = left_ht.high_quality & ~left_ht.sample_filters.release_related,
    )

    logger.info(
        "Release sample counts:"
        f"{left_ht.aggregate(hl.struct(release=hl.agg.count_where(left_ht.release)))}"
    )

    # Export the final table as a Hail Table
    left_ht.write(meta.path, overwrite=args.overwrite)
    # Export the final table as a TSV file
    left_ht.flatten().export(meta_tsv_path())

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
        "--second-degree-kin-cutoff",
        help="Second degree kinship cutoff for relatedness filtering (default: 0.0884)",
        type=float,
        default=0.08838835,
    )
    
    args = parser.parse_args()
    main(args)
