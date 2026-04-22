import argparse
import logging
import pandas as pd
import matplotlib.pyplot as plt
import os

import hail as hl
from hail.methods import sample_qc
from gnomad.utils.annotations import (
    bi_allelic_expr,
    bi_allelic_site_inbreeding_expr, 
    get_adj_expr
)
from gnomad.utils.filtering import (
    add_filters_expr,
    filter_to_adj,
)
from gnomad.sample_qc.filtering import (
    compute_stratified_sample_qc,
)
from typing import Callable, Dict, List, Optional, Tuple, Union

from resources.utils import *

logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("gen_mt_qc")
logger.setLevel(logging.INFO)

initialize_hail(log_file="gen_mt_qc_2.log", memory="512g")

# Load data and filter to autosomes
vds = get_twb_data(remove_hard_filtered_samples=True, autosomes_only=True, prefix="test")
n_auto_var = vds.variant_data.count_rows()
logger.info(f"Number of autosomal variants: {n_auto_var}")

# Split multi-allelics
vds = hl.vds.split_multi(vds)
n_auto_split_var = vds.variant_data.count_rows()
logger.info(f"Number of autosomal split variants: {n_auto_split_var}")

# Filter to bi-allelic SNVs
ht = vds.variant_data.rows()
variant_filter_expr = True

logger.info("Filtering to SNVs")
variant_filter_expr &= hl.is_snp(ht.alleles[0], ht.alleles[1])
logger.info(ht.aggregate(hl.agg.counter(variant_filter_expr)))

logger.info("Filtering to biallelic sites")
variant_filter_expr &= ht.was_split == False
logger.info(ht.aggregate(hl.agg.counter(variant_filter_expr)))

vds = hl.vds.filter_variants(vds, ht.filter(variant_filter_expr), keep=True)

# Filter to high confidence regions
logger.info("Filtering to high confidence regions")
conf_ht = hl.import_locus_intervals("resources/3conf.intersect.hg38.bed")
vds = hl.vds.filter_intervals(
    vds, intervals=conf_ht.interval.collect(), keep=True
)
logger.info(f"Number of high confidence variants: {vds.variant_data.count_rows()}")

# Filter to variants ovelapped with gnomAD high quality sites
logger.info("Filtering to variants overlapped with gnomAD high quality sites")
gnomad_ht = hl.read_table("/staging/reserve/jacobhsu/TWB/TWB_1492_MEI/gnomad/gnomad.genomes.v3.1.2.sites.high_qual.ht")
gnomad_ht = gnomad_ht.key_by("locus", "alleles")
vds = hl.vds.filter_variants(vds, gnomad_ht.filter(hl.is_defined(gnomad_ht.freq)), keep=True)
logger.info(f"Number of high quality variants: {vds.variant_data.count_rows()}")

# Densify VDS to MT
mt = hl.vds.to_dense_mt(vds)
mt = mt.select_entries("GT", "GQ", "DP", "AD")

# Filter genotypes to adj criteria.
# adj_gq=20, adj_dp=10, adj_ab=0.2, haploid_adj_dp=5
mt = filter_to_adj(mt)

annotation_expr = {
    "was_split": mt.was_split,
    "AC": hl.agg.sum(mt.GT.n_alt_alleles()),
    "AN": hl.agg.count_where(hl.is_defined(mt.GT)) * 2,
    "site_inbreeding_coeff": bi_allelic_site_inbreeding_expr(mt.GT),
    "hwe": hl.agg.hardy_weinberg_test(mt.GT),
}
mt = mt.annotate_rows(**annotation_expr)

# Filter to variants
min_inbreeding_coeff_threshold = -0.8
min_hardy_weinberg_threshold = 1e-8

ht = mt.rows()
variant_filter_expr = True
logger.info(ht.aggregate(hl.agg.counter(variant_filter_expr)))

logger.info("Filtering to inbreeding coefficient")
variant_filter_expr &= ht.site_inbreeding_coeff > min_inbreeding_coeff_threshold
logger.info(ht.aggregate(hl.agg.counter(variant_filter_expr)))

logger.info("Filtering to Hardy-Weinberg equilibrium")
variant_filter_expr &= ht.hwe.p_value > min_hardy_weinberg_threshold
logger.info(ht.aggregate(hl.agg.counter(variant_filter_expr)))

logger.info("Filtering to AF >0.001")
variant_filter_expr &= ht.AC / ht.AN > 0.001
logger.info(ht.aggregate(hl.agg.counter(variant_filter_expr)))

ht = ht.filter(variant_filter_expr)
ht = ht.checkpoint(
    "test_pre_ld_qc.ht",
    overwrite=True,
)

# LD pruning
mt = mt.filter_rows(
    hl.is_defined(ht[mt.row_key]), keep=True
).checkpoint("test_pre_ld_qc.mt", overwrite=True)

ld_mt = hl.ld_prune(mt.GT, r2=0.1)
ld_mt.checkpoint("test_post_ld_qc.mt", overwrite=True)