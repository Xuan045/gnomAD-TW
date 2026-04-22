import os
import logging
import functools
import operator
from typing import List, Optional, Union

import hail as hl

root_dir = "/staging/biology/u4432941/twb_gnomad_qc"
resource_dir = "/staging/reserve/jacobhsu/TWB/TWBR11106-05/Phenotypes_TX/twb_hail_qc/resources"

# Dictionary to store file paths (with `{prefix}` as a placeholder)
DATA_PATHS = {
    # Resource files (unchanged)
    "telomere_bed": "{resource_dir}/hg38.telomeresAndMergedCentromeres.bed",
    "centromere_telomere": "{resource_dir}/hg38.telomeresAndMergedCentromeres.ht",
    "lcr": "{resource_dir}/LCRFromHengHg38.ht",
    "segdup": "{resource_dir}/GRCh38_segdups.ht",
    "high_conf": "{resource_dir}/giab_hg001_hg002_hg005_intersect_conf.ht",
    
    "gnomad_v312_table": "{resource_dir}/gnomad.genomes.v3.1.2.sites.ht",
    "gnomad_v312_high_qual_table": "{resource_dir}/gnomad.genomes.v3.1.2.sites.high_qual.ht",
    "gnomad_v312_hgdp_1kg_subset_mt": "{resource_dir}/gnomad.genomes.v3.1.2.hgdp_1kg_subset_dense.mt",
    "hgdp_1kg_metadata": "{resource_dir}/gnomad.genomes.v3.1.2.hgdp_1kg_subset_sample_meta.ht",
    "wgs_interval": "/work/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/wgs_calling_regions.hg38.interval_list",
    "qc_metrics": "{root_dir}/TWB1492_metadata/TWB1492_metadata.tsv",
    
    "v4_loadings": "{resource_dir}/gnomad.v4.0.pca_loadings.ht",
    "v4_omnx_rf": "{resource_dir}/gnomad.v4.0.RF_fit.onnx",
    
    "clinvar_mt": "{resource_dir}/clinvar_20250209.mt",
}

def get_data(key, prefix="test", root_dir=root_dir, resource_dir=resource_dir):
    """
    Retrieve the file path for the given key.

    :param key: The name of the dataset (e.g., "telomere_bed")
    :param prefix: The prefix to use in filenames (default: "test")
    :param root_dir: The root directory path
    :param resource_dir: The resource directory path
    :return: File path as a string
    :raises ValueError: If the key is not found
    """

    # General case: replace placeholders in paths
    if key in DATA_PATHS:
        return DATA_PATHS[key].format(prefix=prefix, root_dir=root_dir, resource_dir=resource_dir)

    # If key is invalid
    raise ValueError(f"ERROR: Invalid key '{key}'. Available keys: {list(DATA_PATHS.keys())}")
    
def initialize_hail(log_file="hail.log", partition="ngs53G", logger=None):
    """
    Initializes Hail and loads the GRCh38 reference genome.

    :param log_file: Log filename for Hail
    :param partition: Partition name for Spark configuration
    :param logger: Optional logger instance. If None, a default logger is created.
    """
    # Define partition-specific Spark settings
    partition_config = {
        "ngs7G": {"driver_memory": "5g", "executor_memory": "5g", "cores": 1, "parallelism": 1},
        "ngs13G": {"driver_memory": "10g", "executor_memory": "8g", "cores": 2, "parallelism": 2},
        "ngs26G": {"driver_memory": "18g", "executor_memory": "12g", "cores": 4, "parallelism": 4},
        "ngs53G": {"driver_memory": "40g", "executor_memory": "20g", "cores": 8, "parallelism": 8},
        "ngs92G": {"driver_memory": "70g", "executor_memory": "40g", "cores": 14, "parallelism": 14},
        "ngs186G": {"driver_memory": "140g", "executor_memory": "90g", "cores": 28, "parallelism": 28},
        "ngs372G": {"driver_memory": "280g", "executor_memory": "180g", "cores": 56, "parallelism": 56},
        "ngs224core": {"driver_memory": "700g", "executor_memory": "160g", "cores": 56, "parallelism": 224},
        "ngs448core": {"driver_memory": "1400g", "executor_memory": "320g", "cores": 56, "parallelism": 448},
        "ngs512G": {"driver_memory": "400g", "executor_memory": "250g", "cores": 9, "parallelism": 9},
        "ngs1T_18": {"driver_memory": "450g", "executor_memory": "450g", "cores": 18, "parallelism": 18},
        "ngs2T_36": {"driver_memory": "1800g", "executor_memory": "900g", "cores": 36, "parallelism": 36},
        "ngs4T_72": {"driver_memory": "3500g", "executor_memory": "1800g", "cores": 72, "parallelism": 72},
        "ngs2T_28": {"driver_memory": "1800g", "executor_memory": "900g", "cores": 28, "parallelism": 28},
        "ngs3T_56": {"driver_memory": "2800g", "executor_memory": "1400g", "cores": 56, "parallelism": 56},
        "ngs6T_112": {"driver_memory": "5500g", "executor_memory": "3000g", "cores": 112, "parallelism": 112},
    }
    
    # Get settings for the selected partition
    if partition not in partition_config:
        raise ValueError(f"Unknown partition: {partition}. Available options: {list(partition_config.keys())}")
    config = partition_config[partition]
    
    # Use the specific path to OpenBLAS
    conda_lib_path = "/home/u4432941/.conda/envs/hail_env/lib"
    libblas_path = os.path.join(conda_lib_path, "libblas.so")
    liblapack_path = os.path.join(conda_lib_path, "liblapack.so")
    
    # Calculate memory overhead and create spark_conf dict
    memory_overhead = max(int(float(config["executor_memory"][:-1]) * 0.3), 4)
    spark_conf = {
        'spark.driver.memory': config["driver_memory"],
        'spark.executor.memory': config["executor_memory"],
        'spark.executor.memoryOverhead': f"{memory_overhead}g",
        'spark.driver.cores': str(config["cores"]),
        'spark.driver.maxResultSize': '40g',  # Prevent large result crashes
        'spark.default.parallelism': str(config["parallelism"]),
        'spark.sql.shuffle.partitions': str(config["parallelism"]),
        'spark.executor.extraClassPath': f"{libblas_path}:{liblapack_path}",
    }
    
    hl.init(
        master=f'local[{config["cores"]}]',  # Use explicit core count
        spark_conf=spark_conf,
        log=log_file,
        # tmp_dir='/staging/reserve/jacobhsu/TWB/TWBR11106-05/Phenotypes_TX/twb_hail_qc/tmp',
        tmp_dir='/staging/biology/u4432941/twb_gnomad_qc/tmp',
    )
    
    # Log the actual Spark configuration after initialization
    # If no logger is provided, use the global logger if available
    if logger is None:
        logger = logging.getLogger(__name__)  # Fallback to module-level logger

    logger.info(f"Initializing Hail with log file: {log_file} on partition: {partition}...")
    
    sc = hl.spark_context()
    spark_conf = sc.getConf()
    logger.info("Actual Spark configuration after initialization:")
    for entry in sorted(spark_conf.getAll()):
        logger.info(f"  {entry[0]}: {entry[1]}")

    # Load GRCh38 reference genome
    rg = hl.get_reference('GRCh38')
    rg.add_sequence(
        '/work/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/Homo_sapiens_assembly38.fasta',
        '/work/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/Homo_sapiens_assembly38.fasta.fai'
    )
    hl.default_reference("GRCh38")

def low_conf_regions_expr(
    locus_expr: hl.expr.LocusExpression,
    filter_lcr: bool = True,
    filter_segdup: bool = True,
    filter_telomeres_and_centromeres: bool = True,
    high_conf_regions: Optional[List[str]] = None,
) -> hl.expr.BooleanExpression:
    """
    Create an expression to filter low confidence regions.

    :param locus_expr: Locus expression to use for filtering.
    :param filter_lcr: Whether to filter LCR regions
    :param filter_segdup: Whether to filter Segdup regions
    :param filter_telomeres_and_centromeres: Whether to filter telomeres and centromeres
    :param high_conf_regions: Paths to set of high confidence regions to restrict to (union of regions)
    :return: Bool expression of whether loci are not low confidence (TRUE) or low confidence (FALSE)
    """
    criteria = []
    if filter_lcr:
        lcr = hl.read_table(get_data("lcr"))
        criteria.append(hl.is_missing(lcr[locus_expr]))

    if filter_segdup:
        segdup = hl.read_table(get_data("segdup"))
        criteria.append(hl.is_missing(segdup[locus_expr]))


    if filter_telomeres_and_centromeres:
        telomeres_and_centromeres = hl.read_table(get_data("centromere_telomere"))
        criteria.append(hl.is_missing(telomeres_and_centromeres[locus_expr]))

    if high_conf_regions is not None:
        for region in high_conf_regions:
            region = hl.import_locus_intervals(region)
            criteria.append(hl.is_defined(region[locus_expr]))

    if criteria:
        filter_criteria = functools.reduce(operator.iand, criteria)
        return filter_criteria
    else:
        raise ValueError("No low confidence regions requested for filtering.")

def filter_low_conf_regions(
    t: Union[hl.MatrixTable, hl.Table],
    **kwargs,
) -> Union[hl.MatrixTable, hl.Table]:
    """
    Filter low-confidence regions.

    :param t: MatrixTable or Table to filter.
    :param kwargs: Keyword arguments to pass to `low_conf_regions_expr`.
    :return: MatrixTable or Table with low confidence regions removed.
    """
    filter_criteria = low_conf_regions_expr(t.locus, **kwargs)
    if isinstance(t, hl.MatrixTable):
        t = t.filter_rows(filter_criteria)
    else:
        t = t.filter(filter_criteria)

    return t
    