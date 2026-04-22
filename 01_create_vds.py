"""Script to combine VDSes and GVCFs into a single VDS."""

import argparse
import logging
import os
from typing import Optional

import hail as hl
from resources.utils import *
from resources.twb_versioned_resources import *

logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("create_vds")
logger.setLevel(logging.INFO)

# CHROMOSOMES = ["chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10",
#                "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr20",
#                "chr21", "chr22", "chrX", "chrY"]
CHROMOSOMES = ["chr10", "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19", "chr20",
               "chr21", "chr22", "chrX", "chrY"]

def define_outdir_and_init(
    interval: Optional[str] = None,
    base_output_dir: str = get_sample_qc_root(CURRENT_VERSION),
    partition: str = "ngs186G",
) -> str:
    """
    Define the output directory and initialize Hail with a log file.
    
    :param interval: Path to text file with intervals to use for VDS creation.
    :param base_output_dir: Base output directory path.
    :param partition: Partition size for Spark configuration.
    :return: Output path for the VDS.
    """
    # Modify output path based on chromosome interval
    if interval:
        chr_interval = os.path.basename(interval).replace(".txt", "")
        output_path = f"{base_output_dir}/{chr_interval}.vds"
        
        # Initialize Hail with log file using the current VDS version
        initialize_hail(
            log_file=f"logs/{CURRENT_VERSION}_{chr_interval}_combine_vds.log",
            partition=partition,
        )
        
        logger.info(f"VDS for {chr_interval} saved to: {output_path}")
    else:
        output_path = f"{base_output_dir}/{CURRENT_VERSION}.vds"
        
        # Initialize Hail with log file using the current VDS version
        initialize_hail(
            log_file=f"logs/{CURRENT_VERSION}_combine_vds.log",
            partition=partition,
        )
    
    return output_path

def combine_chr_vds(
    base_output_dir: str = get_sample_qc_root(CURRENT_VERSION),
    chr_intervals: list = CHROMOSOMES,
) -> hl.vds.VariantDataset:
    """
    Combine chromosome VDSes into a single VDS.
    """
    logger.info("Combining chromosome VDSes into a single VDS...")
    
    # Collect paths for all chromosome VDSes
    existed_vds_paths = [f"{base_output_dir}/01_create_vds/TWB1492_chr1_9.vds"]
    vds_paths = existed_vds_paths + [
        f"{base_output_dir}/{chr_interval}.vds" for chr_interval in chr_intervals
    ]
    # vds_paths = [
    #     f"{base_output_dir}/{chr_interval}.vds" for chr_interval in chr_intervals
    # ]
    
    vds_per_chrom = [hl.vds.read_vds(path) for path in vds_paths]
    vds = hl.vds.VariantDataset.union_rows(*vds_per_chrom)
    
    # Write combined VDS to output directory
    output_path = f"{base_output_dir}/01_create_vds/"
    os.makedirs(output_path, exist_ok=True)
    # vds.write(os.path.join(output_path, f"{CURRENT_VERSION}.vds"), overwrite=True)
    vds.write(os.path.join("/staging/biology/u4432941/twb_gnomad_qc/TWB1492", f"{CURRENT_VERSION}.vds"), overwrite=True)    
    
    return vds

def read_list_data(file_path: str) -> list:
    """
    Reads a text file containing a list of paths and returns them as a list.

    :param file_path: Path to a text file containing paths (e.g., VDSes or GVCFs).
    :return: A list of file paths.
    """
    with hl.hadoop_open(file_path, "r") as f:
        return [line.strip() for line in f if line.strip()]

def create_vds(
    output_path: str,
    temp_path: str,
    vdses: Optional[str] = None,
    gvcfs: Optional[str] = None,
    save_path: Optional[str] = None,
    use_genome_default_intervals: bool = False,
    use_exome_default_intervals: bool = False,
    intervals: Optional[str] = None,
    batch_size: Optional[int] = None,
    reference_genome: str = "GRCh38",
) -> hl.vds.VariantDataset:
    """
    Combine GVCFs into a single VDS.

    :param output_path: Path to write output VDS.
    :param temp_path: Directory path to write temporary files.
    :param vdses: Path to file containing VDS paths with no header.
    :param gvcfs: Path to file containing GVCF paths with no header.
    :param save_path: Path to write combiner metadata for restart in case of failure.
    :param use_genome_default_intervals: Use default genome intervals.
    :param use_exome_default_intervals: Use default exome intervals.
    :param intervals: Path to text file with intervals to use for VDS creation.
    :param batch_size: Number of GVCFs to combine into a Variant Dataset at once.
    :param reference_genome: Reference genome to use (default: GRCh38).
    :return: Combined VDS.
    """
    if not vdses and not gvcfs:
        raise ValueError("No VDSes or GVCFs provided to combine into a VDS.")

    if not save_path and temp_path:
        save_path = os.path.join(temp_path, "combiner_plan.json")

    vdses = read_list_data(vdses) if vdses else None
    gvcfs = read_list_data(gvcfs) if gvcfs else None
    intervals = (
        hl.import_locus_intervals(
            intervals, reference_genome=reference_genome
        ).interval.collect()
        if intervals
        else None
    )

    if vdses and not len(vdses) > 0:
        raise ValueError("No VDSes provided in file")
    if gvcfs and not len(gvcfs) > 0:
        raise ValueError("No GVCFs provided in file")
    if intervals and not len(intervals) > 0:
        raise ValueError("No intervals provided in passed intervals file")
    
    # Record the save path
    logger.info(f"Temp path: {temp_path}")
    logger.info(f"Combiner plan save to path: {save_path}")
    
    combiner = hl.vds.new_combiner(
        output_path=output_path,
        temp_path=temp_path,
        save_path=save_path,
        vds_paths=vdses,
        gvcf_paths=gvcfs,
        use_genome_default_intervals=use_genome_default_intervals,
        use_exome_default_intervals=use_exome_default_intervals,
        intervals=intervals,
        gvcf_batch_size=batch_size,
        branch_factor=300,
        target_records=50000,
    )
    combiner.run()
    vds = hl.vds.read_vds(output_path)
    return vds



def main(args):
    partition = args.partition
    interval = args.intervals if args.intervals else None
    vdses = args.vdses
    gvcfs = args.gvcfs

    if args.combine_chr: # Combine chromosome VDSes into a single VDS
        output_path = define_outdir_and_init(
            interval=interval, 
            partition=partition
        )
        vds = combine_chr_vds()
        logger.info("VDS variant data schema: %s", vds.variant_data.describe())
        logger.info("VDS reference data schema: %s", vds.reference_data.describe())
    
    else: # Combine gvcfs/vdses based on provided intervals
        output_path = define_outdir_and_init(
            interval=interval, 
            partition=partition
        )

        temp_path = output_path
        save_path = os.path.join(temp_path, "combiner_plan.json")
        
        if not vdses and not gvcfs:
            raise ValueError("No VDSes or GVCFs provided to combine into a VDS.")
        
        vds = create_vds(
            output_path=output_path,
            temp_path=temp_path,
            gvcfs=gvcfs,
            vdses=vdses,
            save_path=save_path,
            use_genome_default_intervals=args.use_genome_default_intervals,
            use_exome_default_intervals=args.use_exome_default_intervals,
            intervals=args.intervals,
            batch_size=args.batch_size,
        )

        logger.info("VDS variant data schema: %s", vds.variant_data.describe())
        logger.info("VDS reference data schema: %s", vds.reference_data.describe())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--partition",
        help="Partition size for Spark configuration.",
        type=str,
        default="ngs186G",
    )
    parser.add_argument(
        "--vdses",
        help="Path to text file with only VDS paths.",
        type=str,
    )
    parser.add_argument(
        "--gvcfs",
        help="Path to text file with only GVCF paths.",
        type=str,
    )
    parser.add_argument(
        "--use-genome-default-intervals",
        help="Use hail's default genome intervals.",
        action="store_true",
    )
    parser.add_argument(
        "--use-exome-default-intervals",
        help="Use hail's default exome intervals.",
        action="store_true",
    )
    parser.add_argument(
        "--intervals",
        help="Text file of intervals to use for VDS creation.",
        type=str,
    )
    parser.add_argument(
        "--batch-size",
        help="Number of GVCFs to combine into a Variant Dataset at once.",
        type=int,
        default=100,
    )
    parser.add_argument(
        "--combine-chr",
        help="Combine chromosome VDSes into a single VDS.",
        action="store_true",
    )
    args = parser.parse_args()
    main(args)