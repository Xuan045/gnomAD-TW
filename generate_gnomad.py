import hail as hl
import logging
from resources.utils import *

logging.basicConfig(format="%(levelname)s (%(name)s %(lineno)s): %(message)s")
logger = logging.getLogger("gnomad_high_qual")
logger.setLevel(logging.INFO)

def filter_and_track_gnomad(ht, logger):
    """
    Filter gnomAD variants and track the number filtered at each step.
    
    Args:
        ht: Input Hail Table
        logger: Logger instance
    Returns:
        filtered Hail Table
    """
    initial_count = ht.count()
    logger.info(f"Initial variant count: {initial_count:,}")
    
    # Filter QC
    ht_filtered = ht.filter(
        (hl.len(ht.filters) == 0)
    )
    count = ht_filtered.count()
    logger.info(f"After passing filters: {count:,} variants")
    
    # Filter to common variants either in whole populations or in EAS
    ht_filtered = ht_filtered.filter(
        ((ht_filtered.freq[0].AF > 0.001) & (ht_filtered.freq[0].AF < 0.999)) |
        ((ht_filtered.freq[9].AF > 0.001) & (ht_filtered.freq[0].AF < 0.999))
    )
    count = ht_filtered.count()
    logger.info(f"After AF filtering (0.001 < AF < 0.999): {count:,} variants")
    
    # Filter to variants with high call rate
    n_total = 76156
    callrate_threshold = 76156 * 2 * 0.99
    
    ht_filtered = ht_filtered.filter(
        ht_filtered.freq[0].AN > callrate_threshold
    )
    count = ht_filtered.count()
    logger.info(f"After call rate filter: {count:,} variants")
    
    # Filter biallelic
    ht_filtered = ht_filtered.filter(
        ht_filtered.was_split == False
    )
    count = ht_filtered.count()
    logger.info(f"After biallelic filter: {count:,} variants")
    
    # Filter to SNVs
    ht_filtered = ht_filtered.filter(
        hl.is_snp(ht_filtered.alleles[0], ht_filtered.alleles[1])
    )
    count = ht_filtered.count()
    logger.info(f"After SNV filter: {count:,} variants")
    
    # Filter LCR regions
    ht_filtered = ht_filtered.filter(
        (ht_filtered.region_flag.lcr == False)
    )
    count = ht_filtered.count()
    logger.info(f"After LCR filters: {count:,} variants")
    
    # Filter segdup regions
    ht_filtered = ht_filtered.filter(
        ht_filtered.region_flag.segdup == False
    )
    count = ht_filtered.count()
    logger.info(f"After segdup filter: {count:,} variants")
    
    return ht_filtered

def main():
   
    # Initialize Hail
    initialize_hail(log_file="gnomad_312_high_qual.log", memory="92g")
    
    # Read gnomAD data
    gnomad_ht = hl.read_table("/staging/reserve/jacobhsu/TWB/TWB_1492_MEI/gnomad/gnomad.genomes.v3.1.2.sites.ht")
    logger.info(f"Read gnomAD variant count: {gnomad_ht.count()}")
    
    # Apply filters with tracking
    gnomad_ht = filter_and_track_gnomad(gnomad_ht, logger)
    
    # Select final fields
    gnomad_ht = gnomad_ht.select(
        "freq",
        "rsid",
    )
    
    # Write output
    output_path = "/staging/reserve/jacobhsu/TWB/TWBR11106-05/Phenotypes_TX/twb_hail_qc/resources/gnomad.genomes.v3.1.2.sites.high_qual.ht"
    logger.info(f"Writing filtered variants to: {output_path}")
    gnomad_ht.write(output_path, overwrite=True)
    
    logger.info("Filtering complete")

if __name__ == "__main__":
    main()
