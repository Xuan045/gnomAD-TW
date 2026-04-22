import hail as hl

# Set the base path
BASE_PATH = "/staging/reserve/jacobhsu/TWB/TWBR11106-05/Phenotypes_TX/twb_hail_qc/TWB1492"

# Define VDS files to process
VDS_FILES = [f"chr{i}.vds" for i in range(10,15)]
# VDS_FILES.append("01_create_vds/TWB1492_chr1_5.vds")  # Additional VDS file

def count_variants(vds_path):
    """Load a VDS file and count samples and variants."""
    vds = hl.vds.read_vds(vds_path)
    vd = vds.variant_data
    return vd.cols().count(), vd.rows().count()

def main():
    """Main function to process VDS files and count variants."""
    hl.init()
    
    variant_counts = {}

    with open("validate_chr_count.txt", "a") as f:
        for vds_file in VDS_FILES:
            full_path = f"{BASE_PATH}/{vds_file}"
            num_samples, num_variants = count_variants(full_path)

            variant_counts[vds_file] = {"Samples": num_samples, "Variants": num_variants}
            output_line = f"{vds_file}: Samples={num_samples}, Variants={num_variants}\n"
            print(output_line, end="")  # Print to console
            f.write(output_line)  # Write to file

    hl.stop()

if __name__ == "__main__":
    main()