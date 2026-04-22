import os

def split_wgs_intervals(input_file: str, output_dir: str):
    """
    Splits a full WGS interval list into separate files for each chromosome (chr1-chr22, chrX, chrY, and others).

    :param input_file: Path to the input WGS interval list file.
    :param output_dir: Directory where individual chromosome files will be saved.
    """
    os.makedirs(output_dir, exist_ok=True)

    # Define chromosome groups
    autosomes = {f"chr{i}" for i in range(1, 23)}
    all_chromosomes = autosomes | {"chrX", "chrY"}
    
    # Dictionary to store interval lines
    interval_dict = {chrom: [] for chrom in all_chromosomes}
    interval_dict["others"] = []  # For unrecognized contigs

    # Store the original header
    header_lines = []
    
    # Read input file and distribute intervals
    with open(input_file, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue  # Skip empty lines
            
            if line.startswith("@"):
                # Store header lines
                header_lines.append(line)
                continue
            
            chrom = line.split()[0]  # Get chromosome name from the first column
            if chrom in all_chromosomes:
                interval_dict[chrom].append(line)
            else:
                interval_dict["others"].append(line)

    # Write each chromosome's intervals to a separate file with a header
    for chrom, intervals in interval_dict.items():
        output_file = os.path.join(output_dir, f"{chrom}.txt")
        with open(output_file, "w") as out_f:
            # Write the original header
            for header in header_lines:
                out_f.write(header + "\n")

            # Write the intervals
            for interval in intervals:
                out_f.write(interval + "\n")

        print(f"Saved {len(intervals)} intervals to {output_file}")

# Example Usage
input_interval_file = "/work/opt/ohpc/Taiwania3/pkg/biology/reference/Homo_sapiens/GATK/hg38/wgs_calling_regions.hg38.interval_list"  # Replace with actual input file path
output_directory = "/staging/biology/u4432941/twb_gnomad_qc/resources/interval_list"  # Replace with desired output directory

split_wgs_intervals(input_interval_file, output_directory)