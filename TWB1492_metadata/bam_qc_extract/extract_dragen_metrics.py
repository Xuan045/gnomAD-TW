import os
import pandas as pd
import csv

def extract_median_insert_from_file(file_path):
    """Extracts the median insert size from a single metrics file."""
    try:
        with open(file_path, 'r') as f:
            csv_reader = csv.reader(f)
            for row in csv_reader:
                if row and len(row) >= 4 and 'MAPPING/ALIGNING SUMMARY' in row[0] and 'Insert length: median' in row[2]:
                    return float(row[3])
    except Exception as e:
        print(f"ERROR: Unable to read file {file_path} - {str(e)}")
    return None

def extract_chimeric_reads(file_path):
    """Calculates the fraction of chimeric reads from a mapping metrics file."""
    total_alignments = None
    supplementary_alignments = None
    
    try:
        with open(file_path, 'r') as f:
            csv_reader = csv.reader(f)
            for row in csv_reader:
                if row and len(row) >= 4:
                    if 'Total alignments' in row[2]:
                        total_alignments = int(row[3])
                    elif 'Supplementary (chimeric) alignments' in row[2]:
                        supplementary_alignments = int(row[3])
                    
                    if total_alignments is not None and supplementary_alignments is not None:
                        return round(supplementary_alignments / total_alignments, 4)
    except Exception as e:
        print(f"ERROR: Unable to read file {file_path} - {str(e)}")
    return None

def extract_ploidy_metrics(file_path):
    """Extracts ploidy estimation metrics from a ploidy estimation file. """
    ploidy_data = {
        "ploidy_est_x_ploidy": None,
        "ploidy_est_y_ploidy": None,
        "ploidy_est": None
    }
    
    try:
        with open(file_path, 'r') as f:
            csv_reader = csv.reader(f)
            for row in csv_reader:
                if row and len(row) >= 4:
                    if 'X median / Autosomal median' in row[2]:
                        ploidy_data["ploidy_est_x_ploidy"] = float(row[3])
                    elif 'Y median / Autosomal median' in row[2]:
                        ploidy_data["ploidy_est_y_ploidy"] = float(row[3])
                    elif 'Ploidy estimation' in row[2]:
                        ploidy_data["ploidy_est"] = row[3]
    except Exception as e:
        print(f"ERROR: Unable to read file {file_path} - {str(e)}")
    return ploidy_data

def extract_coverage_metrics(file_path):
    """Extracts coverage metrics from a wgs_coverage_metrics.csv file."""
    coverage_data = {
        "mean_wgs_cov": None,
        "mean_x_cov": None,
        "mean_y_cov": None,
        "mean_mito_cov": None,
        "mean_autosomal_cov": None,
        "median_autosomal_cov": None
    }
    
    try:
        with open(file_path, 'r') as f:
            csv_reader = csv.reader(f)
            for row in csv_reader:
                if row and len(row) >= 4:
                    if 'Average alignment coverage over genome' in row[2]:
                        coverage_data["mean_wgs_cov"] = float(row[3])
                    elif 'Average chr X coverage over genome' in row[2]:
                        coverage_data["mean_x_cov"] = float(row[3])
                    elif 'Average chr Y coverage over genome' in row[2]:
                        coverage_data["mean_y_cov"] = float(row[3])
                    elif 'Average mitochondrial coverage over genome' in row[2]:
                        coverage_data["mean_mito_cov"] = float(row[3])
                    elif 'Average autosomal coverage over genome' in row[2]:
                        coverage_data["mean_autosomal_cov"] = float(row[3])
                    elif 'Median autosomal coverage over genome' in row[2]:
                        coverage_data["median_autosomal_cov"] = float(row[3])
    except Exception as e:
        print(f"ERROR: Unable to read file {file_path} - {str(e)}")
    return coverage_data

def find_metrics_file(base_path, sample_id, suffix):
    """Searches for the appropriate metrics file in multiple possible locations."""
    search_dirs = [
        os.path.join(base_path, sample_id),  # Original location
        os.path.join(base_path, 'v4.2.4', sample_id)  # Alternative location
    ]
    
    for directory in search_dirs:
        for root, _, files in os.walk(directory):
            for file in files:
                if file.endswith(suffix):
                    return os.path.join(root, file)
    return None

def process_folder(base_path):
    """Processes a given folder and extracts insert size, chimeric reads, and ploidy metrics."""
    results = []
    print(f"Processing folder: {base_path}")
    
    for sample_id in os.listdir(base_path):
        if not sample_id.startswith('NGS'):
            continue
        
        mapping_file = find_metrics_file(base_path, sample_id, 'graph.mapping_metrics.csv')
        ploidy_file = find_metrics_file(base_path, sample_id, 'ploidy_estimation_metrics.csv')
        coverage_file = find_metrics_file(base_path, sample_id, 'v4.0.3_hs38DH_graph.wgs_coverage_metrics.csv')

        median_size = extract_median_insert_from_file(mapping_file) if mapping_file else None
        chimeric_reads = extract_chimeric_reads(mapping_file) if mapping_file else None
        ploidy_data = extract_ploidy_metrics(ploidy_file) if ploidy_file else {}
        coverage_data = extract_coverage_metrics(coverage_file) if coverage_file else {}
        
        results.append({
            'sample_id': sample_id,
            **coverage_data,
            **ploidy_data,
            'median_insert_size': median_size,
            'frac_chimeric_reads': chimeric_reads,
        })
    
    return results

def main():
    """Main function to process all samples and generate the results file."""
    paths = [
        '/staging/reserve/paylong_ntu/AI_SHARE/Pipeline/DRAGEN/TWB',
        '/staging/reserve/paylong_ntu/AI_SHARE/Annotation/TWB_HQ164'
    ]
    
    results = []
    for path in paths:
        results.extend(process_folder(path))
    
    df = pd.DataFrame(results)
    if not df.empty:
        df.sort_values('sample_id', inplace=True)
        output_file = 'mapping_ploidy_metrics.csv'
        df.to_csv(output_file, index=False)
        
        print("\nResults summary:")
        print(f"Total samples processed: {len(df)}")
        print("\nFirst few rows:")
        print(df.head())
        print(f"\nResults saved to {output_file}")
    else:
        print("No results found.")

if __name__ == "__main__":
    main()
