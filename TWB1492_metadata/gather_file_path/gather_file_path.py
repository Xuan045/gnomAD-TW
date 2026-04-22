import os
import pandas as pd

def read_sample_ids(file_path):
    """Reads the sample IDs from a given file."""
    with open(file_path, 'r') as f:
        return [line.strip() for line in f if line.strip()]

def find_fastq_files(base_dir, sample_id):
    """Finds FASTQ R1 and R2 files for a given sample."""
    fastq_dir = os.path.join(base_dir, sample_id)
    fastq_r1, fastq_r2 = None, None
    
    if os.path.exists(fastq_dir):
        for root, _, files in os.walk(fastq_dir):
            for file in files:
                if file.endswith("_R1_001.fastq.gz") or file.endswith(".R1.fastq.gz"):
                    fastq_r1 = os.path.join(root, file)
                elif file.endswith("_R2_001.fastq.gz") or file.endswith(".R2.fastq.gz"):
                    fastq_r2 = os.path.join(root, file)
    
    return fastq_r1, fastq_r2, fastq_dir if fastq_r1 and fastq_r2 else None

def find_dragen_files(base_paths, sample_id):
    """Finds CRAM, GVCF, and VCF files for a given sample across multiple locations."""
    file_types = {
        "CRAM_DRAGEN_v4.0.3": "_dragen_v4.0.3_hs38DH_graph.cram",
        "GVCF_DRAGEN_v4.0.3": "_dragen_v4.0.3_hs38DH_graph.hard-filtered.gvcf.gz",
        "VCF_DRAGEN_v4.0.3": "_dragen_v4.0.3_hs38DH_graph.hard-filtered.vcf.gz",
    }
    
    result_files = {key: None for key in file_types.keys()}
    
    for base_path in base_paths:
        sample_dir = os.path.join(base_path, sample_id)
        for file_type, suffix in file_types.items():
            file_path = os.path.join(sample_dir, sample_id + suffix)
            if os.path.exists(file_path):
                result_files[file_type] = file_path
    
    # Check additional location for CRAM v4.0.3
    alternative_cram_path = "/staging/biology/u4432941/s3/TWB1492_Dragenv4.0.3"
    alternative_cram_file = os.path.join(alternative_cram_path, sample_id + file_types["CRAM_DRAGEN_v4.0.3"])
    if os.path.exists(alternative_cram_file):
        result_files["CRAM_DRAGEN_v4.0.3"] = os.path.join("s3/TWB1492_Dragenv4.0.3", sample_id + file_types["CRAM_DRAGEN_v4.0.3"])
    
    return result_files

def check_twb_hq164_inclusion(sample_id, twb_hq164_path):
    """Checks if a sample is included in TWB_HQ164 by verifying file existence."""
    file_path = os.path.join(twb_hq164_path, sample_id, f"{sample_id}_dragen_v4.0.3_hs38DH_graph.hard-filtered.gvcf.gz")
    return os.path.exists(file_path)

def process_samples(sample_file, fastq_base, dragen_paths, twb_hq164_path):
    """Processes all sample IDs and collects file paths."""
    sample_ids = read_sample_ids(sample_file)
    results = []
    
    for sample_id in sample_ids:
        fastq_r1, fastq_r2, fastq_dir = find_fastq_files(fastq_base, sample_id)
        dragen_files = find_dragen_files(dragen_paths, sample_id)
        is_in_twb_hq164 = check_twb_hq164_inclusion(sample_id, twb_hq164_path)

        results.append({
            "sample_id": sample_id,
            "TWB_HQ164": is_in_twb_hq164,
            "FASTQ_R1": fastq_r1,
            "FASTQ_R2": fastq_r2,
            **dragen_files
        })
    
    return results

def main():
    sample_file = "/staging/biology/u4432941/twb_gnomad_qc/bam_qc_extract/TWB1492_ID.list"
    fastq_base = "/staging/biodata/lions/twbk/TWBR11106-05/WGS/FASTQ"
    dragen_paths = [
        "/staging/reserve/paylong_ntu/AI_SHARE/Pipeline/DRAGEN/TWB",
        "/staging/reserve/paylong_ntu/AI_SHARE/Annotation/TWB_HQ164"
    ]
    twb_hq164_path = "/staging/reserve/paylong_ntu/AI_SHARE/Annotation/TWB_HQ164"
    
    results = process_samples(sample_file, fastq_base, dragen_paths, twb_hq164_path)
    df = pd.DataFrame(results)
    
    if not df.empty:
        df.sort_values("sample_id", inplace=True)
        missing_data = df.isnull().any(axis=1)
        missing_samples = df[missing_data]
        
        output_file = "file_directory.csv"
        df.to_csv(output_file, index=False)
        print(f"Results saved to {output_file}")
        
        if not missing_samples.empty:
            missing_output_file = "missing_samples.csv"
            missing_samples.to_csv(missing_output_file, index=False)
            print(f"Missing sample information saved to {missing_output_file}")
        else:
            print("No missing values detected.")
    else:
        print("No valid results found.")

if __name__ == "__main__":
    main()
