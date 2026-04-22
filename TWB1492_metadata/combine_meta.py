import os
import pandas as pd

def merge_csv_files(file_paths, merge_column="s"):
    """Merges multiple CSV files on a specified column."""
    dataframes = []
    
    for file_path in file_paths:
        if os.path.exists(file_path):
            df = pd.read_csv(file_path)
            dataframes.append(df)
        else:
            print(f"WARNING: File not found - {file_path}")
    
    if not dataframes:
        print("ERROR: No valid files found to merge.")
        return None
    
    merged_df = dataframes[0]
    for df in dataframes[1:]:
        merged_df = merged_df.merge(df, on=merge_column, how="outer")
    
    return merged_df

def main():
    file_dir = "/staging/biology/u4432941/twb_gnomad_qc/TWB1492_metadata"
    file_paths = [
        f"{file_dir}/bam_qc_extract/mapping_ploidy_metrics.csv",
        f"{file_dir}/twb1492_sex_age.csv",
    ]
    
    merged_df = merge_csv_files(file_paths, merge_column="sample_id")
    merged_df = merged_df.rename(columns={"sample_id": "s"})

    # Add releasable column to merged_df
    merged_df["releasable"] = True
    
    if merged_df is not None:
        output_file = "TWB1492_metadata.tsv"
        merged_df.to_csv(output_file, index=False, sep="\t")
        print(f"Merged file saved to {output_file}")
    else:
        print("No data merged.")

if __name__ == "__main__":
    main()