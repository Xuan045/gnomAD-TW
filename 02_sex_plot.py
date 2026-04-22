import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

def sex_infer_plot(
    sex_table: pd.DataFrame,
    out_dir: str
):
    """
    Plot f-stat frequency chart and chrX_ploidy vs chrY_ploidy scatter plot
    with threshold lines at f-stat = 0.2 and 0.8.

    :param sex_csv_path: Path to CSV file with sex inference metrics
    :param out_dir: Output directory
    """
    # Frequency chart of f-stat with threshold lines
    plt.figure(figsize=(8, 6))
    plt.hist(sex_table['f_stat'], bins=50, color='#2980b9', alpha=0.7, edgecolor='black')
    
    # Add dashed threshold lines
    plt.axvline(x=0.2, color='red', linestyle='--', linewidth=1.5)
    plt.axvline(x=0.8, color='red', linestyle='--', linewidth=1.5)
    
    # Annotate thresholds directly on the plot
    ymax = plt.gca().get_ylim()[1]
    plt.text(0.2, ymax * 1.03, '0.2', ha='center', va='top', fontsize=10)
    plt.text(0.8, ymax * 1.03, '0.8', ha='center', va='top', fontsize=10)
    
    plt.title('f-stat', loc='left')
    plt.ylabel('Frequency')
    plt.grid(axis='y', alpha=0.75)
    plt.savefig(f"{out_dir}/f_stat_frequency_chart_0.2.png", dpi=300, bbox_inches='tight')
    plt.close()
    
def plot_f_stat_by_sex(
    sex_table: pd.DataFrame,
    out_dir: str
):
    """
    Plot dot plot of f_stat split by is_female (False/True) on x-axis.
    Color the dots by reported sex.
    
    :param sex_table: DataFrame with f_stat and is_female columns
    :param out_dir: Output directory
    """
    plt.figure(figsize=(8, 6))

    # Map is_female to x-axis positions (e.g., False -> 0, True -> 1)
    x_map = {False: 0, True: 1}
    color_map = {'M': '#e74c3c', 'F': '#3498db'}

    for is_female_val, group_data in sex_table.groupby('is_female'):
        for reported_sex, sub_group in group_data.groupby('reported_sex'):
            x_vals = [x_map[is_female_val]] * len(sub_group)
            jitter = (np.random.rand(len(sub_group)) - 0.5) * 0.2
            label = "Male" if reported_sex == 'M' else "Female" if reported_sex == 'F' else None
            plt.scatter(
                x=np.array(x_vals) + jitter,
                y=sub_group['f_stat'],
                alpha=0.6,
                color=color_map.get(reported_sex, 'gray'),
                edgecolor='black',
                linewidth=0.5,
                label=label
            )

    plt.axhline(0.2, color='red', linestyle='--', linewidth=1.2)
    plt.axhline(0.8, color='red', linestyle='--', linewidth=1.2)

    plt.text(-0.1, 0.2, '0.2', ha='center', va='top', fontsize=10)
    plt.text(-0.1, 0.8, '0.8', ha='center', va='top', fontsize=10)

    plt.xticks([0, 1], ['Annotated Male', 'Annotated Female'])
    plt.ylabel('f_stat')
    plt.title('f_stat by annotated sex (colored by reported sex)')
    plt.grid(axis='y', linestyle='--', alpha=0.6)
    plt.legend(title='Reported Sex', loc='lower center', bbox_to_anchor=(0.5, -0.15), ncol=2)
    plt.tight_layout()
    plt.savefig(f"{out_dir}/f_stat_by_annot_vs_reported_sex.png", dpi=300, bbox_inches='tight')
    plt.close()
    

sex_table = pd.read_csv("/staging/biology/u4432941/twb_gnomad_qc/TWB1492/02_sex_infer/TWB1492_sex.csv")
reported_table = pd.read_csv("/staging/biology/u4432941/twb_gnomad_qc/TWB1492_metadata/twb1492_sex_age.csv")

# Merge on sample ID
merged = sex_table.merge(reported_table, left_on='s', right_on='sample_id', how='outer')
merged.rename(columns={'sex': 'reported_sex'}, inplace=True)

# Preview mismatches (optional)
mismatches = merged[(merged['is_female'] & (merged['reported_sex'] == 'M')) | 
                    (~merged['is_female'] & (merged['reported_sex'] == 'F'))]
print("Sex mismatches:")
print(mismatches[['s', 'is_female', 'reported_sex', 'f_stat']])

# Filter samples with f_stat between 0.2 and 0.8
ambiguous_samples = sex_table[(sex_table['f_stat'] >= 0.2) & (sex_table['f_stat'] <= 0.8)]
print("Samples with ambiguous f_stat (between 0.2 and 0.8):")
print(ambiguous_samples['s'].tolist())
    
sex_infer_plot(
    sex_table=sex_table,
    out_dir="/staging/biology/u4432941/twb_gnomad_qc/TWB1492/02_sex_infer"
)
plot_f_stat_by_sex(
    sex_table=merged,
    out_dir="/staging/biology/u4432941/twb_gnomad_qc/TWB1492/02_sex_infer"
)