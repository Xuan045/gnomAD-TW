import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

df = pd.read_csv('TWB1492_metadata.tsv', sep='\t')
df['sex'] = df['sex'].map({'M': 'Male', 'F': 'Female'})

# Set up the figure with two subplots side by side
plt.figure(figsize=(12, 5))

# First plot: colored by ploidy_est
plt.subplot(1, 2, 1)
sns.scatterplot(data=df, 
                x='ploidy_est_x_ploidy', 
                y='ploidy_est_y_ploidy', 
                hue='ploidy_est',
                alpha=0.6)
plt.grid(True, linestyle='--', alpha=0.7)
plt.title('Ploidy Estimates Colored by Estimated Ploidy')
plt.xlabel('chrX Ploidy')
plt.ylabel('chrY Ploidy')
plt.legend(title='Ploidy Type')

# Second plot: colored by sex
plt.subplot(1, 2, 2)
sns.scatterplot(data=df, 
                x='ploidy_est_x_ploidy', 
                y='ploidy_est_y_ploidy', 
                hue='sex',
                alpha=0.6)
plt.grid(True, linestyle='--', alpha=0.7)
plt.title('Ploidy Estimates Colored by Sex')
plt.xlabel('chrX Ploidy')
plt.ylabel('chrY Ploidy')
plt.legend(title='Sex')

# Adjust layout and display
plt.tight_layout()
plt.savefig('ploidy_estimates.png', dpi=500)