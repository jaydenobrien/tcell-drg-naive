"""
Box plots and PCA are for younger females vs other population comparisons.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
import warnings
warnings.filterwarnings('ignore')

# Set style
plt.rcParams['font.family'] = 'Arial'
plt.rcParams['font.size'] = 10
sns.set_style("whitegrid")
sns.set_palette("Set2")

# Define constants
CELL_TYPES = ['Neurons', 'NMSchwann', 'MSchwann', 'Fibroblasts', 'SGCs',
              'Bcells', 'Granulocytes', 'MastCells', 'NKcells', 'Macrophages',
              'Pericytes', 'Endothelial.Cells', 'SMCs']

COMPOSITE_VARS = ['Immune_composite', 'Glial_composite', 'Stromal_composite',
                  'ProInflam_composite', 'NeuroGlial_composite', 'Vascular_composite']

YOUNGER_FEMALES = ['F1-1', 'F1-2', 'F3-1', 'F3-2']
OLDER_FEMALES = ['F2-1', 'F2-2', 'F4-1', 'F4-2']
INFANT_SAMPLES = ['IF1-1', 'IM1-1']  # Female 2mo, Male 14mo
ALL_MALES = ['M1-1', 'M1-2', 'M2-1', 'M2-2', 'M3-1', 'M3-2', 'M4-1', 'M4-2']  # Adult males only

print("Loading data and creating visualizations...")
# TODO: could use plotly for an interactive version with hover labels

# Load data
sample_corr = pd.read_csv('sample_correlations_ALL_CELL_TYPES.csv')
results_sample = pd.read_csv('younger_females_SAMPLE_LEVEL_analysis.csv')

# Recreate composite variables
IMMUNE_CELLS = ['Bcells', 'Granulocytes', 'MastCells', 'NKcells', 'Macrophages']
GLIAL_CELLS = ['NMSchwann', 'MSchwann', 'SGCs']
STROMAL_CELLS = ['Fibroblasts', 'Pericytes', 'Endothelial.Cells', 'SMCs']

sample_corr['Immune_composite'] = sample_corr[[f'{ct}_corr' for ct in IMMUNE_CELLS]].mean(axis=1)
sample_corr['Glial_composite'] = sample_corr[[f'{ct}_corr' for ct in GLIAL_CELLS]].mean(axis=1)
sample_corr['Stromal_composite'] = sample_corr[[f'{ct}_corr' for ct in STROMAL_CELLS]].mean(axis=1)
sample_corr['ProInflam_composite'] = sample_corr[[f'{ct}_corr' for ct in
                                                   ['Bcells', 'MastCells', 'NKcells', 'Macrophages']]].mean(axis=1)
sample_corr['NeuroGlial_composite'] = sample_corr[[f'{ct}_corr' for ct in
                                                     ['Neurons', 'NMSchwann', 'MSchwann', 'SGCs']]].mean(axis=1)
sample_corr['Vascular_composite'] = sample_corr[[f'{ct}_corr' for ct in
                                                   ['Pericytes', 'Endothelial.Cells', 'SMCs']]].mean(axis=1)

# box plots for all comparisons
# tried seaborn first but couldn't get individual sample labels to work cleanly

def create_boxplot_grid(comparison_name, group1_samples, group2_samples, variables, title, filename):
    """Create a grid of boxplots for multiple variables."""

    n_vars = len(variables)
    ncols = 4
    nrows = int(np.ceil(n_vars / ncols))

    fig, axes = plt.subplots(nrows, ncols, figsize=(20, 5*nrows))
    axes = axes.flatten() if n_vars > 1 else [axes]

    for idx, var in enumerate(variables):
        ax = axes[idx]

        # Prepare data
        data_list = []
        labels_list = []

        for sample in group1_samples:
            val = sample_corr[sample_corr['Sample'] == sample][var].values[0]
            data_list.append(val)
            labels_list.append('Younger\nFemales')

        for sample in group2_samples:
            val = sample_corr[sample_corr['Sample'] == sample][var].values[0]
            data_list.append(val)
            labels_list.append('Comparison\nGroup')

        df_plot = pd.DataFrame({'Value': data_list, 'Group': labels_list})

        # Create boxplot
        bp = ax.boxplot([df_plot[df_plot['Group'] == 'Younger\nFemales']['Value'],
                          df_plot[df_plot['Group'] == 'Comparison\nGroup']['Value']],
                         labels=['Younger\nFemales\n(n=4)', 'Comparison\nGroup\n(n={})'.format(len(group2_samples))],
                         patch_artist=True,
                         widths=0.6,
                         medianprops=dict(color='red', linewidth=2),
                         boxprops=dict(facecolor='lightblue', alpha=0.7),
                         flierprops=dict(marker='o', markerfacecolor='gray', markersize=8, alpha=0.5))

        # Add individual points
        for i, group in enumerate(['Younger\nFemales', 'Comparison\nGroup']):
            y = df_plot[df_plot['Group'] == group]['Value']
            x = np.random.normal(i+1, 0.04, size=len(y))
            ax.plot(x, y, 'o', color='darkblue', alpha=0.6, markersize=10)

        # pull stats from results CSV
        result_row = results_sample[(results_sample['Comparison'] == comparison_name) &
                                     (results_sample['Variable'] == var)]

        if len(result_row) > 0:
            p_val = result_row['P_mannwhitney'].values[0]
            p_bonf = result_row['P_bonferroni'].values[0]
            hedges_g = result_row['Hedges_g'].values[0]
            mean_diff = result_row['Mean_difference'].values[0]

            # Determine significance
            if p_bonf < 0.05:
                sig_marker = '***'
                color = 'red'
            elif p_val < 0.01:
                sig_marker = '**'
                color = 'orange'
            elif p_val < 0.05:
                sig_marker = '*'
                color = 'green'
            else:
                sig_marker = 'n.s.'
                color = 'black'

            # sig line
            y_max = max(df_plot['Value']) * 1.05
            y_min = min(df_plot['Value']) * 0.95
            y_range = y_max - y_min
            y_line = y_max + y_range * 0.05
            ax.plot([1, 2], [y_line, y_line], 'k-', linewidth=1.5)
            ax.text(1.5, y_line + y_range * 0.02, sig_marker, ha='center', va='bottom',
                   fontsize=14, fontweight='bold', color=color)

            # Add p-value text
            p_text = f'p = {p_val:.4f}\n'
            if p_bonf < 1.0:
                p_text += f'p_bonf = {p_bonf:.4f}\n'
            p_text += f"Hedges' g = {hedges_g:.2f}\n"
            p_text += f'Δ = {mean_diff:.4f}'

            ax.text(0.02, 0.98, p_text, transform=ax.transAxes,
                   fontsize=9, verticalalignment='top',
                   bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

        # Formatting
        var_name = var.replace('_corr', '').replace('_composite', '\nComposite').replace('_', ' ')
        ax.set_title(f'{var_name}', fontsize=12, fontweight='bold')
        ax.set_ylabel('T Cell Colocalization\n(Pearson r)', fontsize=10)
        ax.grid(axis='y', alpha=0.3)
        ax.axhline(y=0, color='gray', linestyle='--', linewidth=1, alpha=0.5)

    # Remove empty subplots
    for idx in range(n_vars, len(axes)):
        fig.delaxes(axes[idx])

    plt.suptitle(title, fontsize=16, fontweight='bold', y=0.995)
    plt.tight_layout()
    plt.savefig(filename, dpi=300, bbox_inches='tight')
    plt.close()
    print(f"  Saved: {filename}")


# Generate plots for each comparison
print("\nYounger vs older females...")
create_boxplot_grid(
    'Younger_vs_Older_Females',
    YOUNGER_FEMALES,
    OLDER_FEMALES,
    [f'{ct}_corr' for ct in CELL_TYPES] + COMPOSITE_VARS,
    'Younger Pre-Menopausal Females vs. Older Post-Menopausal Females\nT Cell Colocalization Patterns',
    'younger_vs_older_females_SAMPLE_LEVEL.png'
)
create_boxplot_grid(
    'Younger_vs_Older_Females',
    YOUNGER_FEMALES,
    OLDER_FEMALES,
    [f'{ct}_corr' for ct in CELL_TYPES] + COMPOSITE_VARS,
    'Younger Pre-Menopausal Females vs. Older Post-Menopausal Females\nT Cell Colocalization Patterns',
    'younger_vs_older_females_SAMPLE_LEVEL.pdf'
)

print("\nYounger vs all females...")
create_boxplot_grid(
    'Younger_vs_AllFemales',
    YOUNGER_FEMALES,
    OLDER_FEMALES + ['IF1-1'],  # Only female infant
    [f'{ct}_corr' for ct in CELL_TYPES] + COMPOSITE_VARS,
    'Younger Pre-Menopausal Females vs. All Other Females (including infant)\nT Cell Colocalization Patterns',
    'younger_vs_all_females_SAMPLE_LEVEL.png'
)
create_boxplot_grid(
    'Younger_vs_AllFemales',
    YOUNGER_FEMALES,
    OLDER_FEMALES + ['IF1-1'],  # Only female infant
    [f'{ct}_corr' for ct in CELL_TYPES] + COMPOSITE_VARS,
    'Younger Pre-Menopausal Females vs. All Other Females (including infant)\nT Cell Colocalization Patterns',
    'younger_vs_all_females_SAMPLE_LEVEL.pdf'
)

print("\nYounger vs all adults...")
create_boxplot_grid(
    'Younger_vs_AllAdults',
    YOUNGER_FEMALES,
    OLDER_FEMALES + ALL_MALES,
    [f'{ct}_corr' for ct in CELL_TYPES] + COMPOSITE_VARS,
    'Younger Pre-Menopausal Females vs. All Adults (male and female)\nT Cell Colocalization Patterns',
    'younger_vs_all_adults_SAMPLE_LEVEL.png'
)
create_boxplot_grid(
    'Younger_vs_AllAdults',
    YOUNGER_FEMALES,
    OLDER_FEMALES + ALL_MALES,
    [f'{ct}_corr' for ct in CELL_TYPES] + COMPOSITE_VARS,
    'Younger Pre-Menopausal Females vs. All Adults (male and female)\nT Cell Colocalization Patterns',
    'younger_vs_all_adults_SAMPLE_LEVEL.pdf'
)

print("\nYounger vs all patients...")
create_boxplot_grid(
    'Younger_vs_AllPatients',
    YOUNGER_FEMALES,
    OLDER_FEMALES + ALL_MALES + INFANT_SAMPLES,  # All infants (M+F)
    [f'{ct}_corr' for ct in CELL_TYPES] + COMPOSITE_VARS,
    'Younger Pre-Menopausal Females vs. All Patients (entire cohort)\nT Cell Colocalization Patterns',
    'younger_vs_all_patients_SAMPLE_LEVEL.png'
)
create_boxplot_grid(
    'Younger_vs_AllPatients',
    YOUNGER_FEMALES,
    OLDER_FEMALES + ALL_MALES + INFANT_SAMPLES,  # All infants (M+F)
    [f'{ct}_corr' for ct in CELL_TYPES] + COMPOSITE_VARS,
    'Younger Pre-Menopausal Females vs. All Patients (entire cohort)\nT Cell Colocalization Patterns',
    'younger_vs_all_patients_SAMPLE_LEVEL.pdf'
)

print("\nFocused plot for significant findings...")

# Filter for significant or near-significant findings
sig_results = results_sample[
    ((results_sample['P_mannwhitney'] < 0.05) |
     (results_sample['P_bonferroni'] < 0.05)) &
    (results_sample['Comparison'].isin(['Younger_vs_AllAdults', 'Younger_vs_AllPatients']))
].sort_values('P_bonferroni')

if len(sig_results) > 0:
    fig, axes = plt.subplots(2, len(sig_results)//2 + len(sig_results)%2, figsize=(6*len(sig_results)//2, 10))
    if len(sig_results) == 1:
        axes = [axes]
    else:
        axes = axes.flatten()

    for idx, (_, row) in enumerate(sig_results.iterrows()):
        ax = axes[idx]
        var = row['Variable']
        comp = row['Comparison']

        if comp == 'Younger_vs_AllAdults':
            group2_samples = OLDER_FEMALES + ALL_MALES
            title_suffix = 'All Adults'
        else:
            group2_samples = OLDER_FEMALES + ALL_MALES + INFANT_SAMPLES
            title_suffix = 'All Patients'

        # Prepare data
        data_list = []
        labels_list = []

        for sample in YOUNGER_FEMALES:
            val = sample_corr[sample_corr['Sample'] == sample][var].values[0]
            data_list.append(val)
            labels_list.append('Younger\nFemales')

        for sample in group2_samples:
            val = sample_corr[sample_corr['Sample'] == sample][var].values[0]
            data_list.append(val)
            labels_list.append(title_suffix)

        df_plot = pd.DataFrame({'Value': data_list, 'Group': labels_list})

        # Create boxplot with enhanced styling
        bp = ax.boxplot([df_plot[df_plot['Group'] == 'Younger\nFemales']['Value'],
                          df_plot[df_plot['Group'] == title_suffix]['Value']],
                         labels=['Younger\nFemales\n(n=4)', f'{title_suffix}\n(n={len(group2_samples)})'],
                         patch_artist=True,
                         widths=0.5,
                         medianprops=dict(color='red', linewidth=3),
                         boxprops=dict(facecolor='#3498db', alpha=0.6, linewidth=2),
                         whiskerprops=dict(linewidth=2),
                         capprops=dict(linewidth=2),
                         flierprops=dict(marker='D', markerfacecolor='red', markersize=8))

        # jitter points
        for i, group in enumerate(['Younger\nFemales', title_suffix]):
            y = df_plot[df_plot['Group'] == group]['Value']
            x = np.random.normal(i+1, 0.05, size=len(y))
            ax.plot(x, y, 'o', color='darkblue', alpha=0.8, markersize=12, markeredgewidth=1.5,
                   markeredgecolor='white')

        # Add significance annotation
        p_val = row['P_mannwhitney']
        p_bonf = row['P_bonferroni']
        hedges_g = row['Hedges_g']

        if p_bonf < 0.05:
            sig_text = f'***\np_bonf = {p_bonf:.4f}'
            color = 'red'
        elif p_val < 0.01:
            sig_text = f'**\np = {p_val:.4f}'
            color = 'orange'
        elif p_val < 0.05:
            sig_text = f'*\np = {p_val:.4f}'
            color = 'green'

        y_max = max(df_plot['Value']) * 1.1
        y_min = min(df_plot['Value']) * 0.9
        y_range = y_max - y_min
        y_line = y_max + y_range * 0.05

        ax.plot([1, 2], [y_line, y_line], 'k-', linewidth=2.5)
        ax.text(1.5, y_line + y_range * 0.03, sig_text, ha='center', va='bottom',
               fontsize=14, fontweight='bold', color=color)

        # Add effect size box
        effect_text = f"Hedges' g = {hedges_g:.2f}\n({row['Effect_size_interpretation']} effect)"
        ax.text(0.5, 0.05, effect_text, transform=ax.transAxes,
               fontsize=11, ha='center',
               bbox=dict(boxstyle='round', facecolor='yellow', alpha=0.7, edgecolor='black', linewidth=2))

        var_name = var.replace('_corr', '').replace('_composite', ' Composite').replace('_', ' ')
        ax.set_title(f'{var_name}\nvs. {title_suffix}', fontsize=14, fontweight='bold')
        ax.set_ylabel('T Cell Colocalization (Pearson r)', fontsize=12, fontweight='bold')
        ax.grid(axis='y', alpha=0.4, linestyle='--')
        ax.axhline(y=0, color='black', linestyle='-', linewidth=1.5, alpha=0.7)
        ax.tick_params(labelsize=11)

    plt.suptitle('SIGNIFICANT FINDINGS: Younger Pre-Menopausal Females Show Distinct T Cell Spatial Patterns',
                 fontsize=16, fontweight='bold', y=0.998)
    plt.tight_layout()
    plt.savefig('younger_females_SIGNIFICANT_FINDINGS.png', dpi=300, bbox_inches='tight')
    plt.savefig('younger_females_SIGNIFICANT_FINDINGS.pdf', bbox_inches='tight')
    plt.close()
    print("  Saved: younger_females_SIGNIFICANT_FINDINGS.png/pdf")

print("\nPCA visualization...")

pca_df = pd.read_csv('younger_females_PCA.csv')

fig, ax = plt.subplots(figsize=(10, 8))

colors = {'Younger_Female': '#e74c3c', 'Older_Female': '#3498db',
          'Male': '#2ecc71', 'Infant': '#f39c12'}
markers = {'Younger_Female': 'o', 'Older_Female': 's', 'Male': '^', 'Infant': 'D'}

for group in ['Younger_Female', 'Older_Female', 'Male', 'Infant']:
    subset = pca_df[pca_df['Group'] == group]
    if len(subset) > 0:
        ax.scatter(subset['PC1'], subset['PC2'], c=colors[group], marker=markers[group],
                  s=300, alpha=0.7, edgecolors='black', linewidths=2,
                  label=group.replace('_', ' '))

        # sample labels
        for _, row in subset.iterrows():
            ax.annotate(row['Sample'], (row['PC1'], row['PC2']),
                       xytext=(5, 5), textcoords='offset points',
                       fontsize=9, alpha=0.8)

ax.set_xlabel('PC1 (30.4% variance)', fontsize=14, fontweight='bold')
ax.set_ylabel('PC2 (22.9% variance)', fontsize=14, fontweight='bold')
ax.set_title('PCA: T Cell Colocalization Patterns Separate Younger Females', fontsize=16, fontweight='bold')
ax.legend(fontsize=12, loc='best', framealpha=0.9)
ax.grid(alpha=0.3)
ax.axhline(y=0, color='k', linestyle='--', linewidth=0.5)
ax.axvline(x=0, color='k', linestyle='--', linewidth=0.5)

plt.tight_layout()
plt.savefig('younger_females_PCA.png', dpi=300, bbox_inches='tight')
plt.savefig('younger_females_PCA.pdf', bbox_inches='tight')  # same as png just vector
plt.close()
print("  Saved: younger_females_PCA.png/pdf")

print("\nDone.")
