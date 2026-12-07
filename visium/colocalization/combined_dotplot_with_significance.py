"""
Dot plot summarizing T-cell colocalization across human sample groups.
Dot color = Pearson r; dot size = significance (larger = more significant).
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
import matplotlib.cm as cm
from scipy import stats
import warnings
warnings.filterwarnings('ignore')

print("Loading human data...")
human_df = pd.read_excel('human_age_sex_coloc.xlsx')
# switched from Spearman to Pearson to match analysis_all_cell_types.py

# Update IM1-1 age
human_df.loc[human_df['sample'] == 'IM1-1', 'Age_years'] = 14/12

all_cell_types = ['Neurons', 'NMSchwann', 'MSchwann', 'Fibroblasts', 'SGCs',
                  'Bcells', 'Granulocytes', 'MastCells', 'NKcells', 'Macrophages',
                  'Pericytes', 'Endothelial.Cells', 'SMCs']

# per-sample correlations
human_samples = human_df['sample'].unique()
human_sample_data = []
for sample in human_samples:
    sample_df = human_df[human_df['sample'] == sample]
    sex = sample_df['Sex_info'].iloc[0]
    age = sample_df['Age_years'].iloc[0]
    row = {'Sample': sample, 'Sex': sex, 'Age': age}
    for ct in all_cell_types:
        if ct in sample_df.columns:
            corr, _ = stats.pearsonr(sample_df['Tcells'], sample_df[ct])
            row[f'{ct}_corr'] = corr
    human_sample_data.append(row)
human_sample_df = pd.DataFrame(human_sample_data)

infant_samples = ['IF1-1', 'IM1-1']
human_adult_df = human_sample_df[~human_sample_df['Sample'].isin(infant_samples)]
human_infant_df = human_sample_df[human_sample_df['Sample'].isin(infant_samples)]
human_f_infant = human_sample_df[human_sample_df['Sample'] == 'IF1-1']
human_m_infant = human_sample_df[human_sample_df['Sample'] == 'IM1-1']
human_females = human_adult_df[human_adult_df['Sex'] == 'F']
human_males = human_adult_df[human_adult_df['Sex'] == 'M']

# Premenopausal (younger) females vs all other adults
younger_female_samples = ['F1-1', 'F1-2', 'F3-1', 'F3-2']
human_younger_f = human_adult_df[human_adult_df['Sample'].isin(younger_female_samples)]
human_other_adults = human_adult_df[~human_adult_df['Sample'].isin(younger_female_samples)]

print(f"Human adult females: n={len(human_females)}")
print(f"Human adult males: n={len(human_males)}")
print(f"Premenopausal females: n={len(human_younger_f)}")
print(f"All other adults: n={len(human_other_adults)}")
print(f"Human infants: n={len(human_infant_df)}")

print("\nLoading p-values...")

# Human sex comparison (for columns 5-6: adult F vs M)
human_sex_pvals = pd.read_csv('sex_comparison_ALL_CELL_TYPES.csv')
human_sex_pvals = human_sex_pvals.set_index('Cell_Type')['MW_P'].to_dict()
# infant vs adult
infant_adult_pvals = pd.read_csv('infant_vs_adult_ALL_CELL_TYPES.csv')
infant_adult_pvals = infant_adult_pvals.set_index('Cell_Type')['P_Value'].to_dict()

# premenopausal vs all other adults
younger_vs_adults_df = pd.read_csv('younger_females_SAMPLE_LEVEL_analysis.csv')
younger_vs_adults_df = younger_vs_adults_df[younger_vs_adults_df['Comparison'] == 'Younger_vs_AllAdults']
younger_adult_pvals = younger_vs_adults_df.set_index('Variable')['P_mannwhitney'].to_dict()

def get_sig_marker(p):
    # note: non-standard thresholds -- these are for visual sizing only, not inference
    if p < 0.05:
        return '***'
    elif p < 0.1:
        return '**'
    elif p < 0.2:
        return '*'
    else:
        return ''

print("\nBuilding data matrices...")

column_labels = ['Adult\nMean\n(n=16)', 'Female\nInfant\n(2mo)', 'Male\nInfant\n(14mo)',
                 'Female\n(n=8)', 'Male\n(n=8)', 'Pre-\nmenopausal\n(n=4)', 'Other\nAdults\n(n=12)']

data_matrix = []
pval_matrix = []
sig_matrix = []

for ct in all_cell_types:
    col = f'{ct}_corr'

    # Premenopausal and other adults
    premeno = human_younger_f[col].mean()
    other_adults = human_other_adults[col].mean()

    # Infants and adult mean
    f_infant = human_f_infant[col].values[0]
    m_infant = human_m_infant[col].values[0]
    adult_mean = human_adult_df[col].mean()

    # Adult F vs M
    f_human = human_females[col].mean()
    m_human = human_males[col].mean()

    data_matrix.append([adult_mean, f_infant, m_infant, f_human, m_human, premeno, other_adults])

    # P-values for each column
    younger_p = younger_adult_pvals.get(f'{ct}_corr', 1.0)
    infant_p = infant_adult_pvals.get(ct, 1.0)
    human_sex_p = human_sex_pvals.get(ct, 1.0)

    # Columns 0 -> no comparison; 1,2 -> infant vs adult; 3,4 -> human sex; 5,6 -> premenopausal vs other adults
    # TODO: col 0 could show self-comparison or just be dropped
    pval_matrix.append([1.0, infant_p, infant_p, human_sex_p, human_sex_p, younger_p, younger_p])

    # Significance markers
    younger_sig = get_sig_marker(younger_p)
    infant_sig = get_sig_marker(infant_p)
    human_sex_sig = get_sig_marker(human_sex_p)
    sig_matrix.append(['', infant_sig, infant_sig, human_sex_sig, human_sex_sig, younger_sig, younger_sig])

data_matrix = np.array(data_matrix)
pval_matrix = np.array(pval_matrix)

# Map p-values to dot sizes (smaller p = larger dot)
# p >= 0.2 → baseline; p < 0.2, 0.1, 0.05 → progressively larger
# Adult Mean column gets a fixed medium size (no comparison)

MIN_SIZE = 80
MAX_SIZE = 900

def pval_to_size(p, is_adult_mean=False):
    """Map p-value to dot size. Smaller p = larger dot."""
    if is_adult_mean:
        return 400  # Fixed medium size for Adult Mean (no comparison)
    # Use -log10(p) for sizing, capped
    neg_log_p = -np.log10(max(p, 1e-10))
    # Map range: -log10(0.2)=0.70 to -log10(0.001)=3.0 -> MIN_SIZE to MAX_SIZE
    # Below threshold (p>=0.2, -log10 < 0.70): MIN_SIZE
    if neg_log_p < 0.70:
        return MIN_SIZE
    size = MIN_SIZE + (MAX_SIZE - MIN_SIZE) * (neg_log_p - 0.70) / (3.0 - 0.70)
    return min(size, MAX_SIZE)

size_matrix = np.zeros_like(pval_matrix)
for i in range(len(all_cell_types)):
    for j in range(7):
        is_adult_mean = (j == 0)
        size_matrix[i, j] = pval_to_size(pval_matrix[i, j], is_adult_mean)

print("\nCreating dot plot...")

fig, ax = plt.subplots(figsize=(14, 10))

# Set up colormap normalization (same as original: RdBu_r centered at 0)
norm = TwoSlopeNorm(vmin=-0.15, vcenter=0, vmax=0.15)
cmap = plt.cm.RdBu_r

# light grid
for i in range(len(all_cell_types)):
    ax.axhline(y=i, color='#e0e0e0', linewidth=0.5, zorder=0)
for j in range(7):
    ax.axvline(x=j, color='#e0e0e0', linewidth=0.5, zorder=0)

# Plot dots
for i in range(len(all_cell_types)):
    for j in range(7):
        val = data_matrix[i, j]
        size = size_matrix[i, j]
        color = cmap(norm(val))

        ax.scatter(j, i, s=size, c=[color], edgecolors='black', linewidths=0.5, zorder=2)

        # Add Pearson r value as text annotation
        # Position text slightly below center of dot for large dots, or beside for small
        text_color = 'white' if abs(val) > 0.07 and size > 300 else 'black'
        fontweight = 'bold' if sig_matrix[i][j] else 'normal'

        if size >= 400:
            # Large enough dot: place text inside
            ax.text(j, i, f'{val:.3f}', ha='center', va='center',
                    color=text_color, fontsize=7.5, fontweight=fontweight, zorder=3)
        else:
            # Smaller dot: place text just above the dot
            ax.text(j, i + 0.35, f'{val:.3f}', ha='center', va='center',
                    color='black', fontsize=7, fontweight=fontweight, zorder=3)

# Set ticks
ax.set_xticks(range(7))
ax.set_xticklabels(column_labels, fontsize=10, ha='center')
ax.set_yticks(range(len(all_cell_types)))
ax.set_yticklabels(all_cell_types, fontsize=11)

# Set axis limits with padding
ax.set_xlim(-0.6, 6.6)
ax.set_ylim(len(all_cell_types) - 0.6, -0.6)

# Add vertical lines separating comparison groups
ax.axvline(x=0.5, color='black', linewidth=1.5, linestyle='--', zorder=4)
ax.axvline(x=2.5, color='black', linewidth=1.5, linestyle='--', zorder=4)
ax.axvline(x=4.5, color='black', linewidth=1.5, linestyle='--', zorder=4)

# Group labels
ax.text(0, -1.3, 'Adults', ha='center', va='bottom', fontsize=9, fontweight='bold')
ax.text(1.5, -1.3, 'Infants', ha='center', va='bottom', fontsize=9, fontweight='bold')
ax.text(3.5, -1.3, 'Female vs Male\n(Adults)', ha='center', va='bottom', fontsize=9, fontweight='bold')
ax.text(5.5, -1.3, 'Premenopausal\nvs Other Adults', ha='center', va='bottom', fontsize=9, fontweight='bold')

# Colorbar
sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
sm.set_array([])
cbar = plt.colorbar(sm, ax=ax, shrink=0.8, pad=0.02)
cbar.set_label('Pearson r (T cell correlation)', fontsize=11)

# Title
ax.set_title('T Cell Colocalization: Human DRG Comparisons\n(Per-sample Pearson r with significance markers)',
             fontsize=14, fontweight='bold', pad=40)

# Size legend for p-value thresholds
legend_sizes = [
    (pval_to_size(0.5), 'p > 0.2 (ns)'),
    (pval_to_size(0.15), 'p < 0.2 (*)'),
    (pval_to_size(0.08), 'p < 0.1 (**)'),
    (pval_to_size(0.02), 'p < 0.05 (***)'),
]

legend_elements = []
for size, label in legend_sizes:
    legend_elements.append(
        Line2D([0], [0], marker='o', color='w', label=label,
               markerfacecolor='grey', markeredgecolor='black',
               markersize=np.sqrt(size) * 0.6, markeredgewidth=0.5)
    )

# Add a separator entry for Adult Mean
legend_elements.append(
    Line2D([0], [0], marker='o', color='w', label='Adult Mean\n(no comparison)',
           markerfacecolor='grey', markeredgecolor='black',
           markersize=np.sqrt(400) * 0.6, markeredgewidth=0.5,
           linestyle='--')
)

size_legend = ax.legend(handles=legend_elements, title='Dot size (p-value)',
                        loc='lower left', bbox_to_anchor=(0.0, -0.22),
                        ncol=5, fontsize=9, title_fontsize=10,
                        frameon=True, fancybox=True, framealpha=0.9)

# Comparison context text
context_text = 'Adults: no comparison | Infant: vs adults | Female/Male: adult sex comparison | Premenopausal: vs all other adults'
ax.text(0.5, -0.16, context_text, transform=ax.transAxes, ha='center', va='top', fontsize=10,
        bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))

plt.tight_layout()
plt.savefig('combined_dotplot_significance.png', dpi=150, bbox_inches='tight')
plt.savefig('combined_dotplot_significance.pdf', bbox_inches='tight')
print("Saved: combined_dotplot_significance.png/pdf")
plt.close()

print("\nSignificance summary:")

print(f"\n{'Cell Type':<18} {'Premeno p':<14} {'Infant p':<14} {'Sex p':<14} {'Premeno':<10} {'Infant':<10} {'Sex':<10}")
print("-"*90)
for i, ct in enumerate(all_cell_types):
    y_p = younger_adult_pvals.get(f'{ct}_corr', 1.0)
    i_p = infant_adult_pvals.get(ct, 1.0)
    h_p = human_sex_pvals.get(ct, 1.0)
    y_sig = get_sig_marker(y_p) or 'ns'
    i_sig = get_sig_marker(i_p) or 'ns'
    h_sig = get_sig_marker(h_p) or 'ns'
    print(f"{ct:<18} {y_p:<14.4f} {i_p:<14.4f} {h_p:<14.4f} {y_sig:<10} {i_sig:<10} {h_sig:<10}")

print("\nDone!")
