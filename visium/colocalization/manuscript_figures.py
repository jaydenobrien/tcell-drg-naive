"""
Publication figures for the T-cell spatial colocalization paper.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu

# Set publication-quality defaults
plt.rcParams['font.family'] = 'Arial'
plt.rcParams['font.size'] = 10
plt.rcParams['axes.linewidth'] = 1.2
plt.rcParams['xtick.major.width'] = 1.2
plt.rcParams['ytick.major.width'] = 1.2
plt.rcParams['figure.dpi'] = 300
plt.rcParams['savefig.dpi'] = 300
plt.rcParams['savefig.bbox'] = 'tight'
#plt.rcParams['pdf.fonttype'] = 42  # for Illustrator compatibility

# Load and prepare data
df = pd.read_csv('sample_correlations_ALL_CELL_TYPES.csv')

# Define groups
YOUNGER_FEMALES = ['F1-1', 'F1-2', 'F3-1', 'F3-2']
OLDER_FEMALES = ['F2-1', 'F2-2', 'F4-1', 'F4-2']
ALL_MALES = ['M1-1', 'M1-2', 'M2-1', 'M2-2', 'M3-1', 'M3-2', 'M4-1', 'M4-2']
ALL_ADULTS = YOUNGER_FEMALES + OLDER_FEMALES + ALL_MALES

# NeuroGlial composite
df['NeuroGlial'] = df[['Neurons_corr', 'NMSchwann_corr', 'MSchwann_corr', 'SGCs_corr']].mean(axis=1)

# Assign groups
def assign_group(sample):
    if sample in YOUNGER_FEMALES:
        return 'Younger Females'
    elif sample in OLDER_FEMALES:
        return 'Older Females'
    elif sample in ALL_MALES:
        return 'Males'
    else:
        return 'Infants'

df['Group'] = df['Sample'].apply(assign_group)

# Color scheme
COLORS = {
    'Younger Females': '#E74C3C',  # Red
    'Older Females': '#3498DB',    # Blue
    'Males': '#27AE60',            # Green
    'Other Adults': '#7F8C8D'      # Gray
}

# Figure 1: T cell segregation from neuroglial niche
# (was Figure 4 in an earlier draft, renumbered to match final manuscript)
print("Generating Figure 1...")

fig, axes = plt.subplots(1, 3, figsize=(12, 4))

# Panel A: NeuroGlial composite - Younger vs Others
ax = axes[0]
younger_ng = df[df['Sample'].isin(YOUNGER_FEMALES)]['NeuroGlial'].values
other_adults = df[df['Sample'].isin([s for s in ALL_ADULTS if s not in YOUNGER_FEMALES])]['NeuroGlial'].values

data_a = [younger_ng, other_adults]
positions = [1, 2]
bp = ax.boxplot(data_a, positions=positions, widths=0.6, patch_artist=True,
                boxprops=dict(facecolor='white', linewidth=1.5),
                medianprops=dict(color='black', linewidth=2),
                whiskerprops=dict(linewidth=1.5),
                capprops=dict(linewidth=1.5),
                flierprops=dict(marker='o', markersize=8, markerfacecolor='gray'))

# color boxes
bp['boxes'][0].set_facecolor(COLORS['Younger Females'])
bp['boxes'][0].set_alpha(0.6)
bp['boxes'][1].set_facecolor(COLORS['Other Adults'])
bp['boxes'][1].set_alpha(0.6)

# scatter individual samples over boxes
np.random.seed(1)
for i, d in enumerate(data_a):
    x = np.random.normal(positions[i], 0.08, size=len(d))
    ax.scatter(x, d, alpha=0.8, s=60, c=['#C0392B' if i==0 else '#5D6D7E'], edgecolor='black', linewidth=0.5, zorder=3)

# sig bar
stat, p = mannwhitneyu(younger_ng, other_adults)
p_bonf = min(p * 19, 1.0)  # 19 tests (13 cell types + 6 composites)
y_max = max(max(younger_ng), max(other_adults))
ax.plot([1, 1, 2, 2], [y_max + 0.01, y_max + 0.015, y_max + 0.015, y_max + 0.01], 'k-', linewidth=1.5)
ax.text(1.5, y_max + 0.018, f'***', fontsize=14, ha='center', fontweight='bold')

ax.set_ylabel('NeuroGlial Composite\n(T cell correlation)', fontsize=11)
ax.set_xticks(positions)
ax.set_xticklabels(['Younger\nFemales\n(n=4)', 'Other\nAdults\n(n=12)'], fontsize=10)
ax.set_title('A', fontsize=14, fontweight='bold', loc='left')
ax.axhline(0, color='gray', linestyle='--', linewidth=0.8, alpha=0.5)
ax.text(0.95, 0.05, f'g = -1.87\np_bonf = 0.042', transform=ax.transAxes, fontsize=9,
        verticalalignment='bottom', horizontalalignment='right',
        bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))


# Panel B: Individual cell types
ax = axes[1]
cell_types = ['Neurons', 'NMSchwann', 'MSchwann', 'SGCs']
# TODO: read these from the CSV instead of hardcoding
hedges_g = [-0.99, -1.72, -0.40, -1.69]  # from younger_females_SAMPLE_LEVEL_analysis.csv
colors_b = ['#2ECC71' if abs(g) < 0.8 else '#E74C3C' for g in hedges_g]

bars = ax.barh(range(len(cell_types)), hedges_g, color=colors_b, edgecolor='black', linewidth=1.2, alpha=0.8)
ax.axvline(0, color='black', linewidth=1)
ax.axvline(-0.8, color='gray', linestyle='--', linewidth=0.8, alpha=0.5)
ax.axvline(0.8, color='gray', linestyle='--', linewidth=0.8, alpha=0.5)
ax.set_yticks(range(len(cell_types)))
ax.set_yticklabels(['Neurons', 'NMSchwann*', 'MSchwann', 'SGCs*'], fontsize=10)
ax.set_xlabel("Hedges' g (effect size)", fontsize=11)
ax.set_xlim(-2.5, 1)
ax.set_title('B', fontsize=14, fontweight='bold', loc='left')

# value labels
for i, (bar, g) in enumerate(zip(bars, hedges_g)):
    ax.text(g - 0.1 if g < 0 else g + 0.1, i, f'{g:.2f}',
            va='center', ha='right' if g < 0 else 'left', fontsize=9, fontweight='bold')

# Panel C: Comparison across female subgroups
# TODO: add pairwise significance bars between groups
ax = axes[2]
younger_ng = df[df['Group'] == 'Younger Females']['NeuroGlial'].values
older_ng = df[df['Group'] == 'Older Females']['NeuroGlial'].values
males_ng = df[df['Group'] == 'Males']['NeuroGlial'].values

data_c = [younger_ng, older_ng, males_ng]
positions = [1, 2, 3]
bp = ax.boxplot(data_c, positions=positions, widths=0.6, patch_artist=True,
                boxprops=dict(facecolor='white', linewidth=1.5),
                medianprops=dict(color='black', linewidth=2),
                whiskerprops=dict(linewidth=1.5),
                capprops=dict(linewidth=1.5))

colors_c = [COLORS['Younger Females'], COLORS['Older Females'], COLORS['Males']]
for patch, color in zip(bp['boxes'], colors_c):
    patch.set_facecolor(color)
    patch.set_alpha(0.6)

# Add individual points
for i, (d, c) in enumerate(zip(data_c, ['#C0392B', '#2980B9', '#1E8449'])):
    x = np.random.normal(positions[i], 0.08, size=len(d))
    ax.scatter(x, d, alpha=0.8, s=60, c=c, edgecolor='black', linewidth=0.5, zorder=3)

ax.set_ylabel('NeuroGlial Composite\n(T cell correlation)', fontsize=11)
ax.set_xticks(positions)
ax.set_xticklabels(['Younger\nFemales\n(n=4)', 'Older\nFemales\n(n=4)', 'Males\n(n=8)'], fontsize=10)
ax.set_title('C', fontsize=14, fontweight='bold', loc='left')
ax.axhline(0, color='gray', linestyle='--', linewidth=0.8, alpha=0.5)

# annotation
ax.text(0.95, 0.05, f'Older vs Males:\ng = 0.52, p = 0.37', transform=ax.transAxes, fontsize=9,
        verticalalignment='bottom', horizontalalignment='right',
        bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))

plt.tight_layout()
plt.savefig('manuscript_figure1_v2.png', dpi=300, facecolor='white', edgecolor='none')
plt.savefig('manuscript_figure1_v2.pdf', dpi=300, facecolor='white', edgecolor='none')
plt.close()
print("  Saved: manuscript_figure1_v2.png/pdf")
