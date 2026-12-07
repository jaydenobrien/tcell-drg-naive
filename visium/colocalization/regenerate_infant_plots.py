"""
Re-run infant vs adult analysis with both infants included:
  IF1-1: female, 2 months; IM1-1: male, 14 months (corrected from unknown)
Generates prediction interval figure and summary heatmap.
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
from scipy.stats import t as t_dist
import warnings
warnings.filterwarnings('ignore')

# Load data
df = pd.read_excel('human_age_sex_coloc.xlsx')

# Update IM1-1 age to 14 months = 1.1667 years
# IM1-1 was originally listed as adult (unknown age) -- corrected Jan 2025
df.loc[df['sample'] == 'IM1-1', 'Age_years'] = 14/12  # 1.1667 years

all_cell_types = ['Neurons', 'NMSchwann', 'MSchwann', 'Fibroblasts', 'SGCs',
                  'Bcells', 'Granulocytes', 'MastCells', 'NKcells', 'Macrophages',
                  'Pericytes', 'Endothelial.Cells', 'SMCs']

# Calculate per-sample correlations
samples = df['sample'].unique()
sample_data = []
for sample in samples:
    sample_df = df[df['sample'] == sample]
    sex = sample_df['Sex_info'].iloc[0]
    age = sample_df['Age_years'].iloc[0]
    row = {'Sample': sample, 'Sex': sex, 'Age': age}
    for ct in all_cell_types:
        if ct in sample_df.columns:
            corr, _ = stats.pearsonr(sample_df['Tcells'], sample_df[ct])
            row[f'{ct}_corr'] = corr
    sample_data.append(row)
sample_df_all = pd.DataFrame(sample_data)
#print(sample_df_all[['Sample', 'Age']].to_string())  # check ages look right

# Define infants and adults
infant_samples = ['IF1-1', 'IM1-1']
adult_df = sample_df_all[~sample_df_all['Sample'].isin(infant_samples)]
infant_df = sample_df_all[sample_df_all['Sample'].isin(infant_samples)]
f_infant_df = sample_df_all[sample_df_all['Sample'] == 'IF1-1']  # Female infant
m_infant_df = sample_df_all[sample_df_all['Sample'] == 'IM1-1']  # Male infant

# Adult sex groups
females = adult_df[adult_df['Sex'] == 'F']
males = adult_df[adult_df['Sex'] == 'M']
#print(f"F adult samples: {females['Sample'].tolist()}")

print(f"Adults: {len(adult_df)} samples")
print(f"  Female adults: {len(females)}")
print(f"  Male adults: {len(males)}")
print(f"Infants: {len(infant_df)} samples")
print(f"  Female infant (IF1-1): age = {f_infant_df['Age'].values[0]:.3f} years")
print(f"  Male infant (IM1-1): age = {m_infant_df['Age'].values[0]:.3f} years")

# infant vs adult PI test -- mean of both infants
print("\nInfant vs adult (n=2 vs n=16)...")

print("\n--- 95% Prediction Interval Test (Infant Mean vs Adults) ---")
print(f"{'Cell Type':<18} {'Infant Mean':>12} {'Adult Mean':>11} {'Adult SD':>9} {'Z':>7} {'P-value':>10} {'Result':>12}")
print("-" * 90)

infant_results = []
for ct in all_cell_types:
    col = f'{ct}_corr'

    # Mean of both infants
    infant_vals = infant_df[col].values
    infant_mean = np.mean(infant_vals)
    infant_sd = np.std(infant_vals, ddof=1) if len(infant_vals) > 1 else 0

    adult_vals = adult_df[col].values
    adult_mean = np.mean(adult_vals)
    adult_sd = np.std(adult_vals, ddof=1)

    # Z-score and p-value using mean of infants
    z_score = (infant_mean - adult_mean) / adult_sd if adult_sd > 0 else 0

    n = len(adult_vals)
    n_inf = len(infant_vals)

    # Two-sample t-test comparing infant mean to adult distribution
    # Using prediction interval approach
    t_stat = z_score * np.sqrt(n) / np.sqrt(n + 1)
    p_val = 2 * (1 - t_dist.cdf(abs(t_stat), n - 1))

    t_crit = t_dist.ppf(0.975, n - 1)
    pi_lower = adult_mean - t_crit * adult_sd * np.sqrt(1 + 1/n)
    pi_upper = adult_mean + t_crit * adult_sd * np.sqrt(1 + 1/n)

    within_pi = pi_lower <= infant_mean <= pi_upper
    result = "Within PI" if within_pi else "OUTSIDE PI"

    print(f"{ct:<18} {infant_mean:>12.4f} {adult_mean:>11.4f} {adult_sd:>9.4f} {z_score:>7.2f} {p_val:>10.4f} {result:>12}")

    infant_results.append({
        'Cell_Type': ct,
        'Infant_Mean': infant_mean,
        'Infant_SD': infant_sd,
        'Infant_F_Value': f_infant_df[col].values[0],
        'Infant_M_Value': m_infant_df[col].values[0],
        'Adult_Mean': adult_mean,
        'Adult_SD': adult_sd,
        'PI_Lower': pi_lower,
        'PI_Upper': pi_upper,
        'Z_Score': z_score,
        'P_Value': p_val,
        'Within_95PI': within_pi,
        'N_Infants': n_inf,
        'N_Adults': n
    })

infant_results_df = pd.DataFrame(infant_results)
infant_results_df = infant_results_df.sort_values('P_Value')
infant_results_df.to_csv('infant_vs_adult_ALL_CELL_TYPES.csv', index=False)

print("\nSaved: infant_vs_adult_ALL_CELL_TYPES.csv")

n_outside = sum(1 for r in infant_results if not r['Within_95PI'])
print(f"\nOutside 95% PI: {n_outside}/{len(infant_results)} cell types")

print("\nCreating infant vs adult figure...")

fig, axes = plt.subplots(1, 2, figsize=(14, 7))

# Panel A: Comparison bar chart
ax = axes[0]
infant_means = []
adult_means = []
adult_sds = []
within_pi = []

for ct in all_cell_types:
    row = infant_results_df[infant_results_df['Cell_Type'] == ct].iloc[0]
    infant_means.append(row['Infant_Mean'])
    adult_means.append(row['Adult_Mean'])
    adult_sds.append(row['Adult_SD'])
    within_pi.append(row['Within_95PI'])

x = np.arange(len(all_cell_types))
width = 0.35

# Adult bars with error bars
bars1 = ax.barh(x - width/2, adult_means, width, xerr=adult_sds, label='Adults (n=16, mean±SD)',
                color='#2196F3', alpha=0.7, capsize=3)

# Infant bars - color by whether within PI
infant_colors = ['#4CAF50' if w else '#F44336' for w in within_pi]
bars2 = ax.barh(x + width/2, infant_means, width, label='Infants (n=2, mean)',
                color=infant_colors, alpha=0.7)

ax.set_yticks(x)
ax.set_yticklabels(all_cell_types, fontsize=9)
ax.set_xlabel('Pearson r (T cell correlation)', fontsize=10)
ax.set_title('T Cell Colocalization: Infants vs Adults\n(Green=within 95% PI, Red=outside)', fontsize=11, fontweight='bold')
ax.axvline(0, color='gray', linestyle='-', alpha=0.5)
ax.legend(loc='lower right', fontsize=9)
ax.grid(True, alpha=0.3, axis='x')

# Panel B: P-value forest plot
ax2 = axes[1]
pvals_infant = [infant_results_df[infant_results_df['Cell_Type'] == ct].iloc[0]['P_Value'] for ct in all_cell_types]
log_p = [-np.log10(p) for p in pvals_infant]
colors_p = ['#F44336' if p < 0.05 else 'gray' for p in pvals_infant]

ax2.barh(x, log_p, color=colors_p, alpha=0.7)
ax2.axvline(-np.log10(0.05), color='red', linestyle='--', alpha=0.7, label='p=0.05')
ax2.axvline(-np.log10(0.05/13), color='darkred', linestyle=':', alpha=0.7, label=f'Bonferroni (p={0.05/13:.4f})')
ax2.set_yticks(x)
ax2.set_yticklabels(all_cell_types, fontsize=9)
ax2.set_xlabel('-log10(p-value)', fontsize=10)
ax2.set_title('Statistical Significance\n(95% Prediction Interval Test)', fontsize=11, fontweight='bold')
ax2.legend(loc='lower right', fontsize=8)
ax2.grid(True, alpha=0.3, axis='x')

# Add significance markers
for i, (p, ct) in enumerate(zip(pvals_infant, all_cell_types)):
    if p < 0.05:
        sig = '**' if p < 0.01 else '*'
        ax2.annotate(sig, (-np.log10(p) + 0.1, i), va='center', fontsize=12, fontweight='bold', color='red')

plt.suptitle('Infant vs Adult T Cell Colocalization - ALL Cell Types\n(n=2 infants vs n=16 adult samples)',
             fontsize=13, fontweight='bold', y=1.02)
plt.tight_layout()
plt.savefig('infant_vs_adult_pi_test_v3.png', dpi=150, bbox_inches='tight')
plt.savefig('infant_vs_adult_pi_test_v3.pdf', bbox_inches='tight')
print("Saved: infant_vs_adult_pi_test_v3.png/pdf")
plt.close()

# 5-column summary heatmap
print("\nCreating summary heatmap...")

fig, ax = plt.subplots(figsize=(12, 8))

# Create matrix: rows = cell types, cols = [Female, Male, Female Infant, Male Infant, Adult Mean]
data_matrix = []
for ct in all_cell_types:
    col = f'{ct}_corr'
    f_mean = females[col].mean()
    m_mean = males[col].mean()
    f_infant_val = f_infant_df[col].values[0]
    m_infant_val = m_infant_df[col].values[0]
    adult_mean = adult_df[col].mean()
    data_matrix.append([f_mean, m_mean, f_infant_val, m_infant_val, adult_mean])

data_matrix = np.array(data_matrix)

im = ax.imshow(data_matrix, cmap='RdBu_r', aspect='auto', vmin=-0.15, vmax=0.15)

ax.set_xticks([0, 1, 2, 3, 4])
ax.set_xticklabels(['Female\n(n=8)', 'Male\n(n=8)', 'Female Infant\n(2mo)', 'Male Infant\n(14mo)', 'Adult Mean\n(n=16)'], fontsize=10)
ax.set_yticks(range(len(all_cell_types)))
ax.set_yticklabels(all_cell_types, fontsize=10)

# Add text annotations
for i in range(len(all_cell_types)):
    for j in range(5):
        val = data_matrix[i, j]
        color = 'white' if abs(val) > 0.08 else 'black'
        ax.text(j, i, f'{val:.3f}', ha='center', va='center', color=color, fontsize=8)

# Add colorbar
cbar = plt.colorbar(im, ax=ax, shrink=0.8)
cbar.set_label('Pearson r (T cell correlation)', fontsize=10)

ax.set_title('T Cell Colocalization Summary - ALL Cell Types\n(Per-sample Pearson correlation)',
             fontsize=12, fontweight='bold')

plt.tight_layout()
plt.savefig('summary_heatmap_ALL_CELL_TYPES.png', dpi=150, bbox_inches='tight')
plt.savefig('summary_heatmap_ALL_CELL_TYPES.pdf', bbox_inches='tight')
print("Saved: summary_heatmap_ALL_CELL_TYPES.png/pdf")
plt.close()

# Print summary of infant values
print("\nInfant correlation values:")
print(f"\n{'Cell Type':<18} {'F Infant':>10} {'M Infant':>10} {'Mean':>10} {'Adult Mean':>11}")
print("-" * 65)
for ct in all_cell_types:
    col = f'{ct}_corr'
    f_val = f_infant_df[col].values[0]
    m_val = m_infant_df[col].values[0]
    mean_val = (f_val + m_val) / 2
    adult_val = adult_df[col].mean()
    print(f"{ct:<18} {f_val:>10.4f} {m_val:>10.4f} {mean_val:>10.4f} {adult_val:>11.4f}")

print("\nDone!")
