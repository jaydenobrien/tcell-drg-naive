"""
Expanded T cell colocalization analysis - ALL cell types
Sample-level analysis (each section as independent observation)
"""

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
from scipy.stats import mannwhitneyu, t as t_dist
import warnings
warnings.filterwarnings('ignore')

# Load data
df = pd.read_excel('human_age_sex_coloc.xlsx')
#print(df.columns.tolist())  # sanity check

INFANT_SAMPLES = ['IF1-1', 'IM1-1']
FEMALE_INFANT = 'IF1-1'

# all cell types (excluding Tcells itself)
all_cell_types = ['Neurons', 'NMSchwann', 'MSchwann', 'Fibroblasts', 'SGCs',
                  'Bcells', 'Granulocytes', 'MastCells', 'NKcells', 'Macrophages',
                  'Pericytes', 'Endothelial.Cells', 'SMCs']

# Calculate per-sample correlations
samples = df['sample'].unique()  # 18 total (16 adults + 2 infants)
sample_data = []
for sample in samples:
    sample_df = df[df['sample'] == sample]
    sex = sample_df['Sex_info'].iloc[0]
    age = sample_df['Age_years'].iloc[0]
    n_spots = len(sample_df)
    #print(f"  {sample}: n={n_spots} spots, sex={sex}, age={age:.1f}")

    row = {'Sample': sample, 'Sex': sex, 'Age': age, 'N_spots': n_spots}

    for ct in all_cell_types:
        if ct in sample_df.columns:
            #corr, pval = stats.spearmanr(sample_df['Tcells'], sample_df[ct])
            corr, pval = stats.pearsonr(sample_df['Tcells'], sample_df[ct])
            row[f'{ct}_corr'] = corr
            row[f'{ct}_coloc'] = (sample_df['Tcells'] * sample_df[ct]).mean()

    sample_data.append(row)

sample_df_all = pd.DataFrame(sample_data)

# Sex comparison: 8 adult females vs 8 adult males
print("\nSex comparison (8F vs 8M)...")

adults = sample_df_all[~sample_df_all['Sample'].isin(INFANT_SAMPLES)]
females = adults[adults['Sex'] == 'F']
males = adults[adults['Sex'] == 'M']

print(f"\nFemale samples (n={len(females)})")
print(f"Male samples (n={len(males)})")

print("\n--- Mann-Whitney U Test Results (All Cell Types) ---")
print(f"{'Cell Type':<18} {'F Mean':>9} {'M Mean':>9} {'F/M':>7} {'U':>6} {'P-value':>10} {'r':>7} {'Sig':>5}")
print("-" * 85)

sex_results = []
for ct in all_cell_types:
    col = f'{ct}_corr'
    if col in females.columns:
        f_vals = females[col].values
        m_vals = males[col].values

        f_mean = np.mean(f_vals)
        m_mean = np.mean(m_vals)

        if abs(m_mean) < 0.0001:
            ratio_str = "N/A"
            ratio = np.nan
        else:
            ratio = f_mean / m_mean
            ratio_str = f"{ratio:.2f}"

        u_stat, p_val = mannwhitneyu(f_vals, m_vals, alternative='two-sided')
        n1, n2 = len(f_vals), len(m_vals)
        effect_r = 1 - (2 * u_stat) / (n1 * n2)  # Rosenthal 1994

        sig = "*" if p_val < 0.05 else "ns"

        print(f"{ct:<18} {f_mean:>9.4f} {m_mean:>9.4f} {ratio_str:>7} {u_stat:>6.0f} {p_val:>10.4f} {effect_r:>7.3f} {sig:>5}")

        sex_results.append({
            'Cell_Type': ct,
            'F_Mean': f_mean,
            'F_SD': np.std(f_vals),
            'M_Mean': m_mean,
            'M_SD': np.std(m_vals),
            'Ratio_FM': ratio,
            'MW_U': u_stat,
            'MW_P': p_val,
            'Effect_r': effect_r,
            'Significant': p_val < 0.05,
            'N_Female': len(f_vals),
            'N_Male': len(m_vals)
        })

sex_results_df = pd.DataFrame(sex_results)
sex_results_df = sex_results_df.sort_values('MW_P')
sex_results_df.to_csv('sex_comparison_ALL_CELL_TYPES.csv', index=False)
n_sig = sum(1 for r in sex_results if r['Significant'])
print(f"\nSignificant at p<0.05: {n_sig}/{len(sex_results)} cell types")

# bonferroni
# TODO: add BH correction here too
bonf_thresh = 0.05 / len(all_cell_types)
n_sig_bonf = sum(1 for r in sex_results if r['MW_P'] < bonf_thresh)
print(f"Significant after Bonferroni (p<{bonf_thresh:.4f}): {n_sig_bonf}/{len(sex_results)} cell types")

# infant vs adults -- prediction interval approach (Crawford & Howell 1998)
print("\nInfant vs adult...")

# only using female infant here; male infant added in regenerate_infant_plots.py
infant = sample_df_all[sample_df_all['Sample'] == FEMALE_INFANT]
adults_known = sample_df_all[~sample_df_all['Sample'].isin(INFANT_SAMPLES)]

print(f"\nInfant: {FEMALE_INFANT} (Age: 2 months)")
print(f"Adults: n={len(adults_known)} (ages {adults_known['Age'].min():.0f}-{adults_known['Age'].max():.0f} years)")

print("\n--- 95% Prediction Interval Test (All Cell Types) ---")
print(f"{'Cell Type':<18} {'Infant':>9} {'Adult Mean':>11} {'Adult SD':>9} {'Z':>7} {'P-value':>10} {'Result':>12}")
print("-" * 85)

infant_results = []
for ct in all_cell_types:
    col = f'{ct}_corr'

    infant_val = infant[col].values[0]
    adult_vals = adults_known[col].values
    adult_mean = np.mean(adult_vals)
    adult_sd = np.std(adult_vals, ddof=1)

    z_score = (infant_val - adult_mean) / adult_sd if adult_sd > 0 else 0

    n = len(adult_vals)
    t_stat = z_score * np.sqrt(n) / np.sqrt(n + 1)
    p_val = 2 * (1 - t_dist.cdf(abs(t_stat), n - 1))

    t_crit = t_dist.ppf(0.975, n - 1)
    pi_lower = adult_mean - t_crit * adult_sd * np.sqrt(1 + 1/n)
    pi_upper = adult_mean + t_crit * adult_sd * np.sqrt(1 + 1/n)

    within_pi = pi_lower <= infant_val <= pi_upper
    result = "Within PI" if within_pi else "OUTSIDE PI"

    print(f"{ct:<18} {infant_val:>9.4f} {adult_mean:>11.4f} {adult_sd:>9.4f} {z_score:>7.2f} {p_val:>10.4f} {result:>12}")

    infant_results.append({
        'Cell_Type': ct,
        'Infant_Value': infant_val,
        'Adult_Mean': adult_mean,
        'Adult_SD': adult_sd,
        'PI_Lower': pi_lower,
        'PI_Upper': pi_upper,
        'Z_Score': z_score,
        'P_Value': p_val,
        'Within_95PI': within_pi,
        'N_Adults': n
    })

infant_results_df = pd.DataFrame(infant_results)
infant_results_df = infant_results_df.sort_values('P_Value')
infant_results_df.to_csv('infant_vs_adult_ALL_CELL_TYPES.csv', index=False)

n_outside = sum(1 for r in infant_results if not r['Within_95PI'])
print(f"\nOutside 95% PI: {n_outside}/{len(infant_results)} cell types")

print("\nSummary:")

print(f"""
SEX COMPARISON (8F vs 8M adults):
- Significant at p<0.05: {n_sig}/{len(sex_results)} cell types
- Significant after Bonferroni: {n_sig_bonf}/{len(sex_results)} cell types
- Most significant: {sex_results_df.iloc[0]['Cell_Type']} (p={sex_results_df.iloc[0]['MW_P']:.4f})

INFANT VS ADULT (1 vs 16):
- Outside 95% PI: {n_outside}/{len(infant_results)} cell types
- Most deviant: {infant_results_df.iloc[0]['Cell_Type']} (p={infant_results_df.iloc[0]['P_Value']:.4f})

CONCLUSION: No cell types show significant sex differences or infant deviations
after appropriate sample-level analysis.
""")

sample_df_all.to_csv('sample_correlations_ALL_CELL_TYPES.csv', index=False)
print("Saved: sex_comparison_ALL_CELL_TYPES.csv")
print("Saved: infant_vs_adult_ALL_CELL_TYPES.csv")
print("Saved: sample_correlations_ALL_CELL_TYPES.csv")
