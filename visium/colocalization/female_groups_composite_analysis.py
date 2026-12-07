"""
Repeat composite variable analysis for additional female group comparisons:
  - Older adult females (F2, F4, post-menopausal)
  - All adult females (F1-F4)
  - All females (adult + female infant IF1-1)
"""

import pandas as pd
import numpy as np
from scipy import stats
from scipy.stats import mannwhitneyu, ttest_ind
import warnings
warnings.filterwarnings('ignore')

# Define constants
CELL_TYPES = ['Neurons', 'NMSchwann', 'MSchwann', 'Fibroblasts', 'SGCs',
              'Bcells', 'Granulocytes', 'MastCells', 'NKcells', 'Macrophages',
              'Pericytes', 'Endothelial.Cells', 'SMCs']

IMMUNE_CELLS = ['Bcells', 'Granulocytes', 'MastCells', 'NKcells', 'Macrophages']
GLIAL_CELLS = ['NMSchwann', 'MSchwann', 'SGCs']
STROMAL_CELLS = ['Fibroblasts', 'Pericytes', 'Endothelial.Cells', 'SMCs']

# Sample definitions
YOUNGER_FEMALES = ['F1-1', 'F1-2', 'F3-1', 'F3-2']  # Ages 44, 34
OLDER_FEMALES = ['F2-1', 'F2-2', 'F4-1', 'F4-2']     # Ages 57, 53
ALL_ADULT_FEMALES = YOUNGER_FEMALES + OLDER_FEMALES
FEMALE_INFANT = ['IF1-1']  # Female, 2 months
MALE_INFANT = ['IM1-1']    # Male, 14 months
ALL_FEMALES = ALL_ADULT_FEMALES + FEMALE_INFANT
ALL_MALES = ['M1-1', 'M1-2', 'M2-1', 'M2-2', 'M3-1', 'M3-2', 'M4-1', 'M4-2']
ALL_ADULTS = ALL_ADULT_FEMALES + ALL_MALES
ALL_PATIENTS = ALL_ADULTS + FEMALE_INFANT + MALE_INFANT

# NOTE: this uses equal-weight pooled SD for Hedges' g (see younger_females_comprehensive_analysis.py for weighted version)
print("Composite variable analysis: additional female groups")

print("\nLoading data...")

sample_corr = pd.read_csv('sample_correlations_ALL_CELL_TYPES.csv')

# CORRECTION: IM1-1 is a 14-month-old male infant
sample_corr.loc[sample_corr['Sample'] == 'IM1-1', 'Age'] = 14.0 / 12.0
print(f"  Loaded {len(sample_corr)} samples")

print("\nCreating composite variables...")

# Immune cell composite
sample_corr['Immune_composite'] = sample_corr[[f'{ct}_corr' for ct in IMMUNE_CELLS]].mean(axis=1)
# Glial cell composite
sample_corr['Glial_composite'] = sample_corr[[f'{ct}_corr' for ct in GLIAL_CELLS]].mean(axis=1)

# Stromal cell composite
sample_corr['Stromal_composite'] = sample_corr[[f'{ct}_corr' for ct in STROMAL_CELLS]].mean(axis=1)

# pro-inflammatory (excl. granulocytes)
sample_corr['ProInflam_composite'] = sample_corr[[f'{ct}_corr' for ct in
                                                   ['Bcells', 'MastCells', 'NKcells', 'Macrophages']]].mean(axis=1)

# Neural/glial niche
sample_corr['NeuroGlial_composite'] = sample_corr[[f'{ct}_corr' for ct in
                                                     ['Neurons', 'NMSchwann', 'MSchwann', 'SGCs']]].mean(axis=1)

# Vascular niche
sample_corr['Vascular_composite'] = sample_corr[[f'{ct}_corr' for ct in
                                                   ['Pericytes', 'Endothelial.Cells', 'SMCs']]].mean(axis=1)

COMPOSITE_VARS = ['NeuroGlial_composite', 'Glial_composite', 'Immune_composite',
                  'ProInflam_composite', 'Stromal_composite', 'Vascular_composite']

print(f"  Created {len(COMPOSITE_VARS)} composite variables")

def analyze_group(group_name, group_samples, comparisons, sample_corr):
    """
    Analyze a focus group against multiple comparison groups.
    Returns DataFrame with all results.
    """
    results = []

    for comp_name, comp_samples in comparisons.items():
        for var in COMPOSITE_VARS:
            # Extract data
            g1_data = sample_corr[sample_corr['Sample'].isin(group_samples)][var].values
            g2_data = sample_corr[sample_corr['Sample'].isin(comp_samples)][var].values

            if len(g1_data) < 2 or len(g2_data) < 2:
                continue

            # Mann-Whitney U test
            stat_mw, p_mw = mannwhitneyu(g1_data, g2_data, alternative='two-sided')
            # t-test
            stat_t, p_t = ttest_ind(g1_data, g2_data)

            # Effect size: Cohen's d
            # FIXME: should use sample-size-weighted pooled SD (see younger_females_comprehensive_analysis.py)
            #pooled_std = np.sqrt(((n1-1)*np.var(g1_data, ddof=1) + (n2-1)*np.var(g2_data, ddof=1)) / (n1+n2-2))
            pooled_std = np.sqrt((np.var(g1_data, ddof=1) + np.var(g2_data, ddof=1)) / 2)
            cohens_d = (np.mean(g1_data) - np.mean(g2_data)) / pooled_std if pooled_std > 0 else 0

            # Hedges' g (bias-corrected)
            n1, n2 = len(g1_data), len(g2_data)
            correction_factor = 1 - (3 / (4 * (n1 + n2) - 9))
            hedges_g = cohens_d * correction_factor

            # permutation test (1000 iters)

            combined = np.concatenate([g1_data, g2_data])
            observed_diff = np.mean(g1_data) - np.mean(g2_data)
            perm_diffs = []
            np.random.seed(42)
            for _ in range(1000):
                perm = np.random.permutation(combined)
                perm_diffs.append(np.mean(perm[:n1]) - np.mean(perm[n1:]))
            p_perm = np.mean(np.abs(perm_diffs) >= np.abs(observed_diff))

            results.append({
                'Focus_Group': group_name,
                'Comparison': comp_name,
                'Variable': var,
                'N_focus': n1,
                'N_comparison': n2,
                'Mean_focus': np.mean(g1_data),
                'Mean_comparison': np.mean(g2_data),
                'Mean_difference': observed_diff,
                'Hedges_g': hedges_g,
                'P_mannwhitney': p_mw,
                'P_ttest': p_t,
                'P_permutation': p_perm,
                'Effect_size': 'Small' if abs(hedges_g) < 0.5 else ('Medium' if abs(hedges_g) < 0.8 else 'Large')
            })

    df = pd.DataFrame(results)

    # Multiple testing correction within each comparison
    for comp in df['Comparison'].unique():
        mask = df['Comparison'] == comp
        n_tests = mask.sum()
        df.loc[mask, 'P_bonferroni'] = (df.loc[mask, 'P_mannwhitney'] * n_tests).clip(upper=1.0)
        df.loc[mask, 'Sig_Bonferroni'] = df.loc[mask, 'P_bonferroni'] < 0.05

    return df

print(f"\nRunning analyses... ({len(COMPOSITE_VARS)} composite vars x 3 groups)")

all_results = []

# ----- GROUP 1: OLDER ADULT FEMALES -----
print("\n--- Analyzing: OLDER ADULT FEMALES (F2, F4) ---")
print(f"    Samples: {OLDER_FEMALES}")
print(f"    Ages: F2=57, F4=53 (post-menopausal)")

older_comparisons = {
    'vs_Younger_Females': YOUNGER_FEMALES,
    'vs_All_Males': ALL_MALES,
    'vs_All_Adults': [s for s in ALL_ADULTS if s not in OLDER_FEMALES],
    'vs_All_Patients': [s for s in ALL_PATIENTS if s not in OLDER_FEMALES],
}

df_older = analyze_group('Older_Adult_Females', OLDER_FEMALES, older_comparisons, sample_corr)
all_results.append(df_older)
print(f"    Completed {len(df_older)} tests")

# ----- GROUP 2: ALL ADULT FEMALES -----
print("\n--- Analyzing: ALL ADULT FEMALES (F1, F2, F3, F4) ---")
print(f"    Samples: {ALL_ADULT_FEMALES}")
print(f"    Ages: 34, 44, 53, 57")

adult_female_comparisons = {
    'vs_All_Males': ALL_MALES,
    'vs_All_Patients_excl_self': [s for s in ALL_PATIENTS if s not in ALL_ADULT_FEMALES],
}

df_adult_females = analyze_group('All_Adult_Females', ALL_ADULT_FEMALES, adult_female_comparisons, sample_corr)
all_results.append(df_adult_females)
print(f"    Completed {len(df_adult_females)} tests")

# ----- GROUP 3: ALL FEMALES -----
print("\n--- Analyzing: ALL FEMALES (F1, F2, F3, F4 + IF1-1) ---")
print(f"    Samples: {ALL_FEMALES}")
print(f"    Ages: 34, 44, 53, 57, 0.17 (2 months)")

all_female_comparisons = {
    'vs_All_Males_incl_infant': ALL_MALES + MALE_INFANT,
    'vs_All_Patients_excl_self': [s for s in ALL_PATIENTS if s not in ALL_FEMALES],
}

df_all_females = analyze_group('All_Females', ALL_FEMALES, all_female_comparisons, sample_corr)
all_results.append(df_all_females)
print(f"    Completed {len(df_all_females)} tests")

# Combine all results
combined_df = pd.concat(all_results, ignore_index=True)
combined_df.to_csv('female_groups_composite_analysis.csv', index=False)
print(f"\n  Total tests: {len(combined_df)}")
print(f"  Saved to: female_groups_composite_analysis.csv")

print("\nGenerating summary report...")
print("\nResults summary:")

for group in combined_df['Focus_Group'].unique():
    print(f"\n--- {group} ---")

    group_df = combined_df[combined_df['Focus_Group'] == group]

    for comp in group_df['Comparison'].unique():
        print(f"\n  --- {comp} ---")
        comp_df = group_df[group_df['Comparison'] == comp].sort_values('P_mannwhitney')

        # Get sample sizes
        n_focus = comp_df['N_focus'].iloc[0]
        n_comp = comp_df['N_comparison'].iloc[0]
        print(f"  Sample sizes: n={n_focus} vs n={n_comp}")

        print(f"\n  {'Variable':<25} {'Mean_focus':>10} {'Mean_comp':>10} {'Hedges_g':>10} {'p_MW':>10} {'p_bonf':>10} {'Effect':>8}")
        print(f"  {'-'*25} {'-'*10} {'-'*10} {'-'*10} {'-'*10} {'-'*10} {'-'*8}")

        for _, row in comp_df.iterrows():
            var_name = row['Variable'].replace('_composite', '')
            sig_marker = '***' if row['Sig_Bonferroni'] else ('*' if row['P_mannwhitney'] < 0.05 else '')
            print(f"  {var_name:<25} {row['Mean_focus']:>10.4f} {row['Mean_comparison']:>10.4f} {row['Hedges_g']:>10.2f} {row['P_mannwhitney']:>10.4f} {row['P_bonferroni']:>10.4f} {row['Effect_size']:>6}{sig_marker:>2}")

print("\nKey findings (Bonferroni significant, p < 0.05):")

sig_results = combined_df[combined_df['Sig_Bonferroni'] == True]
if len(sig_results) == 0:
    print("\n  NO Bonferroni-significant results found for any group.")
else:
    for _, row in sig_results.iterrows():
        print(f"\n  {row['Focus_Group']} {row['Comparison']}")
        print(f"    Variable: {row['Variable']}")
        print(f"    Hedges' g = {row['Hedges_g']:.2f}, p_bonf = {row['P_bonferroni']:.4f}")

print("\nUncorrected significant results (p < 0.05):")

uncorr_sig = combined_df[(combined_df['P_mannwhitney'] < 0.05) & (combined_df['Sig_Bonferroni'] == False)]
if len(uncorr_sig) == 0:
    print("\n  No additional uncorrected significant results.")
else:
    for group in uncorr_sig['Focus_Group'].unique():
        print(f"\n  {group}:")
        group_sig = uncorr_sig[uncorr_sig['Focus_Group'] == group]
        for _, row in group_sig.iterrows():
            print(f"    {row['Comparison']}: {row['Variable'].replace('_composite', '')} (g={row['Hedges_g']:.2f}, p={row['P_mannwhitney']:.4f})")

print("\nLarge effects (|g| >= 0.8):")

large_effects = combined_df[combined_df['Effect_size'] == 'Large'].sort_values('Hedges_g')
for group in large_effects['Focus_Group'].unique():
    print(f"\n  {group}:")
    group_large = large_effects[large_effects['Focus_Group'] == group]
    for _, row in group_large.iterrows():
        direction = "higher" if row['Hedges_g'] > 0 else "lower"
        print(f"    {row['Comparison']}: {row['Variable'].replace('_composite', '')} g={row['Hedges_g']:.2f} ({direction} in focus group)")

print("\nNeuroGlial composite: comparison to younger females")

print("\nRecall: Younger Females showed SIGNIFICANT (Bonferroni) NeuroGlial segregation:")
print("  - vs All Adults: g = -1.87, p_bonf = 0.042")
print("  - vs All Patients: g = -1.87, p_bonf = 0.025")

print("\n--- NeuroGlial Composite Results for Each Group ---\n")

for group in combined_df['Focus_Group'].unique():
    print(f"\n{group}:")
    ng_results = combined_df[(combined_df['Focus_Group'] == group) &
                              (combined_df['Variable'] == 'NeuroGlial_composite')]
    for _, row in ng_results.iterrows():
        sig = "SIGNIFICANT" if row['Sig_Bonferroni'] else ("trend" if row['P_mannwhitney'] < 0.05 else "n.s.")
        print(f"  {row['Comparison']}: g={row['Hedges_g']:.2f}, p={row['P_mannwhitney']:.4f}, p_bonf={row['P_bonferroni']:.4f} ({sig})")

print("\nDone.")
