"""
Sample-level analysis comparing pre-menopausal females (F1: age 44, F3: age 34)
against other populations. Primary inference at sample level (n=4 vs 4-16 depending
on comparison). Spot-level results are exploratory only (pseudo-replication).
"""

import pandas as pd
import numpy as np
from scipy import stats
from scipy.stats import mannwhitneyu, ttest_ind, f_oneway
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.ensemble import RandomForestClassifier
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
import warnings
warnings.filterwarnings('ignore')

# Set style
plt.style.use('seaborn-v0_8-darkgrid')
sns.set_palette("husl")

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
INFANT_SAMPLES = ['IF1-1', 'IM1-1']              # IF1-1: F 2mo, IM1-1: M 14mo (1.17 years)
ALL_MALES = ['M1-1', 'M1-2', 'M2-1', 'M2-2', 'M3-1', 'M3-2', 'M4-1', 'M4-2']  # Adult males only

# Patient definitions (for patient-level analysis)
YOUNGER_FEMALE_PATIENTS = ['F1', 'F3']
OLDER_FEMALE_PATIENTS = ['F2', 'F4']

print(f"Younger females (pre-menopausal): {YOUNGER_FEMALES} (F1=44, F3=34)")
print(f"Older females (post-menopausal): {OLDER_FEMALES} (F2=57, F4=53)")
print(f"Infants: IF1-1 (F, 2mo), IM1-1 (M, 14mo, corrected from unknown age)")

print("\nLoading data...")

# Load sample-level correlation data
sample_corr = pd.read_csv('sample_correlations_ALL_CELL_TYPES.csv')
#print(sample_corr[['Sample', 'Sex', 'Age']].to_string())  # verify sample metadata

# CORRECTION: IM1-1 is a 14-month-old male infant, not unknown age adult
sample_corr.loc[sample_corr['Sample'] == 'IM1-1', 'Age'] = 14.0 / 12.0  # 14 months = 1.17 years
print(f"  {len(sample_corr)} samples")
print(f"  Note: IM1-1 age corrected to 14 months")

# Load spot-level data
compiled = pd.read_excel('compiledResults.xlsx')
print(f"  Spot-level data: {len(compiled):,} spots")

# Filter human only
human_data = compiled[compiled['species'] == 'homo_sapiens'].copy()
print(f"  Human spots: {len(human_data):,}")

# Merge with metadata
human_data = human_data.merge(sample_corr[['Sample', 'Sex', 'Age']],
                               left_on='sample', right_on='Sample', how='left')

# Composite niche variables
print("\nCreating composite variables...")

# Immune cell composite (mean T cell colocalization with all immune cells)
sample_corr['Immune_composite'] = sample_corr[[f'{ct}_corr' for ct in IMMUNE_CELLS]].mean(axis=1)

# Glial cell composite
sample_corr['Glial_composite'] = sample_corr[[f'{ct}_corr' for ct in GLIAL_CELLS]].mean(axis=1)

# Stromal cell composite
sample_corr['Stromal_composite'] = sample_corr[[f'{ct}_corr' for ct in STROMAL_CELLS]].mean(axis=1)

# Pro-inflammatory immune composite (excluding granulocytes which show exclusion)
sample_corr['ProInflam_composite'] = sample_corr[[f'{ct}_corr' for ct in
                                                   ['Bcells', 'MastCells', 'NKcells', 'Macrophages']]].mean(axis=1)

# Neural/glial niche
sample_corr['NeuroGlial_composite'] = sample_corr[[f'{ct}_corr' for ct in
                                                     ['Neurons', 'NMSchwann', 'MSchwann', 'SGCs']]].mean(axis=1)

# Vascular niche
sample_corr['Vascular_composite'] = sample_corr[[f'{ct}_corr' for ct in
                                                   ['Pericytes', 'Endothelial.Cells', 'SMCs']]].mean(axis=1)

COMPOSITE_VARS = ['Immune_composite', 'Glial_composite', 'Stromal_composite',
                  'ProInflam_composite', 'NeuroGlial_composite', 'Vascular_composite']

print(f"  Created {len(COMPOSITE_VARS)} composite variables")

# Sample-level analysis (primary inference)
print("\nSample-level analysis...")

results_sample = []

# Define comparison groups
comparisons = {
    'Younger_vs_Older_Females': (YOUNGER_FEMALES, OLDER_FEMALES),
    'Younger_vs_AllFemales': (YOUNGER_FEMALES, OLDER_FEMALES + ['IF1-1']),  # Only female infant
    'Younger_vs_AllAdults': (YOUNGER_FEMALES, OLDER_FEMALES + ALL_MALES),
    'Younger_vs_AllPatients': (YOUNGER_FEMALES, OLDER_FEMALES + ALL_MALES + INFANT_SAMPLES)  # All infants included
}

# Analyze all cell types + composites
all_variables = [f'{ct}_corr' for ct in CELL_TYPES] + COMPOSITE_VARS

for comp_name, (group1, group2) in comparisons.items():
    for var in all_variables:
        # Extract data
        g1_data = sample_corr[sample_corr['Sample'].isin(group1)][var].values
        g2_data = sample_corr[sample_corr['Sample'].isin(group2)][var].values

        # Skip if insufficient data
        if len(g1_data) < 2 or len(g2_data) < 2:
            continue

        # Mann-Whitney U (non-parametric, robust to small n)
        stat_mw, p_mw = mannwhitneyu(g1_data, g2_data, alternative='two-sided')
        # t-test for comparison
        stat_t, p_t = ttest_ind(g1_data, g2_data)
        # TODO: spearman sensitivity check on raw correlations

        # Effect size: Cohen's d
        n1, n2 = len(g1_data), len(g2_data)
        pooled_std = np.sqrt(((n1 - 1) * np.var(g1_data, ddof=1) + (n2 - 1) * np.var(g2_data, ddof=1)) / (n1 + n2 - 2))
        cohens_d = (np.mean(g1_data) - np.mean(g2_data)) / pooled_std if pooled_std > 0 else 0

        # Hedges' g (corrected for small sample bias)
        correction_factor = 1 - (3 / (4 * (n1 + n2) - 9))
        hedges_g = cohens_d * correction_factor

        # Permutation test (1000 -- was 10000 but too slow for this loop)
        combined = np.concatenate([g1_data, g2_data])
        observed_diff = np.mean(g1_data) - np.mean(g2_data)
        perm_diffs = []
        np.random.seed(42)
        for _ in range(1000):
            perm = np.random.permutation(combined)
            perm_diffs.append(np.mean(perm[:n1]) - np.mean(perm[n1:]))
        p_perm = np.mean(np.abs(perm_diffs) >= np.abs(observed_diff))

        results_sample.append({
            'Comparison': comp_name,
            'Variable': var,
            'N_younger': n1,
            'N_comparison': n2,
            'Mean_younger': np.mean(g1_data),
            'Mean_comparison': np.mean(g2_data),
            'Median_younger': np.median(g1_data),
            'Median_comparison': np.median(g2_data),
            'SD_younger': np.std(g1_data, ddof=1),
            'SD_comparison': np.std(g2_data, ddof=1),
            'Mean_difference': observed_diff,
            'Cohens_d': cohens_d,
            'Hedges_g': hedges_g,
            'P_mannwhitney': p_mw,
            'P_ttest': p_t,
            'P_permutation': p_perm,
            'Effect_size_interpretation': 'Small' if abs(hedges_g) < 0.5 else ('Medium' if abs(hedges_g) < 0.8 else 'Large')
        })

df_sample = pd.DataFrame(results_sample)

# Multiple testing correction
for comp in comparisons.keys():
    comp_data = df_sample[df_sample['Comparison'] == comp].copy()

    # Bonferroni correction
    n_tests = len(comp_data)
    comp_data['P_bonferroni'] = comp_data['P_mannwhitney'] * n_tests
    comp_data['P_bonferroni'] = comp_data['P_bonferroni'].clip(upper=1.0)

    # BH FDR
    sorted_p = comp_data['P_mannwhitney'].sort_values()
    bh_critical = [(i+1)/n_tests * 0.05 for i in range(n_tests)]
    bh_reject = sorted_p.values <= bh_critical
    if any(bh_reject):
        bh_threshold = sorted_p.values[bh_reject][-1]
    else:
        bh_threshold = 0
    comp_data['Sig_BH'] = comp_data['P_mannwhitney'] <= bh_threshold
    comp_data['Sig_Bonferroni'] = comp_data['P_bonferroni'] < 0.05

    df_sample.loc[comp_data.index, 'P_bonferroni'] = comp_data['P_bonferroni']
    df_sample.loc[comp_data.index, 'Sig_BH'] = comp_data['Sig_BH']
    df_sample.loc[comp_data.index, 'Sig_Bonferroni'] = comp_data['Sig_Bonferroni']

# Save results
df_sample.to_csv('younger_females_SAMPLE_LEVEL_analysis.csv', index=False)
print(f"  Sample-level analysis complete: {len(df_sample)} tests")
print(f"  Saved to: younger_females_SAMPLE_LEVEL_analysis.csv")

# Patient-level (mean per donor, n=2 younger patients - limited power)
print("\nPatient-level analysis (n=2, limited power)...")

# Aggregate to patient level (mean of two sections per patient)
patient_data = sample_corr.copy()
patient_data['Patient'] = patient_data['Sample'].str.extract(r'^([FM]\d+)')[0]
patient_agg = patient_data.groupby('Patient')[all_variables].mean().reset_index()
# Add Sex and Age (taking first value since they're same within patient)
patient_agg = patient_agg.merge(patient_data.groupby('Patient')[['Sex', 'Age']].first(), on='Patient')

results_patient = []

comparisons_patient = {
    'Younger_vs_Older_Females': (YOUNGER_FEMALE_PATIENTS, OLDER_FEMALE_PATIENTS),
}

for comp_name, (group1, group2) in comparisons_patient.items():
    for var in all_variables:
        g1_data = patient_agg[patient_agg['Patient'].isin(group1)][var].values
        g2_data = patient_agg[patient_agg['Patient'].isin(group2)][var].values

        if len(g1_data) < 2 or len(g2_data) < 2:
            continue

        # Mann-Whitney U
        try:
            stat_mw, p_mw = mannwhitneyu(g1_data, g2_data, alternative='two-sided')
        except:
            stat_mw, p_mw = np.nan, np.nan

        # Effect size
        n1_p, n2_p = len(g1_data), len(g2_data)
        pooled_std = np.sqrt(((n1_p - 1) * np.var(g1_data, ddof=1) + (n2_p - 1) * np.var(g2_data, ddof=1)) / (n1_p + n2_p - 2))
        cohens_d = (np.mean(g1_data) - np.mean(g2_data)) / pooled_std if pooled_std > 0 else 0

        results_patient.append({
            'Comparison': comp_name,
            'Variable': var,
            'N_younger_patients': len(g1_data),
            'N_comparison_patients': len(g2_data),
            'Mean_younger': np.mean(g1_data),
            'Mean_comparison': np.mean(g2_data),
            'Mean_difference': np.mean(g1_data) - np.mean(g2_data),
            'Cohens_d': cohens_d,
            'P_mannwhitney': p_mw,
        })

df_patient = pd.DataFrame(results_patient)
df_patient.to_csv('younger_females_PATIENT_LEVEL_analysis.csv', index=False)
print(f"  Patient-level analysis complete: {len(df_patient)} tests")
print(f"  Saved to: younger_females_PATIENT_LEVEL_analysis.csv")

# Spot-level (exploratory only - not for inference, pseudo-replication)
print("\nSpot-level analysis (exploratory)...")

# Calculate T cell colocalization at spot level
results_spot = []

# Add group labels
human_data['Group'] = 'Other'
human_data.loc[human_data['sample'].isin(YOUNGER_FEMALES), 'Group'] = 'Younger_Female'
human_data.loc[human_data['sample'].isin(OLDER_FEMALES), 'Group'] = 'Older_Female'

for comp_name in ['Younger_vs_Older_Females', 'Younger_vs_AllAdults']:
    if comp_name == 'Younger_vs_Older_Females':
        subset = human_data[human_data['sample'].isin(YOUNGER_FEMALES + OLDER_FEMALES)].copy()
        g1_label = 'Younger_Female'
        g2_label = 'Older_Female'
    else:
        adult_samples = YOUNGER_FEMALES + OLDER_FEMALES + ALL_MALES
        subset = human_data[human_data['sample'].isin(adult_samples)].copy()
        subset['Group'] = 'Other'
        subset.loc[subset['sample'].isin(YOUNGER_FEMALES), 'Group'] = 'Younger_Female'
        g1_label = 'Younger_Female'
        g2_label = 'Other'

    for ct in CELL_TYPES:
        col = f'{ct}'

        g1_data = subset[subset['Group'] == g1_label][col].values
        g2_data = subset[subset['Group'] == g2_label][col].values

        if len(g1_data) < 10 or len(g2_data) < 10:
            continue

        # Correlation between T cells and target cell type
        tcell_col = 'Tcells'

        g1_corr, g1_p = stats.pearsonr(subset[subset['Group'] == g1_label][tcell_col],
                                        subset[subset['Group'] == g1_label][col])
        g2_corr, g2_p = stats.pearsonr(subset[subset['Group'] == g2_label][tcell_col],
                                        subset[subset['Group'] == g2_label][col])

        # Mann-Whitney on cell type abundances
        stat_mw, p_mw = mannwhitneyu(g1_data, g2_data, alternative='two-sided')

        results_spot.append({
            'Comparison': comp_name,
            'Cell_type': ct,
            'N_spots_younger': len(g1_data),
            'N_spots_comparison': len(g2_data),
            'Tcell_corr_younger': g1_corr,
            'Tcell_corr_comparison': g2_corr,
            'Corr_difference': g1_corr - g2_corr,
            'P_mw_abundance': p_mw,
        })

df_spot = pd.DataFrame(results_spot)
df_spot.to_csv('younger_females_SPOT_LEVEL_analysis.csv', index=False)
print(f"  Spot-level analysis complete: {len(df_spot)} tests")
print(f"  Saved to: younger_females_SPOT_LEVEL_analysis.csv")

# random forest -- can we classify younger females from colocalization patterns?
print("\nRandom forest classifier (LOO cross-validation)...")

# Prepare data for classification
X = sample_corr[[f'{ct}_corr' for ct in CELL_TYPES]].values
y = sample_corr['Sample'].isin(YOUNGER_FEMALES).astype(int).values  # 1 = younger female, 0 = other
sample_names = sample_corr['Sample'].values

# Exclude infants for fair comparison (both male and female infants)
exclude_samples = INFANT_SAMPLES
mask = ~sample_corr['Sample'].isin(exclude_samples)
X_filt = X[mask]
y_filt = y[mask]
samples_filt = sample_names[mask]

# Random Forest with cross-validation
from sklearn.model_selection import LeaveOneOut, cross_val_score

#rf = RandomForestClassifier(n_estimators=200, max_depth=5, random_state=42)
rf = RandomForestClassifier(n_estimators=100, max_depth=3, random_state=42)

# Leave-one-out cross-validation (appropriate for small n)
loo = LeaveOneOut()
predictions = []
true_labels = []
probabilities = []

for train_idx, test_idx in loo.split(X_filt):
    X_train, X_test = X_filt[train_idx], X_filt[test_idx]
    y_train, y_test = y_filt[train_idx], y_filt[test_idx]

    rf.fit(X_train, y_train)
    pred = rf.predict(X_test)
    prob = rf.predict_proba(X_test)[:, 1]

    predictions.append(pred[0])
    true_labels.append(y_test[0])
    probabilities.append(prob[0])

accuracy = np.mean(np.array(predictions) == np.array(true_labels))
print(f"  LOO Cross-validation accuracy: {accuracy:.3f}")

# Feature importance
rf.fit(X_filt, y_filt)
feature_importance = pd.DataFrame({
    'Cell_type': CELL_TYPES,
    'Importance': rf.feature_importances_
}).sort_values('Importance', ascending=False)

feature_importance.to_csv('younger_females_ML_feature_importance.csv', index=False)
print(f"  Top predictors: {', '.join(feature_importance.head(3)['Cell_type'].values)}")

# PCA on sample-level correlations
print("\nPCA...")

# PCA on sample-level correlations
scaler = StandardScaler()
X_scaled = scaler.fit_transform(sample_corr[[f'{ct}_corr' for ct in CELL_TYPES]])

#pca = PCA(n_components=3)
pca = PCA(n_components=2)
X_pca = pca.fit_transform(X_scaled)

pca_df = pd.DataFrame({
    'PC1': X_pca[:, 0],
    'PC2': X_pca[:, 1],
    'Sample': sample_corr['Sample'],
    'Group': sample_corr['Sample'].apply(lambda x: 'Younger_Female' if x in YOUNGER_FEMALES
                                         else ('Older_Female' if x in OLDER_FEMALES
                                         else ('Infant' if x in INFANT_SAMPLES else 'Male')))
})

pca_df.to_csv('younger_females_PCA.csv', index=False)
print(f"  PCA explained variance: PC1={pca.explained_variance_ratio_[0]:.3f}, PC2={pca.explained_variance_ratio_[1]:.3f}")

print("\nAnalysis complete.")
