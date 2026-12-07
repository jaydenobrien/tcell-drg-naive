# T cell spatial colocalization analysis (Figure 6)

## Data files

The two data files are not yet included in this repository. Place them in this folder before running the scripts.

- `human_age_sex_coloc.xlsx`: human Visium spot-level data (16 adult and 2 infant samples; ~42,000 spots)
- `compiledResults.xlsx`: multi-species spot-level data (66 samples, 5 species; ~120,000 spots)

## Scripts

Run in order from this folder. Later scripts read files written by earlier ones.

1. `analysis_all_cell_types.py`: per-sample Pearson correlations for all 13 cell types; sex and infant vs. adult comparisons.
   Outputs: `sample_correlations_ALL_CELL_TYPES.csv`, `sex_comparison_ALL_CELL_TYPES.csv`, `infant_vs_adult_ALL_CELL_TYPES.csv`
2. `regenerate_infant_plots.py`: infant vs. adult analysis with both infants (female, 2 months; male, 14 months) and the prediction interval figure.
   Outputs: `infant_vs_adult_ALL_CELL_TYPES.csv` (updated), `infant_vs_adult_pi_test_v3.pdf`
3. `younger_females_comprehensive_analysis.py`: sample-level comparisons for pre-menopausal females vs. all other adults, with machine learning validation and PCA. Bonferroni correction over 19 variables (13 cell types and 6 composites; adjusted alpha = 0.0026). Hedges' g uses the sample-size-weighted pooled SD.
   Outputs: `younger_females_SAMPLE_LEVEL_analysis.csv`, `younger_females_PCA.csv`, `younger_females_ML_feature_importance.csv`
4. `female_groups_composite_analysis.py`: composite niche variables for additional female group comparisons.
   Outputs: `female_groups_composite_analysis.csv`
5. `combined_dotplot_with_significance.py`: dot plot summary (Figure 6B).
   Outputs: `combined_dotplot_significance.pdf`
6. `younger_females_visualizations.py`: PCA and other plots for the younger female analysis.
   Outputs: `younger_females_PCA.pdf`
7. `manuscript_figures.py`: NeuroGlial composite and individual neuroglial cell type figure (Figure 6D).
   Outputs: `manuscript_figure1_v2.pdf`

## Environment

Python 3.12

    pip install pandas==2.3.3 numpy==2.4.0 scipy==1.16.3 scikit-learn==1.8.0 matplotlib==3.10.8 seaborn==0.13.2 openpyxl==3.1.5
