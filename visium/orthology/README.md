# T cell marker gene orthology analysis

## Data files

- `sn_matrixGenes.tsv`: marker genes from snRNA-seq clustering (enriched genes per cluster; 2,693 unique genes across 14 cell types)
- `markers_results_FILT.xlsx`: filtered cell type marker results (cluster, gene and differential expression columns)
- `final_orthologous_genes_pig_seurat_human_hcgn.csv`: human to pig ortholog table (13,924 pairs; Ensembl BioMart)
- `ortho_gene_names_human_nhp.csv`: human to non-human primate (NHP) ortholog table (17,672 pairs; Ensembl BioMart)

## Scripts

Run in order, with this folder as the working directory.

1. `jayden_Tcell_marker_orthology_check_by_cell_type.R`: joins the marker genes with the pig and NHP ortholog tables and flags genes whose symbol is identical across human, pig and NHP.
   Output: `sn_matrixGenes-orthologs.xlsx`
2. `cell_type_stats.R`: per-cluster conservation flags (human-pig, human-NHP, pig-NHP).
   Outputs: `orthology_matches.xlsx`, `clustersdf.xlsx`
3. `create_supplementary_orthology.py`: per-cell-type conservation counts and percentages.
   Output: `supplementary_orthology_conservation.csv`

    Rscript jayden_Tcell_marker_orthology_check_by_cell_type.R
    Rscript cell_type_stats.R
    python create_supplementary_orthology.py

## Environment

Tested with R 4.3.3 (dplyr 1.2.0, writexl 2.0.1, readxl 1.6.0, openxlsx 4.2.9) and Python 3.12 (pandas 2.3.3, numpy 2.4.0, openpyxl 3.1.5).
