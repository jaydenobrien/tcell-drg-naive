"""
Generate supplementary orthology conservation table.
Reads clustersdf.xlsx (the output of cell_type_stats.R) and produces supplementary_orthology_conservation.csv
"""

import pandas as pd
import numpy as np


# Load gene-level orthology data (per-cluster, for per-cell-type stats)
df = pd.read_excel('clustersdf.xlsx', sheet_name='clustersdf')

# Cluster name cleanup -- R used dot notation in some places
df['cluster'] = df['cluster'].str.replace('.', ' ', regex=False)

#print(df['cluster'].unique())  # sanity check

# Load unique gene list for ALL GENES summary row (sn_matrixGenes-orthologs.xlsx has one row per gene)
# orthology_matches.xlsx has ph/nh/pn columns added by cell_type_stats.R
all_genes_df = pd.read_excel('orthology_matches.xlsx')

# Per-cluster conservation stats
results = []

clusters = list(df['cluster'].unique()) + ['ALL GENES']

for cluster in clusters:
    if cluster == 'ALL GENES':
        sub = all_genes_df.rename(columns={'enrGenes': 'gene'})
    else:
        sub = df[df['cluster'] == cluster]

    total = len(sub)

    # has pig ortholog = ph is not NA (found an entry in pig table, name may differ)
    has_pig = sub['ph'].notna().sum()
    # has nhp ortholog = nh is not NA
    has_nhp = sub['nh'].notna().sum()
    # has either
    has_either = (sub['ph'].notna() | sub['nh'].notna()).sum()
    # has both entries (pig AND nhp ortholog found, regardless of name match)
    has_both = (sub['ph'].notna() & sub['nh'].notna()).sum()
    # strictly conserved = same gene name in all three species
    strict = (sub['conserved'] == True).sum()
    # no match in either species
    no_match = (sub['ph'].isna() & sub['nh'].isna()).sum()

    results.append({
        'Cell Type': cluster,
        'Total Markers': total,
        'Has Pig Ortholog': has_pig,
        'Has NHP Ortholog': has_nhp,
        'Has Either': has_either,
        'Has Both': has_both,
        'Strict Conserved (all 3)': strict,
        'No Match Either': no_match,
        'Pct Pig': has_pig / total * 100,
        'Pct NHP': has_nhp / total * 100,
        'Pct Either': has_either / total * 100,
        'Pct Both': has_both / total * 100,
        'Pct Strict': strict / total * 100,
    })

results_df = pd.DataFrame(results)

# sort alphabetically, keep ALL GENES at bottom
data_rows = results_df[results_df['Cell Type'] != 'ALL GENES'].sort_values('Cell Type')
summary_row = results_df[results_df['Cell Type'] == 'ALL GENES']
results_df = pd.concat([data_rows, summary_row], ignore_index=True)

results_df.to_csv('supplementary_orthology_conservation.csv', index=False)
print("Saved supplementary_orthology_conservation.csv")
