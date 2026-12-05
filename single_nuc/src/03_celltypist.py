import scanpy as sc
import celltypist
import pandas as pd
from celltypist import models

# load Allen Immune Health model and run
#new_model = models.Model.load("data/ref_pbmc_clean_celltypist_model_flex-features_AIFI_L2_2024-04-19.pkl")
predictions = celltypist.annotate("outs/hdrg_tcell.csv", # query data set from Seurat GetAssayData
                                  #model="data/ref_pbmc_clean_celltypist_model_flex-features_AIFI_L2_2024-04-19.pkl",
                                  model = "data/ref_pbmc_clean_celltypist_model_flex-features_AIFI_L3_2024-04-19.pkl",
                                  transpose_input=True,
                                  majority_voting=True)
predictions.predicted_labels.to_csv("outs/hdrg_tcell_predictions_l3.csv", index=True)
#adata = predictions.to_adata()
#sc.pl.umap(adata, color = ['cell_type', 'predicted_labels', 'majority_voting'], legend_loc = 'on data')
#celltypist.dotplot(predictions, use_as_reference = 'cell_type', use_as_prediction = 'majority_voting')

# CD8
predictions = celltypist.annotate("outs/hdrg_cd8.csv", # query data set from Seurat GetAssayData
                                  #model="data/ref_pbmc_clean_celltypist_model_flex-features_AIFI_L2_2024-04-19.pkl",
                                  model = "data/ref_pbmc_clean_celltypist_model_flex-features_AIFI_L3_2024-04-19.pkl",
                                  transpose_input=True,
                                  majority_voting=True)
predictions.predicted_labels.to_csv("outs/hdrg_cd8_predictions_l3.csv", index=True)

# CD4
predictions = celltypist.annotate("data/hdrg_cd4.csv", # query data set from Seurat GetAssayData
                                  #model="data/ref_pbmc_clean_celltypist_model_flex-features_AIFI_L2_2024-04-19.pkl",
                                  model = "data/ref_pbmc_clean_celltypist_model_flex-features_AIFI_L3_2024-04-19.pkl",
                                  transpose_input=True,
                                  majority_voting=True)
predictions.predicted_labels.to_csv("outs/hdrg_cd4_predictions_l3.csv", index=True)