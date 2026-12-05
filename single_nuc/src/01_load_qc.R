library(Seurat)
library(ggplot2)
library(RColorBrewer)
library(ggrepel)
library(data.table)
library(patchwork)
library(tidyverse)

# Directories
base_dir <- file.path("single_nuc")

data_dir <- file.path(base_dir, "data")
src_dir <- file.path(base_dir, "src")
out_dir <- file.path(base_dir, "outs")

# Load custom functions
source(file.path(src_dir, "utils.R"))

set.seed(42)

# Load Seurat object
sc.t <- LoadSeuratRds(file.path(data_dir, "t_clean.rds")) # unannotated
sc.t <- JoinLayers(sc.t)
#sc.t <- LoadSeuratRds(file.path(out_dir, "hrdg_tcell_annotated_20260924.rds")) # annotated

# Add extra metadata
meta_data <- read.csv(file.path(data_dir, "metadata.csv"))
sc.t$sample_id <- meta_data$sample_id
sc.t$donor_id <- meta_data$donor_id
sc.t$sex <- meta_data$sex
sc.t$age <- meta_data$age
sc.t$level <- meta_data$level
sc.t$paindrg <- meta_data$paindrg
sc.t$neuropathy <- meta_data$neuropathy
sc.t$dataset <- meta_data$dataset

# QC
# UMAP by cell phase
DimPlot(sc.t, reduction="umap", group.by = "Phase") + coord_fixed(ratio=1)
saveThePlot(path=file.path(out_dir, paste0("DimPlot_Phase")), w=6, h=6) 

# UMAP by sample
DimPlot(sc.t, reduction="umap", group.by = "sample") + coord_fixed(ratio=1)
saveThePlot(path=file.path(out_dir, paste0("DimPlot_Sample")), w=6, h=6) 

# count number of cells per donor
cell_counts <- as.data.frame(table(sc.t$donor_id))
colnames(cell_counts) <- c("donor_id", "total_cells")

ggplot(cell_counts, aes(x = donor_id, y = total_cells)) +
  geom_col(fill = "steelblue") +
  labs(x = "Donor", y = "Total cells", title = "Cells Per Donor") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

saveThePlot(path=file.path(out_dir, paste0("Cells_Per_Donor")), w=10, h=4) 

# composition by donor_id
cluster_comp <- data.frame(
  donor_id = sc.t$donor_id,
  cluster = sc.t$cleaned_clusters
)

ggplot(cluster_comp, aes(x = donor_id, fill = cluster)) +
  geom_bar(position = "fill") +
  labs(x = "Sample", y = "Fraction of cells", fill = "Cluster",
       title = "Cluster Composition by Donor") +
  scale_y_continuous(labels = scales::percent) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

saveThePlot(path=file.path(out_dir, paste0("Cluster_Comp_Per_Sample")), w=10, h=4)