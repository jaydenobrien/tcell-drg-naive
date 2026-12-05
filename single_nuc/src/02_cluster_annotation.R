# Load packages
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

# UMAPS
# UMAP by cluster
Idents(sc.t) <- "cleaned_clusters"
cell_ids <- levels(sc.t)
n <- length(cell_ids)
palette <- brewer.pal(min(max(n, 3), 8), "Dark2")
palette <- colorspace::lighten(palette, amount = 0.3)
palette <- rev(colorRampPalette(palette)(n))
cols <- setNames(palette, cell_ids)
Idents(sc.t) <- "cleaned_clusters"

DimPlot(sc.t, reduction="umap", group.by = "cleaned_clusters", cols=cols, label=T) + coord_fixed(ratio=1)
saveThePlot(path=file.path(out_dir, paste0("Dimplot")), w=6, h=6)

# Manual cluster annotations
Idents(sc.t) <- "cleaned_clusters"
new.cluster.ids <- c(
  "CD8.Cytotoxic",
  "Sparse",
  "CD8.Trm-like",
  "Naive/Tcm",
  "CD4 T-enriched",
  "Th17/MAIT-like",
  "NK-like",
  "gdT-like"
)
names(new.cluster.ids) <- levels(sc.t)
sc.t <- RenameIdents(sc.t, new.cluster.ids)
sc.t[["annotated"]] <- Idents(sc.t)

Idents(sc.t) <- "annotated"
cell_ids <- levels(sc.t)
n <- length(cell_ids)
palette <- brewer.pal(min(max(n, 3), 8), "Dark2")
palette <- colorspace::lighten(palette, amount = 0.3)
palette <- rev(colorRampPalette(palette)(n))
cols <- setNames(palette, cell_ids)
Idents(sc.t) <- "annotated"

DimPlot(sc.t, reduction="umap", group.by = "annotated", cols=cols, label=T) + coord_fixed(ratio=1)
saveThePlot(path=file.path(out_dir, paste0("Dimplot_annotated")), w=6, h=6)

# Find marker genes between specific clusters
# SETTINGS
find.marker.cluster <- c(7)
compare <- c(6)

find.marker.cluster_s <- paste(find.marker.cluster, collapse=",")
compare_s <- paste(compare, collapse=",")
markers_cluster <- FindMarkers(sc.t, ident.1 = find.marker.cluster, 
                               ident.2 = compare)
head(markers_cluster, n = 20)
write.csv(markers_cluster, file=file.path(out_dir, paste0("Cluster", 
                                                          find.marker.cluster_s, 
                                                          "_difffrom_",
                                                          compare_s,
                                                          ".csv")))

# Expression plots
Idents(sc.t) <- "annotated"
cell_ids <- levels(sc.t)
n <- length(cell_ids)
palette <- brewer.pal(min(max(n, 3), 8), "Dark2")
palette <- colorspace::lighten(palette, amount = 0.3)
palette <- rev(colorRampPalette(palette)(n))
cols <- setNames(palette, cell_ids)
Idents(sc.t) <- "annotated"

Idents(sc.t) <- factor(sc.t@active.ident, levels = rev(c(
  "Naive/Tcm", "CD4 T-enriched", "Th17/MAIT-like", "CD8.Cytotoxic", "CD8.Trm-like", "gdT-like", "NK-like", "Sparse"
)))

# Marker genes
marker_genes <- c(
  "CD2", "CD3E", "CD4", "CD8A", # Key markers
  "TRBC2", "TRDC", # TCR genes
  "CCR7", "SELL", # naive/Tcm/resting/recirculation
  "IL7R", 
  "GZMB", "GZMK", "NKG7", "GZMH", "CCL5", # cytotoxic
  "PDCD1", # checkpoint/coactivation/exhaustion/residence
  #"ITGA1", "CXCR6", # residence
  "RORC", "STAT3",  # Th17
  "CCR6", # MAIT
  "NCR1" # NK cell markers
)
VlnPlot(sc.t, features = marker_genes, stack = T, flip = T, fill.by = "ident", cols = cols,
        assay = "RNA") + NoLegend()
saveThePlot(path=file.path(out_dir, paste0("VlnPlot_MarkerGenes")), w=4.5, h=11)

DotPlot(sc.t, features = marker_genes, cluster.idents = F, cols = "RdBu") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
saveThePlot(path=file.path(out_dir, paste0("DotPlot_MarkerGenes")), w=8.5, h=4)


FeaturePlot(sc.t, reduction = "umap", features = marker_genes, pt.size = 0.1, ncol = 6)
saveThePlot(path=file.path(out_dir, paste0("FeaturePlot_MarkerGenes")), w=20, h=20)

# GENE EXPRESSION
# Interesting genes
all_marker_genes <- c(
  "CD2", "CD3E", "CD4", "CD8A", # Key markers
  "TRBC2", "TRDC", # TCR genes
  "SELL", "CCR7", "TCF7", "S1PR1", # naive/Tcm/resting/recirculation
  "IL4R", "TNFRSF25", # activation
  "TBX21", "CXCR3", # Th1
  "GATA3", "CCR3",  # Th2
  "STAT1", "STAT5B", # Activation transcription factors
  "GZMB", "GZMK", "NKG7", "GZMH", "CCL5", "KLRK1", "KLRC4", # cytotoxic
  "CXCR6", # residence
  "RORA", "RORC", "IL23R", "STAT3",  # Th17
  "CCR6", "SLC4A10", # MAIT
  "PDCD1", # checkpoint/coactivation/exhaustion
  "FOXP3", "IL2RA", "IL7R", "CTLA4", "TIGIT", # Treg
  "NCR1" # NK cell markers
)


expr_genes <- c(
  "LAG3", "PDCD1", "CTLA4", "TIGIT", "ENTPD1", "CD27", "CD28", # exhaustion/chronic stimulation
  "ICOS",
  "TBX21", # Th1
  "GATA3", # Th2
  "RORC", "IL23R", # Th17
  "FOXP3", "IL2RA", "IL7R", # Treg
  "GZMB", "GZMK", "GZMH", "PRF1", "GNLY", "NKG7",  "CCL5", "KLRK1", "KLRC4", # cytotoxic
  "STAT1", "STAT3", "STAT5B", # STATs
  "CCR1", "CCR2", "CCR3", "CCR4", "CCR5", "CCR6", "CCR7", "CCR8", "CCR9", "CCR10", # c-c chemokine receptors
  "CXCR1", "CXCR2", "CXCR3", "CXCR4", "CXCR5", "CXCR6", "CX3CR1" #"XCR1", # other receptors
  # activation
  # recent infiltration markers
)

DotPlot(sc.t, features = expr_genes, cluster.idents = F, cols="RdBu") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
saveThePlot(path=file.path(out_dir, paste0("DotPlot_ExprGenes")), w=14, h=4)

VlnPlot(sc.t, features = expr_genes, stack = T, flip = T, fill.by = "ident", cols = cols,
        assay = "RNA") + NoLegend()
saveThePlot(path=file.path(out_dir, paste0("VlnPlot_ExprGenes")), w=10, h=15)

# Residence
resi_genes <- c(
  "CD69", "ITGA1", "CXCR6", "ZNF683", "RUNX3", "PDCD1"
)

DotPlot(sc.t, features = resi_genes, cluster.idents = F, cols="RdBu") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
saveThePlot(path=file.path(out_dir, paste0("Resi_DotPlot_ExprGenes")), w=6, h=4)

VlnPlot(sc.t, features = resi_genes, stack = T, flip = T, fill.by = "ident", cols = cols,
        assay = "RNA") + NoLegend()
saveThePlot(path=file.path(out_dir, paste0("Resi_VlnPlot_ExprGenes")), w=10, h=15)


# Chemokine Receptors
ccr_genes <- c(
  "CCR1", "CCR2", "CCR3", "CCR4", "CCR5", "CCR6", "CCR7", "CCR8", "CCR9", "CCR10", # c-c chemokine receptors
  "CXCR1", "CXCR2", "CXCR3", "CXCR4", "CXCR5", "CX3CR1" #"XCR1"
)

DotPlot(sc.t, features = ccr_genes, cluster.idents = F, cols="RdBu") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
saveThePlot(path=file.path(out_dir, paste0("CCR_DotPlot_ExprGenes")), w=8, h=4)

# CLUSTER ABUNDANCE
clusNum <- data.table(table(Idents(sc.t)))
clusNum$V1 <- factor(clusNum$V1, levels = rev(c(
  "Naive/Tcm", "CD4 T-enriched", "Th17/MAIT-like", "CD8.Cytotoxic", "CD8.Trm-like", "gdT-like", "NK-like", "Sparse"
)))

Idents(sc.t) <- factor(sc.t@active.ident, levels = rev(c(
  "Naive/Tcm", "CD4 T-enriched", "Th17/MAIT-like", "CD8.Cytotoxic", "CD8.Trm-like", "gdT-like", "NK-like", "Sparse"
)))

# bar graph
prop <- ggplot(clusNum, aes(x = V1, y = N, fill = V1)) +
  geom_col(colour="black") +
  scale_fill_manual(values=cols) +
  coord_flip() +
  theme_classic() +
  theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        axis.title.y = element_blank(),
        legend.position = "none")

# combined prop and marker gene plot
mkr.plot <- DotPlot(sc.t, features = marker_genes, cluster.idents = F, cols = "RdBu") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "left")

mkr.plot + prop + plot_layout(widths = c(5,1))
saveThePlot(path = file.path(out_dir, paste0("Dotplot_with_Abundance")), w = 10, h = 4)

# QC by annotated cluster
Idents(sc.t) <- "annotated"
cell_ids <- levels(sc.t)
n <- length(cell_ids)
palette <- brewer.pal(min(max(n, 3), 8), "Dark2")
palette <- colorspace::lighten(palette, amount = 0.3)
palette <- rev(colorRampPalette(palette)(n))
cols <- setNames(palette, cell_ids)
Idents(sc.t) <- "annotated"

Idents(sc.t) <- factor(sc.t@active.ident, levels = c(
  "Naive/Tcm", "CD4 T-enriched", "Th17/MAIT-like", "CD8.Cytotoxic", "CD8.Trm-like", "gdT-like", "NK-like", "Sparse"
))
VlnPlot(sc.t, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), split.by="ident", ncol = 3)
saveThePlot(path=file.path(out_dir, paste0("QC_By_Cluster")), w=10, h=6)

# save counts matrix for import to CellTypist in Python
mtx <- sc.t[["RNA"]]$counts
write.csv(mtx, file.path(out_dir, "hdrg_tcell.csv"))

# Save data
SaveSeuratRds(sc.t, file=file.path(out_dir, "hdrg_t.rds"))