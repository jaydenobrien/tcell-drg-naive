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

## Load Celltypist predictions
pred <- read.csv(file.path(out_dir, "hdrg_tcell_predictions_l3.csv"))
sc.t@meta.data$allen_l3 <- pred$majority_voting

Idents(sc.t) <- "allen_l3"
cell_ids <- levels(sc.t)
n <- length(cell_ids)
palette <- brewer.pal(min(max(n, 3), 8), "Dark2")
palette <- colorspace::lighten(palette, amount = 0.3)
palette <- rev(colorRampPalette(palette)(n))
cols <- setNames(palette, cell_ids)
Idents(sc.t) <- "allen_l3"

DimPlot(sc.t, reduction="umap", group.by = "allen_l3", cols=cols, label=T, repel=T) + coord_fixed(ratio=1)
saveThePlot(path=file.path(out_dir, paste0("DimPlot_AllenL3")), w=10, h=8) 

# violin plot
VlnPlot(sc.t, features = marker_genes, stack = T, flip = T, fill.by = "ident", cols = cols,
        assay = "RNA") + NoLegend()
saveThePlot(path=file.path(out_dir, paste0("VlnPlot_MarkerGenes_AllenL3")), w=8, h=10)

VlnPlot(sc.t, features = expr_genes, stack = T, flip = T, fill.by = "ident", cols = cols,
        assay = "RNA") + NoLegend()
saveThePlot(path=file.path(out_dir, paste0("VlnPlot_ExprGenes_AllenL3")), w=8, h=10)

# Dot plot
DotPlot(sc.t, features = marker_genes, cluster.idents = T) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
saveThePlot(path=file.path(out_dir, paste0("DotPlot_ExprGenes")), w=14, h=6)

# Predicted cell type proportions
clusNum <- data.table(table(Idents(sc.t)))

# donut plot
hsize <- 2
ggplot(clusNum, aes(x = hsize, y = N, fill = V1)) +
  geom_col(colour="black") +
  geom_text_repel(aes(label = paste0(V1, "\n", N, "\n", round(N/sum(N)*100,1), "%")),
                  max.overlaps = 20,
                  position = position_stack(vjust = 0.5)) +
  coord_polar(theta = "y") +
  xlim(c(0.2, hsize + 0.5)) + 
  scale_fill_manual(values=cols) +
  theme(panel.background = element_rect(fill = "white"),
        panel.grid = element_blank(),
        axis.title = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank())
saveThePlot(path = file.path(out_dir, paste0("Donut_AllenL3")), w = 8, h = 6)

# Save data
SaveSeuratRds(sc.t, file=file.path(out_dir, "hdrg_t.rds"))