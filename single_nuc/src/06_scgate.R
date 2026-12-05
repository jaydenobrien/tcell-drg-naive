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

# scGate 
# CD4 from the top
gate_model <- gating_model(name = "CD4 T", signature = c("CD4","CD8A-"))  # create gating model
#cd4.perf <- test_my_model(gate_model, target = "CD4T")  # test model against reference data sets

sc.gate <- scGate(data = sc.t, model = gate_model) # gate cells
DimPlot(sc.gate, reduction="umap", group.by = "is.pure")
saveThePlot(path=file.path(out_dir, paste0("CD4_Dimplot")), w=6, h=6)
sc.t.cd4 <- subset(sc.gate, subset = `is.pure` == "Pure")

# CD8 from the top
gate_model <- gating_model(name = "CD8 T", signature = c("CD8A","CD4-"))  # create gating model
#cd8.perf <- test_my_model(gate_model, target = "CD8T")  # test model against reference data sets

sc.gate <- scGate(data = sc.t, model = gate_model) # gate cells
DimPlot(sc.gate, reduction="umap", group.by = "is.pure")
saveThePlot(path=file.path(out_dir, paste0("CD8_Dimplot")), w=6, h=6)
sc.t.cd8 <- subset(sc.gate, subset = `is.pure` == "Pure")

# scGate CD4 characterisation
# Subcluster
cd4_genes <- c(
  "CD4", "CD8A", "TRBC2", # Key markers
  "SELL", "CCR7", "TCF7", # naive/Tcm/resting/recirculation
  "TBX21", "GATA3", "RORC", "FOXP3", "IL2RA", "IL7R", "CTLA4", "TIGIT", 
  "CD28",  "HAVCR2", "PRDM1",
  "STAT1", "STAT3", "STAT5B", 
  "TNFRSF25" # effector/activation
  # checkpoint/coactivation/exhaustion
)
sc.t.cd4 <- FindVariableFeatures(sc.t.cd4, selection.method = "vst", nfeatures = 2000)
sc.t.cd4 <- ScaleData(sc.t.cd4)
sc.t.cd4 <- RunPCA(sc.t.cd4, npcs=50)
ElbowPlot(sc.t.cd4)
sc.t.cd4 <- FindNeighbors(sc.t.cd4, dims = 1:20) #1:20
sc.t.cd4 <- RunUMAP(sc.t.cd4, dims = 1:20, reduction.name = "CD4") #1:20
sc.t.cd4 <- FindClusters(sc.t.cd4, resolution = 1.1, cluster.name = "subclusters.cd4")

Idents(sc.t.cd4) <- "subclusters.cd4"
new.cluster.ids <- c(
  "Naive/Tcm",
  "Sparse",
  "Tem/Th17-like",
  "Treg"
)
names(new.cluster.ids) <- levels(sc.t.cd4)
sc.t.cd4 <- RenameIdents(sc.t.cd4, new.cluster.ids)
sc.t.cd4[["annotated.cd4"]] <- Idents(sc.t.cd4)

Idents(sc.t.cd4) <- factor(sc.t.cd4@active.ident, levels = rev(c(
  "Naive/Tcm", "Tem/Th17-like", "Treg", "Sparse"
)))


Idents(sc.t.cd4) <- "annotated.cd4"
cell_ids <- levels(sc.t.cd4)
n <- length(cell_ids)
palette <- brewer.pal(min(max(n, 3), 8), "Dark2")
palette <- colorspace::lighten(palette, amount = 0.3)
palette <- rev(colorRampPalette(palette)(n))
cols <- setNames(palette, cell_ids)
Idents(sc.t.cd4) <- "annotated.cd4"


DimPlot(sc.t.cd4, reduction="CD4", group.by = "annotated.cd4", cols=cols, label=T) + coord_fixed(ratio=1)
saveThePlot(path=file.path(out_dir, paste0("CD4_Dimplot_Annotated")), w=6, h=6)

DotPlot(sc.t.cd4, features = cd4_genes) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
VlnPlot(sc.t.cd4, features = cd4_genes, stack = T, flip = T, fill.by = "ident", #cols = cols,
        assay = "RNA") + NoLegend()

# find markers
cd4.markers <- FindAllMarkers(sc.t.cd4, only.pos = T)
write.csv(cd4.markers, file.path(out_dir, "CD4_FindAllMarkers.csv"))
cd4.markers


# Marker genes
marker_genes <- c(
  "CCR7", "S1PR1", "SELL",  # naive/Tcm
  "CXCR3", # memory?
  "RORC", "STAT3", "CCR6", "CD40LG", # Th17
  "SLAMF7","LAG3", "CD69", "ITGA1", "CXCR6", # Tem-like/residence
  "FOXP3", "IL2RA", "IL7R", "CTLA4", "TIGIT", "ICOS", # Treg
  #other genes
  
  "TBX21", "STAT1",  # Th1
  "GATA3" # Th2  # Activation transcription factors
)
VlnPlot(sc.t.cd4, features = marker_genes, stack = T, flip = T, fill.by = "ident", cols = cols,
        assay = "RNA") + NoLegend()
saveThePlot(path=file.path(out_dir, paste0("CD4_VlnPlot_MarkerGenes")), w=10, h=18)

DotPlot(sc.t.cd4, features = marker_genes, cluster.idents = F, cols="RdBu") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
saveThePlot(path=file.path(out_dir, paste0("CD4_DotPlot_MarkerGenes")), w=8, h=3)

# Interesting genes
expr_genes <- c(
  "CD69", "ITGA1", "CXCR6", "ZNF683", "RUNX3", "PDCD1", # residence - cd4+cd8
  "TIGIT", "LAG3", #"ITGAE",   # residence - CD8 enriched
  "CCR1", "CCR2", "CCR3", "CCR4", "CCR5", "CCR6", "CCR7", "CCR8", "CCR9", "CCR10", # c-c chemokine receptors
  "CXCR1", "CXCR2", "CXCR3", "CXCR4", "CXCR5", "CX3CR1" #"XCR1", # other receptors
  # exhaustion markers
  # recent infiltration markers
)

DotPlot(sc.t.cd4, features = expr_genes, cluster.idents = T) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
saveThePlot(path=file.path(out_dir, paste0("CD4_DotPlot_ExprGenes")), w=14, h=6)

VlnPlot(sc.t.cd4, features = expr_genes, stack = T, flip = T, fill.by = "ident", cols = cols,
        assay = "RNA") + NoLegend()
saveThePlot(path=file.path(out_dir, paste0("CD4_VlnPlot_ExprGenes")), w=10, h=15)

# celltypist prep
mtx <- GetAssayData(sc.t.cd4, layer = "counts")
write.csv(mtx, file.path(out_dir, "hdrg_cd4.csv"))

# Load predictions
pred <- read.csv(file.path(out_dir, "hdrg_cd4_predictions_l3.csv"))
sc.t.cd4@meta.data$allen_l3 <- pred$majority_voting


Idents(sc.t.cd4) <- "allen_l3"
cell_ids <- levels(sc.t.cd4)
n <- length(cell_ids)
palette <- brewer.pal(min(max(n, 3), 8), "Dark2")
palette <- colorspace::lighten(palette, amount = 0.3)
palette <- rev(colorRampPalette(palette)(n))
cols <- setNames(palette, cell_ids)
Idents(sc.t.cd4) <- "allen_l3"

DimPlot(sc.t.cd4, reduction = "CD4", group.by = "allen_l3", cols=cols, label=T, repel=T) + coord_fixed(ratio=1)
saveThePlot(path=file.path(out_dir, paste0("CD4_DimPlot_AllenL3")), w=6, h=6) 

SaveSeuratRds(sc.t.cd4, file=file.path(out_dir, "hrdg_tcell_cd4.rds"))