library(svglite)
library(tidyverse)
library(data.table) #data table methods
library(readxl) #read in excel files
library(openxlsx) #write excel files
library(dplyr)
library(Seurat)
library(viridis)
library(ggplot2)
library(colorspace)
library(rstatix)
library(patchwork)
library(ggtext)
library(loupeR)


#### 0 - INITIAL CLUSTERS ####

#Define Fxn
getSubs <- function( srat = merged.object,
                     sub_ident = 'Name',
                     cellType = 'Tcells',
                     clus.names = c('Tcells'),
                     cells_thresh = 20,
                     numPC = 60,
                     seurRes = 0.8 ) {
  
  #Subcluster dir
  setwd(outputDir)
  if(!dir.exists(cellType)){dir.create(cellType)}
  setwd(cellType)
  
  #Subset object
  Idents(srat) <- sub_ident
  cellPop <- subset( srat, idents = clus.names )
  
  #Increase limit; needed to prevent errors
  options(future.globals.maxSize= 5000000000)
  
  #Remove samples with only one cell (will cause errors)
  sampCounts <- data.frame(table(cellPop$sample)) #Get counts per sample
  write.xlsx(sampCounts, 'sampCounts.xlsx', rowNames = T) #keep record of cell counts per sample
  samps_remove <- as.character(sampCounts$Var1[ which(sampCounts$Freq == 1)])
  cells_remove <- cellPop@meta.data[cellPop$sample %in% samps_remove, ]
  write.xlsx(cells_remove, "singleton_samples_removed.xlsx", rowNames = TRUE)
  Idents(cellPop) <- 'sample'
  cellPop <- subset( cellPop, idents = samps_remove, invert = T)
  
  #identify samples that have enough cells to allow feature selection
  #low cell count samples will cause this errors:
  #https://github.com/satijalab/seurat/issues/8347
  #https://github.com/satijalab/seurat/issues/7622
  sampCounts <- sampCounts[ which(sampCounts$Freq >= cells_thresh) ,] #only keep samples w >=30 cells
  cellPop2 <- subset( cellPop, idents = sampCounts$Var1)
  
  #Feature selection (Norm already done, and samps should be split in layers)
  cellPop2 <- FindVariableFeatures(cellPop2, nfeatures = 3000)
  hvgs <- VariableFeatures( cellPop2 )
  hvgs <- setdiff(hvgs, blacklist)
  write.table(hvgs, 'hvgs.txt')
  
  #Continue workflow
  #Will continue to use Harmony. RPCA cannot complete for ~ >400K cells
  cat( c( 'Starting Integration with Harmony', 
          format(Sys.time(), "%H:%M:%S")))
  cellPop <- ScaleData(cellPop, features = hvgs)
  cellPop <- RunPCA(cellPop, features = hvgs, 
                    npcs = numPC, return.model = TRUE)
  cellPop <- IntegrateLayers(cellPop, method = HarmonyIntegration,  
                             orig.reduction = 'pca', new.reduction = 'harmony')
  cellPop <- FindNeighbors(cellPop, reduction = 'harmony', 
                           dims = 1:numPC)
  cellPop <- FindClusters(cellPop, cluster.name = 'subclusters', 
                          resolution = seurRes)
  cellPop <- RunUMAP(cellPop, reduction = 'harmony', 
                     dims = 1:numPC, reduction.name = cellType, return.model = TRUE)
  
  #Plots
  Idents(cellPop) <- "subclusters"
  umaps(cellPop, "subclusters", cellType )
  feat_plots(cellPop, "subclusters", cellType, "RNA", "data", markers.gen )
  qc_violinsRNA(cellPop, "subclusters")
  write.xlsx(data.table(table(Idents(cellPop))), "ClusterCounts.xlsx")
  
  #Umap w old clusters
  Idents(cellPop) <- 'celltype.full'
  umaps( cellPop, 'celltype.full', cellType)
  
  #Save object
  Idents(cellPop) <- "subclusters"
  saveRDS( cellPop@meta.data, paste0(cellType, '.meta.rds') )
  saveRDS( cellPop[[cellType]], paste0(cellType, '.umap.rds'))
  
  #reset dir
  setwd(outputDir)
  gc()
  
  return(cellPop)
}

#Use samples from MLC paper (all published samples)
#(mitotic lymphocytes not included in the Tcell obj because they also have Bcells)
Tcells <- getSubs( srat = hDRG, cellType = 'Tcells', clus.names = c('Tcells'),
                   cells_thresh = 20, numPC = 60, seurRes = 0.8 )
saveRDS(Tcells, 'Tcells.rds')
DimPlot( Tcells, group.by = 'subclusters', reduction = 'Tcells', label = T)
ggsave( 'tcells_initial_umap.png')

#Markers
Tcells <- JoinLayers(Tcells)
markers <- FindAllMarkers( Tcells, only.pos = T)
write.xlsx(markers, 'markers.xlsx')



#### 1 - CLEANED CLUSTERS ####

#Rm contam (2901 to 1444 cells)
Idents(Tcells) <- 'subclusters'
t_clean <- subset( Tcells, idents = c("0","1","2","3","7","9","11","12","14") )

#Rerun clus and UMAP
t_clean <- JoinLayers(t_clean)
t_clean <- FindNeighbors(t_clean, reduction = 'harmony', dims = 1:60)
t_clean <- FindClusters(t_clean, cluster.name = 'cleaned_clusters', 
                              resolution = 0.8)
t_clean <- RunUMAP(t_clean, reduction = 'harmony', dims = 1:60, 
                         return.model = T)
DimPlot( t_clean, group.by = 'cleaned_clusters', reduction = 'umap', label = T)
ggsave( 'cleaned_tcells_umap.png')

#Markers from cleaned obj
Idents(t_clean) <- 'cleaned_clusters'
markers <- FindAllMarkers( t_clean, only.pos = T)
write.xlsx( markers, 'cleaned_markers.xlsx' )

