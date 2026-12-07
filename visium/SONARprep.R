## Libraries ####
library(R.utils)
library(svglite)
library(tidyverse)
library(data.table)
library(readxl)
library(openxlsx)
library(dplyr)
library(glmGamPoi)
library(Seurat)
library(patchwork)
library(readr)

#STEP 0: Set working directory #####
#Set it to where you want output to be saved
setwd("drg_deconvolution/1_seq_files_input/singlecell_input")
getwd()

#STEP 1: Load Seurat Object #####
wholecell <- readRDS("wholecell.rds")

#STEP 2: Get Enriched genes per cluster #####
  
  #Get all markers
  DefaultAssay(wholecell) <- 'RNA'
  Idents(wholecell) <- 'clusLabsFinal' #set it to metadata slot with cluster info
  cluster.markers <- Seurat::FindAllMarkers(wholecell, only.pos = T, logfc.threshold = 1.0, 
                                            assay = 'RNA', slot = 'data')
  write.xlsx( cluster.markers, "markers_results.xlsx")
  
  #select top 250 genes per cell type
  #Some cell types may have more than 250 if they share markers w another cell type
  cellTypes <- unique(cluster.markers$cluster)
  cluster.markers2 <- data.frame(cluster.markers[1,])[-c(1),]
  for(cell in cellTypes){
    cellMark <- cluster.markers[which(cluster.markers$cluster == cell),]
    cellMark <- cellMark[1:250,]
    cluster.markers2 <- rbind( cluster.markers2, cellMark )
  }
  write.xlsx( cluster.markers2, "markers_results_FILT.xlsx")
  
  #Get vector of gene symbols, rm dups
  enrGenes <- cluster.markers2$gene
  which(duplicated(enrGenes)) #check
  enrGenes <- enrGenes[!duplicated(enrGenes)]
  which(duplicated(enrGenes)) #check

#STEP 3: Get the count matrix for just the sig matrix genes #####
  count_matrix <- wholecell[["RNA"]]$counts
  count_matrix <- data.frame(count_matrix[which(rownames(count_matrix) %in% enrGenes),])
  count_matrix <- rownames_to_column(count_matrix)
  write_tsv(count_matrix, "sn_matrix.tsv") # INPUT FILE #1
  write_tsv(data.frame(enrGenes), "sn_matrixGenes.tsv") #saving enriched genes in case its needed later
  write_tsv(cluster.markers, "sn_markers.tsv") 
  
#STEP 4: Get the cell type annotations per barcode #####
  Idents(wholecell) <- 'clusLabsFinal' #set it to metadata slot with cluster info
  cellstypelist <- data.frame(Idents(wholecell))
  cellstypelist <- rownames_to_column(cellstypelist)
  colnames(cellstypelist) <- c('cellname','celltype')
  cellstypelist$cellname <- sub("-", ".",cellstypelist$cellname)
  write_tsv(cellstypelist, "sn_labels.tsv", col_names = T) #INPUT FILE #2

#STEP 5: Get spatial matrix subsetted to sig genes #####
  #Make sure all the visium data is in one folder. This folder should have one subfolder which has the name of the sample
  #Inside each sample folder should be 2 contents: the file "filtered_feature_bc_matrix.h5" and the "spatial" folder 
  #which has a .csv file with tissue position info
  #Note: The main folder should have no files/folders other than the sample folders. The spatial folder should have 
  #no CSV files other than the tissue position file
  
  enrGenes <- read_tsv("sn_matrixGenes.tsv")
  enrGenes <- c(enrGenes$enrGenes)
  
  spatial_dir <- "1_seq_files_input/visium_input/" #must end in a "/"
  samples <- list.files(spatial_dir)

  for(sample in samples){
    
    print(paste0("sample is ", sample))
    sampPath <- paste0(spatial_dir, sample)
    print(paste0("sampPath is ", sampPath))
    
    matPath <- paste0(sampPath, "/filtered_feature_bc_matrix.h5")
    mat_values <- Read10X_h5(matPath)
    
    #matrix w/ sig genes
    mat_values <- mat_values[which(rownames(mat_values) %in% enrGenes),]
    mat_values2 <- data.frame(mat_values)
    mat_values2 <- rownames_to_column(mat_values2)
    write_tsv(mat_values2, paste0(sample,"_vis_matrix.tsv")) # INPUT FILE #3
    
    #Get Barcode Coords
    spatial_path <- sampPath
    csv_files <- list.files(path = spatial_path, pattern = "csv")#, full.names = TRUE)
    csv_path <- paste0(spatial_path, "/" ,csv_files)
    print(csv_path)
    vis_coords <- read.table(csv_path, sep = ",", header = T)
    vis_coords <- vis_coords[,-c(2,3,4)]
    vis_coords <- vis_coords[,c(1,3,2)]
    colnames(vis_coords) <- c("barcodes", "xcoord", "ycoord")
    vis_coords$barcodes <- sub("-", ".",vis_coords$barcodes)
    print(paste0("at end of spatial pipeline ", sample))
    write.table(vis_coords, paste0(sample,'_vis_coords.tsv'), sep="\t", row.names = F)  # INPUT FILE #4
    
}
  