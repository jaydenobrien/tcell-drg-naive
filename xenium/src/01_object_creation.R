# load packages
cran_packages <- c("arrow", "scales", 
                   "tidyverse", "devtools", "ggplot2", "Seurat",
                   "SeuratObject", "future")
invisible(lapply(cran_packages, library, character.only = TRUE))

bioc_packages <- c("glmGamPoi")
 for (package in bioc_packages) {
   if(!require(package, character)) BiocManager::install(package)
   library(package, character.only = T)
}
if(!require("spacexr", character)) pak::pak("dmcable/spacexr")

# Set up directories
base_dir <- file.path("xenium")
data_dir <- file.path(base_dir, "data")
src_dir <- file.path(base_dir, "src")
out_dir <- file.path(base_dir, "outs")

# Load custom functions
source("utils.R")

# load in sample metadata
meta.data <- read.csv(file = file.path(data_dir, "metadata.csv"))

# load Seurat object list from directory
obj.list <- list()
for(unique.id in meta.data$unique_id) {
  obj <- LoadXenium(file.path(data_dir, meta.data$file_id_orig[meta.data$unique_id==unique.id]), 
                    fov = as.character(unique.id), 
                    segmentations = NULL)
  
  # pre-filter QC
  VlnPlot(obj, features = c("nFeature_Xenium", "nCount_Xenium"), ncol = 2, pt.size = 0)
  saveThePlot(path=file.path(out_dir, paste("1_violin_prefilter", unique.id, sep="_")), w = 8, h = 4)
  
  # filter cells
  obj <- subset(obj, subset = nCount_Xenium >= 10)  # remove cells with fewer than 10 counts
  
  # post-filter QC
  VlnPlot(obj, features = c("nFeature_Xenium", "nCount_Xenium"), ncol = 2, pt.size = 0)
  saveThePlot(path=file.path(out_dir, paste("2_violin_postfilter", unique.id, sep="_")), w = 8, h = 4)
  
  # add metadata
  obj$sample <- meta.data$utd_id[meta.data$unique_id==unique.id]
  obj$section <- unique.id
  obj$age <- meta.data$Age..years.[meta.data$unique_id==unique.id]
  obj$sex <- meta.data$Sex[meta.data$unique_id==unique.id]
  obj$level <- meta.data$Level[meta.data$unique_id==unique.id]
  
  obj.list <- append(obj.list, obj)
}
obj <- merge(x = obj.list[[1]], 
             y = obj.list[-1],
             merge.data=T)
rm(obj.list)

# save loaded Seurat object to file
SaveSeuratRds(obj, file = file.path(out_dir, paste0("xenium_dev.rds")))


# CROP UTD-DN0530, 516, 490, 432, 150
# UTD.DN0530
fov <- "UTD.DN0530"
cropped_coords <- Crop(obj[[fov]], x = c(1000, 6000), y = c(4200, 11500), coords = "plot")
obj[[fov]] <-  cropped_coords

# UTD.DN0516
fov <- "UTD.DN0516"
cropped_coords <- Crop(obj[[fov]], x = c(0, 7000), y = c(0, 4200), coords = "plot")
obj[[fov]] <-  cropped_coords

# UTD.DN0490
fov <- "UTD.DN0490"
cropped_coords <- Crop(obj[[fov]], x = c(0, 7000), y = c(7000, 11000), coords = "plot")
obj[[fov]] <-  cropped_coords

# UTD.DN0432
fov <- "UTD.DN0432"
cropped_coords <- Crop(obj[[fov]], x = c(7000, 15000), y = c(8000, 12000), coords = "plot")
obj[[fov]] <-  cropped_coords

# UTD.DN0150
fov <- "UTD.DN0150"
cropped_coords <- Crop(obj[[fov]], x = c(500, 5500), y = c(0, 7000), coords = "plot")
obj[[fov]] <-  cropped_coords

# Inspecting and testing cropping
# fov <- "UTD.DN0150"
# ImageDimPlot(obj, fov = fov,   # Inspect
#              dark.background = T, size = 0.7, axes = T) + coord_fixed()
# cropped_coords <- Crop(obj[[fov]], x = c(500, 5500), y = c(0, 7000), coords = "plot")
# obj[["test"]] <-  cropped_coords
# ImageDimPlot(obj, fov = "test", # Inspect
#              dark.background = T, size = 0.7, axes = T) + coord_fixed()
# 
# obj[["test"]] <- NULL # clean up

# save cropped Seurat object to file
SaveSeuratRds(obj, file = file.path(out_dir, paste0("xenium_dev_cropped.rds")))

# Session info
writeLines(capture.output(sessionInfo()), file.path(out_dir, paste0("sessionInfo_tcellxenium01_", Sys.Date(), ".txt")))