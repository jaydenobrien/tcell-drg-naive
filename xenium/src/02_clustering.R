library(Seurat)
BiocManager::install("glmGamPoi")
install.packages("fs") # for SaveSeuratRds on HPC

# base_dir <- file.path("xenium")

src_dir <- file.path("src")
data_dir <- file.path("data")
out_dir <- file.path("outs")

options(future.globals.maxSize = +Inf) # required for SCTransform and Crop
options(future.seed=TRUE) # to prevent stochasticity in FindClusters

xe <- LoadSeuratRds(file = file.path(out_dir, paste0("xenium_dev_cropped.rds"))) # from 01
xe[["Xenium"]] <- JoinLayers(xe[["Xenium"]])

# Transform, dimensionality reduction, and clustering
xe <- xe |> SCTransform(assay = "Xenium") |>
  RunPCA(npcs = 50, features = rownames(xe))

xe <- xe |> RunUMAP(dims = 1:30, uwot.init = "agspectral") |> 
  FindNeighbors(reduction = "pca", dims = 1:30) |>
  FindClusters(resolution = 0.3)

# save cropped Seurat object to file
SaveSeuratRds(xe, file = file.path(out_dir, paste0("xenium_dev_02_clustered.rds")))

# Session info
writeLines(capture.output(sessionInfo()), file.path(dir, paste0("sessionInfo_Tcell_Xenium_02_", Sys.Date(), ".txt")))