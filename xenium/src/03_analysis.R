library(Seurat)
library(scales)
if(!require("presto", character)) pak::pak('immunogenomics/presto') # makes FindMarkers much faster


# Directories
base_dir <- file.path("xenium")
src_dir <- file.path(base_dir, "src")
data_dir <- file.path(base_dir, "data")
out_dir <- file.path(base_dir, "outs")

# Load custom functions
source(file.path(src_dir, "utils.R"))

# Load data
xe <- LoadSeuratRds(file = file.path(out_dir, paste0("xenium_dev_02_clustered.rds")))

# Number of cells per cluster and per sample
write.csv(table(xe$seurat_clusters), file=file.path(out_dir, "n_per_cluster.csv"))
write.csv(table(xe$sample, xe$seurat_clusters), file=file.path(out_dir, "n_per_cluster_per_sample.csv"))

# Dimplots
DimPlot(xe, reduction = "umap", group.by = "seurat_clusters", split.by = "sample", raster = T, label = T, ncol = 4) #+ coord_fixed(ratio = 1)
saveThePlot(path = file.path(out_dir, paste0("umap_by_sample", Sys.Date())), w = 12, h = 8) + coord_fixed()
DimPlot(xe, reduction = "umap", group.by = "seurat_clusters", split.by = "group", raster = T, label = T, ncol = 4)
saveThePlot(path = file.path(out_dir, paste0("umap_by_group", Sys.Date())), w = 12, h = 8)
DimPlot(xe, reduction = "umap", group.by = "seurat_clusters", raster = T, label = T) + coord_fixed(ratio = 1)
saveThePlot(path = file.path(out_dir, paste0("umap_", Sys.Date())), w = 5, h = 4)

# Find markers
markers <- FindAllMarkers(xe, only.pos = TRUE)
marker.genes <- markers |>
  group_by(cluster) |>
  dplyr::filter(avg_log2FC > 1 & p_val == 0)
write.csv(marker.genes, file=file.path(out_dir, "marker_genes.csv"))

# Marker genes for clusters
genes <- c(
  "SOX10", # Glia
  "NRXN1", "SCN7A",  # Schwann, nonmyelinating
  "FABP7", "HEPACAM", "KCNJ10", # SGC
  "PDGFRA", "MMP2", "PI16", "CCN1", "THBS1", "FBLN1",  # Fibroblasts
  "CSF1R", "CD68", "CD14", # Mph
  "MPZ", "MBP", # Schwann, myelinating
  "CD34", "VWF", # Endothelial cells
  "NEFH", "PRPH", "SCN10A", "SCN11A", "TRPV1", "HTR3A", "P2RX3", "MRGPRE", "VSNL1", # Neuron
  "CX3CR1", # MLC
  "CACNA1H",
  "STAT1",
  "CD2", "CD3D", "CD3E", "CD3G", # T cell
  "AQP7", "GPAM", "PLIN1" # Adipocytes
)
DefaultAssay(xe) <- "SCT"

DotPlot(xe, features = genes) + 
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1))
saveThePlot(path = file.path(out_dir, paste0("dotplot_", Sys.Date())), 
            w = 12, h = 7)

cluster <- 15 # T cells are cluster 15

# Niche analysis
tcell_prop <- list()
for(fov in names(xe@images)) {
  assay_name <- paste("niche", fov, sep="_") # save each niche analysis to a new assay named by fov, otherwise it overwrites
  xe <- BuildNicheAssay(object = xe, 
                        fov = fov, 
                        assay = assay_name, 
                        group.by = "seurat_clusters",
                        niches.k = 4, neighbors.k = 30)
  
  DefaultAssay(xe) <- assay_name
  
  ImageDimPlot(xe, fov=fov, group.by = "niches", size = 1.2, dark.background = F) + 
    scale_fill_manual(values = c("#442288", 
                                 "#6CA2EA", 
                                 "#B5D33D", 
                                 #"#FED23F", 
                                 "#EB7D5B"))
  saveThePlot(path = file.path(out_dir, paste0("niches_", 
                                               fov, "_", Sys.Date())), 
              w = 9.5, h = 10.5)
  
  # numbers of cells per cluster per niche AND per sample
  xe_sub <- subset(xe, subset = section == gsub("UTD.", "UTD-", fov))
  
  niche_n <- table(xe_sub$seurat_clusters, xe_sub$niches) |> prop.table(margin=2) |>
    apply(1, function(x) x*100) |> t() |> as.data.frame() |> rownames_to_column(var="cluster") |>
    pivot_longer(cols=xe$niches |> unique() |> na.omit() |> as.character(), names_to = "niche", values_to = "prop") |>
    mutate(niche = factor(niche, levels=c("1", "2", "4", "3")))
  niche_n$fov <- fov
  
  tcell_prop[[fov]] <- niche_n # append result
  
  # proportion graph
  nichen_plot <- niche_n |> ggplot(aes(
    x = niche,
    y = prop,
    fill = cluster
  )) + geom_col(position = "stack", colour = "black") +
    #scale_fill_brewer(palette = "Blues") +
    geom_text(aes(label=cluster), position = position_stack(vjust=0.5), check_overlap = T) +
    theme_classic() +
    scale_y_continuous(limits = c(0,100), expand = expansion(c(0, NA))) +
    coord_cartesian(clip="off") +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
    theme(strip.background = element_rect(colour = "white", fill = "white"))
  nichen_plot
  saveThePlot(nichen_plot, path = file.path(out_dir, paste0("niche_abundance_", fov, "_", Sys.Date())), w = 6, h = 6)
}
tcell_prop <- do.call(rbind, tcell_prop)

# manually annotate niches (since the number order is different per fov)
tcell_prop <- tcell_prop |> mutate(niche_name = case_when(
  fov == "UTD.DN0446" & niche == 1 ~ "Nerve",
  fov == "UTD.DN0446" & niche == 2 ~ "Neu_SGC",
  fov == "UTD.DN0446" & niche == 3 ~ "Connective",
  fov == "UTD.DN0446" & niche == 4 ~ "Epineurium",
  
  fov == "UTD.DN0241" & niche == 1 ~ "Nerve",
  fov == "UTD.DN0241" & niche == 2 ~ "Neu_SGC",
  fov == "UTD.DN0241" & niche == 3 ~ "Epineurium",
  fov == "UTD.DN0241" & niche == 4 ~ "Connective",
  
  fov == "UTD.DN0521" & niche == 1 ~ "Nerve",
  fov == "UTD.DN0521" & niche == 2 ~ "Neu_SGC",
  fov == "UTD.DN0521" & niche == 3 ~ "Epineurium",
  fov == "UTD.DN0521" & niche == 4 ~ "Connective",
  
  fov == "UTD.DN0217.1" & niche == 1 ~ "Epineurium",
  fov == "UTD.DN0217.1" & niche == 2 ~ "Nerve",
  fov == "UTD.DN0217.1" & niche == 3 ~ "Connective",
  fov == "UTD.DN0217.1" & niche == 4 ~ "Neu_SGC",
  
  fov == "UTD.DN0217.2" & niche == 1 ~ "Neu_SGC",
  fov == "UTD.DN0217.2" & niche == 2 ~ "Nerve",
  fov == "UTD.DN0217.2" & niche == 3 ~ "Epineurium",
  fov == "UTD.DN0217.2" & niche == 4 ~ "Connective",
  
  fov == "UTD.DN0418" & niche == 1 ~ "Nerve",
  fov == "UTD.DN0418" & niche == 2 ~ "Epineurium",
  fov == "UTD.DN0418" & niche == 3 ~ "Neu_SGC",
  fov == "UTD.DN0418" & niche == 4 ~ "Immune",
  
  fov == "UTD.DN0500" & niche == 1 ~ "Epineurium",
  fov == "UTD.DN0500" & niche == 2 ~ "Neu_SGC",
  fov == "UTD.DN0500" & niche == 3 ~ "Nerve",
  fov == "UTD.DN0500" & niche == 4 ~ "Connective",
  
  fov == "UTD.DN0530" & niche == 1 ~ "Neu_SGC",
  fov == "UTD.DN0530" & niche == 2 ~ "Epineurium",
  fov == "UTD.DN0530" & niche == 3 ~ "Connective",
  fov == "UTD.DN0530" & niche == 4 ~ "Nerve",
  
  fov == "UTD.DN0516" & niche == 1 ~ "Epineurium",
  fov == "UTD.DN0516" & niche == 2 ~ "Connective",
  fov == "UTD.DN0516" & niche == 3 ~ "Neu_SGC",
  fov == "UTD.DN0516" & niche == 4 ~ "Nerve",
  
  fov == "UTD.DN0271.1" & niche == 1 ~ "Neu_SGC",
  fov == "UTD.DN0271.1" & niche == 2 ~ "Epineurium",
  fov == "UTD.DN0271.1" & niche == 3 ~ "Neu_SGC",
  fov == "UTD.DN0271.1" & niche == 4 ~ "Nerve",
  
  fov == "UTD.DN0271.2" & niche == 1 ~ "Neu_SGC",
  fov == "UTD.DN0271.2" & niche == 2 ~ "Neu_SGC",
  fov == "UTD.DN0271.2" & niche == 3 ~ "Epineurium",
  fov == "UTD.DN0271.2" & niche == 4 ~ "Nerve",
  
  fov == "UTD.DN0127.1" & niche == 1 ~ "Epineurium",
  fov == "UTD.DN0127.1" & niche == 2 ~ "Connective",
  fov == "UTD.DN0127.1" & niche == 3 ~ "Neu_SGC",
  fov == "UTD.DN0127.1" & niche == 4 ~ "Neu_SGC",
  
  fov == "UTD.DN0127.2" & niche == 1 ~ "Epineurium",
  fov == "UTD.DN0127.2" & niche == 2 ~ "Neu_SGC",
  fov == "UTD.DN0127.2" & niche == 3 ~ "Neu_SGC",
  fov == "UTD.DN0127.2" & niche == 4 ~ "Connective",
  
  fov == "UTD.DN0490" & niche == 1 ~ "Neu_SGC",
  fov == "UTD.DN0490" & niche == 2 ~ "Epineurium",
  fov == "UTD.DN0490" & niche == 3 ~ "Connective",
  fov == "UTD.DN0490" & niche == 4 ~ "Nerve",
  
  fov == "UTD.DN0296" & niche == 1 ~ "Neu_SGC",
  fov == "UTD.DN0296" & niche == 2 ~ "Epineurium",
  fov == "UTD.DN0296" & niche == 3 ~ "Connective",
  fov == "UTD.DN0296" & niche == 4 ~ "Nerve",
  
  fov == "UTD.DN0098" & niche == 1 ~ "Immune",
  fov == "UTD.DN0098" & niche == 2 ~ "Nerve",
  fov == "UTD.DN0098" & niche == 3 ~ "Epineurium",
  fov == "UTD.DN0098" & niche == 4 ~ "Neu_SGC",
  
  fov == "UTD.DN0351" & niche == 1 ~ "Epineurium",
  fov == "UTD.DN0351" & niche == 2 ~ "Nerve",
  fov == "UTD.DN0351" & niche == 3 ~ "Neu_SGC",
  fov == "UTD.DN0351" & niche == 4 ~ "Epineurium",
  
  fov == "UTD.DN0432" & niche == 1 ~ "Epineurium",
  fov == "UTD.DN0432" & niche == 2 ~ "Nerve",
  fov == "UTD.DN0432" & niche == 3 ~ "Nerve",
  fov == "UTD.DN0432" & niche == 4 ~ "Neu_SGC",
  
  fov == "UTD.DN0150" & niche == 1 ~ "Connective",
  fov == "UTD.DN0150" & niche == 2 ~ "Epineurium",
  fov == "UTD.DN0150" & niche == 3 ~ "Neu_SGC",
  fov == "UTD.DN0150" & niche == 4 ~ "Nerve",
  
  TRUE ~ NA_character_
))
# add viral exposure info based on seros
meta.data <- read.csv(file = file.path(data_dir, "metadata.csv"))
xe$exposures <- meta.data$Positive.Seros.COVID.PCR[
  match(xe$section, meta.data$unique_id)
]

# add donor as separate metadata in object
xe$donor <- substr(xe$section, 1, 10)

# add age, sex, and exposure metadata
tcell_prop <- tcell_prop |>
  left_join(xe@meta.data |> select(section, age, sex, exposures) |> distinct(section, .keep_all = TRUE) |>
              mutate(section = gsub("-", ".", section)), by = join_by(fov == section))


# aggregate duplicate niches and sections by donor
tcell_prop$donor <- substr(tcell_prop$fov, 1, 10)
tcell_prop <- tcell_prop |> group_by(cluster, donor, niche_name, age, sex, exposures) |>
  dplyr::summarise(prop = mean(prop)) |> 
  ungroup()

# overall niche proportions
nichen_plot <- tcell_prop |> group_by(cluster, niche_name) |> 
  summarise(prop=mean(prop)) |> 
  mutate(cluster = factor(cluster, levels=c(0:19))) |>
  mutate(niche_name = factor(niche_name, levels=c("Neu_SGC", "Nerve", "Epineurium", "Connective", "Immune"))) |>
  ggplot(aes(
  x = niche_name,
  y = prop,
  fill = cluster
)) + geom_col(position = "stack", colour = "black") +
  #scale_fill_brewer(palette = "Blues") +
  geom_text(aes(label=cluster), position = position_stack(vjust=0.5), check_overlap = T) +
  theme_classic() +
  scale_y_continuous(limits = c(0,100), expand = expansion(c(0, NA))) +
  coord_cartesian(clip="off") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
  theme(strip.background = element_rect(colour = "white", fill = "white"))
nichen_plot
saveThePlot(nichen_plot, path = file.path(out_dir, paste0("niche_abundance_overall_", Sys.Date())), w = 5, h = 6)


# binarise into infant and child/teen
tcell_prop <- tcell_prop |> mutate(age_group = case_when(
  age < 3 ~ "Infant",
  age > 10  ~ "Adolescent",
  TRUE ~ NA_character_
)) |> mutate(age_group = factor(age_group, levels=c("Infant", "Adolescent")))

tcell_prop |> filter(cluster==15) |> write.csv(file.path(out_dir, "tcell_prop.csv")) # save to disk

# Compare tcell_prop across fovs
palette <- c("#A39FC9", "#94D0C0", "grey")

tcell_prop |> filter(cluster == 15 & niche_name != "Immune") |> # filter T-cells only
  mutate(niche_name = factor(niche_name, levels=c("Neu_SGC", "Nerve", "Epineurium", "Connective"))) |>
  ggplot(aes(
  x = niche_name,
  y = prop,
  fill = age_group,
  group = age_group,
  label = donor
)) +  
  stat_summary(geom="errorbar", fun.data = "mean_se", position=position_dodge(0.9), width = 0.2) +
  stat_summary(geom="bar", fun.data = "mean_se", position=position_dodge(0.9), colour="black") +
  geom_point(aes(shape=sex), position=position_jitterdodge(0.1), size = 1.5, alpha=0.8) +
  scale_shape_manual(values=c(2,3,4)) +
  #scale_y_continuous(limits=c(0,100)) +
  scale_fill_manual(values=palette) +
 #geom_text(position=position_jitterdodge(0.1)) +
  labs(title="",x="", y = "T-cells, % of Total") + 
  theme_classic() + theme(axis.text.x = element_text(
    hjust=1,
    angle = 45)
  )
saveThePlot(path=file.path(out_dir, "Tcells_per_Niche"), w=4, h=3.5)

# stats
aov <- tcell_prop |> filter(cluster == 15 & niche_name != "Immune") |>
  anova_test(formula=formula("prop ~ age_group * niche_name + sex")) |> add_significance()
aov
write.csv(aov, file=file.path(out_dir, paste0("niche_anova.csv")))

pwc <- tcell_prop |> filter(cluster == 15 & niche_name != "Immune") |> 
  group_by(niche_name) |>
  pairwise_t_test(formula = formula("prop ~ age_group"))
pwc
write.csv(pwc, file=file.path(out_dir, paste0("niche_posthoc.csv")))

pwc <- pwc |> add_xy_position(x = "Species", step.increase = 0.01) # for plotting

# Now compare within infants based on exposure status
tcell_prop |> filter(cluster == 15 & age_group == "Infant" & exposures != "Unknown" & niche_name != "Immune") |> # filter out donors with no sero data
  ggplot(aes(
    x = niche_name,
    y = prop,
    fill = exposures,
    group = exposures,
    label = donor
  )) +  
  stat_summary(geom="errorbar", fun.data = "mean_se", position=position_dodge(0.9), width = 0.2) +
  stat_summary(geom="bar", fun.data = "mean_se", position=position_dodge(0.9), colour="black") +
  geom_point(aes(shape=sex), position=position_jitterdodge(0.1), size = 1.5, alpha=0.8) +
  scale_shape_manual(values=c(2,3,4)) +
  scale_fill_manual(values=palette) +
  labs(title="",x="", y = "T-cells, % of Total") + 
  theme_classic() + theme(axis.text.x = element_text(
    hjust=1,
    angle = 45)
  )
saveThePlot(path=file.path(out_dir, "Tcells_Exposures"), w=4, h=3.5)

# stats
aov <- tcell_prop |> filter(cluster == 15 & age_group == "Infant" & exposures != "Unknown" & niche_name != "Immune") |>
  anova_test(formula=formula("prop ~ exposures * niche_name")) |> add_significance()
aov
write.csv(aov, file=file.path(out_dir, paste0("niche_anova.csv")))

# Overlay niches with T-cells
# Choose fov
fov <- "UTD.DN0516" # rep infant
col1 <- "#442288" # change colours around so the niches fit between rep samples
col2 <- "#FED23F"
col3 <- "#EB7D5B"
col4 <- "#6CA2EA"

fov <- "UTD.DN0150" # rep adolescent
col1 <- "#FED23F" # change colours around so the niches fit between rep samples
col2 <- "#442288"
col3 <- "#EB7D5B"
col4 <- "#6CA2EA"

coords <- GetTissueCoordinates(xe[[fov]], which = "centroids") |>
  left_join( # add metadata
    xe@meta.data |>
      rownames_to_column("cell"),
    by = "cell"
  ) |> mutate(niches = factor(niches))

ggplot(coords, aes(
x = x,
y = y
)) + geom_point(data = coords, aes(x = x, y = y, colour = niches), size = 0.8) +
  geom_point(data = subset(coords, seurat_clusters == "15"), shape = 21, fill = "#B5D33D", colour = "black", size = 3) + 
  scale_colour_manual(values = c("1" = col1, 
                                 "2" = col2, 
                                 "3" = col3, 
                                 "4" = col4
  )) +
  coord_fixed() + # prevent distortion across x and y
  theme_void()

saveThePlot(path = file.path(out_dir, paste0("Tcell_niche_", 
                                             fov, "_", Sys.Date())), 
            #w = 9.5, h = 10.5) # infant
            w = 10.5, h = 8) # adolescent


# Save rds
SaveSeuratRds(xe, file = file.path(out_dir, paste0("xenium_dev_03_analysed.rds")))

# Session info
writeLines(capture.output(sessionInfo()), file.path(dir, paste0("sessionInfo_Tcell_Xenium_03_", Sys.Date(), ".txt")))
