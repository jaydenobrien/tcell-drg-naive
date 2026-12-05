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

# Sample PCA
# Create a matrix from our table of counts
pca_matrix <- AggregateExpression(subset(sc.t, cells = sc.t@meta.data |> 
                                           rownames_to_column("cell_id") |> group_by(donor_id) |> 
                                           slice_sample(n = min(table(sc.t@meta.data$donor_id))) |> pull(cell_id)),
                                  group.by = "donor_id", 
                                  #slot = "data",
                                  slot = "scale.data", # non-neurons
                                  assays = "RNA",  
                                  normalization.method = "LogNormalize",
                                  scale.factor = 10000,
                                  return.seurat = F) 

# Perform the PCA
sample_pca <- prcomp(pca_matrix$RNA)

#extract eigenvalues
pc_eigenvalues <- sample_pca$sdev^2
pc_eigenvalues <- tibble(PC = factor(1:length(pc_eigenvalues)), 
                         variance = pc_eigenvalues) |> 
  mutate(pct = variance/sum(variance)*100) |>
  mutate(pct_cum = cumsum(pct))

pc_eigenvalues |>
  ggplot(aes(x = PC)) +
  geom_col(aes(y = pct)) +
  geom_line(aes(y = pct_cum, group = 1)) + 
  geom_point(aes(y = pct_cum)) +
  labs(x = "Principal component", y = "Fraction variance explained")
saveThePlot(path = file.path(out_dir, paste0("SamplePCA_FractionVariance")), w = 5, h = 4)

# extract sample metadata
meta.data <- sc.t@meta.data |> distinct(donor_id, .keep_all=T)

# plot by nCount_RNA
pc_scores <- sample_pca$rotation |> as_tibble(rownames = "donor_id")
pc_scores$condition <- meta.data$nCount_RNA
pc_scores |> ggplot(aes(
  x = PC1, y = PC2,
  color = condition, label = donor_id)) +
  geom_point() + 
  #geom_text(position = position_nudge(y = 0.05)) + 
  scale_color_viridis_c(option="plasma") +
  theme_bw()
saveThePlot(path = file.path(out_dir, paste0("SamplePCA_Counts")), w = 5, h = 4)

# plot by sex
pc_scores <- sample_pca$rotation |> as_tibble(rownames = "sample")
pc_scores$condition <- meta.data$sex
pc_scores |> ggplot(aes(
  x = PC1, y = PC2,
  color = condition
)) +
  geom_point() + 
  scale_color_manual(values=c("blue", "red", "black")) +
  theme_bw()
saveThePlot(path = file.path(out_dir, paste0("SamplePCA_Sex")), w = 5, h = 4)

# top genes contributing to PC1 and PC2
pc_loadings <- sample_pca$x |> as_tibble(rownames = "gene")
top_genes <- pc_loadings |>
  dplyr::select(gene, PC1, PC2) |>
  pivot_longer(matches("PC"), names_to = "PC", values_to = "loading") |>
  group_by(PC) |>
  arrange(desc(abs(loading))) |> 
  dplyr::slice(1:10) |>
  pull(gene) |> unique()
top_genes

top_loadings <- pc_loadings |> 
  filter(gene %in% top_genes)

ggplot(data = top_loadings) +
  geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2), 
               arrow = arrow(length = unit(0.1, "in")),
               color = "dodgerblue") +
  geom_text_repel(aes(x = PC1, y = PC2, label = gene),
                  size = 3, max.overlaps = 20) +
  scale_x_continuous(expand = c(0.02, 0.02)) + 
  theme_bw()
saveThePlot(path = file.path(out_dir, paste0("SamplePCA_LoadingsTop10")), w = 4.5, h = 4)

write.csv(tidy(sample_pca, matrix = "eigenvalues"), file=file.path(out_dir, "SamplePCA_Eigenvalues.csv")) # save PC variances
write.csv(tidy(sample_pca, matrix = "x"), file=file.path(out_dir, "SamplePCA_Loadings.csv")) # save variable loadings
write.csv(top_loadings, file=file.path(out_dir, "SamplePCA_Loadings_Top.csv")) # save variable loadings
write.csv(pc_scores, file=file.path(out_dir, "SamplePCA_Scores.csv")) # save per-sample scores