library(DESeq2)
library(EnhancedVolcano)
library(tidyr)
library(dplyr)
library(enrichR)
library(Seurat)

# Directories
base_dir <- file.path("single_nuc")

data_dir <- file.path(base_dir, "data")
src_dir <- file.path(base_dir, "src")
out_dir <- file.path(base_dir, "outs")

# Load custom functions
source(file.path(src_dir, "utils.R"))

# SETTINGS - adjust based on which grouping(s) is used for comparison
cluster_level <- "cleaned_clusters" 
group_id <- "sex" # sex, paindrg, neuropathy

# Load Seurat object
sc.t <- LoadSeuratRds(file.path(out_dir, "hdrg_t.rds")) # annotated

# Run DEA
top <- data.frame()
for(cluster in unique(sc.t@meta.data[[cluster_level]])) {
  bulk <- subset(sc.t, !!sym(cluster_level) == cluster)
  bulk.subset <- AggregateExpression(bulk, group.by = c("donor_id"), 
                                     slot = "counts", 
                                     assays = "RNA",  
                                     normalization.method = "LogNormalize",
                                     scale.factor = 10000,
                                     return.seurat = F)
  if(ncol(bulk.subset$RNA) < 3) next # skip iteration if  cluster is represented in less than 3 samples
  if(cluster %in% c(1,5,6,7)) next # too sparse for any comparisons
  counts <- as.matrix(bulk.subset$RNA)
  coldata <- bulk@meta.data |> dplyr::select(c(donor_id, .data[[group_id]])) |> unique() |> arrange(desc(.data[[group_id]]))
  coldata <- as.matrix(data.frame(condition = coldata[[group_id]],
                                  row.names = coldata[["donor_id"]]))
  counts <-  counts[ , row.names(coldata)] # forces column order to fit the arranged coldata by group_id
  coldata <- subset(coldata, rownames(coldata) %in% colnames(counts)) # filters out samples where the cluster is not represented
  
  dds <- DESeqDataSetFromMatrix(countData = counts,
                                colData = coldata,
                                design = ~ condition)
  
  # pca
  rld <- rlog(dds, blind=TRUE)
  deseq_pca <- DESeq2::plotPCA(rld, intgroup = "condition", returnData = T) 
  deseq_pca |> ggplot(aes(
    x = PC1, y = PC2, 
    fill = condition,
    group = condition
  )) + 
    geom_point(size = 5, pch = 21, colour="black") +
    theme_bw() + 
    theme(aspect.ratio = 1)# + 
  # scale_fill_viridis_c(option="magma") 
  saveThePlot(path = file.path(out_dir, paste0("diff_", group_id, "_", cluster, "_pca")), w = 5, h = 4)
  
  dds <- DESeq(dds)
  
  # LFC SHRINKAGE
  resLFC <- lfcShrink(dds, coef=2, type="apeglm")
  resLFC
  
  plotMA(resLFC, ylim=c(-3,3), cex=.8)
  abline(h=c(-1,1), col="dodgerblue", lwd=2)
  
  diff <- as.data.frame(resLFC) #|> filter(!is.na(padj)) # edit
  diff
  
  diff["gene"] <- rownames(diff) # add gene names as their own column for easy referencing
  head(diff, n = 10)
  diff_write <- diff #|> filter(pvalue < 0.05)  # edit
  write.csv(diff_write, file=file.path(out_dir, paste0("diff_", group_id, "_", cluster, "_result_allgenes.csv")))
  #mark which genes are significantly different
  diff <- diff |>
    mutate(
      significance =
        case_when(
          padj < 0.05 & log2FoldChange > 0.585 ~ "increased",
          padj < 0.05 & log2FoldChange < -0.585 ~ "decreased",
          .default = "no change"
        )
    )
  
  # plot differentially expressed genes
  #EnhancedVolcano
  EnhancedVolcano(diff,
                  lab = rownames(diff),
                  x = 'log2FoldChange',
                  y = 'pvalue',
                  ylim = c(0, max(-log10(diff[['pvalue']]), na.rm = TRUE) + 0.5),
                  xlim = c(min(diff[['log2FoldChange']], na.rm = TRUE) - 0.5, 
                           max(diff[['log2FoldChange']], na.rm = TRUE) + 0.5),
                  title = paste0('Cluster ', cluster),
                  subtitle = "",
                  drawConnectors = T,
                  pCutoff = 0.05,
                  pCutoffCol = 'padj',
                  FCcutoff = 0.585,
                  pointSize = 3.0,
                  labSize = 6.0)
  saveThePlot(path = file.path(out_dir, paste0("diff_", group_id, "_", cluster, "_volc")), w = 8, h = 4)
  
  # flat volcano
  EnhancedVolcano(diff,
                  lab = rownames(diff),
                  x = 'log2FoldChange',
                  y = 'pvalue',
                  ylim = c(0, max(-log10(diff[['pvalue']]), na.rm = TRUE) + 0.25),
                  xlim = c(min(diff[['log2FoldChange']], na.rm = TRUE) - 0.5, 
                           max(diff[['log2FoldChange']], na.rm = TRUE) + 0.5),
                  title = paste0(cluster),
                  subtitle = "",
                  caption="",
                  drawConnectors = T,
                  widthConnectors = 0.25,
                  boxedLabels = T,
                  pCutoff = 0.05,
                  pCutoffCol = 'padj',
                  FCcutoff = 0.585,
                  pointSize = 2.0,
                  labSize = 2.5,
                  col = c("#919191", "#C29B7D", "#EB78B5", "#FB8556")) + theme_bw() + theme(panel.grid = element_blank()) #+ coord_flip()
  
  saveThePlot(path = file.path(out_dir, paste0("diff_", group_id, "_", cluster, "_volc_flat")), w = 8, h = 3)
  
  violin_data <- as.data.frame(bulk.subset$RNA)
  violin_data["gene"] <- rownames(violin_data)
  violin_data <- violin_data |> pivot_longer(
    cols = -gene,
    names_to = "donor_id",
    values_to = "count"
  )
  
  top_genes <- head(diff |> arrange(padj), n = 12)
  top_genes["gene"] <- rownames(top_genes)
  top_genes <- top_genes$gene
  violin_data |> filter(gene %in% top_genes) |> 
    left_join(dplyr::select(bulk@meta.data, .data[[group_id]], donor_id), by="donor_id", copy = T) |> 
    ggplot(aes(
      x = .data[[group_id]],
      y = count
    )) + geom_boxplot() + facet_wrap("gene", scales = "free")
  saveThePlot(path = file.path(out_dir, paste0("diff_", group_id, "_", cluster, "_boxplot")), w = 14, h = 8)
  
  # add to overall
  top <- rbind(top, head(diff |> arrange(padj), n = 10) |> mutate(cluster = cluster))
  
  # heatmap
  ntd <- normTransform(dds)
  if(length(unique(diff$significance)) > 1) { # only generate heatmap if there are DE genes
    sel <- diff |> filter(significance != "no change") |> 
      arrange(desc(significance), padj) |> pull(gene)
    select <- match(sel, rownames(dds))
    if(length(select) > 1) { # if more than one DE gene
      df <- as.data.frame(colData(dds)["condition"]) |> arrange(condition)
      df2 <- data.frame(
        significance=diff$significance,
        row.names=diff$gene
      )
      library("pheatmap")
      hm <- pheatmap(assay(ntd)[select,], cluster_rows=F, show_rownames=TRUE,
                     cluster_cols=T, 
                     annotation_col=df, 
                     annotation_row=df2)
      hm
      save_pheatmap_pdf(hm, file.path(out_dir, paste0("diff_", group_id, "_", cluster, "_Heatmap.pdf")),  
                        width = 6, height = 10)
    }
  }
  # enrichR for specifically this pseudobulked cluster
  markers_dea <- diff |> filter(log2FoldChange > 0.5 & padj < 0.05)
  if(dim(markers_dea)[1] > 0) { # check that df is not empty
    dbs <- c("GO_Molecular_Function_2026", "GO_Biological_Process_2026", "KEGG_2026", "Panther_2016")
    enriched <- enrichr(markers_dea$gene, dbs)
    for(db in names(enriched)) {
      if(dim(enriched[[db]])[1] > 0) {
        plot_db <- enriched[[db]] |> 
          mutate(logP = -log10(pmax(Adjusted.P.value, .Machine$double.xmin))) |>
          arrange(Adjusted.P.value, Term) |> # sort by padj
          slice_head(n = 10) |> # extract top 20 by padj
          arrange(desc(Adjusted.P.value), Term) |> # get the right order on the plot
          mutate(Term = factor(Term, levels = unique(Term))) |> # set as factor so ggplot obeys the ordering
          dplyr::select(-Old.P.value, -Old.Adjusted.P.value) # remove junk columns
        ggplot(plot_db, aes(x = logP, y = Term)) + # dot plot
          geom_point(aes(size = Odds.Ratio, color = Adjusted.P.value)) +
          scale_color_viridis_c(direction = -1, name = "Adjusted P-value") +
          scale_size_continuous(name = "Odds Ratio") +
          labs(x = expression(-log[10]("adjusted p-value")), y = NULL) +
          ggtitle(db) +
          theme_bw()
        saveThePlot(path = file.path(out_dir, paste("diff", group_id, cluster, db, sep="_")), 
                    w = 8, h = 4) 
        write.csv(enriched[[db]], file = file.path(out_dir, paste0("diff_", group_id, 
                                                                   "_", cluster, "_", db, ".csv")))
      }
    }
  } else {
    print(paste0(cluster, ": No markers to enrich"))
  }
}

# Session info
writeLines(capture.output(sessionInfo()), file.path(out_dir, paste0("session_tcell_sn_05_dea_", Sys.Date(), ".txt")))