
#Libraries
library(svglite)
library(tidyverse)
library(Matrix)
library(tibble)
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


#### LOAD DATA ####

# Load Tcells Data
t_clean <- readRDS("t_clean.rds")
table( t_clean$cleaned_clusters, t_clean$sample )

#Load full DRG data and rm old labels
hDRG <- readRDS("hDRG.rds") #has cleaned t_cells
# 1444 Tcells in here and in the t_clean obj; should match
hDRG$MLC_paper_label <- hDRG$Name_label
hDRG$Name <- NULL
hDRG$HighName <- NULL
hDRG$Name_label <- NULL

#Add Donor Metadata
hDRG_metadata <- read_excel("hDRG_metadata.xlsx",
                                sheet = 2)[ , c(2,4,8,9,5,14)] #keeps sample, donor, age group, sex, level, and neuropathy cols
conditions_exclude <- c("AID", "ALN", "CSR.AID", "DPN", "TSR.CIPN") #exclude neuropathies and autoimmune disease
hDRG_metadata$tcell_paper <- ifelse( hDRG_metadata$Neuropathy %in% conditions_exclude,
                                         'Exclude', 'Include')
hDRG_meta <- hDRG@meta.data
hDRG_meta$barcode <- rownames( hDRG_meta )
hDRG_meta <- left_join( hDRG_meta, hDRG_metadata, join_by( 'sample' == 'Samp_ID'))

#Add Tcell subcluster info
tcell_clus <- data.frame( barcode = colnames(t_clean) , tcell_cluster = t_clean$cleaned_clusters )
hDRG_meta <- left_join( hDRG_meta, tcell_clus, join_by( 'barcode' == 'barcode'))
rownames(hDRG_meta) <- hDRG_meta$barcode
colnames(hDRG_meta)
hDRG_meta <- hDRG_meta[ , c(1:5,8:12,6,13:14)]
hDRG <- AddMetaData( hDRG, hDRG_meta)

#FINALIZE CELL TYPES
# Using MLC_paper_label for non-Tcells; overwrite with the T cell cluster for Tcells
md <- hDRG@meta.data
tc <- as.character(md$tcell_cluster)
has_tc <- !is.na(tc) & tc != ""
md$celltype <- as.character(md$MLC_paper_label)
md$celltype[has_tc] <- paste0("Tcell.0", tc[has_tc])
hDRG$Tcell_paper_label <- md$celltype

#Update Reductions
hDRG[['umap.tcells']] <- t_clean[['umap']]
DimPlot( hDRG, reduction = 'umap.tcells')
DimPlot( hDRG, reduction = 'umap.tcells', group.by = 'Tcell_paper_label', label = T)

#Clear memory and save
saveRDS(hDRG, 'hDRG.rds') #has all published samples, including neuropathy that we exclude
rm(list = setdiff(ls(), "hDRG"))
gc()



#### Gene Expression Table ####

#Set min number of cells; a donor needs >= this many cells of a cell type to count for it
min_cells <- 3 

#Categories
table( hDRG$Donor, hDRG$Sex ) #We will compare b/w sexes
table( hDRG$Donor, hDRG$tcell_paper ) #We will exclude neuropathy samples
table( hDRG$Tcell_paper_label ) #Final cell labels


#1. DROP EXCLUDED DONORS
keep <- hDRG$tcell_paper %in% "Include"
meta <- hDRG@meta.data[keep, ] %>%
  transmute(cell     = rownames(.),
            celltype = Tcell_paper_label,
            donor    = as.character(Donor),
            sex      = as.character(Sex))
length(unique(meta$donor))   # number of included donors


#2. CELL COUNT TABLE
# n for all included donors, before the min_cells filter)
cell_counts <- meta %>%
  mutate(donor = factor(donor, levels = sort(unique(donor)))) %>%
  count(celltype, donor, .drop = FALSE)
cells_per_donor <- cell_counts %>%
  pivot_wider(names_from = donor, values_from = n, values_fill = 0) %>%
  arrange(celltype)
# Donor x cell type combinations that pass the threshold
passing <- cell_counts %>%
  mutate(donor = as.character(donor)) %>%
  filter(n >= min_cells) %>%
  left_join(distinct(meta, donor, sex),
            by = "donor")
# n for passing female / male donors per cell type
donors_per_sex <- passing %>%
  count(celltype, sex) %>%
  pivot_wider(names_from = sex, values_from = n, values_fill = 0, names_prefix = "n_") %>%
  mutate(n_total = rowSums(across(starts_with("n_")))) %>%
  arrange(celltype)
donors_per_sex


#3. PSEUDOBULK CPM (passing donor x cell type groups only)
meta_pass <- meta %>%
  semi_join(passing, by = c("celltype", "donor")) 
hDRG_pass <- subset(hDRG, cells = meta_pass$cell)
hDRG_pass$cell.donor <- paste0( hDRG_pass$Tcell_paper_label, "_", hDRG_pass$Donor)
geneExpression <- AggregateExpression(hDRG_pass, group.by = "cell.donor", return.seurat = T,
                                      normalization.method = "RC", scale.factor = 1e6)
geneExpression <- data.frame(geneExpression[["RNA"]]$data)
colSums(geneExpression)   # each should be 1e6
colnames(geneExpression)


#4. MATCH geneExpression COLS TO CELL TYPE / DONOR / SEX
col_meta <- meta_pass %>%
  distinct(celltype, donor, sex) %>%
  mutate(col = make.names(paste0(gsub("_", "-", celltype), "-", donor)))
col_meta <- col_meta[match(colnames(geneExpression), col_meta$col), ]
stopifnot(!anyNA(col_meta$celltype))   # every column matched


#5. MEAN / SEM BY CELL TYPE x SEX
cpm <- as.matrix(geneExpression)
ct_sex <- paste0(col_meta$celltype, "_", col_meta$sex)
expr_tbl <- data.frame(gene = rownames(cpm), check.names = FALSE)
for (k in sort(unique(ct_sex))) {
  x <- cpm[, ct_sex == k, drop = FALSE]
  expr_tbl[[paste0(k, "_mean")]] <- rowMeans(x)
  expr_tbl[[paste0(k, "_sem")]]  <- if (ncol(x) > 1) apply(x, 1, sd) / sqrt(ncol(x)) else NA
}


#6. SAVE DATA and COUNTS
saveRDS( geneExpression, 'geneExpression.rds')
saveRDS( hDRG_pass@meta.data, 'hDRG_pass_meta.rds')
wb <- createWorkbook()
addWorksheet(wb, "CPM"); writeData(wb, 1, expr_tbl)
addWorksheet(wb, "cell_counts");     writeData(wb, 2, cells_per_donor)
addWorksheet(wb, "n_passing_donors");      writeData(wb, 3, donors_per_sex)
saveWorkbook(wb, "hdrg_cpm.xlsx", overwrite = TRUE)


#7. KERNEL DENSITY PLOTS
mean_cols <- grep("_mean$", colnames(expr_tbl), value = TRUE)
pdf("kde_thresholds.pdf", width = 6, height = 4)
for (ct in mean_cols) {
  cpm_data <- expr_tbl[[ct]]
  x <- log10(cpm_data + 1)
  d <- density(x)
  plot(d, main = ct, xlab = "log10(mean CPM + 1)", ylab = "Density")
  abline(v = 1.0, col = "blue", lty = 2)
}
dev.off()

#Clear memory
rm(list = setdiff(ls(), "hDRG"))
gc()



#### Differential Expression - Cell type markers ####

wilcox <- FindAllMarkers(hDRG_pass, group.by = "Tcell_paper_label",
                         logfc.threshold = 1, min.pct = 0.03,
                         only.pos = T)
write.xlsx(wilcox, 'de_results_ALLmarkers.xlsx')


#### Differential Expression - F v M ####

#Get subset obj and prep
hDRG_pass <- NormalizeData( hDRG_pass )
hDRG_pass$Type.sex <- paste0( hDRG_pass$Tcell_paper_label, "_", hDRG_pass$Sex )

#DEGs for all cell types, F vs M
cell_types <- sort(unique(hDRG_pass$Tcell_paper_label))
results <- lapply(setNames(seq_along(cell_types), cell_types), function(i) {
  ct <- cell_types[i]
  id1 <- paste0(ct, "_F"); id2 <- paste0(ct, "_M")
  message("[", i, "/", length(cell_types), "] ", ct)
  
  # Skip cell types missing a sex (or with too few cells to test)
  n1 <- sum(hDRG_pass$Type.sex == id1); n2 <- sum(hDRG_pass$Type.sex == id2)
  if (n1 < 3 || n2 < 3) {
    message("  Skipping: ", n1, " F cells, ", n2, " M cells")
    return(NULL)
  }
  
  wilcox <- FindMarkers(hDRG_pass, group.by = "Type.sex", ident.1 = id1, ident.2 = id2,
                        min.pct = 0, logfc.threshold = 0) #will get stats for all genes
  degs <- rownames(wilcox)[which(wilcox$p_val_adj < 0.05)]
  
  if (length(degs) == 0) {
    message("  No Wilcoxon DEGs; skipping MAST")
    return(list(wilcox = wilcox, degs = degs, mast = NULL))
  }
  
  message("  Running MAST on ", length(degs), " Wilcoxon DEGs")
  mast <- FindMarkers(hDRG_pass, group.by = "Type.sex", ident.1 = id1, ident.2 = id2,
                      test.use = "MAST", latent.vars = "Donor", features = degs)
  list(wilcox = wilcox, degs = degs, mast = mast)
})
results <- compact(results)  # drop skipped cell types
saveRDS(results, 'de_results_sex.rds')

#Clear memory
rm(list = setdiff(ls(), c( 'hDRG_pass', "hDRG")) )
gc()



#### JOIN TABLES ####

#Load M v F DE Stats
de_results_sex <- results
de_tbl <- imap_dfr(de_results_sex, function(res, ct) {
  w <- res$wilcox
  w$gene <- rownames(w)
  w$celltype <- ct
  w$mast_p_val_adj <- if (!is.null(res$mast)) {
    res$mast$p_val_adj[match(w$gene, rownames(res$mast))]
  } else NA_real_
  w %>%
    select(celltype, gene, pct.2, pct.1, avg_log2FC, mast_p_val_adj)
})
rownames(de_tbl) <- NULL
colnames(de_tbl)[c(5:6)] <- c('L2FC.F', 'MASTpadj.F')

#Get pct data for any cell types that are absent
#They would be absent if there were no cells in one of the sexes (ex. no Bcells in males)
#I double checked the pct values to make sure they are accurate
cell_types <- sort(unique(hDRG_pass$Tcell_paper_label))
missing_ct <- setdiff(cell_types, names(de_results_sex))
cnt <- LayerData(hDRG_pass, assay = "RNA", layer = "counts")
#Percent of cells expressing (same rounding as FindMarkers)
calc_pct <- function(cells) {
  if (length(cells) == 0) return(rep(NA_real_, length(rownames(cnt))))
  round(Matrix::rowMeans(cnt[, cells, drop = FALSE] > 0), 3)
}
pct_tbl <- map_dfr(missing_ct, function(ct) {
  f_cells <- colnames(hDRG_pass)[hDRG_pass$Tcell_paper_label == ct & hDRG_pass$Sex == "F"]
  m_cells <- colnames(hDRG_pass)[hDRG_pass$Tcell_paper_label == ct & hDRG_pass$Sex == "M"]
  tibble(celltype  = ct,
         gene      = rownames(cnt),
         pct.1     = calc_pct(f_cells),
         pct.2     = calc_pct(m_cells))
})
de_tbl <- bind_rows(de_tbl, pct_tbl) %>%
  arrange(celltype, gene)
colnames(de_tbl)[c(3:4)] <- c('pct.M', 'pct.F')

#Load Cell Type Marker DE Stats
de_results_ALLmarkers <- wilcox %>%
  select( cluster, gene, pct.2, avg_log2FC, p_val_adj)
colnames( de_results_ALLmarkers ) <- c( 'celltype', 'gene', 
                                        'pct.Other', 'L2FC.Other', 'padj.Other')
de_tbl_all <- left_join( de_tbl, de_results_ALLmarkers, 
                     by = c("celltype", "gene"))

#Load the gene expression data and merge
hdrg_cpm <- read_excel("2_gene_expression_data/hdrg_cpm.xlsx")
cpm_long <- hdrg_cpm %>%
  pivot_longer(
    -gene,
    names_to      = c("celltype", ".value"),
    names_pattern = "^(.*)_([FM]_(?:mean|sem))$"
  )
merged <- de_tbl_all %>%
  mutate(pct.F = unname(pct.F)) %>%
  left_join(cpm_long, by = c("celltype", "gene"))
rm(list = setdiff(ls(), c( 'hDRG_pass', "hDRG", "merged")) )
gc()

#Annotate genes that will be input for interactome
#Must be specific to the cell type or be DE with sex
#Must have CPM > 9 in male or female (from KD plot)
merged <- merged %>%
  mutate(
    Interactome_Input = coalesce(
      (padj.Other < 0.05 | MASTpadj.F < 0.05) & (F_mean > 9 | M_mean > 9),
      FALSE
    )
  )
length( unique( merged$gene[merged$Interactome_Input]) ) #14481 genes
saveRDS(merged, "all_stats.rds")

#Clear memory
rm(list = setdiff(ls(), c( 'hDRG_pass', "hDRG")) )
gc()



#### Gene lists per cell group ####

#Load prev table if needed
merged <- readRDS("all_stats.rds")

#Assign Categories
merged <- merged %>%
  mutate(
    celltype_group = case_when(
      celltype %in% c("ALTMR", "APEP", "AProp", "ATF3", "CLTMR",
                      "CNP.MRGPRX1", "CNP.SST", "CPEP", "CThermo") ~ "Neurons",
      grepl("^(Glia\\.|MSC\\.|NMSC\\.|SGC\\.)", celltype)          ~ "Glia",
      grepl("^(EC\\.|MC\\.)", celltype)                            ~ "Vascular",
      celltype == "Adipocytes" | grepl("^Fibro\\.", celltype)      ~ "Stromal",
      celltype %in% c("Bcells", "PlasmaCells", "Lymph.Mitotic", "DendriticCells",
                      "Granulocytes", "MastCells", "MNP.Mitotic", "HeatShock") |
        grepl("^(Tcell\\.|MDM\\(|MLC\\(|Mono\\()", celltype)        ~ "Immune",
      TRUE ~ "Unassigned"
    )
  )
# Check: should be Glia 13, Immune 24, Neurons 9, Stromal 7, Vascular 11
merged %>% distinct(celltype, celltype_group) %>% count(celltype_group)

#Tab 1: one row per gene, T/F column for each group
all_groups <- merged %>%
  filter(Interactome_Input == TRUE) %>%
  distinct(gene, cell_group = celltype_group) %>%
  mutate(value = TRUE) %>%
  pivot_wider(names_from = cell_group, values_from = value,
              values_fill = FALSE, names_sort = TRUE) %>%
  arrange(gene)
colSums(all_groups[-1])  # gene counts per group

#Tab 2: T cells only
tcell_genes <- merged %>%
  filter(Interactome_Input == TRUE, startsWith(celltype, "Tcell.")) %>%
  distinct(gene) %>%
  mutate(Tcells = "Tcells") %>%
  arrange(gene)

#Write Excel file
sheets <- list(all_genes = all_groups, tcell_genes = tcell_genes)
wb <- createWorkbook()
for (sheet in names(sheets)) {
  addWorksheet(wb, sheet)
  writeData(wb, sheet, sheets[[sheet]],
            headerStyle = createStyle(textDecoration = "bold"))
  freezePane(wb, sheet, firstRow = TRUE)
  setColWidths(wb, sheet, cols = 1:2, widths = "auto")
}
saveWorkbook(wb, "Interactome_Input.xlsx", overwrite = TRUE)

#Clear memory
rm(list = setdiff(ls(), c( 'hDRG_pass', "hDRG", "merged")) )
gc()



#### INTERACTOME DATA ####

#Used website to make interactomes, no filter/ranking (10/19/2026); https://sensoryomics.shinyapps.io/Interactome/

#Read interactome genes
int_fromT <- read_excel("interactome_app/Interactome_output.xlsx", sheet = 1)
int_toT <- read_excel("interactome_app/Interactome_output.xlsx", sheet = 2)
genes_T_lig <- unique(int_fromT$Ligand)
genes_T_rec <- unique(int_toT$Receptor)
genes_Other_lig <- unique(int_toT$Ligand)
genes_Other_rec <- unique(int_fromT$Receptor)

#Replace TRUE in the cell group cols with why the gene passed in that group
#ENRICHED = padj.Other < 0.05, SEXDIFF = MASTpadj.F < 0.05, ENR_SEX = both
#Sex suffix from L2FC.F of the sex DE cell types: .F = all up in F, .M = all up in M, .B = mixed
#Checked across all passing cell types in the group, so ENR_SEX can come from 2 diff cell types
reason_tbl <- merged %>%
  filter(Interactome_Input == TRUE) %>%
  mutate(sex_de = coalesce(MASTpadj.F < 0.05, FALSE)) %>%
  group_by(gene, celltype_group) %>%
  summarise(enriched = any(padj.Other < 0.05, na.rm = TRUE),
            sexdiff  = any(sex_de),
            any_F    = any(L2FC.F[sex_de] > 0),
            any_M    = any(L2FC.F[sex_de] < 0),
            .groups = "drop") %>%
  mutate(sex_dir = case_when(any_F & any_M ~ ".B",
                             any_F         ~ ".F",
                             any_M         ~ ".M",
                             TRUE          ~ ""),
         reason  = case_when(enriched & sexdiff ~ paste0("ENR_SEX", sex_dir),
                             enriched           ~ "ENRICHED",
                             sexdiff            ~ paste0("SEXDIFF", sex_dir)))
add_reason <- function(int_tbl, gene_col, prefix) {
  grp_cols <- grep(paste0("^", prefix, "_(Glia|Immune|Neurons|Stromal|Vascular)$"),
                   colnames(int_tbl), value = TRUE)
  for (col in grp_cols) {
    grp <- sub(paste0("^", prefix, "_"), "", col)
    lk  <- filter(reason_tbl, celltype_group == grp)
    why <- lk$reason[match(int_tbl[[gene_col]], lk$gene)]
    stopifnot(!anyNA(why[int_tbl[[col]]]))   # every TRUE has a reason
    int_tbl[[col]] <- ifelse(int_tbl[[col]], why, "FALSE")
  }
  int_tbl
}
int_fromT <- add_reason(int_fromT, "Receptor", "Rec")
int_toT   <- add_reason(int_toT,   "Ligand",   "Lig")

#Add a T/F col per T cell cluster (TRUE = gene is interactome input in that cluster)
tcell_input <- merged %>%
  filter(Interactome_Input == TRUE, startsWith(celltype, "Tcell.")) %>%
  distinct(gene, celltype)
add_tclusters <- function(int_tbl, gene_col, tcell_col) {
  for (ct in rev(sort(unique(tcell_input$celltype)))) {
    genes <- tcell_input$gene[tcell_input$celltype == ct]
    int_tbl <- int_tbl %>%
      mutate(!!ct := .data[[gene_col]] %in% genes, .after = all_of(tcell_col))
  }
  int_tbl
}
int_fromT <- add_tclusters(int_fromT, "Ligand",   "Lig_Tcells")
int_toT   <- add_tclusters(int_toT,   "Receptor", "Rec_Tcells")

#From Tcells interactome data
data_T_lig <- merged %>%
  filter(Interactome_Input == TRUE) %>%
  filter(startsWith(celltype, "Tcell.")) %>%
  filter(gene %in% genes_T_lig)
length(unique(data_T_lig$gene))
data_Other_rec <- merged %>%
  filter(Interactome_Input == TRUE) %>%
  filter(gene %in% genes_Other_rec)
length(unique(data_Other_rec$gene))

#To Tcells interactome data
data_T_rec <- merged %>%
  filter(Interactome_Input == TRUE) %>%
  filter(startsWith(celltype, "Tcell.")) %>%
  filter(gene %in% genes_T_rec)
length(unique(data_T_rec$gene))
data_Other_lig <- merged %>%
  filter(Interactome_Input == TRUE) %>%
  filter(gene %in% genes_Other_lig)
length(unique(data_Other_lig$gene))

#Write to file
tables <- list(
  "int_fromT"      = int_fromT,
  "int_toT"        = int_toT,
  "data_T_lig"     = data_T_lig,
  "data_Other_rec" = data_Other_rec,
  "data_T_rec"     = data_T_rec,
  "data_Other_lig" = data_Other_lig
)
wb <- createWorkbook()
header_style <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9",
                            border = "bottom")
for (nm in names(tables)) {
  addWorksheet(wb, nm)
  writeData(wb, nm, tables[[nm]], headerStyle = header_style)
  freezePane(wb, nm, firstRow = TRUE)
  setColWidths(wb, nm, cols = seq_along(tables[[nm]]), widths = "auto")
}
saveWorkbook(wb, "Interactome_data.xlsx", overwrite = TRUE)

#Clear memory
rm(list = setdiff(ls(), c( 'hDRG_pass', "hDRG", "int_fromT", "int_toT")) )
gc()



#### Sankey ####

#Ligand -> receptor sankeys for both interactomes (int_fromT, int_toT from section above)
#Requires ggplot2 >= 3.5.0 (fill = I() / colour = I() for the cell-group tiles)

cat_cols <- c(
  "cell adhesion"                            = "#936757",
  "cytokine"                                 = "#EF6C00",
  "defense/immunity"                         = "#F9A825",
  "extracellular matrix"                     = "#E5220D",
  "G-protein coupled receptor"               = "#ED457D",
  "growth factor"                            = "#F48FB1",
  "ion channel"                              = "#6A1B9A",
  "membrane traffic"                         = "#A92BCA",
  "metabolite interconversion enzyme"        = "#CE93D8",
  "neuropeptide"                             = "#1257A2",
  "neurotrophic factor"                      = "#0D85E9",
  "other intercellular signal"               = "#64B5F6",
  "other transmembrane signal receptor"      = "#2E7D32",
  "peptide hormone"                          = "#4CAF50",
  "protein modifying enzyme"                 = "#A5D6A7",
  "serine/threonine protein kinase receptor" = "#C0BC00",
  "transfer/carrier"                         = "#FFEB3B",
  "transporter"                              = "#000000",
  "tyrosine protein kinase receptor"         = "#777777"
)

#Cell group colours (used by the sankey tile strips, grids and venns)
group_cols <- c(
  "Glia"     = "#1E88E5",   # blue
  "Immune"   = "#8E24AA",   # purple
  "Neurons"  = "#E53935",   # red
  "Stromal"  = "#FB8C00",   # orange
  "Vascular" = "#FDD835"    # yellow
)

#T cell cluster colours (sankey T cluster tile strip)
tclus_cols <- c(
  "Tcell.00" = "#0D3B8C",   # dark blue
  "Tcell.01" = "#1E88E5",   # blue
  "Tcell.02" = "#8E24AA",   # purple
  "Tcell.03" = "#8B1A1A",   # dark red
  "Tcell.04" = "#E53935",   # red
  "Tcell.05" = "#FB8C00",   # orange
  "Tcell.06" = "#FDD835",   # yellow
  "Tcell.07" = "#43A047"    # green
)

# ---- Settings
span       <- 0.4    # horizontal distance between ligand and receptor columns
gap        <- 0.6    # space between boxes (1 = one flow's thickness)
w          <- 0.04   # box width
lab_gap    <- 0.015  # distance from box (or tile strip) to label
lab_room   <- 0.32   # space reserved for labels on each side
curve_k    <- 5      # curve steepness: ~1 = almost straight, 10 = sharp S
flow_alpha <- 0.45
txt_size   <- 4.5    # gene label size

tile_w     <- 0.03   # width of each cell-group tile (x units)
tile_h     <- 0.8    # height of each tile (y units; 1 = one flow's thickness)
tile_gap   <- 0.008  # space between gene names and tile strip
hdr_size   <- 4      # size of the cell-group / T cluster headers above the strip
char_w     <- 0.022  # x space per letter of the longest gene name on that side (raise if names hit the strip)
hdr_labels <- names(group_cols)   # headers; use c("G", "I", "N", "S", "V") for short ones
tclus_labels <- sub("^Tcell\\.0?", "T", names(tclus_cols))   # T cluster headers: T0 ... T7

x_lig <- 1
x_rec <- 1 + span


#### Hits (needed by sankey tile strips and grids) ####

#Long table of hits: gene x cell group, hit = TRUE/FALSE
#Hit = ENRICHED or ENR_SEX.* in that group (sex diff only is NOT a hit)
#Genes with no hits are dropped
get_hits <- function(int_tbl, gene_col, prefix) {
  int_tbl %>%
    select(gene = all_of(gene_col), starts_with(paste0(prefix, "_"), ignore.case = FALSE)) %>%
    select(-any_of(paste0(prefix, "_Tcells"))) %>%
    distinct() %>%
    pivot_longer(-gene, names_to = "cell_group", names_prefix = paste0(prefix, "_"),
                 values_to = "label", values_transform = as.character) %>%
    mutate(hit = startsWith(label, "ENR")) %>%   # ENRICHED or ENR_SEX.*
    group_by(gene) %>% filter(any(hit)) %>% ungroup() %>%
    mutate(gene = factor(gene, levels = rev(sort(unique(gene)))),   # A at top
           fill = ifelse(hit, cell_group, "none"))
}

hits_fromT <- get_hits(int_fromT, "Receptor", "Rec")   # receptors on other cells
hits_toT   <- get_hits(int_toT,   "Ligand",   "Lig")   # ligands from other cells

#T cluster hits: gene x T cluster, hit = TRUE if the gene is interactome input in that cluster
#(from the Tcell.00 ... Tcell.07 T/F cols); cell_group = cluster name so it works with the strip code
get_tclus_hits <- function(int_tbl, gene_col) {
  int_tbl %>%
    select(gene = all_of(gene_col), all_of(names(tclus_cols))) %>%
    distinct() %>%
    pivot_longer(-gene, names_to = "cell_group", values_to = "hit") %>%
    mutate(hit = as.logical(hit))
}

tclus_fromT <- get_tclus_hits(int_fromT, "Ligand")     # T cell ligands
tclus_toT   <- get_tclus_hits(int_toT,   "Receptor")   # T cell receptors


# ---- Sankey function ----
#lead = which column is sorted by category then name; the other column follows it
#flow_by = colour flows by ligand or receptor category
#lig_cat_order = optional ligand category order (top to bottom); NULL = alphabetical
#untangle = TRUE reorders ligands and receptors to cut down crossing flows (ignores category grouping)
#annot = optional hits table (from get_hits) drawn as a cell-group tile strip
#annot_side = which column gets the strip: "ligand" or "receptor"
#tannot / tannot_side = optional T cluster hits (from get_tclus_hits) drawn as a second strip
#ylim = optional shared y limits (split_sankey sets this so every panel uses the same scale)
plot_LR_sankey <- function(int_tbl, title, lead = "ligand", flow_by = "ligand",
                           lig_cat_order = NULL, untangle = FALSE,
                           annot = NULL, annot_side = "ligand",
                           tannot = NULL, tannot_side = "ligand", ylim = NULL) {
  
  # 1. Pairs and categories
  pairs <- int_tbl %>% distinct(Ligand, Receptor)
  
  lig_cat <- int_tbl %>%
    distinct(node = Ligand, category = lig_final_category) %>%
    arrange(node, is.na(category)) %>%
    distinct(node, .keep_all = TRUE)
  
  rec_cat <- int_tbl %>%
    distinct(node = Receptor, category = rec_final_category) %>%
    arrange(node, is.na(category)) %>%
    distinct(node, .keep_all = TRUE)
  
  # 2. Order (first item = top)
  if (lead == "ligand") {
    lig_order <- lig_cat %>%
      arrange(match(category, lig_cat_order), category, node, .locale = "en") %>%
      pull(node)
    
    rec_order <- pairs %>%
      left_join(rec_cat, by = c("Receptor" = "node")) %>%
      mutate(lig_rank = match(Ligand, lig_order)) %>%
      arrange(lig_rank, category, Receptor, .locale = "en") %>%
      distinct(Receptor) %>%
      pull(Receptor)
  } else {
    #Receptor-led: receptors by category then name, ligands follow
    rec_order <- rec_cat %>%
      arrange(category, node, .locale = "en") %>%
      pull(node)
    
    lig_order <- pairs %>%
      left_join(lig_cat, by = c("Ligand" = "node")) %>%
      mutate(rec_rank = match(Receptor, rec_order)) %>%
      arrange(rec_rank, category, Ligand, .locale = "en") %>%
      distinct(Ligand) %>%
      pull(Ligand)
  }
  
  #Untangle: move each gene to the average position of its partners, repeat until it settles
  if (untangle) {
    for (it in 1:30) {
      rec_pos   <- tapply(match(pairs$Ligand, lig_order), pairs$Receptor, mean)
      rec_order <- rec_order[order(rec_pos[rec_order])]
      lig_pos   <- tapply(match(pairs$Receptor, rec_order), pairs$Ligand, mean)
      lig_order <- lig_order[order(lig_pos[lig_order])]
    }
  }
  
  # 3. Box positions (stacked top to bottom, centred)
  stack_nodes <- function(counts, order, x_pos) {
    counts %>%
      mutate(rank = match(node, order)) %>%
      arrange(rank) %>%
      mutate(ymax = -(cumsum(n) - n + (row_number() - 1) * gap),
             ymin = ymax - n,
             shift = (max(ymax) + min(ymin)) / 2,   # centre column on 0
             ymax = ymax - shift,
             ymin = ymin - shift,
             x = x_pos)
  }
  
  lig_nodes <- pairs %>% count(node = Ligand) %>%
    stack_nodes(lig_order, x_lig) %>% left_join(lig_cat, by = "node")
  rec_nodes <- pairs %>% count(node = Receptor) %>%
    stack_nodes(rec_order, x_rec) %>% left_join(rec_cat, by = "node")
  
  # 3b. Tile strips next to the columns (cell groups and/or T clusters)
  #Layout: label | tiles | box  (ligand side)
  #        box | tiles | label  (receptor side)
  #hits = gene x cell_group table with hit = TRUE/FALSE; cols = named colours (names = cell_group values)
  make_strip <- function(hits, cols, labels, side) {
    groups     <- names(cols)
    strip_w    <- tile_gap + length(groups) * tile_w
    side_nodes <- if (side == "ligand") lig_nodes else rec_nodes
    x_box      <- side_nodes$x[1]
    #Strip on the outside: box | names | strip
    #Name space sized to the longest gene name on this side, so the gap stays small
    name_w     <- max(nchar(side_nodes$node)) * char_w
    strip_left <- if (side == "ligand") x_box - w / 2 - lab_gap - name_w - strip_w
                  else x_box + w / 2 + lab_gap + name_w + tile_gap
    df <- side_nodes %>%
      transmute(gene = node, yc = (ymin + ymax) / 2) %>%
      tidyr::crossing(cell_group = groups) %>%
      left_join(hits %>% transmute(gene = as.character(gene), cell_group, hit),
                by = c("gene", "cell_group")) %>%
      mutate(hit  = coalesce(hit, FALSE),          # genes with no hits -> all white
             xmin = strip_left + (match(cell_group, groups) - 1) * tile_w,
             xmax = xmin + tile_w,
             fill = ifelse(hit, cols[cell_group], "white"))
    hdr <- tibble(cell_group = labels,
                  x = strip_left + (seq_along(groups) - 0.5) * tile_w,
                  y = max(side_nodes$ymax) + 0.6,
                  col = unname(cols[groups]))
    list(df = df, hdr = hdr, width = strip_w, reach = w / 2 + lab_gap + name_w + strip_w, side = side)
  }
  strips <- list()
  if (!is.null(annot))  strips$grp  <- make_strip(annot,  group_cols, hdr_labels,   annot_side)
  if (!is.null(tannot)) strips$tclu <- make_strip(tannot, tclus_cols, tclus_labels, tannot_side)
  #Extra x room past lab_room so an outside strip fits in the panel
  side_off <- function(sd) {
    if (!any(sapply(strips, `[[`, "side") == sd)) return(0)
    reach <- max(sapply(strips, function(s) if (s$side == sd) s$reach else 0))
    max(0, reach + 0.01 - lab_room)
  }
  lig_off  <- side_off("ligand")
  rec_off  <- side_off("receptor")
  annot_df  <- if (length(strips)) bind_rows(lapply(strips, `[[`, "df"))  else NULL
  annot_hdr <- if (length(strips)) bind_rows(lapply(strips, `[[`, "hdr")) else NULL
  
  # 4. Flow end positions
  flows <- pairs %>%
    mutate(lpos = match(Ligand, lig_order),
           rpos = match(Receptor, rec_order)) %>%
    left_join(lig_nodes %>% select(Ligand = node, l_ymax = ymax, lig_category = category),
              by = "Ligand") %>%
    left_join(rec_nodes %>% select(Receptor = node, r_ymax = ymax, rec_category = category),
              by = "Receptor") %>%
    mutate(category = if (flow_by == "ligand") lig_category else rec_category) %>%
    # within each ligand, flows stacked in receptor order
    arrange(lpos, rpos) %>% group_by(Ligand) %>%
    mutate(l_top = l_ymax - (row_number() - 1), l_bot = l_top - 1) %>% ungroup() %>%
    # within each receptor, flows stacked in ligand order
    arrange(rpos, lpos) %>% group_by(Receptor) %>%
    mutate(r_top = r_ymax - (row_number() - 1), r_bot = r_top - 1) %>% ungroup() %>%
    mutate(id = row_number())
  
  # 5. Curved ribbons (end exactly on the boxes)
  ease <- function(t, k = curve_k) {
    s <- plogis(k * (t - 0.5))
    (s - plogis(-k / 2)) / (plogis(k / 2) - plogis(-k / 2))   # rescaled to hit 0 and 1
  }
  tt <- seq(0, 1, length.out = 60)
  x0 <- x_lig + w / 2
  x1 <- x_rec - w / 2
  
  ribbons <- flows %>%
    rowwise() %>%
    reframe(id, category,
            x = c(x0 + (x1 - x0) * tt, x0 + (x1 - x0) * rev(tt)),
            y = c(l_top + (r_top - l_top) * ease(tt),
                  l_bot + (r_bot - l_bot) * ease(rev(tt))))
  
  # 6. Plot
  nodes <- bind_rows(lig_nodes, rec_nodes)
  
  ggplot() +
    geom_polygon(data = ribbons,
                 aes(x = x, y = y, group = id, fill = category),
                 alpha = flow_alpha, show.legend = FALSE) +
    geom_rect(data = nodes,
              aes(xmin = x - w / 2, xmax = x + w / 2,
                  ymin = ymin, ymax = ymax, fill = category),
              show.legend = TRUE) +   # keys drawn even if absent (needed for shared legend)
    # cell-group tile strip (I() = literal colours, bypasses the category fill scale)
    { if (!is.null(annot_df)) list(
      geom_rect(data = annot_df,
                aes(xmin = xmin, xmax = xmax,
                    ymin = yc - tile_h / 2, ymax = yc + tile_h / 2, fill = I(fill)),
                colour = "grey80", linewidth = 0.3, show.legend = FALSE),
      geom_text(data = annot_hdr,
                aes(x = x, y = y, label = cell_group, colour = I(col)),
                angle = 90, hjust = 0, size = hdr_size, fontface = "bold")
    ) } +
    geom_text(data = lig_nodes,
              aes(x = x - w / 2 - lab_gap, y = (ymin + ymax) / 2, label = node),
              hjust = 1, size = txt_size, fontface = "bold.italic") +
    geom_text(data = rec_nodes,
              aes(x = x + w / 2 + lab_gap, y = (ymin + ymax) / 2, label = node),
              hjust = 0, size = txt_size, fontface = "bold.italic") +
    scale_fill_manual(values = cat_cols, na.value = "grey80", name = "Category") +
    scale_x_continuous(breaks = c(x_lig, x_rec), labels = c("Ligand", "Receptor"),
                       limits = c(x_lig - lab_room - lig_off, x_rec + lab_room + rec_off)) +
    coord_cartesian(ylim = ylim, clip = "off") +   # clip off keeps rotated headers visible
    theme_void(base_size = 12) +
    theme(axis.text.x = element_text(size = 11, margin = margin(t = 5)),
          legend.position = "right",
          plot.margin = margin(45, 20, 10, 10)) +   # extra top room for headers
    labs(title = title)
}

# ---- Split by category, panels side by side ----
#Each named category gets its own panel; all other categories go in "other"
#To put several categories in one panel, give a named list element,
#  ex. list("cytokine", "growth factor" = c("extracellular matrix", "growth factor"));
#  its categories are stacked top to bottom in the order given
#split_col = which category col to split on (ligand or receptor category)
#annot / annot_side = passed to plot_LR_sankey for the cell-group tile strip
split_sankey <- function(int_tbl, own_panel, title, lead = "ligand",
                         split_col = "lig_final_category", flow_by = "ligand",
                         untangle = FALSE, annot = NULL, annot_side = "ligand",
                         tannot = NULL, tannot_side = "ligand") {
  own_panel <- as.list(own_panel)
  given <- names(own_panel)
  if (is.null(given)) given <- rep("", length(own_panel))
  panel_names <- ifelse(given == "", sapply(own_panel, `[`, 1), given)
  names(own_panel) <- panel_names
  panel_of <- rep("other", nrow(int_tbl))
  for (pn in panel_names) panel_of[int_tbl[[split_col]] %in% own_panel[[pn]]] <- pn
  
  #Shared y limits: height of the tallest column across all panels, so one flow
  #(and one annotation tile) is the same physical size in every panel
  col_height <- function(tbl) {
    pr <- distinct(tbl, Ligand, Receptor)
    nrow(pr) + (max(n_distinct(pr$Ligand), n_distinct(pr$Receptor)) - 1) * gap
  }
  half <- max(sapply(c(panel_names, "other"),
                     function(pn) col_height(int_tbl[panel_of == pn, ]))) / 2
  ylim <- c(-half, half)
  
  panels <- lapply(c(panel_names, "other"), function(pn) {
    cat_order <- if (length(own_panel[[pn]]) > 1) own_panel[[pn]] else NULL
    plot_LR_sankey(int_tbl[panel_of == pn, ], pn, lead = lead, flow_by = flow_by,
                   lig_cat_order = cat_order, untangle = untangle,
                   annot = annot, annot_side = annot_side,
                   tannot = tannot, tannot_side = tannot_side, ylim = ylim)
  })
  #One shared legend with every category in the interactome
  all_cats <- sort(unique(c(int_tbl$lig_final_category, int_tbl$rec_final_category)))
  wrap_plots(panels, nrow = 1) +
    plot_layout(guides = "collect") +
    plot_annotation(title = title) &
    scale_fill_manual(values = cat_cols, limits = all_cats, na.value = "grey80",
                      name = "Category")
}

#From T: cell group tiles on the receptor side, T cluster tiles on the ligand side
p_fromT_cat <- split_sankey(int_fromT, "cytokine",
                            "T cell ligand → receptor interactions",
                            annot = hits_fromT, annot_side = "receptor",
                            tannot = tclus_fromT, tannot_side = "ligand")
#To T: cell group tiles on the ligand side, T cluster tiles on the receptor side
p_toT_cat   <- split_sankey(int_toT, "cell adhesion",
                            "Ligand → T cell receptor interactions",
                            split_col = "rec_final_category", untangle = TRUE,
                            annot = hits_toT, annot_side = "ligand",
                            tannot = tclus_toT, tannot_side = "receptor")
p_fromT_cat
p_toT_cat
ggsave("Tcell_LR_sankey_fromT_bycat.pdf", p_fromT_cat, width = 18, height = 14)
ggsave("Tcell_LR_sankey_toT_bycat.pdf",   p_toT_cat,   width = 18, height = 22)



#### T cell L/R heatmaps ####

#Expression of T cell ligands (from T) and T cell receptors (to T) in the 8 T cell clusters, split by sex
#Data = pseudobulk CPM from hdrg_cpm.xlsx (hDRG_pass: passing donors only), mean across donors
#Value = log10(mean CPM + 1); +1 so genes with 0 CPM stay at 0
library(ComplexHeatmap)

hdrg_cpm <- read_excel("2_gene_expression_data/hdrg_cpm.xlsx", sheet = "CPM")

#Columns: Tcell.00_F, Tcell.00_M, Tcell.01_F, ...
t_clusters <- sprintf("Tcell.%02d", 0:7)
t_cols     <- paste0(rep(t_clusters, each = 2), c("_F", "_M"), "_mean")

#log10(CPM + 1) per cluster x sex (genes with 0 CPM in every T cell column are dropped)
mean_expr <- function(genes) {
  d <- hdrg_cpm %>% filter(gene %in% genes) %>% arrange(gene)
  m <- log10(as.matrix(d[, t_cols]) + 1)
  dimnames(m) <- list(d$gene, sub("_mean$", "", t_cols))
  m[rowSums(m, na.rm = TRUE) > 0, , drop = FALSE]
}

#Heatmap: rows alphabetical, columns grouped by cluster with F | M inside each
plot_heat <- function(m, title) {
  clus <- sub("_[FM]$", "", colnames(m))
  sex  <- sub(".*_", "", colnames(m))
  ht <- Heatmap(m, name = "log10(CPM+1)",
                col = circlize::colorRamp2(c(0, 1, 2, 2.5, 3, 4),
                                           c("white", "#FFEE00", "#FB8C00",
                                             "#D32F2F", "#9C1B5B", "#3B0A45")),   # values > 4 = top colour
                heatmap_legend_param = list(border = "black"),   # box around colour bar
                cluster_columns = FALSE, cluster_rows = FALSE,   # rows stay in input (A-Z) order
                column_split = factor(clus, levels = t_clusters,
                                      labels = sub("^Tcell\\.0?", "T", t_clusters)),   # Tcell.00 -> T0
                column_gap = unit(1.5, "mm"),
                column_title_gp = gpar(fontsize = 9, fontface = "bold"),
                #F / M written above each column in red / blue
                column_labels = sex, column_names_side = "top",
                column_names_rot = 0, column_names_centered = TRUE,
                column_names_gp = gpar(fontsize = 9, fontface = "bold",
                                       col = ifelse(sex == "F", "#E53935", "#1E88E5")),
                row_names_gp = gpar(fontsize = 8, fontface = "bold.italic"),
                rect_gp = gpar(col = "white", lwd = 0.5))
  draw(ht, column_title = title, column_title_gp = gpar(fontsize = 12, fontface = "bold"))
}



#### Enrichr (by cell group) ####

#10 gene lists, one per cell group (Glia, Immune, Neurons, Stromal, Vascular) for each interactome
#Each list = ligands + receptors together:
#  fromT_<group> = receptors that are hits in that group + the T cell ligands that pair with them
#                  (ex. FPR1 is an Immune hit, so FPR1 and ANXA1 go in fromT_Immune)
#  toT_<group>   = ligands that are hits in that group + the T cell receptors they pair with
#Hit = ENRICHED or ENR_SEX.* (sex diff only is NOT a hit, so ex. IGF2R is in no list)
#Each list is run through Enrichr (newest human libraries); all terms saved, sorted by adj p
library(enrichR)
setEnrichrSite("Enrichr")
enr_dbs <- c("GO_Molecular_Function_2026", "GO_Biological_Process_2026", "GO_Cellular_Component_2026",
             "WikiPathways_2024_Human", "Reactome_Pathways_2024", "KEGG_2026",
             "MGI_Mammalian_Phenotype_Level_4_2024")

pairs_fromT <- distinct(int_fromT, Ligand, Receptor)
pairs_toT   <- distinct(int_toT,   Ligand, Receptor)
gene_lists  <- list()
for (g in names(group_cols)) {
  #From T: hit receptors on group g + their T cell ligands
  recs <- hits_fromT %>% filter(cell_group == g, hit) %>% pull(gene) %>% as.character()
  ligs <- pairs_fromT %>% filter(Receptor %in% recs) %>% pull(Ligand)
  gene_lists[[paste0("fromT_", g)]] <- sort(unique(c(ligs, recs)))
}
for (g in names(group_cols)) {
  #To T: hit ligands from group g + their T cell receptors
  ligs <- hits_toT %>% filter(cell_group == g, hit) %>% pull(gene) %>% as.character()
  recs <- pairs_toT %>% filter(Ligand %in% ligs) %>% pull(Receptor)
  gene_lists[[paste0("toT_", g)]] <- sort(unique(c(ligs, recs)))
}
lengths(gene_lists)

#Run Enrichr on each list (one table per list, Database col says which library)
enr_res <- lapply(gene_lists, function(genes) {
  res <- enrichr(genes, enr_dbs)
  Sys.sleep(1)   # be gentle with the Enrichr server
  bind_rows(res, .id = "Database") %>%
    mutate(Database = factor(Database, levels = enr_dbs)) %>%
    arrange(Database, Adjusted.P.value)
})
sapply(enr_res, function(r) sum(r$Adjusted.P.value < 0.05))   # significant terms per list

#Write: sheet 1 = gene lists, then one sheet per list
gene_list_tbl <- bind_rows(lapply(names(gene_lists), function(n)
  tibble(list = n, gene = gene_lists[[n]])))
wb <- createWorkbook()
header_style <- createStyle(textDecoration = "bold", fgFill = "#D9D9D9", border = "bottom")
for (nm in c("gene_lists", names(enr_res))) {
  tbl <- if (nm == "gene_lists") gene_list_tbl else enr_res[[nm]]
  addWorksheet(wb, nm)
  writeData(wb, nm, tbl, headerStyle = header_style)
  freezePane(wb, nm, firstRow = TRUE)
}
saveWorkbook(wb, "Enrichr_by_cellgroup.xlsx", overwrite = TRUE)

#GO BP only: all 10 lists stacked in one sheet (List col says which list), sorted by list then adj p
gobp_all <- bind_rows(enr_res, .id = "List") %>%
  filter(Database == "GO_Biological_Process_2026") %>%
  select(-Database) %>%
  mutate(List = factor(List, levels = names(enr_res))) %>%
  arrange(List, Adjusted.P.value)
wb <- createWorkbook()
addWorksheet(wb, "GO_BP")
writeData(wb, "GO_BP", gobp_all, headerStyle = header_style)
freezePane(wb, "GO_BP", firstRow = TRUE)
saveWorkbook(wb, "Enrichr_GOBP_all_lists.xlsx", overwrite = TRUE)

#GO BP selected terms: adj p < 0.05, exact terms below (hand-picked list; no expansion), each assigned to a group
term_groups <- tribble(
  ~Group, ~Term,
  "Cell Adhesion", "Cell-cell Junction Organization (GO:0045216)",
  "Cell Adhesion", "Negative Regulation of Cell Adhesion (GO:0007162)",
  "Cell Adhesion", "Negative Regulation of Leukocyte Cell-Cell Adhesion (GO:1903038)",
  "Cell Adhesion", "Positive Regulation of Cell Adhesion (GO:0045785)",
  "Cell Adhesion", "Positive Regulation of Leukocyte Cell-Cell Adhesion (GO:1903039)",
  "Cell Adhesion", "Substrate Adhesion-Dependent Cell Spreading (GO:0034446)",
  "Cell Death", "Negative Regulation of Apoptotic Process (GO:0043066)",
  "Cell Death", "Negative Regulation of Programmed Cell Death (GO:0043069)",
  "Cell Death", "Positive Regulation of Apoptotic Process (GO:0043065)",
  "Cell Death", "Positive Regulation of Programmed Cell Death (GO:0043068)",
  "Cell Differentiation", "Negative Regulation of Cell Differentiation (GO:0045596)",
  "Cell Differentiation", "Negative Regulation of Osteoclast Differentiation (GO:0045671)",
  "Cell Differentiation", "Positive Regulation of Cell Differentiation (GO:0045597)",
  "Cell Differentiation", "Positive Regulation of Osteoclast Differentiation (GO:0045672)",
  "Cell Differentiation", "Regulation of Dendritic Cell Differentiation (GO:2001198)",
  "Cell Motility", "Cell Chemotaxis (GO:0060326)",
  "Cell Motility", "Negative Regulation of Cell Migration (GO:0030336)",
  "Cell Motility", "Negative Regulation of Cell Motility (GO:2000146)",
  "Cell Motility", "Positive Regulation of Cell Migration (GO:0030335)",
  "Cell Motility", "Positive Regulation of Cell Motility (GO:2000147)",
  "Cell Proliferation", "Negative Regulation of Cell Population Proliferation (GO:0008285)",
  "Cell Proliferation", "Positive Regulation of Cell Population Proliferation (GO:0008284)",
  "Immune Response", "Cellular Response to Virus (GO:0098586)",
  "Immune Response", "Host-mediated Suppression of Viral Transcription (GO:0043922)",
  "Immune Response", "Negative Regulation of Cytokine Production (GO:0001818)",
  "Immune Response", "Negative Regulation of Defense Response (GO:0031348)",
  "Immune Response", "Negative Regulation of Immune Response (GO:0050777)",
  "Immune Response", "Negative Regulation of Inflammatory Response (GO:0050728)",
  "Immune Response", "Negative Regulation of Type II Interferon Production (GO:0032689)",
  "Immune Response", "Positive Regulation of Chemokine Production (GO:0032722)",
  "Immune Response", "Positive Regulation of Cytokine Production (GO:0001819)",
  "Immune Response", "Positive Regulation of Defense Response (GO:0031349)",
  "Immune Response", "Positive Regulation of Immune Response (GO:0050778)",
  "Immune Response", "Positive Regulation of Inflammatory Response (GO:0050729)",
  "Immune Response", "Positive Regulation of Interleukin-4 Production (GO:0032753)",
  "Immune Response", "Positive Regulation of Interleukin-6 Production (GO:0032755)",
  "Immune Response", "Positive Regulation of Type II Interferon Production (GO:0032729)",
  "Neuronal Function", "Potassium Ion Transmembrane Transport (GO:0071805)",
  "Neuronal Function", "Sensory Organ Development (GO:0007423)",
  "Neuronal Function", "Synapse Organization (GO:0050808)",
  "Signal Transduction", "Calcium Ion Homeostasis (GO:0055074)",
  "Signal Transduction", "Negative Regulation of SMAD Protein Signal Transduction (GO:0060392)",
  "Signal Transduction", "Pos Reg Phosphatidylinositol 3-Kinase/Protein Kinase B Signal Transduction (GO:0051897)",
  "Signal Transduction", "Positive Regulation of MAPK Cascade (GO:0043410)",
  "Signal Transduction", "Positive Regulation of SMAD Protein Signal Transduction (GO:0060391)",
  "Tcell Regulation", "Alpha-beta T Cell Activation (GO:0046631)",
  "Tcell Regulation", "Gamma-delta T Cell Activation (GO:0046629)",
  "Tcell Regulation", "Negative Regulation of Alpha-Beta T Cell Activation (GO:0046636)",
  "Tcell Regulation", "Negative Regulation of Lymphocyte Proliferation (GO:0050672)",
  "Tcell Regulation", "Negative Regulation of T Cell Activation (GO:0050868)",
  "Tcell Regulation", "Negative Regulation of T Cell Differentiation (GO:0045581)",
  "Tcell Regulation", "Negative Regulation of T Cell Mediated Cytotoxicity (GO:0001915)",
  "Tcell Regulation", "Negative Regulation of T Cell Mediated Immunity (GO:0002710)",
  "Tcell Regulation", "Negative Regulation of T Cell Proliferation (GO:0042130)",
  "Tcell Regulation", "NK T Cell Activation (GO:0051132)",
  "Tcell Regulation", "Positive Regulation of Alpha-Beta T Cell Activation (GO:0046635)",
  "Tcell Regulation", "Positive Regulation of Alpha-Beta T Cell Proliferation (GO:0046641)",
  "Tcell Regulation", "Positive Regulation of Lymphocyte Proliferation (GO:0050671)",
  "Tcell Regulation", "Positive Regulation of NK T Cell Activation (GO:0051135)",
  "Tcell Regulation", "Positive Regulation of T Cell Activation (GO:0050870)",
  "Tcell Regulation", "Positive Regulation of T Cell Cytokine Production (GO:0002726)",
  "Tcell Regulation", "Positive Regulation of T Cell Differentiation (GO:0045582)",
  "Tcell Regulation", "Positive Regulation of T Cell Migration (GO:2000406)",
  "Tcell Regulation", "Positive Regulation of T Cell Proliferation (GO:0042102)",
  "Vascular Regulation", "Artery Development (GO:0060840)",
  "Vascular Regulation", "Sprouting Angiogenesis (GO:0002040)",
  "Vascular Regulation", "Vasculogenesis (GO:0001570)",
  "Vascular Regulation", "Venous Blood Vessel Development (GO:0060841)"
)

gobp_sel <- gobp_all %>%
  filter(Adjusted.P.value < 0.05) %>%
  inner_join(term_groups, by = "Term") %>%
  relocate(Group, .after = List)
table(gobp_sel$List)                            # terms per list
table(gobp_sel$Group)                           # rows per group
setdiff(term_groups$Term, gobp_sel$Term)        # selected terms not significant in any list

wb <- createWorkbook()
addWorksheet(wb, "GO_BP_selected")
writeData(wb, "GO_BP_selected", gobp_sel, headerStyle = header_style)
freezePane(wb, "GO_BP_selected", firstRow = TRUE)
saveWorkbook(wb, "Enrichr_GOBP_selected.xlsx", overwrite = TRUE)



#### Gene annotation plots ####

#One figure per interactome, genes = every gene in the selected GO BP terms (gobp_sel) for that interactome
#x = ligands A-Z, then receptors A-Z; each half has a term group grid with one grid directly on top of it:
#  T cell genes  = dot plot in the 8 T cell clusters (hDRG_pass cells)
#  other genes   = cell groups (same hits and colours as the sankey tile strips)
#  term groups   = gene is coloured if it is in any selected term of that group, in any of the 5 lists
#Dot colour = mean expression, NOT scaled per gene (scale = FALSE), so genes can be compared to each other
term_cols <- c(
  "Cell Adhesion"        = "#882E72",
  "Cell Death"           = "#1965B0",
  "Cell Differentiation" = "#7BAFDE",
  "Cell Motility"        = "#4EB265",
  "Cell Proliferation"   = "#CAE0AB",
  "Immune Response"      = "#F7EE55",
  "Neuronal Function"    = "#F6C141",
  "Signal Transduction"  = "#F1932D",
  "Tcell Regulation"     = "#DC050C",
  "Vascular Regulation"  = "#72190E"
)

tcell_dots <- subset(hDRG_dots, subset = Tcell_paper_label %in% names(tclus_cols))

#Genes and term groups for one interactome ("fromT" or "toT")
get_term_genes <- function(prefix) {
  gobp_sel %>%
    filter(startsWith(as.character(List), prefix)) %>%
    separate_rows(Genes, sep = ";") %>%
    distinct(Group, gene = Genes)
}

# ---- Settings (1 x or y unit = one grid box; coord_fixed keeps the boxes square)
annot_cell   <- 0.18   # box size in the saved pdf (inches)
annot_tick   <- 0.25   # tick length
annot_txt    <- 2.8    # gene and row label size (8 pt)
annot_hdr    <- 3.9    # ligand / receptor header size
annot_left   <- 6.5    # x room for the row labels on the left
annot_right  <- 3.5    # x room for the row labels on the right
annot_top    <- 5.5    # y room above the tallest grid for gene labels and header
annot_bottom <- 3.5    # y room below the term grid for gene labels

#Pdf width: all genes + gap between ligands and receptors + label room + legend (inches)
annot_w <- function(genes, col_gap) {
  annot_cell * (n_distinct(genes$gene) + col_gap + annot_left + annot_right) + 1.2
}
annot_h <- annot_cell * (length(term_cols) + 8 + annot_top + annot_bottom) + 0.4

#t_side = which side holds the T cell genes ("ligand" or "receptor"): they get the dot plot,
#         the genes from other cells get the cell group grid (from hits)
#col_gap = space between the ligand and receptor halves, in boxes
plot_gene_annot <- function(term_genes, int_tbl, hits, t_side, role_labels, title, col_gap) {
  gene_tbl <- tibble(gene = sort(unique(term_genes$gene))) %>%
    mutate(side = ifelse(gene %in% int_tbl$Ligand, "ligand", "receptor"))
  n_lig <- sum(gene_tbl$side == "ligand")
  n_rec <- sum(gene_tbl$side == "receptor")
  gene_tbl <- gene_tbl %>%
    group_by(side) %>%
    mutate(x = row_number() + ifelse(side == "ligand", 0, n_lig + col_gap)) %>%
    ungroup()

  #Row positions: term grid at the bottom, the two upper grids sit directly on it
  n_term  <- length(term_cols)
  term_y  <- setNames(rev(seq_len(n_term)), names(term_cols))
  t_rows  <- names(tclus_cols)
  grp_rows <- names(group_cols)
  t_y     <- setNames(n_term + rev(seq_along(t_rows)), t_rows)
  grp_y   <- setNames(n_term + rev(seq_along(grp_rows)), grp_rows)
  other_side <- setdiff(c("ligand", "receptor"), t_side)
  t_genes    <- filter(gene_tbl, side == t_side)
  other_genes <- filter(gene_tbl, side == other_side)

  # 1. Grid boxes
  term_df <- crossing(gene_tbl, row = names(term_cols)) %>%
    left_join(term_genes %>% transmute(gene, row = Group, hit = TRUE), by = c("gene", "row")) %>%
    mutate(y = term_y[row], fill = ifelse(coalesce(hit, FALSE), term_cols[row], "white"))
  grp_df <- crossing(other_genes, row = grp_rows) %>%
    left_join(hits %>% transmute(gene = as.character(gene), row = cell_group, hit),
              by = c("gene", "row")) %>%
    mutate(y = grp_y[row], fill = ifelse(coalesce(hit, FALSE), group_cols[row], "white"))
  dot_grid <- crossing(t_genes, row = t_rows) %>%
    mutate(y = t_y[row], fill = "white")
  tiles <- bind_rows(term_df, grp_df, dot_grid)

  # 2. Dots
  dots <- DotPlot(tcell_dots, features = t_genes$gene,
                  group.by = "Tcell_paper_label", scale = FALSE)$data %>%
    transmute(gene = as.character(features.plot), row = as.character(id),
              expr = avg.exp.scaled, pct = pct.exp) %>%
    left_join(t_genes, by = "gene") %>%
    mutate(y = t_y[row])

  # 3. Black boxes around each grid (shared edge = one line, same thickness as the outer box)
  x_rng <- list(ligand   = c(0.5, n_lig + 0.5),
                receptor = c(n_lig + col_gap + 0.5, n_lig + col_gap + n_rec + 0.5))
  top_of <- c(n_term + 0.5 + length(t_rows), n_term + 0.5 + length(grp_rows))
  names(top_of) <- c(t_side, other_side)
  boxes <- tibble(xmin = c(x_rng$ligand[1], x_rng$receptor[1], x_rng$ligand[1], x_rng$receptor[1]),
                  xmax = c(x_rng$ligand[2], x_rng$receptor[2], x_rng$ligand[2], x_rng$receptor[2]),
                  ymin = c(0.5, 0.5, n_term + 0.5, n_term + 0.5),
                  ymax = c(n_term + 0.5, n_term + 0.5, top_of[["ligand"]], top_of[["receptor"]]))

  # 4. Gene labels and ticks: bottom of the term grid, top of the upper grids
  bottom_lab <- gene_tbl %>% mutate(y = 0.5)
  top_lab    <- gene_tbl %>% mutate(y = top_of[side])

  # 5. Row labels and ticks: left grids on the left, upper right grid on the right
  row_labs <- function(y, labels, side) {
    tibble(label = labels, y = unname(y),
           x0 = if (side == "ligand") x_rng$ligand[1] else x_rng$receptor[2],
           dir = if (side == "ligand") -1 else 1)
  }
  upper_labs <- function(sd) {
    if (sd == t_side) row_labs(t_y, tclus_labels, sd) else row_labs(grp_y, grp_rows, sd)
  }
  labs_df <- bind_rows(row_labs(term_y, names(term_cols), "ligand"),
                       upper_labs("ligand"), upper_labs("receptor"))

  # 6. Headers above each half
  hdr <- tibble(label = role_labels,
                x = c(mean(x_rng$ligand), mean(x_rng$receptor)),
                y = c(top_of[["ligand"]], top_of[["receptor"]]) + annot_top - 1.2)

  ggplot() +
    geom_tile(data = tiles, aes(x = x, y = y, fill = I(fill)),
              width = 1, height = 1, colour = "grey80", linewidth = 0.3) +
    geom_point(data = dots, aes(x = x, y = y, colour = expr, size = pct)) +
    geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = NA, colour = "black", linewidth = 0.8) +
    #Gene ticks and labels
    geom_segment(data = bottom_lab, aes(x = x, xend = x, y = y, yend = y - annot_tick),
                 colour = "black", linewidth = 0.4) +
    geom_segment(data = top_lab, aes(x = x, xend = x, y = y, yend = y + annot_tick),
                 colour = "black", linewidth = 0.4) +
    geom_text(data = bottom_lab, aes(x = x, y = y - annot_tick - 0.15, label = gene),
              angle = 45, hjust = 1, vjust = 0.5, size = annot_txt, fontface = "italic", colour = "black") +
    geom_text(data = top_lab, aes(x = x, y = y + annot_tick + 0.15, label = gene),
              angle = 45, hjust = 0, vjust = 0.5, size = annot_txt, fontface = "italic", colour = "black") +
    #Row ticks and labels
    geom_segment(data = labs_df, aes(x = x0, xend = x0 + dir * annot_tick, y = y, yend = y),
                 colour = "black", linewidth = 0.4) +
    geom_text(data = labs_df, aes(x = x0 + dir * (annot_tick + 0.15), y = y, label = label,
                                  hjust = ifelse(dir < 0, 1, 0)),
              size = annot_txt, colour = "black") +
    geom_text(data = hdr, aes(x = x, y = y, label = label),
              size = annot_hdr, fontface = "bold", colour = "black") +
    scale_color_gradientn(
      name    = "Mean Expr.",
      colours = c("#FFF9C4", "#F7EE55", "#F6C141",
                  "#F1932D", "#E8601C", "#DC050C", "#72190E")
    ) +
    scale_size(name = "% Expressed", range = c(0, 3.5)) +
    coord_fixed(xlim = c(0.5 - annot_left, x_rng$receptor[2] + annot_right),
                ylim = c(0.5 - annot_bottom, n_term + 8.5 + annot_top),
                expand = FALSE, clip = "off") +
    labs(title = title) +
    theme_void(base_size = 10) +
    theme(text = element_text(colour = "black"),
          plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(5, 5, 5, 5))
}

# ---- From T: dots for the T cell ligands, cell groups for the receptors ----
genes_annot_fromT <- get_term_genes("fromT")
p_annot_fromT <- plot_gene_annot(genes_annot_fromT, int_fromT, hits_fromT, "ligand",
                                 c("Ligands (T cells)", "Receptors (other cells)"),
                                 "T cell ligand → receptor interactions", col_gap = 0.4)
p_annot_fromT
ggsave("Tcell_gene_annot_fromT.svg", p_annot_fromT, height = annot_h,
       width = annot_w(genes_annot_fromT, 0.4))

# ---- To T: cell groups for the ligands, dots for the T cell receptors ----
#Wider gap: the last ligand labels lean right, into the space beside the taller dot plot
genes_annot_toT <- get_term_genes("toT")
p_annot_toT <- plot_gene_annot(genes_annot_toT, int_toT, hits_toT, "receptor",
                               c("Ligands (other cells)", "Receptors (T cells)"),
                               "Ligand → T cell receptor interactions", col_gap = 3)
p_annot_toT
ggsave("Tcell_gene_annot_toT.svg", p_annot_toT, height = annot_h,
       width = annot_w(genes_annot_toT, 3))



#### Sex difference dot plots ####

#Genes and cell types = those with MAST padj < 0.05 (F v M) in the data_Other_rec / data_Other_lig sheets,
#  which match the SEXDIFF and ENR_SEX genes in the from T receptors / to T ligands
#Only significant rows get a dot; an empty box = not significant or not tested in that cell type
#Colour = L2FC.F (> 0 = up in F), size = -log10(MAST padj) capped at 20; same scales in both plots
sex_lfc_max <- 0.75
sex_p_cap   <- 20
sex_cell    <- 0.18   # box size (inches); fixed so the plot is the same scale in both figures

plot_sex_dots <- function(sheet, title) {
  d <- read_excel("6_interactome_data/Interactome_data.xlsx", sheet = sheet)
  hits <- filter(d, MASTpadj.F < 0.05)
  genes <- sort(unique(hits$gene))
  cts   <- sort(unique(hits$celltype))
  dots <- hits %>%
    mutate(logp = pmin(-log10(MASTpadj.F), sex_p_cap))
  ct_groups <- distinct(d, celltype, celltype_group) %>% filter(celltype %in% cts)

  sex_theme <- theme_minimal(base_size = 8) +
    theme(text = element_text(colour = "black"),
          legend.key.size = unit(0.14, "in"),
          legend.spacing.y = unit(4, "pt"),
          axis.title = element_blank(),
          axis.text.y = element_text(colour = "black"),
          axis.ticks = element_line(colour = "black", linewidth = 0.4),
          axis.ticks.length = unit(3, "pt"),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
          panel.grid = element_blank())

  #One col grid next to the cell type names: colour = cell group of that cell type
  p_ct <- ggplot(ct_groups, aes(x = "Cell group", y = factor(celltype, levels = rev(cts)), fill = celltype_group)) +
    geom_tile(colour = "grey80", linewidth = 0.3) +
    scale_fill_manual(values = group_cols, guide = "none") +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    sex_theme +
    theme(axis.text.x = element_text(colour = "black", angle = 45, hjust = 1, vjust = 1))

  p_dot <- ggplot(dots, aes(x = factor(gene, levels = genes), y = factor(celltype, levels = rev(cts)))) +
    geom_tile(data = crossing(gene = genes, celltype = cts), fill = "white",
              colour = "grey80", linewidth = 0.3) +
    geom_point(aes(fill = L2FC.F, size = logp), shape = 21, colour = "grey30", stroke = 0.2) +
    scale_fill_gradient2(name = "Log2(FC)\nF v. M", low = "#1965B0", mid = "white", high = "#DC050C",
                         midpoint = 0, limits = c(-sex_lfc_max, sex_lfc_max)) +
    scale_size_area(name = "-log10(padj)", max_size = 4.2, limits = c(0, sex_p_cap),
                    breaks = c(1.3, 5, 10, 15, 20),
                    labels = c("1.3", "5", "10", "15", "20+")) +
    guides(fill = guide_colourbar(barheight = unit(0.55, "in"), barwidth = unit(0.12, "in"))) +
    scale_x_discrete(expand = c(0, 0), drop = FALSE) +
    scale_y_discrete(expand = c(0, 0), drop = FALSE) +
    coord_cartesian(clip = "off") +
    sex_theme +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.x = element_text(face = "italic", colour = "black", angle = 45, hjust = 1, vjust = 1))

  p_ct + p_dot +
    plot_layout(widths = unit(c(1, length(genes)) * sex_cell, "in"),
                heights = unit(length(cts) * sex_cell, "in"), guides = "collect") +
    plot_annotation(title = title, theme = theme(plot.title = element_text(size = 10)))
}

p_sex_rec <- plot_sex_dots("data_Other_rec", "Sex differences: receptors (from T)")
p_sex_lig <- plot_sex_dots("data_Other_lig", "Sex differences: ligands (to T)")
p_sex_rec
p_sex_lig
#Save at the plot's own size, so there is no empty margin (measured on a temporary device)
save_fit <- function(p, file) {
  cairo_pdf(tempfile(fileext = ".pdf"))
  g <- patchworkGrob(p)
  w <- sum(sapply(seq_along(g$widths),  function(i) grid::convertWidth(g$widths[i], "in", valueOnly = TRUE)))
  h <- sum(sapply(seq_along(g$heights), function(i) grid::convertHeight(g$heights[i], "in", valueOnly = TRUE)))
  dev.off()
  ggsave(file, p, width = w, height = h)
}
save_fit(p_sex_rec, "Tcell_sex_dots_rec_fromT.svg")
save_fit(p_sex_lig, "Tcell_sex_dots_lig_toT.svg")



#### GO BP term heatmap ####

#Selected GO BP terms (gobp_sel) that are significant in that interactome's lists, sorted by category then term
#Left grid = category (term_cols, from Gene annotation plots); right grid = -log10(adj p) of the term per cell group
#White = term not significant (adj p >= 0.05) in that cell group; colour capped at term_p_cap, same scale in both plots
term_cell  <- 0.15   # box size (inches)
term_p_cap <- 10

#Short term names for the plot: name (+Reg. / -Reg.) - GO ID
term_labels <- tribble(
  ~Term, ~Label,
  "Alpha-beta T Cell Activation (GO:0046631)", "αβ T Cell Activation - 0046631",
  "Artery Development (GO:0060840)", "Artery Development - 0060840",
  "Calcium Ion Homeostasis (GO:0055074)", "Calcium Ion Homeostasis - 0055074",
  "Cell Chemotaxis (GO:0060326)", "Cell Chemotaxis - 0060326",
  "Cell-cell Junction Organization (GO:0045216)", "Cell-cell Junction Organization - 0045216",
  "Cellular Response to Virus (GO:0098586)", "Cellular Response to Virus - 0098586",
  "Gamma-delta T Cell Activation (GO:0046629)", "γδ T Cell Activation - 0046629",
  "Host-mediated Suppression of Viral Transcription (GO:0043922)", "Host Suppression of Viral Transcription - 0043922",
  "Negative Regulation of Alpha-Beta T Cell Activation (GO:0046636)", "αβ T Cell Activation (-Reg.) - 0046636",
  "Negative Regulation of Apoptotic Process (GO:0043066)", "Apoptotic Process (-Reg.) - 0043066",
  "Negative Regulation of Cell Adhesion (GO:0007162)", "Cell Adhesion (-Reg.) - 0007162",
  "Negative Regulation of Cell Differentiation (GO:0045596)", "Cell Differentiation (-Reg.) - 0045596",
  "Negative Regulation of Cell Migration (GO:0030336)", "Cell Migration (-Reg.) - 0030336",
  "Negative Regulation of Cell Motility (GO:2000146)", "Cell Motility (-Reg.) - 2000146",
  "Negative Regulation of Cell Population Proliferation (GO:0008285)", "Cell Population Proliferation (-Reg.) - 0008285",
  "Negative Regulation of Cytokine Production (GO:0001818)", "Cytokine Production (-Reg.) - 0001818",
  "Negative Regulation of Defense Response (GO:0031348)", "Defense Response (-Reg.) - 0031348",
  "Negative Regulation of Immune Response (GO:0050777)", "Immune Response (-Reg.) - 0050777",
  "Negative Regulation of Inflammatory Response (GO:0050728)", "Inflammatory Response (-Reg.) - 0050728",
  "Negative Regulation of Leukocyte Cell-Cell Adhesion (GO:1903038)", "Leukocyte Cell-Cell Adhesion (-Reg.) - 1903038",
  "Negative Regulation of Lymphocyte Proliferation (GO:0050672)", "Lymphocyte Proliferation (-Reg.) - 0050672",
  "Negative Regulation of Osteoclast Differentiation (GO:0045671)", "Osteoclast Differentiation (-Reg.) - 0045671",
  "Negative Regulation of Programmed Cell Death (GO:0043069)", "Programmed Cell Death (-Reg.) - 0043069",
  "Negative Regulation of SMAD Protein Signal Transduction (GO:0060392)", "SMAD Protein Signal Transduction (-Reg.) - 0060392",
  "Negative Regulation of T Cell Activation (GO:0050868)", "T Cell Activation (-Reg.) - 0050868",
  "Negative Regulation of T Cell Differentiation (GO:0045581)", "T Cell Differentiation (-Reg.) - 0045581",
  "Negative Regulation of T Cell Mediated Cytotoxicity (GO:0001915)", "T Cell Mediated Cytotoxicity (-Reg.) - 0001915",
  "Negative Regulation of T Cell Mediated Immunity (GO:0002710)", "T Cell Mediated Immunity (-Reg.) - 0002710",
  "Negative Regulation of T Cell Proliferation (GO:0042130)", "T Cell Proliferation (-Reg.) - 0042130",
  "Negative Regulation of Type II Interferon Production (GO:0032689)", "Type II Interferon Production (-Reg.) - 0032689",
  "NK T Cell Activation (GO:0051132)", "NK T Cell Activation - 0051132",
  "Pos Reg Phosphatidylinositol 3-Kinase/Protein Kinase B Signal Transduction (GO:0051897)", "PI3K/Akt Signal Transduction (+Reg.) - 0051897",
  "Positive Regulation of Alpha-Beta T Cell Activation (GO:0046635)", "αβ T Cell Activation (+Reg.) - 0046635",
  "Positive Regulation of Alpha-Beta T Cell Proliferation (GO:0046641)", "αβ T Cell Proliferation (+Reg.) - 0046641",
  "Positive Regulation of Apoptotic Process (GO:0043065)", "Apoptotic Process (+Reg.) - 0043065",
  "Positive Regulation of Cell Adhesion (GO:0045785)", "Cell Adhesion (+Reg.) - 0045785",
  "Positive Regulation of Cell Differentiation (GO:0045597)", "Cell Differentiation (+Reg.) - 0045597",
  "Positive Regulation of Cell Migration (GO:0030335)", "Cell Migration (+Reg.) - 0030335",
  "Positive Regulation of Cell Motility (GO:2000147)", "Cell Motility (+Reg.) - 2000147",
  "Positive Regulation of Cell Population Proliferation (GO:0008284)", "Cell Population Proliferation (+Reg.) - 0008284",
  "Positive Regulation of Chemokine Production (GO:0032722)", "Chemokine Production (+Reg.) - 0032722",
  "Positive Regulation of Cytokine Production (GO:0001819)", "Cytokine Production (+Reg.) - 0001819",
  "Positive Regulation of Defense Response (GO:0031349)", "Defense Response (+Reg.) - 0031349",
  "Positive Regulation of Immune Response (GO:0050778)", "Immune Response (+Reg.) - 0050778",
  "Positive Regulation of Inflammatory Response (GO:0050729)", "Inflammatory Response (+Reg.) - 0050729",
  "Positive Regulation of Interleukin-4 Production (GO:0032753)", "Interleukin-4 Production (+Reg.) - 0032753",
  "Positive Regulation of Interleukin-6 Production (GO:0032755)", "Interleukin-6 Production (+Reg.) - 0032755",
  "Positive Regulation of Leukocyte Cell-Cell Adhesion (GO:1903039)", "Leukocyte Cell-Cell Adhesion (+Reg.) - 1903039",
  "Positive Regulation of Lymphocyte Proliferation (GO:0050671)", "Lymphocyte Proliferation (+Reg.) - 0050671",
  "Positive Regulation of MAPK Cascade (GO:0043410)", "MAPK Cascade (+Reg.) - 0043410",
  "Positive Regulation of NK T Cell Activation (GO:0051135)", "NK T Cell Activation (+Reg.) - 0051135",
  "Positive Regulation of Osteoclast Differentiation (GO:0045672)", "Osteoclast Differentiation (+Reg.) - 0045672",
  "Positive Regulation of Programmed Cell Death (GO:0043068)", "Programmed Cell Death (+Reg.) - 0043068",
  "Positive Regulation of SMAD Protein Signal Transduction (GO:0060391)", "SMAD Protein Signal Transduction (+Reg.) - 0060391",
  "Positive Regulation of T Cell Activation (GO:0050870)", "T Cell Activation (+Reg.) - 0050870",
  "Positive Regulation of T Cell Cytokine Production (GO:0002726)", "T Cell Cytokine Production (+Reg.) - 0002726",
  "Positive Regulation of T Cell Differentiation (GO:0045582)", "T Cell Differentiation (+Reg.) - 0045582",
  "Positive Regulation of T Cell Migration (GO:2000406)", "T Cell Migration (+Reg.) - 2000406",
  "Positive Regulation of T Cell Proliferation (GO:0042102)", "T Cell Proliferation (+Reg.) - 0042102",
  "Positive Regulation of Type II Interferon Production (GO:0032729)", "Type II Interferon Production (+Reg.) - 0032729",
  "Potassium Ion Transmembrane Transport (GO:0071805)", "K+ Transmembrane Transport - 0071805",
  "Regulation of Dendritic Cell Differentiation (GO:2001198)", "Dendritic Cell Differentiation (Reg.) - 2001198",
  "Sensory Organ Development (GO:0007423)", "Sensory Organ Development - 0007423",
  "Sprouting Angiogenesis (GO:0002040)", "Sprouting Angiogenesis - 0002040",
  "Substrate Adhesion-Dependent Cell Spreading (GO:0034446)", "Substrate Adhesion-Dependent Cell Spreading - 0034446",
  "Synapse Organization (GO:0050808)", "Synapse Organization - 0050808",
  "Vasculogenesis (GO:0001570)", "Vasculogenesis - 0001570",
  "Venous Blood Vessel Development (GO:0060841)", "Venous Blood Vessel Development - 0060841"
)

plot_term_heat <- function(prefix, title) {
  d <- gobp_sel %>%
    filter(startsWith(as.character(List), prefix)) %>%
    mutate(cell_group = sub(paste0(prefix, "_"), "", as.character(List), fixed = TRUE),
           logp = pmin(-log10(Adjusted.P.value), term_p_cap))
  #Alphabetical by short name within each category: no direction, then +Reg., then -Reg. of the same term
  #Greek letters sort as their names (alpha, gamma)
  terms <- d %>%
    distinct(Group, Term) %>%
    left_join(term_labels, by = "Term") %>%
    mutate(sort_name = sub(" (\\(|- ).*$", "", Label),
           sort_name = sub("αβ", "alpha", sort_name),
           sort_name = sub("γδ", "gamma", sort_name),
           has_reg = grepl("Reg.)", Label, fixed = TRUE)) %>%
    arrange(Group, tolower(sort_name), has_reg, Label)
  term_lv <- rev(terms$Term)   # first term on top

  box_theme <- theme_minimal(base_size = 8) +
    theme(text = element_text(colour = "black"),
          legend.key.size = unit(0.14, "in"),
          axis.title = element_blank(),
          axis.text = element_text(colour = "black"),
          axis.text.x.top = element_text(colour = "black", angle = 45, hjust = 0, vjust = 0),
          axis.ticks = element_line(colour = "black", linewidth = 0.4),
          axis.ticks.length = unit(3, "pt"),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
          panel.grid = element_blank())

  p_cat <- ggplot(terms, aes(x = "Category", y = factor(Term, levels = term_lv), fill = Group)) +
    geom_tile(colour = "grey80", linewidth = 0.3) +
    scale_fill_manual(name = "Category", values = term_cols) +
    scale_x_discrete(expand = c(0, 0), position = "top") +
    scale_y_discrete(expand = c(0, 0), labels = setNames(term_labels$Label, term_labels$Term)) +
    box_theme

  heat_df <- crossing(Term = terms$Term, cell_group = names(group_cols)) %>%
    left_join(d %>% select(Term, cell_group, logp), by = c("Term", "cell_group"))
  p_heat <- ggplot(heat_df, aes(x = cell_group, y = factor(Term, levels = term_lv), fill = logp)) +
    geom_tile(colour = "grey80", linewidth = 0.3) +
    scale_fill_gradientn(name = "-log10(adj p)", na.value = "white",
                         limits = c(-log10(0.05), term_p_cap),
                         breaks = c(2, 4, 6, 8, term_p_cap),
                         labels = c("2", "4", "6", "8", paste0(term_p_cap, "+")),
                         colours = c("#FFF9C4", "#F7EE55", "#F6C141",
                                     "#F1932D", "#E8601C", "#DC050C", "#72190E")) +
    guides(fill = guide_colourbar(barheight = unit(0.8, "in"), barwidth = unit(0.12, "in"))) +
    scale_x_discrete(expand = c(0, 0), position = "top") +
    scale_y_discrete(expand = c(0, 0)) +
    box_theme +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

  p_cat + p_heat +
    plot_layout(widths = unit(c(1, 5) * term_cell, "in"),
                heights = unit(nrow(terms) * term_cell, "in"), guides = "collect") +
    plot_annotation(title = title)
}

p_term_heat_fromT <- plot_term_heat("fromT", "GO BP terms: T cell ligand → receptor interactions")
p_term_heat_toT <- plot_term_heat("toT", "GO BP terms: ligand → T cell receptor interactions")
p_term_heat_fromT
p_term_heat_toT
save_fit(p_term_heat_fromT, "Tcell_GOBP_heatmap_fromT.svg")
save_fit(p_term_heat_toT,   "Tcell_GOBP_heatmap_toT.svg")

