

### load
#install.packages("readxl")  # if not already installed
library(readxl)

# set working directory to the folder containing this script
#setwd("path/to/code_ship_orthology")
celltypedf <- read_excel("markers_results_FILT.xlsx")
head(celltypedf)

orthology <- read_excel("sn_matrixGenes-orthologs.xlsx")
head(orthology)

orthology$ph <- FALSE
orthology$nh <- FALSE
orthology$pn <- FALSE
head(orthology)

orthology$ph <- orthology$enrGenes == orthology$pig
orthology$nh <- orthology$enrGenes == orthology$nhp
orthology$pn <- orthology$nhp == orthology$pig
head(orthology)


head(orthology)

#install.packages("writexl")
library(writexl)

write_xlsx(orthology, "orthology_matches.xlsx")

clustersdf <- celltypedf[, c("cluster", "gene")]


### 
library(dplyr)

clustersdf <- clustersdf %>%
  left_join(
    orthology %>% select(enrGenes, conserved, nh, ph, pn),
    by = c("gene" = "enrGenes")
  )
head(clustersdf)
write_xlsx(clustersdf, "clustersdf.xlsx")

library(dplyr)

cluster_false_counts <- clustersdf %>%
  group_by(cluster) %>%
  summarise(num_conserved_false = sum(conserved == FALSE, na.rm = TRUE))
head(cluster_false_counts)

library(dplyr)

cluster_stats <- clustersdf %>%
  group_by(cluster) %>%
  summarise(
    genes = n(),
    cons_false = sum(conserved == FALSE, na.rm = TRUE),# / n() * 100,
    nh_f = sum(nh == FALSE, na.rm = TRUE),# / n() * 100,
    ph_f = sum(ph == FALSE, na.rm = TRUE),# / n() * 100,
    pn_f = sum(pn == FALSE, na.rm = TRUE),# / n() * 100,
    
    cons_f_na = sum(is.na(conserved) | conserved == FALSE),# / n() * 100,
    nh_f_na = sum(is.na(nh) | nh == FALSE),# / n() * 100,
    ph_f_na = sum(is.na(ph) | ph == FALSE),# / n() * 100,
    pn_f_na = sum(is.na(ph) | ph == FALSE),# / n() * 100
    
  )
print(cluster_stats)


library(openxlsx)

# Load existing workbook (or create new if it doesn't exist)
wb <- createWorkbook()          # if you want a new workbook
# OR: wb <- loadWorkbook("clustersdf.xlsx")  # if you want to add to an existing file

# Add the first sheet (clustersdf)
addWorksheet(wb, "clustersdf")
writeData(wb, "clustersdf", clustersdf)

# Add the second sheet (cluster_stats)
addWorksheet(wb, "cluster_stats")
writeData(wb, "cluster_stats", cluster_stats)

# Save the workbook
saveWorkbook(wb, "clustersdf.xlsx", overwrite = TRUE)


