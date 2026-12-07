
getwd()

# set working directory to the folder containing this script
#setwd("path/to/code_ship_orthology")
getwd()



list.files()
#file.info(list.files())




  # Basic way
df <- read.delim("sn_matrixGenes.tsv")
head(df)
# Equivalent with read.table (explicitly setting sep = "\t")
#df <- read.table("your_file.tsv", sep = "\t", header = TRUE)

# If your file has no header row
#df <- read.delim("your_file.tsv", header = FALSE)





# install if not already
#install.packages("writexl")

library(writexl)




# Add empty columns (initialized as NA)
#df$pig    <- NA
#df$nhp   <- NA
df$conserved <- NA

head(df)
# read genes for NHP (non human primates) 
# Reads CSV with header row
pig <- read.csv("final_orthologous_genes_pig_seurat_human_hcgn.csv")
head(pig)

nhp <- read.csv("ortho_gene_names_human_nhp.csv")
head(nhp)



library(dplyr)

df <- df %>%
  left_join(pig %>% select(human_symbol, pig_symbol),
            by = c("enrGenes" = "human_symbol")) %>%
  rename(pig = pig_symbol)



df <- df %>%
  left_join(nhp %>% select(human_gene, nhp_gene),
            by = c("enrGenes" = "human_gene")) %>%
  rename(nhp = nhp_gene)


df <- df %>%
  mutate(conserved = enrGenes == pig & enrGenes == nhp)

head(df)

percent_conserved <- mean(df$conserved, na.rm = TRUE) * 100
print(percent_conserved)


match_outright <- sum(df$conserved, na.rm = TRUE)      # number of TRUE entries
total <- nrow(df)                             # total number of rows
print("percent with explicit match: ")
print(match_outright/total * 100)


# write to Excel
write_xlsx(df, "sn_matrixGenes-orthologs.xlsx")






