
#Put all SONAR results into 1 table
#Using run2 results

#Libraries
library(openxlsx)
library(stringr)
library(plyr)
library(ggplot2)

#Get results files list
results_files <- list.files(path = './', pattern = "results.txt")

#Start final table
compiled <- data.frame(read.table(results_files[1], sep = ',')[c(1),])
compiled$species <- ''
compiled$sample <- ''
compiled$barcode <- ''
compiled <- compiled[-c(1),]

#Loop per file
for(result in results_files){
  
  #sample name
  sample <- str_replace(result, '.SONAR.results.txt', '')
  
  #species name
  species <- 'homo_sapiens'
  if(str_detect( sample, pattern = 'anubis')){ species <- 'papio_anubis' }
  if(str_detect( sample, pattern = 'scrofa')){ species <- 'sus_scrofa' }
  if(str_detect( sample, pattern = 'fascicularis')){ species <- 'macaca_fascicularis' }
  if(str_detect( sample, pattern = 'mulatta')){ species <- 'macaca_mulatta' }
  sample <- str_replace(sample, paste0(species,'_'), '')
  resultTab <- data.frame(read.table(result, sep = ','))
  resultTab$species <- species
  resultTab$sample <- sample
  resultTab$barcode <- rownames(resultTab)
  compiled <- rbind( compiled, resultTab )
  
}

#Write to file
write.xlsx( compiled, 'compiledResults.xlsx')