# Define functions
saveThePlot <- function(plot, path, w = 8, h = 6) {
  for(fileformat in c("pdf", "tiff")) {
    ggsave(paste0(path, ".", fileformat), 
           device = fileformat, width = w, height = h)   
  }
}