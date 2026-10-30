rm(list = ls())

################
# dependencies #
################
library(dplyr)

results_folder <- paste0(getwd(), "/Results" )  
if (!file.exists(results_folder)) {
  dir.create(results_folder)
}


######################
# Variables          #
# adapt for own data #
######################
path <- "/path/to/cellsegmentation/data"



##########
# Script #
##########
samples <- list.files(path,  full.names = TRUE)    
all_cells <- data.frame()
metadata <- data.frame()

for (i in 1:length(samples)) {
  print(samples[i])

  expres <- read.csv(paste0(samples[i],"/cell_info/cell_expression_mean.csv"), header = TRUE, sep = ",")
  morph <- read.csv(paste0(samples[i],"/cell_info/morphology.csv"), header = TRUE, sep = ",")
  #print(paste0("expres contains nrow:", nrow(expres), " vs ", nrow(morph), " for morph"))
  
  expres$UID <- paste(expres$mask, expres$Label, sep = "_")
  morph$UID <- paste(morph$Mask_Name, morph$Label, sep = "_")
  merge <- merge(morph, expres, by = 'UID')
  merge$roi <- basename(samples[i])
  
  all_cells <- bind_rows(all_cells, merge, .id = "source")
  metadata <- rbind(metadata, basename(samples[i]))
}

names(metadata)[1] <- "roi"
colnames(all_cells)[12:ncol(all_cells)] <- sub("\\..*", "", colnames(all_cells)[12:ncol(all_cells)])

metadata$sample <- NA
metadata$group <- NA

save(all_cells, file = paste0(results_folder, "/01_all_cells_no_metadata.RData"))
write.csv2(metadata, paste0(results_folder, "/01_sample_info.csv"), row.names = FALSE)

