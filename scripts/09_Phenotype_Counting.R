################
# dependencies #
################
library(stringr)
library(dplyr)

source("./Scripts/06_Variables.R")
load(paste0(results_folder, "/05_all_cells_final.RData"))
load(paste0(results_folder, "/02_metadata_roi.Rdata"))
load(paste0(results_folder, "/02_metadata_sample.Rdata"))

#############
# Variables #
#############

level <- "lvl_2_minor"  #this can be adapted to the different levels: lvl_0_compartment, lvl_1_major,lvl_2_minor or lvl_3_detailed



##########
# Script #
##########
phenotype_list <- all_cells_combined %>% count(.data[[level]]) 
pheno_names <- phenotype_list[[level]]
pheno_names_rep <- str_replace_all(pheno_names,"\\+","_plus_") #note: as the plus isn't recognized, the name is changed to cotain a 'plus' instead of +...
rm(pheno_counts)
pheno_counts <- data.frame()
ROIs <- unique(all_cells_combined$roi)

#loop through all files and count each phenotype, these are combined into one 'phenocountscomb' file
for (j in 1:length(unique(all_cells_combined$roi))) { 
  
  ROI_name <- ROIs[j]
  rm(all_cells_subset)
  all_cells_subset <- all_cells_combined %>% filter(roi == ROI_name)
  all_cells_subset[[level]] <- str_replace_all(all_cells_subset[[level]],"\\+","_plus_")
  
  for (t in 1:length(pheno_names_rep)) { 
    
    pheno <- pheno_names_rep[t]
    
    count <- sum(all_cells_subset[[level]] == pheno)
    count_pheno <- data.frame(count, pheno, ROI_name)
    pheno_counts<- rbind(pheno_counts, count_pheno)  
    
  }
  
  print (paste0("counted"," ", ROI_name))
}

print("looped")

#change the 'plus' back to '+' and transform the counts to counts per sample instead of per ROI
pheno_counts$pheno <- str_replace_all(pheno_counts$pheno,"_plus_","+")
pheno_counts <- pheno_counts %>% rename("roi" = ROI_name)
pheno_counts <-inner_join(pheno_counts, metadata, by = c("roi"))

pheno_counts <- pheno_counts %>% filter(!grepl(rois_to_exclude, roi)) 

pheno_counts_sample <- pheno_counts %>%
  group_by(pheno, sample) %>%
  summarise(totalsample = sum(count, na.rm=TRUE),
            meansample = mean(count, na.rm=TRUE))

pheno_counts_sample <-inner_join(pheno_counts_sample, metadata_sample, by = c("sample"))
#pheno_counts_sample$meansample_corrected <- pheno_counts_sample$totalsample/(pheno_counts_sample$total_tissuesize/1000000)

save(pheno_counts_sample, file = paste0(results_folder, "/09_", level, "_counts_sample.RData"))
save(pheno_counts, file = paste0(results_folder, "/09_", level, "_counts_image.RData"))
print("saved phenotype counts")


