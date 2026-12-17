library(adegenet)
library(adegraphics)
library(vcfR)
library(pegas)
library(StAMPP)
library(gplots)
library(ape)
library(dplyr)
library(data.table)
library(cowplot)
library(gridGraphics)
library(grid)
library(ggplot2)
library(factoextra)
library(poppr)
library(dartR)
library(pheatmap)
source("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/RangeExpansion/adegenet_functions_VH.R")   #read in function for faster calculation of PCA (also at the end of the extended version of this tutotrial)

##############################
### IMPORT SNP data from VCF 
##############################

setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/RangeExpansion/ALP")
vcf <- read.vcfR("ALP_minDP8_maxDP200_R80var_OG_LD.vcf.gz")      # 48887 SNPs
head(vcf)               #check
vcf@fix[1:10,1:5]      #check

### convert to genlight
aa.genlight <- vcfR2genlight.tetra(vcf)
pop(aa.genlight)<-substr(indNames(aa.genlight),5,9)               # add pop names: here pop names are first 5 chars of ind name


# Extract genotype matrix (individuals x loci)
geno_mat <- as.matrix(aa.genlight)

# Replace NAs with '?'
geno_mat[is.na(geno_mat)] <- '?'

# Add individual names at the start of each row
geno_df <- data.frame(ID = indNames(aa.genlight), geno_mat, check.names = FALSE)

# Combine into the desired comma-separated format
lines <- apply(geno_df, 1, function(x) paste(x, collapse = ","))

# Write to a file
writeLines(lines, "ALP_genotypes.snapp")


# write locations file
metadat = read.csv("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Samples/Samples_noOG.csv", sep = ";")
metadat_sub = metadat[match(indNames(aa.genlight), metadat$Sample), ]

# compute mean site coordinates
pop_coords <- metadat_sub %>%
  group_by(Site) %>%
  summarise(
    mean_lon = mean(Longitude, na.rm=TRUE),
    mean_lat = mean(Latitude, na.rm=TRUE)
  )

metadat_sub = merge(metadat_sub, pop_coords, by.x = "Site", by.y = "Site", all.x = TRUE)
locs = metadat_sub %>% select(Sample, mean_lat, mean_lon)
colnames(locs) = c("id", "latitude", "longitude")
locs$region = "REGION_1"
locs$pop = metadat_sub[match(locs$id, metadat_sub$Sample), "Site"]


write.csv(locs, file = "ALP_locations.csv", row.names = F, quote = F)

