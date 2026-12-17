library(adegenet)
library(vcfR)
source("/Volumes/AG_Botanik/FG_Biodiversität/Valentin/LUZALP/Genomics/3RAD/Analysis/00_NEW/Core/All/dimin8_tetramin30_hexamin40_maxDP200_clean_noOG_R50/adegenet_functions_VH.R")   #read in function for faster calculation of PCA (also at the end of the extended version of this tutotrial)


setwd("/Volumes/AG_Botanik/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/HybridIndex")
vcf <- read.vcfR("EXS_MUL_minDP8_maxDP200_noadmixture.vcf.gz")

# Converting VCF data to a genlight object

genlight <- vcfR2genlight.tetra(vcf)  # you can find this function in the script Neis_distances.R
locNames(genlight) <- paste(vcf@fix[,1],vcf@fix[,2],sep="_")   # add real SNP.names

indNames(genlight)
substr(indNames(genlight), 1, 3)
pop(genlight) = substr(indNames(genlight), 1, 3)
pops <- as.factor(substr(indNames(genlight), 1, 3))

diffs <- genetic_diff(vcf, pops = pops, method = 'nei')

write.table(diffs, file = "EXS_MUL_minDP8_maxDP200_noadmixture.diff", quote = F, row.names = F)


# select only SNPs with Gprimeest == 1
diffs_GP1 = diffs[diffs$Gprimest == 1, ]
diffs_GP1 = diffs_GP1[complete.cases(diffs_GP1),]
write.table(diffs_GP1, file = "EXS_MUL_minDP8_maxDP200_noadmixture_GP1.diff", quote = F, row.names = F)
