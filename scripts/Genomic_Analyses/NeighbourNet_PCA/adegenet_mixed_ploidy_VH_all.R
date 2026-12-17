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
source("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Genomics/3RAD/Analysis/00_NEW/Core/All/dimin8_tetramin30_hexamin40_maxDP200_clean_noOG_R50/adegenet_functions_VH.R")   #read in function for faster calculation of PCA (also at the end of the extended version of this tutotrial)


my_cols <- c(
  ALP = "#D75452",
  EXS = "#e1b22c",
  MUL = "#31588E"
)

#### 1. Import SNP data from VCF ####
setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/NN")
vcf <- read.vcfR("ALP_MUL_EXS_minDP8_maxDP200_clean_noOG_R50.vcf.gz")      # 54523 SNPs (49724 biallelic)
head(vcf)               #check
vcf@fix[1:10,1:5]      #check

#### 2. Convert to genlight ####
aa.genlight <- vcfR2genlight.tetra(vcf)
#locNames(aa.genlight) <- paste(vcf@fix[,1],vcf@fix[,2],sep="_")   # add real SNP.names
pop(aa.genlight)<-substr(indNames(aa.genlight),5,9)               # add pop names: here pop names are first 5 chars of ind name



#### 3. Data checks & statistics ####

#### 3.1 Plot the entire matrix ####
png("glplot.png",width = 1000, height = 500, units = "px")
glPlot (aa.genlight)  # takes some time
dev.off()

#### 3.2 N missing SNPs per sample ####
x <- summary(t(as.matrix(aa.genlight)))
write.table(substr(x[7,],9,100), file = "missing.persample.txt", sep = "\t", quote=F, col.names=F)  # NAs, if present, are in seventh row of summary

z = t(as.matrix(aa.genlight))
max(z[,76:77], na.rm = T)
sum(is.na(z[,5]))
sum(is.na(z[,15:150]))
(na_sum = sum(is.na(z)))
(not_na_sum = sum(!is.na(z)))
(total_variants = na_sum + not_na_sum)
(proportion_na = na_sum/total_variants)

miss_SNPs<-read.table("missing.persample.txt")
half<-aa.genlight$n.loc/2
half
miss_SNPs_50<-subset(miss_SNPs, miss_SNPs$V2>half)
miss_SNPs_50  #individuals >50% missing SNPs #use this on the original datamatrix to determine which individuals to exclude

NAtable <- miss_SNPs
NAtable$V3 <- NAtable$V2/aa.genlight$n.loc

png("percent.NA.png",width = 1200, height = 1200, units = "px")
barplot(NAtable$V3, names.arg = NAtable$V1, horiz = TRUE, las=2, cex.names = 0.6)
abline(v=0.5, col="orange")
abline(v=0.8, col="red")
dev.off()

#### 3.3  check persample read depth and plot it ####
dp <- extract.gt(vcf, element='DP', as.numeric=TRUE)
mean(colMeans(dp,na.rm=T)) #average coverage

png(file="DP.png",width=3000, height=500)
par(mar=c(8,4,1,1))
boxplot(dp, las=3, col=c("#C0C0C0", "#808080"), ylab="Read Depth (DP)", las=2, cex=0.7, cex.axis=0.6)
dev.off()

png(file="DP_detail.png",width=1000, height=500)
par(mar=c(8,4,1,1))
boxplot(dp, las=3, col=c("#C0C0C0", "#808080"), ylab="Read Depth (DP)", las=2, cex=0.7, ylim=c(0,200))
abline(h=4, col="red")
dev.off()



#### 4. plot total allele frequency spectrum (AFS) of entire dataset #### 
mySum <- glSum(aa.genlight, alleleAsUnit = TRUE) 
png("total_AFS_clean.png",width = 1000, height = 500, units = "px")
barplot(table(mySum), col="blue", space=0, xlab="Allele counts",  main="Distribution of ALT allele counts in total dataset")
dev.off()



#### 5. PCA ####
# run PCA, retain first 300 axes (for later use in find.clusters)
pca.1 <- glPcaFast(aa.genlight, nf=300) # see the modified function glPcaFast


# proportion of explained variance by first three axes
round((pca.1$eig[1]/sum(pca.1$eig)*100),1) # proportion of variation explained by 1st axis
round((pca.1$eig[2]/sum(pca.1$eig)*100),1) # proportion of variation explained by 2nd axis
round((pca.1$eig[3]/sum(pca.1$eig)*100),1) # proportion of variation explained by 3rd axis
pca_scores <- as.data.frame(pca.1$scores)

metadat = read.csv("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Samples/Samples_noOG.csv", sep = ";")

pca_scores$species =  metadat[match(indNames(aa.genlight), metadat$Sample), "Species.abbreviation"]
pca_scores$Sample =  metadat[match(indNames(aa.genlight), metadat$Sample), "Sample"]



PCA_plot = ggplot() +
  geom_point(data = pca_scores, aes(x = PC1, y =  PC2, color = species), size = 3, pch = 16) +
  scale_color_manual(values = my_cols) +
  theme_bw(base_size = 14) +
  labs(
    x = paste0("PC1 (", round(pca.1$eig[1] / sum(pca.1$eig) * 100, 1), "%)"),
    y = paste0("PC2 (", round(pca.1$eig[2] / sum(pca.1$eig) * 100, 1), "%)"),
  ) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5),
    legend.position = "none"
  )

ggsave(PCA_plot, file = "PCA_species_colors.pdf", width = 7, height= 7)


# with sample labels
PCA_plot_labels = ggplot() +
  geom_point(data = pca_scores, aes(x = PC1, y =  PC2, color = species), size = 3, pch = 16) +
  geom_text(data = pca_scores, aes(x = PC1, y =  PC2, label = Sample)) +
  
  scale_color_manual(values = my_cols) +
  theme_bw(base_size = 14) +
  labs(
    x = paste0("PC1 (", round(pca.1$eig[1] / sum(pca.1$eig) * 100, 1), "%)"),
    y = paste0("PC2 (", round(pca.1$eig[2] / sum(pca.1$eig) * 100, 1), "%)"),
  ) +
  theme(
    panel.grid = element_blank(),
    plot.title = element_text(hjust = 0.5),
    legend.position = "none"
  )

ggsave(PCA_plot_labels, file = "PCA_species_colors_samples.pdf", width = 7, height= 7)



#### 5. Distance matrix for SplitsTree ####
# calculate matrix Nei's 1972 distance between indivs and pops
# export matrix - open it then in SplitsTree
#change ind names: stampPhylip otherwise crop to 11 characters!
aa.genlight$ind.names<-sub ("_","",aa.genlight$ind.names)
aa.genlight$ind.names    


aa.D.ind <- stamppNeisD(aa.genlight, pop = FALSE)                 # Nei's 1972 distance between indivs
stamppPhylip(aa.D.ind, file="ALP_MUL_EXS_minDP8_maxDP200_clean_noOG_R50.phy.dst")    
isSymmetric(aa.D.ind)

