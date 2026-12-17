### VH. November 2025; Adapted from: 
# Marske et al. 2020
## Estimates Peter & Slatkin's (2013) directionality index using the X-Origin package by Qixin He
## The code below require the following source code for execution: 

# https://github.com/KnowlesLab/X-ORGIN/blob/master/precheck/re_functions_resistance.r

#Acknowledgement: A huge thanks to Qixin He for help getting started!



# Each geographic cluster (identified via STRUCTURE) is run separately.

#snapp files based on stru file used for regional input in Procrutes, with 25% limit on missing data

#To generate snapp file from structure file:
#Open in excel, text to columns, delete second column (population number), save as csv
#Open in Notepad++, save by overwriting another snapp file to get correct extension



########################### 

rm(list = ls())

library(geosphere)
library(rworldmap)

#########  EXS   ########################################################

source("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/RangeExpansion/re_functions_resistance.r")
setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/RangeExpansion/EXS")

snp_file <-c("EXS_genotypes.snapp")
coords_file <-c("EXS_locations.txt") ##must be comma delimited
psi_name<-c("EXS_PsiOut.txt")
res.tbl <- data.frame()

ploidy <- 2  #set ploidy of individuals. 1=haploid, 2 =diploid
subSample <- 0 #Value of number of individual subsample down to, if no subsample is required, put 0
outgroup_columns <- 1:3 # first 3 rows! of the SNAPP file
nsnp <- NULL
out_file_id = sprintf( "out_%s", basename( snp_file ) )
region <- list("Southwest",
               "Northeast", 
               c("Southwest", "Northeast"))



if(!is.data.frame(data))data <- c()
read_data_snapp(snp_file=snp_file,
                coords_file=coords_file, nsnp=nsnp,
                outgroup_columns=outgroup_columns
)

pops <- make_pops_snapp( coords,n=subSample)
pop_data <- make_pop_data_from_pops( pops, data )
pop_coords <- make_pop_coords_from_pops( pops, coords)
pop_ss <- make_pop_ss_from_pops( pops, data, ploidy=ploidy)
pop_coords <- cbind( pop_coords, hets=get_heterozygosity(pop_data,pop_ss))


##Calculate pairwise Psi
all_psi <- get_all_psi(pop_data, pop_ss ,n=subSample)
psiVec<-c()
k = 1
for (i in 1: (nrow(all_psi)-1)) {
  for (j in (i+1): nrow(all_psi)) {
    psiVec<-cbind(psiVec, all_psi[i,j])
    colnames(psiVec)[k]<-paste("psi",i,"_",j,sep = "")
    k = k+1
  }
}

write.table(psiVec,psi_name,col.names=T,row.names=F,sep="\t",quote=F)

#bbox<-get_sample_bbox(pop_coords)
SIbbox<-rbind(c(8.8, 16.5), c(45.5, 48))
bbox = SIbbox
m <- getMap("high")

plot(NA, xlim=bbox[1,], ylim=bbox[2,], xlab="longitude", ylab="latitude")
plot(m, xlim=bbox[1,], ylim=bbox[2,], add = TRUE)
# loop over regions 


for (i in region){
  res.tbl = data.frame()
  print(paste0("Processing region " ,i))
  
  #generates the statistic (the next command does the same anyway)
  #origin <- find_origin(pop_coords, all_psi, region=i, countries=NULL, xlen=100, ylen=100, doPlot=F, doPdf=F,f.dist="haversine", rescale = 1000,bbox = SIbbox, IBRmap = NA)#fdist could also be euclidean
  #write.table(origin, file = paste0("Expansion_stats_", paste0(i, collapse = "_"), ".csv"),col.names=T,row.names=F,sep="\t",quote=F)
  
  #makes the plot
  run_region(region=i,loc_file_id=out_file_id, xlen=100, ylen=100, f.dist="haversine", rescale=1000, bbox=SIbbox, IBRmap = NA)
  res.tbl
  write.table(res.tbl, file = paste0("Expansion_stats_", paste0(i, collapse = "_"), ".csv"),col.names=T,row.names=F,sep="\t",quote=F)
}
