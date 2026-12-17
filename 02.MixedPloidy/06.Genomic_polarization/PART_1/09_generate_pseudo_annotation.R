## Luis Leal 2024
## Generate pseudo annotation file based on Radseq data



# Input folder
setwd("/scratch/c7171227/LUZALP/3RAD/Analysis/Core/Polyploid_polarization_Lniv")



# Input file
chr_pos_Infile <- "GATK_HardFiltering/List_chromosome_position_DPfilter.txt"


# load input file
chr_pos_df <- read.csv(chr_pos_Infile, sep="\t", header=FALSE)
head(chr_pos_df)




# get chromosome list
#chr_list <- unique(chr_pos_df$V1)



# for each chromosome, get start/stop position of genomic regions with coverage > 0
# divide by genomic regions within 10k bp in length

rest_distance_ref <- 1000

pseudo_annot_chr <- c()
pseudo_annot_start <- c()
pseudo_annot_stop <- c()
pseudo_annot_snp <- c()

counterGlobal <- 0
counterSNP <- 0
flagStop <- 1
start_ref <- 0


for (i in c(1:length(chr_pos_df$V1))) {
  
  # check if variant site
  if (chr_pos_df[i,'V5'] != '.') {
    counterSNP <- counterSNP + 1
  }
  
  if (counterGlobal == 0) {
    pseudo_annot_chr <- append(pseudo_annot_chr, chr_pos_df[i,'V1'])
    pseudo_annot_start <- append(pseudo_annot_start, chr_pos_df[i, 'V2'])
    start_ref <- chr_pos_df[i, 'V2']
    #flagStop <- 1
  } else {
    # check chromosome
    if (chr_pos_df[i,'V1'] != chr_aux) {
       # if new chromosome
       pseudo_annot_stop <- append(pseudo_annot_stop, pos_aux)
       pseudo_annot_snp <- append(pseudo_annot_snp, counterSNP)
       counterSNP <- 0
       pseudo_annot_chr <- append(pseudo_annot_chr, chr_pos_df[i,'V1'])
       pseudo_annot_start <- append(pseudo_annot_start, chr_pos_df[i, 'V2'])
       start_ref <- chr_pos_df[i, 'V2']
    } else {
       # if same chromosome
       # check distance from last locus with non-zero coverage; 
       # if distance < reference distance then assume it's the same restriction site
       # if distance to start position > 10*rest_distance_ref, then start new restriction site
       aux_dist <- chr_pos_df[i, 'V2'] - pos_aux
       aux_start_dist <- chr_pos_df[i, 'V2'] - start_ref
       if (aux_dist > rest_distance_ref || aux_start_dist > 10*rest_distance_ref) {
          pseudo_annot_stop <- append(pseudo_annot_stop, pos_aux)
          pseudo_annot_snp <- append(pseudo_annot_snp, counterSNP)
          counterSNP <- 0
          pseudo_annot_chr <- append(pseudo_annot_chr, chr_pos_df[i,'V1'])
          pseudo_annot_start <- append(pseudo_annot_start, chr_pos_df[i, 'V2'])
          start_ref <- chr_pos_df[i, 'V2']
       }
    }
  }
  
  chr_aux <- chr_pos_df[i,'V1']
  pos_aux <- chr_pos_df[i,'V2']
  
  counterGlobal <- counterGlobal + 1
  #dist_ref <- dist_ref + 1
  
}



if (flagStop == 1) {
  pseudo_annot_stop <- append(pseudo_annot_stop, chr_pos_df[i, 'V2'])
  pseudo_annot_snp <- append(pseudo_annot_snp, counterSNP)
}


# annotation file
annot_df <- data.frame(chr=pseudo_annot_chr, start=pseudo_annot_start, stop=pseudo_annot_stop, Nsnp=pseudo_annot_snp)

#restriction sites, length
annot_df$length <- annot_df$stop - annot_df$start
max(annot_df$length)
min(annot_df$length)
hist(annot_df$length, breaks=1000)
hist(annot_df$length, breaks=1000, xlim = c(0,1000))

hist(annot_df$Nsnp, breaks=500)
hist(annot_df$Nsnp, breaks=500, xlim = c(0,50))
max(annot_df$Nsnp)
min(annot_df$Nsnp)

# number of restriction sites with more than XXXX #snps
nrow(annot_df[annot_df$Nsnp > 100,])
nrow(annot_df[annot_df$Nsnp > 50,])
nrow(annot_df[annot_df$Nsnp > 10,])

mean(annot_df[annot_df$Nsnp > 100,"length"])
mean(annot_df[annot_df$Nsnp > 50,"length"])


# save pseudo-annotation to file
aux_ps <- annot_df[annot_df$Nsnp > 10,]
write.table(aux_ps, file = "pseudo_annotation.bed", 
            sep = "\t", quote = FALSE, row.names = FALSE)
