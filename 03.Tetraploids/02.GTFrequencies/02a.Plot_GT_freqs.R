###### Script to plot Genotype frequencies ~ Allele frequencies (from Gruenig et al., 2024, New Phytologist) #####

library(vcfR)
library(ggplot2)
library(reshape2)
library(gridExtra)
library(mgcv)
library(ggborderline)
library(tidyverse)
library(cowplot)
library(ggpubr)

start_time <- Sys.time()
#REQUIRES
# To have extracted AC/AF tables for each pop (using sub_vcf_to_popAF_AC.sh)
# i.e tables = 1 column with header being Nameofthepop_Numberofalleles ex: BUC_44
#pop=BUC and 44 = 11 samples x 4 alleles
# POP_AF.table and POP_AC.table need to be in the directories AF_tables and AC_tables, respectively and POP_vcfs need to be in the pop_vcf directory

# read metadata
metadat = read.csv("Supplementary_Table1_Inds_clean.csv", sep = ";")

spec="Lalp_mul" # CHANGE
R="R70" # CHANGE (missing data filtering)
wd=paste0("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Genomics/3RAD/Analysis/00_NEW/Core/Tetraploids/", spec, "/plotGTfreqs/", R, "/")
setwd(wd)


# ALLELES FREQUENCIES
pops<-gsub("_.*$", "",list.files("AF_tables/"))

# identify populations with less than 2 individuals (makes no sense to plot them)
ind_per_pop=as.data.frame(pops)
ind_per_pop$inds=rep(NA, length(pops))

for (i in pops) {
  input<-paste("AF_tables/",i,"_AF.table", sep = "")
  AF<-read.table(input, header = TRUE)
  ind_per_pop[ind_per_pop$pop == i, "inds"]<-as.numeric(gsub("^.*_", "",colnames(AF)))/4 # 4 is number of allele copies in tetraploids
  
}

# remove populations with less than two individuals
pops = ind_per_pop[ind_per_pop$inds > 1, "pops"]
length(pops)

# adjust colnumber and rownumber for plotting dynamically based on the number of populations for each species
if(length(pops) >= 7){
  colnum1=7
  colnum2=7
  rownum=ceiling(length(pops)/7)
  pdfwidth1=20
  pdfwidth2=20
  pdfheight=ceiling(length(pops)/2.5)
}else{
  colnum1=length(pops)
  colnum2=length(pops)+1
  rownum=1
  pdfwidth1=5
  pdfwidth2=10
  pdfheight=5
}

pdf(width = pdfwidth1, height = pdfheight, file = paste0("plots/",spec,"_AF_histograms.pdf"))
par(mfrow = c(rownum, colnum1))
# Plot % of positions for each AF
for (i in pops) {
  input<-paste("AF_tables/",i,"_AF.table", sep = "")
  AF<-read.table(input, header = TRUE)
  NALLELES<-as.numeric(gsub("^.*_", "",colnames(AF)))
  if(NALLELES < 8){print(paste0("Population ", i, " contains less than 2 individuals, skipping."))} # don't produce plots for populations with less than 2 individuals
  else{
  h=hist(AF[,1], breaks=NALLELES, plot=FALSE)
  h$density = h$counts/sum(h$counts)*100
  plot(h,freq=FALSE, main=paste(substr(i, 1, 4)), ylab= "[%]", xlab="AF",
       col="grey")
  }
}
dev.off()


#### plot GT freq vs Allele freq ####
### adapt these with your paths and files names
## input vcfs (to extract genotypes)
VCFDIR = "pop_vcf/" # directory with input vcf must include the "/" at the end
VCFNAMESTART = "" # everything before the pop name in this case
VCFNAMEEND = "_varonly.vcf.gz" # everything after the population's name

## write GT tables in (this directory must already exist, create it before running the script)
GTTABLES = "GTTABLES/"


## plot 
PLOTPREFIX = paste0("plots/GT_AF_plot_", spec)




########################


plot_list<-list()

for (i in pops) { # Loop over pops
  
#uncomment for new populations
#store data in column.i as x
    vcf<-read.vcfR(paste(VCFDIR, VCFNAMESTART, i,  VCFNAMEEND, sep = ""))
    gt<-extract.gt(vcf)

    # check for a minimum of 2 samples per population (otherwise plots make no sense)
     if (length(colnames(vcf@gt)[-1]) < 2){
      print(paste0("Population ", i, " contains less than 2 samples, skipping"))
    }else {


    ## Maximal number of NA (it will be used as < MAXNA so if want max 3 NAs, set it as 4; here we will accept up to 25% missing data (< Nsamples / 3)
    MAXNA = length(colnames(vcf@gt)[-1])/3
    #
    write.table(gt, file = paste(GTTABLES, i, ".table",sep=""))
    gt_table<-read.table( paste(GTTABLES, i , ".table",sep="") , header=TRUE)
    head(gt_table)
    #
    # ## count NA genotypes
    gt_table$cnt_na <- apply(gt_table, 1, function(z) sum(is.na(z)))
    #
    #
    # ## Add the AF
    # ### Get AF in vcfR
    # INFO.df <- INFO2df(vcf)
    # head(INFO.df)
    # AF <- as.numeric(INFO.df[, "AF"])
    #
    # ### Get AF from previously extracted table (e.g GATK)
    AF<-read.table(paste("AF_tables/",i,"_AF.table", sep = ""), header=TRUE)
    colnames(AF)<-"AF"
    #
    # ## Add AF table to the gt_table
    gt_table$AF<-AF
    #
    # ## keep only variants (has already been filtered before, but just to make sure)
    gt_table <- gt_table[gt_table$AF > 0.001, ] # > 0.0 was not removing so I put 0.001 (a singleton in 8 tetraploid samples: AF = 0.03125)
    #
    # ## apply MD threshold
     gt_table<-gt_table[gt_table$cnt_na < MAXNA, ]
     NLOC<-as.numeric(length(gt_table[,1]))
    #
    #
    #
    #
     count_AAAA<-c()
     count_AAAa<-c()
     count_AAaa<-c()
     count_Aaaa<-c()
     count_aaaa<-c()
    #
    for (loc in seq(1:NLOC)) {
       count_AAAA[[loc]]<- sum(gt_table[loc,]== "0/0/0/0", na.rm = T)
       count_AAAa[[loc]]<- sum(gt_table[loc,]== "0/0/0/1", na.rm = T)
       count_AAaa[[loc]]<- sum(gt_table[loc,]== "0/0/1/1", na.rm = T)
       count_Aaaa[[loc]]<- sum(gt_table[loc,]== "0/1/1/1", na.rm = T)
       count_aaaa[[loc]]<- sum(gt_table[loc,]== "1/1/1/1", na.rm = T)
     }
    #
     count_AAAA<-unlist(count_AAAA)
     count_AAAa<-unlist(count_AAAa)
     count_AAaa<-unlist(count_AAaa)
     count_Aaaa<-unlist(count_Aaaa)
     count_aaaa<-unlist(count_aaaa)
    #
    #
     AF <- gt_table$AF
     freq<-data.frame(count_AAAA, count_AAAa, count_AAaa, count_Aaaa, count_aaaa, AF) # create a table from these vectors
     freq$NGTcalled<-freq$count_AAAA+freq$count_AAAa+freq$count_AAaa+freq$count_Aaaa+freq$count_aaaa # add a column to the table equals to the sum of counted genotypes (-> get the n of called genotypes for each locus)
     freq$AAAA<-freq$count_AAAA/freq$NGTcalled
     freq$AAAa<-freq$count_AAAa/freq$NGTcalled
     freq$AAaa<-freq$count_AAaa/freq$NGTcalled
     freq$Aaaa<-freq$count_Aaaa/freq$NGTcalled
     freq$aaaa<-freq$count_aaaa/freq$NGTcalled
     write.table(freq, file =paste(GTTABLES, i, "_freq.table",sep=""), sep = "\t", row.names = FALSE)
#  
  freq <- read.table(paste(GTTABLES, i, "_freq.table",sep=""), header = TRUE)
  table(freq$AF)
  
  head(freq)
  freq[, c("AF", "AAAA", "AAAa", "AAaa", "Aaaa", "aaaa")]
  freq_long <- melt(freq[, c("AF", "AAAA", "AAAa", "AAaa", "Aaaa", "aaaa")], id.vars = c("AF"), variable.name = "genotype", value.name = "freq")
  head(freq_long)
  
  
  # create plot to extract legend from
  p1 = ggplot() + 
   geom_smooth(data = freq_long, aes(x = AF, y = freq, group = genotype, color = genotype), method = "gam", formula = y ~ s(x, bs = "cs", fx = TRUE, k = 7), se =FALSE) +
   scale_color_manual(values= c(AAAA="#E69F00", AAAa="#56B4E9", AAaa="#009E73", Aaaa="#0072B2", aaaa="#D55E00"),  name  ="Genotype") +
   ggtitle(paste(i)) + theme(plot.title = element_text(hjust = 0.5)) +
   xlab("Alternative allele frequency")+ylab("Genotype frequency") +
   xlim(0.00, 1.00) + ylim(0.00, 1.00)
 
  legend <- get_legend(p1)
  
  # new PopID (just different name for the final version)
  newPopID = metadat$Site[match(paste(i), metadat$Pop_ID)]
  
  plot_list[[i]]<-ggplot() + 
    geom_smooth(data = freq_long, aes(x = AF, y = freq, group = genotype, color = genotype), lwd = 0.1, method = "gam", formula = y ~ s(x, bs = "cs", fx = TRUE, k = 7), se =FALSE) +
    scale_color_manual(values= c(AAAA="#E69F00", AAAa="#56B4E9", AAaa="#009E73", Aaaa="#0072B2", aaaa="#D55E00"),  name  ="Genotype") +
    ggtitle(newPopID) + theme(plot.title = element_text(hjust = 0.5), axis.text = element_text(size = 8), axis.title = element_text(size = 8)) +
    xlab("Alternative allele frequency")+ylab("Genotype frequency") +
    xlim(1/(max(freq$NGTcalled*4)), 1.00) + ylim(0.00, 1.00) +
    theme(legend.position = "none")
      } 



# Add the legend to the plot_list
plot_list_final <- append(plot_list, list(legend))

pdf(width = pdfwidth2, height = pdfheight , paste0(PLOTPREFIX, ".pdf"))
grid.arrange(grobs = plot_list_final, ncol = colnum2)
dev.off()

}

# rename list according to species to combine them
if (spec == "Lalp_mul") {
    plot_list_final_ALP_MUL = plot_list_final
} else if (spec == "Ldiv") {
    plot_list_final_DIV = plot_list_final
}
                             
# combine alpine tetraploids and L. divulgata
# Create labels as separate plots
title_ALP_MUL <- ggdraw() + draw_label("a) ALP & MUL 4x)", fontface = "bold", size = 14, x = 0, hjust = 0)
title_DIV <- ggdraw() + draw_label("b) DIV", fontface = "bold", size = 14, x = 0, hjust = 0)

# Combine titles with plots
combined_plot <- plot_grid(
  title_ALP_MUL, 
  plot_grid(plotlist = plot_list_final_ALP_MUL, ncol = 5), 
  title_DIV, 
  plot_grid(plotlist = plot_list_final_DIV, ncol = 5),
  ncol = 1, 
  rel_heights = c(0.02, 0.8, 0.02, 0.1)  # Adjust height proportions
)

ggsave(
  filename = "/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Genomics/3RAD/Analysis/00_NEW/Core/Tetraploids/GT_Frequencies_ALL_COMBINED.pdf",
  plot = combined_plot,
  width = 21, height = 70, units = "cm", dpi = 600
)




###### compute mean genotype frequencies across populations and plot them #######

# read all GT tables 
all_files <- list.files(path = GTTABLES, pattern = "*_freq.table", full.names = TRUE)

# Filter files based on pops (in case we did some filtering before, e.g. exclusing some populations)
filtered_files <- all_files[grep(paste(pops, collapse = "|"), all_files)]

# function to extract the matching part of the filename
extract_source <- function(filename, pops) {
  match <- str_extract(filename, paste(pops, collapse = "|"))
  return(match)
}

# Read and combine all frequency tables
combined_df <- filtered_files %>%
  set_names() %>%
  map_df(function(file) {
    pop <- extract_source(file, pops)
    read.table(file, header = TRUE) %>% mutate(pop = pop)
  }, .id = "id")


head(combined_df)

                             
# Compute means for each genotype across all populations at each value of "AF"
mean_freq_by_AF <- combined_df %>%
  group_by(AF) %>%
  summarise(across(c("AAAA", "AAAa", "AAaa", "Aaaa", "aaaa"), mean, na.rm = TRUE)) %>%
  pivot_longer(cols = c("AAAA", "AAAa", "AAaa", "Aaaa", "aaaa"), names_to = "genotype", values_to = "mean_freq")

# Melt combined dataframe for plotting
freq_long <- melt(combined_df[, c("AF", "AAAA", "AAAa", "AAaa", "Aaaa", "aaaa", "pop")], 
                  id.vars = c("AF", "pop"), 
                  variable.name = "genotype", 
                  value.name = "freq")

# Compute mean frequencies
mean_freq_long_all <- mean_freq_by_AF %>%
  mutate(pop = "mean")


# Plot the density plot with mean densities
(mean_GT_freq_plot = ggplot() +
    stat_smooth(geom="line", data = freq_long[freq_long$genotype == "AAAA", ], aes(x=AF, y=freq, group=pop, color=genotype), method = "gam", formula = y ~ s(x, bs = "cs", fx = TRUE, k = 7), se =FALSE, alpha = 2/length(pops), lwd = 1) +
    stat_smooth(geom="line", data = freq_long[freq_long$genotype == "AAAa", ], aes(x=AF, y=freq, group=pop, color=genotype), method = "gam", formula = y ~ s(x, bs = "cs", fx = TRUE, k = 7), se =FALSE, alpha = 4/length(pops), lwd = 1) +
    stat_smooth(geom="line", data = freq_long[freq_long$genotype == "AAaa", ], aes(x=AF, y=freq, group=pop, color=genotype), method = "gam", formula = y ~ s(x, bs = "cs", fx = TRUE, k = 7), se =FALSE, alpha = 2/length(pops), lwd = 1) +
    stat_smooth(geom="line", data = freq_long[freq_long$genotype == "Aaaa", ], aes(x=AF, y=freq, group=pop, color=genotype), method = "gam", formula = y ~ s(x, bs = "cs", fx = TRUE, k = 7), se =FALSE, alpha = 2/length(pops), lwd = 1) +
    stat_smooth(geom="line", data = freq_long[freq_long$genotype == "aaaa", ], aes(x=AF, y=freq, group=pop, color=genotype), method = "gam", formula = y ~ s(x, bs = "cs", fx = TRUE, k = 7), se =FALSE, alpha = 2/length(pops), lwd = 1) +
    # and mean values
    #
     stat_smooth(geom="line", data = mean_freq_long_all[mean_freq_long_all$genotype == "AAAA", ], aes(x=AF, y=mean_freq, color = genotype), linetype = "dashed", method = "gam", formula = y ~ s(x, bs = "cs", fx = TRUE, k = 7), se =FALSE, lwd = 3) +
     stat_smooth(geom="line", data = mean_freq_long_all[mean_freq_long_all$genotype == "AAAa", ], aes(x=AF, y=mean_freq, color = genotype), linetype = "dashed", method = "gam", formula = y ~ s(x, bs = "cs", fx = TRUE, k = 7), se =FALSE, lwd = 3) +
     stat_smooth(geom="line", data = mean_freq_long_all[mean_freq_long_all$genotype == "AAaa", ], aes(x=AF, y=mean_freq, color = genotype), linetype = "dashed", method = "gam", formula = y ~ s(x, bs = "cs", fx = TRUE, k = 7), se =FALSE, lwd = 3) +
     stat_smooth(geom="line", data = mean_freq_long_all[mean_freq_long_all$genotype == "Aaaa", ], aes(x=AF, y=mean_freq, color = genotype), linetype = "dashed", method = "gam", formula = y ~ s(x, bs = "cs", fx = TRUE, k = 7), se =FALSE, lwd = 3) +
     stat_smooth(geom="line", data = mean_freq_long_all[mean_freq_long_all$genotype == "aaaa", ], aes(x=AF, y=mean_freq, color = genotype), linetype = "dashed", method = "gam", formula = y ~ s(x, bs = "cs", fx = TRUE, k = 7), se =FALSE, lwd = 3) +
    #
    scale_color_manual(values= c(AAAA="#E69F00", AAAa="#56B4E9", AAaa="#009E73", Aaaa="#0072B2", aaaa="#D55E00"), name  ="Genotype") +
    theme_bw() +
    theme(axis.text.x = element_text(color = "black", size = 12, face = "plain"),
          axis.text.y = element_text(color = "black", size = 12, face = "plain"),  
          axis.title.x = element_text(color = "black", size = 18, face = "plain", margin = margin(t=16)),
          axis.title.y = element_text(color = "black", size = 18, face = "plain", margin = margin(r=16)), 
          legend.text = element_text(color = "black", size = 12, face = "plain"), 
          legend.title = element_text(color = "black", size = 18, face = "plain")) +
    xlab("Alternative allele frequency")+ylab("Genotype frequency") +
    xlim(0.00, 1.00) + ylim(0.00, 1.00)
)

pdf(width = 8, height = 6, paste0("plots/Mean_GT_freq.pdf"))
mean_GT_freq_plot
dev.off()


end_time <- Sys.time()
end_time - start_time


