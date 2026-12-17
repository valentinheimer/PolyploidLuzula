# install.packages("devtools")
# library(devtools)
# install_github("zgompert/introgress")

library(introgress)
library(vcfR)
library(ggplot2)
library(dplyr)

setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/HybridIndex")
my_cols = c("#D75452", "darkgrey", "#e1b22c","#31588E")
metadata = read.csv("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Samples/Samples_noOG.csv")


# AdmixData
vcf=read.vcfR("ALP_EXS_MUL_minDP8_maxDP200_noadmixture_diffSNPs_LD.vcf.gz")

AdmixData<-extract.gt(vcf)


EXS=read.table("samples_EXS.txt", header = F)  # names of samples of C. rivularis.
cols=colnames(AdmixData)

for (i in 1:dim(AdmixData)[1]) {
  if ( # EXS is 0/0
    length(which((na.omit(unlist(strsplit(AdmixData[i, which(cols %in%  EXS$V1)], split = "/"))))=="0")) > length(which((na.omit(unlist(strsplit(AdmixData[i, which(cols %in%  EXS$V1)], split = "/"))))=="1"))
  ) {
    AdmixData[i, which(AdmixData[i,] == "0/0")] = "P1/P1"
    AdmixData[i, which(AdmixData[i,] == "1/1")] = "P2/P2"
    AdmixData[i, which(AdmixData[i,] == "0|0")] = "P1/P1"
    AdmixData[i, which(AdmixData[i,] == "1|1")] = "P2/P2"
    
    AdmixData[i, which(AdmixData[i,] == "0/0/0/0")] = "P1/P1"
    AdmixData[i, which(AdmixData[i,] == "1/1/1/1")] = "P2/P2"
    AdmixData[i, which(AdmixData[i,] == "0|0|0|0")] = "P1/P1"
    AdmixData[i, which(AdmixData[i,] == "1|1|1|1")] = "P2/P2"
    

  } else { #  RIV is 1/1
    AdmixData[i, which(AdmixData[i,] == "1/1")] = "P1/P1"
    AdmixData[i, which(AdmixData[i,] == "0/0")] = "P2/P2"
    AdmixData[i, which(AdmixData[i,] == "1|1")] = "P1/P1"
    AdmixData[i, which(AdmixData[i,] == "0|0")] = "P2/P2"
    
    AdmixData[i, which(AdmixData[i,] == "1/1/1/1")] = "P1/P1"
    AdmixData[i, which(AdmixData[i,] == "0/0/0/0")] = "P2/P2"
    AdmixData[i, which(AdmixData[i,] == "1|1|1|1")] = "P1/P1"
    AdmixData[i, which(AdmixData[i,] == "0|0|0|0")] = "P2/P2"
    
  }
}

AdmixData[which(AdmixData[,] == "0/1")] = "P1/P2"
AdmixData[which(AdmixData[,] == "0|1")] = "P1/P2"

AdmixData[which(AdmixData[,] == "0/0/0/1")] = "P1/P2"
AdmixData[which(AdmixData[,] == "0/0/1/1")] = "P1/P2"
AdmixData[which(AdmixData[,] == "0/1/1/1")] = "P1/P2"
AdmixData[which(AdmixData[,] == "1/0/0/0")] = "P1/P2"
AdmixData[which(AdmixData[,] == "1/1/0/0")] = "P1/P2"
AdmixData[which(AdmixData[,] == "1/1/1/0")] = "P1/P2"
AdmixData[which(AdmixData[,] == "0/1/0/0")] = "P1/P2"
AdmixData[which(AdmixData[,] == "0/1/1/0")] = "P1/P2"

AdmixData[which(AdmixData[,] == "0|0|0|1")] = "P1/P2"
AdmixData[which(AdmixData[,] == "0|0|1|1")] = "P1/P2"
AdmixData[which(AdmixData[,] == "0|1|1|1")] = "P1/P2"
AdmixData[which(AdmixData[,] == "1|0|0|0")] = "P1/P2"
AdmixData[which(AdmixData[,] == "1|1|0|0")] = "P1/P2"
AdmixData[which(AdmixData[,] == "1|1|1|0")] = "P1/P2"
AdmixData[which(AdmixData[,] == "0|1|0|0")] = "P1/P2"
AdmixData[which(AdmixData[,] == "0|1|1|0")] = "P1/P2"


AdmixData[which(AdmixData[,] == "NA")] = "NA/NA"



# LociData
LociData = cbind(locus=paste(vcf@fix[,1], vcf@fix[,2], sep = "."),
                 type="C",
                 lg=as.numeric(as.factor(vcf@fix[,1])),
                 marker.pos=paste(as.numeric(as.factor(vcf@fix[,1])),vcf@fix[,2], sep = "."))

# prepare data
count.matrix=prepare.data(admix.gen = AdmixData, loci.data = LociData,
                          parental1 = "P1", parental2 = "P2", pop.id = F,ind.id = F, fixed = T)



# estimate HYBRID INDEX
hi.index = est.h(introgress.data = count.matrix, loci.data = LociData, 
                 fixed = T, p1.allele = "P1", p2.allele = "P2")

hi.index.names = cbind(cols, hi.index)
hi.index.names$Species = metadata[match(hi.index.names$cols, metadata$Sample), "Species.abbreviation"]
write.table(hi.index.names, "h.index.EXSMUL.txt", quote = F, sep = ",")

hi.index_summary = hi.index.names %>% group_by(Species) %>% summarise(mean_h = mean(h), sd_h = sd(h), n = n())
write.table(hi.index_summary, "h.index.EXSMUL_sumstats.txt", quote = F, sep = ",")


mk.image(count.matrix, LociData, marker.order = NULL,
         hi.index = hi.index, ylab.image = "indivs",
         xlab.h = "pop 2 ancesty", pdf = T, out.file = "img2.pdf")



# Calculate Interspecific Heterozygosity
int.het = calc.intersp.het(introgress.data=count.matrix)

int.het.names = data.frame(cbind(cols, int.het))
int.het.names$Species = as.factor(metadata[match(int.het.names$cols, metadata$Sample), "Species.abbreviation"])
int.het.names$Species = as.factor(int.het.names$Species)
int.het.names$int.het = as.numeric(int.het.names$int.het)
write.table(int.het.names, "int.het.EXSMUL.txt", quote = F, sep = ",")

int.het_summary = int.het.names %>% group_by(Species) %>% summarise(mean_het = mean(int.het), sd_het = sd(int.het), n = n())
write.table(int.het_summary, "int.het.EXSMUL_sumstats.txt", quote = F, sep = ",")




introgress::triangle.plot(hi.index=hi.index, int.het=int.het, pdf=TRUE,
              out.file="tri_plot.pdf")


species = substr(colnames(AdmixData), 1, 3)
species[c(487:493)] = "ALPxMUL" # previously identified hybrid
plotdata = data.frame(hi = hi.index$h,
                       het = int.het,
                       species = species)
plotdata$label = colnames(AdmixData)

triangle_plot = ggplot(data = plotdata) +
  geom_point(aes(x = hi, y = het, color = species), pch = 19, , size = 5, alpha = 0.6, stroke = NA) +
  scale_color_manual(values = my_cols) +
  scale_y_continuous(limits = c(0, 1)) +
  geom_segment(aes(x = 0, y = 0, xend = 0.5, yend = 1)) +
  geom_segment(aes(x = 1, y = 0, xend = 0.5, yend = 1)) +
  geom_segment(aes(x = 0, y = 0, xend = 1, yend = 0)) +
  geom_segment(aes(x = 0, xend = 1, y = 0, yend = 0), 
               color = "black") + stat_function(fun = function(hi) 2 * 
                                                  hi * (1 - hi), xlim = c(0, 1), color = "black", linetype = "dashed") +
  # Species labels
  annotate("text", x = 0.51, y = 0.54, label = "ALP", size = 5) +
  annotate("text", x = 0, y = 0, label = "EXS", vjust = 6, size = 5) +
  annotate("text", x = 1, y = 0, label = "MUL", vjust = 6, size = 5) +
  annotate("text", x = 0.75, y = 0.25, label = "ALPxMUL", size = 5) +
  labs(x = "Hybrid index", y = "Interspecific heterozygosity") +
  theme_bw() +
  theme(axis.title = element_text(size = 16),
        axis.text = element_text(size = 14, color = "black"),
        axis.ticks = element_line(color = "black"),
        panel.grid = element_blank(),
        panel.ontop = FALSE,
        plot.margin = margin(b = 20),
        legend.position = "none") +
  coord_cartesian(clip = "off")


ggsave(triangle_plot, file = "triangle_plot_ALP_EXS_MUL.pdf", height = 8, width = 8)
