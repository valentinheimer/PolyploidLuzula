#### Short script for visualizing the histogram output of nQuire (https://bmcbioinformatics.biomedcentral.com/articles/10.1186/s12859-018-2128-z) ####
# Valentin Heimer, 2024-02-12

library(tidyverse)
library(dplyr)
library(ggplot2)  
library(viridis)
library(cowplot)

setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Genomics/3RAD/Analysis/00_NEW/Core/Tetraploids/nQuire/histograms/input")


file_names <- dir("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Genomics/3RAD/Analysis/00_NEW/Core/Tetraploids/nQuire/histograms/input") #locations of nQuire histo files
data = do.call(rbind, lapply(file_names, function(x) cbind(read.delim(x, header = FALSE)[-3], name=strsplit(x,'\\.')[[1]][1])))
colnames(data) = c("relative_allelic_depth", "count", "ID")
data$ID = as.factor(data$ID)

# compute relative frequency
data_raw = data %>%                             
  mutate(frequency = count / sum(count))

# keep only samples that were actually included in other analyses
CORE_SAMPLES = read.delim("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Genomics/3RAD/Analysis/00_NEW/Core/All/Core_samples_clean.txt", head = FALSE)
data_raw$Ind_lab_old = substr(data_raw$ID, 1, 13)
data = data_raw[data_raw$Ind_lab %in% CORE_SAMPLES$V1, ]

# assign species identity
metadat = read.csv("Supplementary_Table1_Inds_clean.csv", sep = ";")
levels(as.factor(metadat$Species_abbreviation))
nrow(metadat[metadat$Species_abbreviation == "ALP", ])
nrow(metadat[metadat$Species_abbreviation == "MUL", ])
nrow(metadat[metadat$Species_abbreviation == "DIV", ])

data = merge(data, metadat, by = "Ind_lab_old")

# split into two subsets (denoised or not); denoised is in use
raw = data[-grep("denoised", data$ID), ]
denoise = data[grep("denoised", data$ID), ]

raw$ID = as.factor(as.character(raw$ID))
denoise$ID = as.factor(as.character(denoise$ID))
levels(raw$ID)
levels(denoise$ID)

# plot raw (not needed)
# (raw_density = ggplot(raw, aes(x=relative_allelic_depth,weight=frequency)) + geom_density(linewidth=0.5) + facet_wrap(vars(ID))) 
# (raw_smooth = ggplot() + geom_smooth(data = raw, aes(x=relative_allelic_depth, y=frequency)) + facet_wrap(vars(ID)))
# 
# (raw_density_combined = ggplot(raw, aes(x=relative_allelic_depth,weight=frequency, group=ID, color=ID)) + geom_density(linewidth=0.5) + scale_color_viridis_d())
# 
# (raw_smooth_combined = ggplot(raw, aes(x=relative_allelic_depth,y=frequency, group=ID, color=ID)) + geom_smooth() + scale_color_viridis_d())
# 
# png(filename = "../output/raw_density.png", width = 900, height = 600)
# raw_density
# dev.off()
# 
# png(filename = "../output/raw_smooth.png", width = 900, height = 600)
# raw_smooth
# dev.off()
# 
# png(filename = "../output/raw_density_combined.png", width = 900, height = 600)
# raw_density_combined
# dev.off()
# 
# png(filename = "../output/raw_smooth_combined.png", width = 900, height = 600)
# raw_smooth_combined
# dev.off()
# 


# plot denoised
# 1. Plot alpine tetraploids
ALP = denoise %>% subset(., Species_abbreviation == "ALP")
ALP_denoised_density <- ggplot(ALP, aes(x = relative_allelic_depth, weight = frequency)) +
  geom_density(linewidth = 0.5) +
  annotate("text", label = "AAAa", x = 30, y = 0.001, size = 2, color = "darkgrey") +
  annotate("text", label = "AAaa", x = 50, y = 0.001, size = 2, color = "darkgrey") +
  annotate("text", label = "Aaaa", x = 70, y = 0.001, size = 2, color = "darkgrey") +
  facet_wrap(vars(Ind_lab), ncol = 8) +
  labs(title = expression(bold("a) ALP")), x = "relative allelic depth (%)", y = "density") +
  theme_bw() +  # Move theme_bw() before theme()
  theme(
    strip.text = element_text(size = 8),   # Adjust facet label size
    axis.text = element_text(size = 6),    # Adjust axis tick label size
    axis.title = element_text(size = 8)    # Adjust axis title size
  )
ggsave(filename = "../output/nQuire_ALP.pdf", plot = ALP_denoised_density, width = 21, height = 90, units = "cm", dpi = 300) # save as vertical A4

MUL = denoise %>% subset(., Species_abbreviation == "MUL")
MUL_denoised_density <- ggplot(MUL, aes(x = relative_allelic_depth, weight = frequency)) +
  geom_density(linewidth = 0.5) +
  annotate("text", label = "AAAa", x = 30, y = 0.001, size = 2, color = "darkgrey") +
  annotate("text", label = "AAaa", x = 50, y = 0.001, size = 2, color = "darkgrey") +
  annotate("text", label = "Aaaa", x = 70, y = 0.001, size = 2, color = "darkgrey") +
  facet_wrap(vars(Ind_lab), ncol = 8) +
  labs(title = expression(bold("b) MUL")), x = "relative allelic depth (%)", y = "density") +
  theme_bw() +  # Move theme_bw() before theme()
  theme(
    strip.text = element_text(size = 8),   # Adjust facet label size
    axis.text = element_text(size = 6),    # Adjust axis tick label size
    axis.title = element_text(size = 8)    # Adjust axis title size
  )
ggsave(filename = "../output/nQuire_MUL.pdf", plot = MUL_denoised_density, width = 21, height = 29.7, units = "cm", dpi = 600) # save as vertical A4


# 2. Plot L. divulgata
DIV = denoise %>% subset(., Species_abbreviation == "DIV")
DIV_denoised_density <- ggplot(DIV, aes(x = relative_allelic_depth, weight = frequency)) +
  geom_density(linewidth = 0.5) +
  annotate("text", label = "AAAa", x = 30, y = 0.001, size = 2, color = "darkgrey") +
  annotate("text", label = "AAaa", x = 50, y = 0.001, size = 2, color = "darkgrey") +
  annotate("text", label = "Aaaa", x = 70, y = 0.001, size = 2, color = "darkgrey") +
  facet_wrap(vars(Ind_lab), ncol = 8) +
  labs(title = expression(bold("c) DIV")), x = "relative allelic depth (%)", y = "density") +
  theme_bw() +  # Move theme_bw() before theme()
  theme(
    strip.text = element_text(size = 8),   # Adjust facet label size
    axis.text = element_text(size = 6),    # Adjust axis tick label size
    axis.title = element_text(size = 8)    # Adjust axis title size
  )
ggsave(filename = "../output/nQuire_DIV.pdf", plot = DIV_denoised_density, width = 21, height = 12, units = "cm", dpi = 600) # save as vertical A4

## combine all species ##
combined_denoised <- plot_grid(ALP_denoised_density, MUL_denoised_density, DIV_denoised_density, ncol = 1, rel_heights = c(0.72, 0.2, 0.08))
ggsave(
  filename = "../output/nQuire_ALL_COMBINED.pdf",
  plot = combined_denoised,
  width = 21, height = 120, units = "cm", dpi = 600
)

# count how many samples were processed
length(levels(as.factor(ALP$Ind_lab))) # ALP 316
length(levels(as.factor(MUL$Ind_lab))) # MUL 86
length(levels(as.factor(DIV$Ind_lab))) # DIV 25



(denoised_density = ggplot(denoise, aes(x=relative_allelic_depth,weight=frequency)) + geom_density(linewidth=0.5) + facet_wrap(vars(ID)))
(denoised_smooth = ggplot() + geom_smooth(data = denoise, aes(x=relative_allelic_depth, y=frequency, color = "darkred")) +  theme_bw() + xlab("Alternative allele frequency") + ylab("Genotype frequency")+ facet_wrap(vars(ID)))

(denoised_density_combined = ggplot(denoise, aes(x=relative_allelic_depth,weight=frequency, group=ID, color=ID)) + geom_density(linewidth=0.5) + scale_color_viridis_d())
(denoised_smooth_combined = ggplot(denoise, aes(x=relative_allelic_depth,y=frequency, group=ID, color=ID)) + geom_smooth() + scale_color_viridis_d())

ggsave(filename = "../output/nQuire_CORE_SAMPLES.pdf", plot = denoised_density, width = 21, height = 29.7, units = "cm", dpi = 300) # save as vertical A4
png(filename = "../output/denoised_density.png", width = 3000, height = 1800)
denoised_density
dev.off()

png(filename = "../output/denoised_smooth.png", width = 900, height = 600)
denoised_smooth
dev.off()

png(filename = "../output/denoised_density_combined.png", width = 900, height = 600)
denoised_density_combined
dev.off()

png(filename = "../output/denoised_smooth_combined.png", width = 900, height = 600)
denoised_smooth_combined
dev.off()
