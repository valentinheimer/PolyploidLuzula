library(svglite)
library(rio)
library(tidyverse)
library(terra)
library(sf)
library(rnaturalearth)
library(tidyterra)
library(reshape2)
library(ggspatial)
library(raster)
library(viridis)
library(forcats)
library(grid)
library(ggsci)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(tidyverse)
library(scatterpie)
library(PieGlyph)
library(tidyr)
library(patchwork)
library(cowplot) 
library(ggrepel)
library(pheatmap)
library(vegan)
library(corrplot)
library(ade4)
library(ggpmisc)
library(performance)
library(scales)
library(RColorBrewer)
setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/Private_alleles")

#### 0 . Setup ####

#Colors
warm=brewer.pal(name = "RdYlBu", n = 11)[1:6]
cold=brewer.pal(name = "RdYlBu", n = 11)[7:11]

my_cols <- c(
  ALP = "#D75452",
  EXS = "#e1b22c",
  MUL = "#31588E"
)


#### 1. Metadata #### 
metadat = read.csv("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Samples/Samples_noOG.csv", sep = ",")


#### 2. Population statistics #### 
# private alleles for each species
# ALP
prAl_ALP = read.table("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/Private_alleles/ALP_private_allele_counts.txt", header = FALSE)
prAl_ALP$Species = "ALP"
# MUL
prAl_MUL = read.table("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/Private_alleles/MUL_private_allele_counts.txt", header = FALSE)
prAl_MUL$Species = "MUL"
# EXS
prAl_EXS = read.table("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/Private_alleles/EXS_private_allele_counts.txt", header = FALSE)
prAl_EXS$Species = "EXS"

prAl = rbind(prAl_ALP, prAl_MUL, prAl_EXS)
colnames(prAl) = c("Site", "PrAl", "Species")


# population stats from piawka for each species
popstats_ALP_raw = read.table("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/piawka/ALP_popstats_piawka.txt", header = TRUE)
popstats_ALP = popstats_ALP_raw %>% filter(pop2==".") %>% pivot_wider(id_cols = pop1, names_from = metric, values_from = value)
colnames(popstats_ALP)[1] = "Site"
hist(popstats_ALP$pi)

popstats_MUL_raw = read.table("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/piawka/MUL_popstats_piawka.txt", header = TRUE)
popstats_MUL = popstats_MUL_raw %>% filter(pop2==".") %>% pivot_wider(id_cols = pop1, names_from = metric, values_from = value)
colnames(popstats_MUL)[1] = "Site"
hist(popstats_MUL$pi)

popstats_EXS_raw = read.table("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/piawka/EXS_popstats_piawka.txt", header = TRUE)
popstats_EXS = popstats_EXS_raw %>% filter(pop2==".") %>% pivot_wider(id_cols = pop1, names_from = metric, values_from = value)
colnames(popstats_EXS)[1] = "Site"
hist(popstats_EXS$pi)

# combine all species
popstats_all = rbind(popstats_ALP, popstats_MUL, popstats_EXS)


# population differentiation
popdiff_ALP = popstats_ALP_raw %>% filter(pop2!=".") %>%  pivot_wider(id_cols = c(pop1, pop2), names_from = metric, values_from = value)
popdiff_MUL = popstats_MUL_raw %>% filter(pop2!=".") %>%  pivot_wider(id_cols = c(pop1, pop2), names_from = metric, values_from = value)
popdiff_EXS = popstats_EXS_raw %>% filter(pop2!=".") %>%  pivot_wider(id_cols = c(pop1, pop2), names_from = metric, values_from = value)
popdiff_ALP$Species.abbreviation = "ALP"
popdiff_MUL$Species.abbreviation = "MUL"
popdiff_EXS$Species.abbreviation = "EXS"  
hist(popdiff_ALP$Rho)
hist(popdiff_MUL$Rho)

popdiff_all = rbind(popdiff_ALP, popdiff_MUL, popdiff_EXS)


# mean per species
popdiff_all %>% group_by(Species.abbreviation) %>% 
  summarize(
    mean_rho = mean(Rho),
    mean_Fst = mean(Fst_WC),
    mean_dxy = mean(Dxy)
  ) %>% 
  ungroup


# per individual pi (Ho)
Ho_ALP_raw = read.table("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/piawka/ALP_ind_Ho.txt", header = TRUE)
Ho_ALP = Ho_ALP_raw %>% filter(pop2==".") %>% pivot_wider(id_cols = pop1, names_from = metric, values_from = value)
colnames(Ho_ALP)[1] = "Sample"
hist(Ho_ALP$het)

Ho_EXS_raw = read.table("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/piawka/EXS_ind_Ho.txt", header = TRUE)
Ho_EXS = Ho_EXS_raw %>% filter(pop2==".") %>% pivot_wider(id_cols = pop1, names_from = metric, values_from = value)
colnames(Ho_EXS)[1] = "Sample"
hist(Ho_EXS$het)

Ho_MUL_raw = read.table("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/piawka/MUL_ind_Ho.txt", header = TRUE)
Ho_MUL = Ho_MUL_raw %>% filter(pop2==".") %>% pivot_wider(id_cols = pop1, names_from = metric, values_from = value)
colnames(Ho_MUL)[1] = "Sample"
hist(Ho_MUL$het)

Ho_ALP$Species.abbreviation = "ALP"
Ho_MUL$Species.abbreviation = "MUL"
Ho_EXS$Species.abbreviation = "EXS"  

# combine all species
Ho_all = rbind(Ho_ALP, Ho_MUL, Ho_EXS)
Ho_all$Site = metadat[match(Ho_all$Sample, metadat$Sample),"Site"]

# compute mean heterozygosity per population 
Ho_all_pop <- Ho_all %>%
  group_by(Species.abbreviation, Site) %>%
  summarise(
    het = mean(het, na.rm = TRUE),
    .groups = "drop"
  )
#Ho_all_pop$Site = as.factor(as.character(Ho_all_pop$Site))
Ho_all_pop = Ho_all_pop %>% dplyr::select(-Species.abbreviation)


# compute mean population locations
popdat <- metadat %>%
  filter(Site %in% popstats_all$Site & Species.abbreviation != "xALPxMUL") %>% # only keep sites for which we have popstats (N > 1)
  group_by(Species.abbreviation, Site) %>%
  summarise(
    Latitude = mean(Latitude, na.rm = TRUE),
    Longitude = mean(Longitude, na.rm = TRUE),
    .groups = "drop"
  )

# merge with private allelels
df = left_join(popdat, prAl, by = "Site") # treat mixed-species sites as single site (in contrast to SDMs)

# merge with other popstats
df = left_join(df, popstats_all, by = "Site") 

# merge with  mean heterozygosity
df = left_join(df, Ho_all_pop, by = "Site") 
levels(as.factor(df$Species.abbreviation))


# compute min and max for popstats
result <- df %>%
  pivot_longer(
    cols = c(PrAl,pi, thetaW, TajD, het),
    names_to = "statistic",
    values_to = "value"
  ) %>%
  group_by(Species.abbreviation, statistic) %>%
  filter(value == min(value, na.rm = TRUE) |
           value == max(value, na.rm = TRUE)) %>%
  mutate(extreme = ifelse(value == min(value, na.rm = TRUE),
                          "lowest", "highest")) %>%
  ungroup()

write.csv(result, "species_population_extremes.csv", row.names = FALSE)


#### 3. Test for effect of distance to expansion origin on pi #### 
# Compute euclidean distance to origin of range expansion
# populations 
df_sf <- st_as_sf(df, coords = c("Longitude", "Latitude"), crs = 4326)
df_sf <- st_transform(df_sf, 3035)          # Europe LAEA projection

#EXS
origin_sf_EXS <- st_sfc(st_point(c(11.9111, 45.5758)), crs = 4326)
origin_sf_EXS <- st_transform(origin_sf_EXS, 3035)
df$distance_m_EXS <- as.numeric(st_distance(df_sf, origin_sf_EXS))
df$distance_km_EXS <- df$distance_m_EXS / 1000

#MUL
origin_sf_MUL <- st_sfc(st_point(c(13.8556, 46.8131)), crs = 4326)
origin_sf_MUL <- st_transform(origin_sf_MUL, 3035)
df$distance_m_MUL <- as.numeric(st_distance(df_sf, origin_sf_MUL))
df$distance_km_MUL <- df$distance_m_MUL / 1000

#ALP
origin_sf_ALP <- st_sfc(st_point(c(8.8000, 46.3838)), crs = 4326)
origin_sf_ALP <- st_transform(origin_sf_ALP, 3035)
df$distance_m_ALP <- as.numeric(st_distance(df_sf, origin_sf_ALP))
df$distance_km_ALP <- df$distance_m_ALP / 1000

# Plots and linear models
# EXS
pi_vs_orign_EXS = ggplot() +
  geom_point(data = df[df$Species.abbreviation == "EXS", ], aes(x = distance_km_EXS, y = pi)) + 
  geom_smooth(data = df[df$Species.abbreviation == "EXS", ], aes(x = distance_km_EXS, y = pi), method = lm) +
  theme_bw()
ggsave(plot = pi_vs_orign_EXS, filename = "pi_vs_origin_EXS.pdf", height = 8, width = 10, units = "cm")

EXS_lm_pi = lm(data = df[df$Species.abbreviation == "EXS", ], pi~distance_km_EXS)
summary(EXS_lm_pi)
check_model(EXS_lm_pi)
pdf(file = "Model_check_EXS_pi_vs_origin.pdf", width = 12, height = 10)
check_model((EXS_lm_pi))
dev.off()


# MUL
pi_vs_orign_MUL = ggplot() +
  geom_point(data = df[df$Species.abbreviation == "MUL", ], aes(x = distance_m_MUL, y = pi)) + 
  geom_smooth(data = df[df$Species.abbreviation == "MUL", ], aes(x = distance_m_MUL, y = pi), method = lm) +
  theme_bw()
ggsave(plot = pi_vs_orign_MUL, filename = "pi_vs_origin_MUL.pdf", height = 8, width = 10, units = "cm")

MUL_lm_pi = lm(data = df[df$Species.abbreviation == "MUL", ], pi~distance_m_MUL)
summary(MUL_lm_pi)
check_model(MUL_lm_pi)
pdf(file = "Model_check_MUL_pi_vs_origin.pdf", width = 12, height = 10)
check_model(MUL_lm_pi)
dev.off()


# ALP
pi_vs_orign_ALP = ggplot() +
  geom_point(data = df[df$Species.abbreviation == "ALP", ], aes(x = distance_km_ALP, y = pi)) + 
  geom_smooth(data = df[df$Species.abbreviation == "ALP", ], aes(x = distance_km_ALP, y = pi), method = lm) +
  theme_bw()
ggsave(plot = pi_vs_orign_ALP, filename = "pi_vs_origin_ALP.pdf", height = 8, width = 10, units = "cm")

ALP_lm_pi = lm(data = df[df$Species.abbreviation == "ALP", ], pi~distance_km_ALP)
summary(ALP_lm_pi)
check_model(ALP_lm_pi)
pdf(file = "Model_check_ALP_pi_vs_origin.pdf", width = 12, height = 10)
check_model(ALP_lm_pi)
dev.off()


### Test popstats among species ###
df_long = df %>% pivot_longer(cols = c("PrAl", "pi", "thetaW", "TajD", "het"), names_to = "metric", values_to = "y")
df_long$Species.abbreviation = as.factor(df_long$Species.abbreviation)
# Define species pairs
my_comparisons <- list(
  c("ALP", "EXS"),
  c("ALP", "MUL"),
  c("EXS", "MUL")
)

popstats_boxplot = ggplot(df_long, aes(x = Species.abbreviation, y = y, fill = Species.abbreviation)) +
  geom_boxplot(cex = 0.7, lwd  = 0.5) +
  facet_wrap(~ metric, scales = "free_y", shrink = TRUE) +
  scale_fill_manual(values = my_cols) +
  stat_compare_means(
    comparisons = my_comparisons,   # pairwise comparisons
    method = "wilcox.test",
    label = "p.signif",             # use significance stars
    hide.ns = FALSE,                  # hide non-significant
    vjust = 0,
    size = 3
  ) +
  labs(x = "Species") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  theme_bw() +
  theme(axis.text = element_text(color = "black", size = 12),
        axis.title = element_text(color = "black", size = 18),
        axis.title.y = element_blank(),
        legend.position = "none")
ggsave(plot = popstats_boxplot, filename = paste0("Popstats_boxplot.pdf"), height = 16, width = 14, units = "cm")  # save it 

# summary statistics
summary_popstats = df %>%
  group_by(Species.abbreviation) %>%
  summarise(
    n = n(),
    across(
      where(is.numeric),
      list(
        mean = ~mean(.x, na.rm = TRUE),
        sd   = ~sd(.x, na.rm = TRUE),
        min  = ~min(.x, na.rm = TRUE),
        max  = ~max(.x, na.rm = TRUE)
      ),
      .names = "{.col}_{.fn}"
    )
)
summary_popstats

write.csv(file = "Summary_popstats.csv", summary_popstats)

# population differentiation
rho_plot = ggplot(data = popdiff_all, aes(x = Species.abbreviation, y = Rho, fill = Species.abbreviation)) + 
  geom_violin() +
  geom_boxplot(fill = "white", width = 0.2, cex = 0.9) +
  scale_fill_manual(values = my_cols) +
  stat_compare_means(
    comparisons = my_comparisons,   # pairwise comparisons
    method = "wilcox.test",
    label = "p.signif",             # use significance stars
    hide.ns = FALSE                  # hide non-significant
  ) +
  labs(x = "Species", y = "Rho") +
  theme_bw() +
  theme(axis.text = element_text(color = "black", size = 12),
        axis.title = element_text(color = "black", size = 18),
        legend.position = "none")
ggsave(plot = rho_plot, filename = paste0("Rho_boxplot.pdf"), height = 12, width = 8, units = "cm")  # save it 



#### 4. Isolation-by-distance and isolation-by-environment #### 

species <- c("ALP", "EXS", "MUL")

mantel_ibd_res <- data.frame()
mantel_ibe_res <- data.frame()
mantel_partial_res <- data.frame()

## Load environmental raster
env_stack <- rast(
  "/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Niche_modelling/env/env_stack_cropped.tif"
)
env_stack <- project(env_stack, "EPSG:4326")


## 1.  Isolation-by-distance (IBD)
for (spec in species) {
  
  message("IBD – processing ", spec)
  
  ##  Population data
  IBD_dat <- popdat %>% filter(Species.abbreviation == spec)
  IBD_dat$Population <- metadat[match(IBD_dat$Site, metadat$Site), "ID"]
  
  ##  Geographic distance
  pop_sf <- st_as_sf(IBD_dat, coords = c("Longitude", "Latitude"), crs = 4326) |>
    st_transform(3035)
  
  geo_dist <- st_distance(pop_sf)
  rownames(geo_dist) <- colnames(geo_dist) <- pop_sf$Population
  
  ##  Genetic distance (rho / (1 − rho))
  popdiff <- popdiff_all %>% filter(Species.abbreviation == spec)
  popdiff$Population1 <- metadat[match(popdiff$pop1, metadat$Site), "ID"]
  popdiff$Population2 <- metadat[match(popdiff$pop2, metadat$Site), "ID"]
  
  pops <- unique(c(popdiff$Population1, popdiff$Population2))
  gen_dist <- matrix(NA, length(pops), length(pops),
                     dimnames = list(pops, pops))
  
  for (i in seq_len(nrow(popdiff))) {
    p1 <- as.character(popdiff$Population1[i])
    p2 <- as.character(popdiff$Population2[i])
    rho <- popdiff$Rho[i]
    gen_dist[p1, p2] <- rho / (1 - rho)
    gen_dist[p2, p1] <- rho / (1 - rho)
  }
  
  ## Mantel test
  common <- intersect(rownames(gen_dist), rownames(geo_dist))
  gen_m <- as.dist(gen_dist[common, common])
  geo_m <- as.dist(geo_dist[common, common])
  
  mantel_res <- mantel(gen_m, geo_m, permutations = 20000)
  
  mantel_ibd_res <- rbind(
    mantel_ibd_res,
    data.frame(
      Species = spec,
      Mantel_r = mantel_res$statistic,
      P_value  = mantel_res$signif,
      N_pops   = length(common)
    )
  )
  
#  plot
  df_plot <- data.frame(
    geo = as.vector(geo_m),
    gen = as.vector(gen_m)
  )
  
  p <- ggplot(df_plot, aes(geo, gen)) +
    geom_point(alpha = 0.5, pch = 1) +
    geom_smooth(method = "lm", color = "red") +
    annotate(
      "text",
      x = min(df_plot$geo),
      y = max(df_plot$gen),
      hjust = 0,
      label = paste0(
        "Mantel r = ", round(mantel_res$statistic, 3),
        "\np = ", signif(mantel_res$signif, 3)
      )
    ) +
    theme_bw() +
    labs(
      x = "Geographic distance (m)",
      y = "Genetic distance (rho / (1 − rho))"
    )
  
  ggsave(paste0(spec, "_IBD_scatterplot.pdf"), p, width = 12, height = 12, units = "cm")
}

write.table(mantel_ibd_res, "Mantel_IBD_results.txt",
            quote = FALSE, sep = "\t", row.names = FALSE)

## 2.  Isolation-by-environment (IBE)
for (spec in species) {
  
  message("IBE – processing ", spec)
  
  IBE_dat <- popdat %>% filter(Species.abbreviation == spec)
  
  ## environmental data extraction (climate, bedrock, soil, topography)
  clim_vals <- terra::extract(
    env_stack,
    IBE_dat[, c("Longitude", "Latitude")]
  )[, -1]
  
  clim_vals <- clim_vals[, apply(clim_vals, 2, sd, na.rm = TRUE) > 0]
  clim_scaled <- scale(clim_vals)
  
  ## PCA
  env_pca <- prcomp(clim_scaled)
  scores <- as.data.frame(env_pca$x[, 1:2])
  scores$Site <- IBE_dat$Site
  
  ## Environmental distance
  env_dist <- as.matrix(dist(scores[, 1:2]))
  rownames(env_dist) <- colnames(env_dist) <- scores$Site
  
  ## Genetic distance
  popdiff <- popdiff_all %>% filter(Species.abbreviation == spec)
  pops <- unique(c(popdiff$pop1, popdiff$pop2))
  gen_dist <- matrix(NA, length(pops), length(pops),
                     dimnames = list(pops, pops))
  
  for (i in seq_len(nrow(popdiff))) {
    p1 <- as.character(popdiff$pop1[i])
    p2 <- as.character(popdiff$pop2[i])
    rho <- popdiff$Rho[i]
    gen_dist[p1, p2] <- gen_dist[p2, p1] <- rho / (1 - rho)
  }
  
  common <- intersect(rownames(gen_dist), rownames(env_dist))
  gen_m <- as.dist(gen_dist[common, common])
  env_m <- as.dist(env_dist[common, common])
  
  ## Mantel IBE
  mantel_env <- mantel(gen_m, env_m, permutations = 20000)
  
  mantel_ibe_res <- rbind(
    mantel_ibe_res,
    data.frame(
      Species = spec,
      Mantel_r = mantel_env$statistic,
      P_value  = mantel_env$signif,
      N_pops   = length(common)
    )
  )
  
  ## Partial Mantel test (eco | geo)
  pop_sf <- st_as_sf(IBE_dat, coords = c("Longitude", "Latitude"), crs = 4326) |>
    st_transform(3035)
  
  geo_dist <- st_distance(pop_sf)
  rownames(geo_dist) <- colnames(geo_dist) <- pop_sf$Site
  geo_m <- as.dist(geo_dist[common, common])
  
  mantel_partial <- mantel.partial(gen_m, env_m, geo_m, permutations = 20000)
  
  mantel_partial_res <- rbind(
    mantel_partial_res,
    data.frame(
      Species = spec,
      Partial_r = mantel_partial$statistic,
      P_value   = mantel_partial$signif
    )
  )
  ## ---- Scatter plot
  df_plot <- data.frame(
    geo = as.vector(geo_m),
    env = as.vector(env_m)
  )
  p <- ggplot(df_plot, aes(geo, env)) +
    geom_point(alpha = 0.5, pch = 1) +
    geom_smooth(method = "lm", color = "red") +
    annotate(
      "text",
      x = min(df_plot$geo),
      y = max(df_plot$env),
      hjust = 0,
      label = paste0(
        "Mantel r = ", round(mantel_partial$statistic, 3),
        "\np = ", signif(mantel_partial$signif, 3)
      )
    ) +
    theme_bw() +
    labs(
      x = "Environmental distance",
      y = "Genetic distance (rho / (1 − rho))"
    )
  
  ggsave(paste0(spec, "_IBE_scatterplot.pdf"), p, width = 12, height = 12, units = "cm")
}

write.table(mantel_ibe_res, "Mantel_IBE_results.txt",
            quote = FALSE, sep = "\t", row.names = FALSE)

write.table(mantel_partial_res, "Mantel_partial_IBE_geo_results.txt",
            quote = FALSE, sep = "\t", row.names = FALSE)

