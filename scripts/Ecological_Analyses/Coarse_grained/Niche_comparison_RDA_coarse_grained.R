## Ecological Niche Quantification Script
## Written by Olivier Broennimann. Department of Ecology and Evolution (DEE).
## 16.01.2019. University of Lausanne, Switzerland
## Adapted by TZ and VH

library(ecospat)  # Ecological niche analysis and modeling
library(terra)    # Spatial data handling and raster processing
library(tidyverse)  # Data manipulation and visualization
library(ade4)     # Multivariate data analysis
library(raster)   # Raster manipulation
library(lawstat)
library(dplyr)
library(corrplot)
library(parallel)
library(purrr)
library(vegan)
library(broom)
library(geometry)
library(gridGraphics)
library(patchwork)
library(cowplot)
library(ENMTools)
library(stats)
library(dismo)
library(terra)
library(rstatix)
library(ggpubr)
library(car)

#### 0. Setup ####
setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Niche_comparison/Climate")

#### 1. Load precropped environmental data (from Niche_modelling_RDA.R) ####
env_stack_cropped <- rast("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Niche_modelling/env/env_stack_cropped.tif")
clim = env_stack_cropped
crs(clim)


#### 2. Clean and prepare occurrence data ####
inds <- read.csv("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Niche_modelling/Occurences/Samples_noOG.csv", header = TRUE, sep = ",")

# remove outgroup and hybrid samples
inds = subset(inds, inds$Species.abbreviation %in% c("ALP", "EXS", "MUL"))
# remove samples with >50% missing data
missing = c("EXS_21971_01", "ALP_21041_06")
inds = subset(inds, !(inds$Sample %in% missing))

# compute mean site coordinates for each species
pres= inds %>% group_by(Species.abbreviation, ID) %>%
  summarise(Latitude = mean(Latitude), Longitude = mean(Longitude)) %>%
  ungroup() 
pres = data.frame(pres)
plot(pres$Longitude, pres$Latitude, col = as.factor(pres$Species.abbreviation), pch = 19)


nrow(pres[pres$Species.abbreviation == "ALP", ] ) #59
nrow(pres[pres$Species.abbreviation == "MUL", ] ) #20
nrow(pres[pres$Species.abbreviation == "EXS", ] ) #53

colnames(pres) = c("Species", "Site", "Lat", "Lon")
pres_xy = pres[,c("Lon", "Lat")]
pres_vec = vect(pres, geom = c("Lon", "Lat"), crs = "EPSG:4326")
# Reproject to EPSG:3035
pres_3035 <- project(pres_vec, "EPSG:3035")
# Extract coordinates
pres_3035_df <- as.data.frame(pres_3035, geom = "XY")

occ_all = pres_3035_df

# check
ggplot() +
  # DEM background
  tidyterra::geom_spatraster(data = clim$bedrock_acidity, inherit.aes = FALSE) +
  geom_point(data = occ_all, aes(x = x, y = y, color = Species), size = 2) +
  geom_text(data = occ_all, aes(label = Site, x = x, y = y), color = "black", size = 2)


# Create a spatial object for occurrence coordinates
coords <- unique(occ_all[, c("x", "y")])

#### 3. Get climate data for occurences ####
# Convert `terra` raster to `raster` (dismo needs raster::Raster* object)
clim_r <- raster::stack(clim)

clim.sites <- na.exclude(data.frame(terra::extract(clim, occ_all[,c("x", "y")])))[, 1:nlyr(clim)+1]

# Generate background points (10,000) avoiding occurrence points (run only ocne!)
 # set.seed(123)
 # bkg_points <- randomPoints(mask = clim_r[[1]],    # a single raster layer is enough as mask
 #                           n = 10000,             # number of background points
 #                           p = coords,            # points to avoid (presences)
 #                           ext = extent(clim_r)+50000,  # spatial extent to sample from (extend of occurrences + 50km)
 #                           warn = TRUE)           # gives warning if too close to presence points

# # Save background points as CSV
# write.csv(bkg_points, "Results/background_points.csv", row.names = FALSE)
#Load previously saved background points
bkg_points <- read.csv("Results/background_points.csv")

clim.bkg_rd <- na.exclude(data.frame(terra::extract(clim, bkg_points[, 1:2])))[, 1:nlyr(clim)+1] 

# Combine occurences and background points
clim.bkg <- clim.bkg_rd |> 
   rbind(clim.sites) # |> 
   #dplyr::select(c(bio4, bio10, bio15, bio18, carbon))

occ_climate = cbind(occ_all, clim.sites)



#### 4. Niche comparison ####
# define data
data = occ_climate

### Add combined group MUL+EXS (to test for expected additivity of allopolyploids)
data$Species.grouped <- data$Species
data$Species.grouped[data$Species %in% c("MUL", "EXS")] <- "MULEXS"


# Define colors for species pairs (add one more for ALP vs MULEXS)
my_cols_list <- list(
  c("#31588E", "#e1b22c"),   # MUL_4x vs EXS
  c("#31588E", "#D75452"),   # MUL_4x vs ALP
  c("#e1b22c", "#D75452"),   # EXS vs ALP
  c("#7FB77E", "#D75452")    # MULEXS vs ALP 
)


# Species of interest
all_species <- c("MUL", "EXS", "ALP") # ALP must be last for tests of unfilling etc.
# Add combined group into species list for comparisons
all_species_grouped <- c(all_species, "MULEXS")

# Initialize storage lists
data_list <- list()
pca_list <- list()
pca_scores_list <- list()
screeplot_list <- list()
crcircle_list <- list()
niche_plots_list <- list()

vars <- colnames(clim.bkg_rd)  # predictor variables

# Use all data (no groups now)
bg_dat <- clim.bkg_rd
bg_dat_preds <- bg_dat[, vars]

# PCA on environmental background
pca_all <- dudi.pca(bg_dat_preds, center = TRUE, scale = TRUE, scannf = FALSE, nf = 2)
pca_scores_all <- pca_all$li

screeplot(pca_all, main = "Screeplot - All species")
screeplot_list[[1]] <- recordPlot()
s.corcircle(pca_all$co)
crcircle_list[[1]] <- recordPlot()

# Generate all pairwise species comparisons
species_pairs <- t(combn(all_species, 2))
# Add ALP vs MULEXS only
species_pairs <- rbind(species_pairs, c("MULEXS", "ALP"))


niche_plots_list <- vector("list", nrow(species_pairs))  # one list per species pair
for (j in seq_len(nrow(species_pairs))) {
  niche_plots_list[[j]] <- vector("list", length(vars))    # pre-allocate inner list
}


for (j in 1:nrow(species_pairs)) {
  sp0 <- species_pairs[j, 1]
  sp1 <- species_pairs[j, 2]
  
  if (sp0 == "MULEXS") {
    clim.sp0 <- na.exclude(clim.sites[data$Species.grouped == sp0, ])
    clim.sp1 <- na.exclude(clim.sites[data$Species.grouped == sp1, ])
  }
  else {
    clim.sp0 <- na.exclude(clim.sites[data$Species == sp0, ])
    clim.sp1 <- na.exclude(clim.sites[data$Species == sp1, ])
  }
  
  if (nrow(clim.sp0) == 0 || nrow(clim.sp1) == 0) {
    cat(sprintf("Skipping comparison: %s vs %s (no data available)\n", sp0, sp1))
    next
  }
  scores.bkg <- pca_all$li
  scores.sp0 <- suprow(pca_all, clim.sp0)$lisup
  scores.sp1 <- suprow(pca_all, clim.sp1)$lisup
  
  z0 <- ecospat.grid.clim.dyn(pca_scores_all, pca_scores_all, scores.sp0, R = 100, extend.extent = c(-2,2,-2,2))
  z1 <- ecospat.grid.clim.dyn(pca_scores_all, pca_scores_all, scores.sp1, R = 100, extend.extent = c(-2,2,-2,2))
  
  my_cols <- my_cols_list[[j]]
  
  equ <- ecospat.niche.equivalency.test(z0, z1, rep = 1000, overlap.alternative = "lower", expansion.alternative = "higher", 
                                        stability.alternative = "lower", unfilling.alternative = "higher", ncores = detectCores() - 1)
  sim <- ecospat.niche.similarity.test(z0, z1, rep = 1000, rand.type = 1, overlap.alternative = "higher", expansion.alternative = "higher", 
                                       stability.alternative = "lower", unfilling.alternative = "higher", ncores = detectCores() - 1)
  
  overlap <- data.frame(Species1 = sp0, Species2 = sp1,
                        D = ecospat.niche.overlap(z0, z1, cor = FALSE)$D,
                        I = ecospat.niche.overlap(z0, z1, cor = FALSE)$I) # also uncor for plots
  
  equivalency <- data.frame(Species1 = sp0, Species2 = sp1,
                            pD = equ$p.D, 
                            pI = equ$p.I,
                            pexp = equ$p.expansion,
                            pstab = equ$p.stability,
                            punf = equ$p.unfilling)
  
  similarity <- data.frame(Species1 = sp0, Species2 = sp1,
                           pD = sim$p.D, 
                           pI = sim$p.I,
                           pexp = sim$p.expansion,
                           pstab = sim$p.stability,
                           punf = sim$p.unfilling)
  
  # Save plots
  dir.create("Results/Species", showWarnings = FALSE)
  plot_file <- sprintf("Results/Species/%s_vs_%s_combined.pdf", sp0, sp1)
  pdf(plot_file, width = 11, height = 8)
  par(mfrow = c(2, 3))
  
  # niche dynamics (stability, unfilling, expansion)
  dyn_res = ecospat.niche.dyn.index (z0, z1, intersection=0)
  niche_dynamics = cbind(sp0, sp1, as.data.frame(t(dyn_res$dynamic.index.w)), as.data.frame(t(dyn_res$category_quantity)))
  
  dynamics_file <- "Results/Species/species_niche_dynamics.csv"
  write.table(niche_dynamics, file = dynamics_file, sep = ",", append = TRUE, col.names = !file.exists(dynamics_file), row.names = FALSE)
  

  ecospat.plot.niche(z0, title = sp0)
  points(scores.sp0,  pch = 18, col = my_cols[1], cex = 1.5)
  ecospat.plot.niche(z1, title = sp1)
  points(scores.sp1, pch = 18, col = my_cols[2], cex = 1.5)
  ecospat.plot.niche.dyn(z0, z1, col.unf = my_cols[1], col.exp = my_cols[2], col.stab = "grey")
  points(scores.sp0,  pch = 18, col = my_cols[1], cex = 1.5)
  points(scores.sp1, pch = 18, col = my_cols[2], cex = 1.5)
  ecospat.plot.contrib(pca_all$co, pca_all$eig)
  ecospat.plot.overlap.test(equ, "D", "Equivalency")
  ecospat.plot.overlap.test(sim, "D", "Similarity")
  
  dev.off()
  
  
  ## with centroids ##
  plot_file <- sprintf("Results/Species/%s_vs_%s_combined_centroids.pdf", sp0, sp1)
  pdf(plot_file, width = 11, height = 8)
  par(mfrow = c(2, 3))
  
  ecospat.plot.niche(z0, title = sp0)
  points(scores.sp0,  pch = 18, col = my_cols[1], cex = 1.5)
  ecospat.plot.niche(z1, title = sp1)
  points(scores.sp1, pch = 18, col = my_cols[2], cex = 1.5)
  ecospat.plot.niche.dyn(z0, z1, col.unf = my_cols[1], col.exp = my_cols[2], col.stab = "grey", transparency = 40)
  points(median(scores.sp0[,1]), median(scores.sp0[,2]), pch = 16, col = my_cols[1], cex = 2.5)
  points(median(scores.sp1[,1]), median(scores.sp1[,2]), pch = 16, col = my_cols[2], cex = 2.5)
  ecospat.shift.centroids(scores.sp0, scores.sp1, scores.bkg, scores.bkg, col = "white")
  ecospat.plot.contrib(pca_all$co, pca_all$eig)
  ecospat.plot.overlap.test(equ, "D", "Equivalency")
  ecospat.plot.overlap.test(sim, "D", "Similarity")
  
  dev.off()
  
  # One variable at a time
  plot_file <- sprintf("Results/Species/uni_overlap_%s_vs_%s.pdf", sp0, sp1)
  pdf(plot_file, width = 14, height = 9)
  par(mfrow = c(4, 5))
  
  for (k in 1:length(vars)) {
    # sp0
    z0_uni <- ecospat.grid.clim.dyn(glob = bg_dat_preds[k], glob1 = bg_dat_preds[k],
                                    sp = clim.sp0[k], R = 100, th.sp = 0)
    # sp1
    z1_uni <- ecospat.grid.clim.dyn(glob = bg_dat_preds[k], glob1 = bg_dat_preds[k],
                                    sp = clim.sp1[k], R = 100, th.sp = 0)
    
    # Draw once
    ecospat.plot.niche.dyn(z0_uni, z1_uni,
                           col.unf = unlist(my_cols_list[[j]])[1],
                           col.exp = unlist(my_cols_list[[j]])[2],
                           col.stab = "grey",
                           transparency = 50,
                           title = paste(vars[k], "overlap", sp0, "vs", sp1),
                           name.axis1 = paste0(vars[k]),
                           intersection = 0)
    
    # Then record that plot
    niche_plots_list[[j]][[k]] <- recordPlot()
  }
  
  dev.off()
  
  
  
  
  # Save tables
  overlap_file <- "Results/Species/species_overlap.csv"
  equivalency_file <- "Results/Species/species_equivalency.csv"
  similarity_file <- "Results/Species/species_similarity.csv"
  
  write.table(overlap, file = overlap_file, sep = ",", append = TRUE, col.names = !file.exists(overlap_file), row.names = FALSE)
  write.table(equivalency, file = equivalency_file, sep = ",", append = TRUE, col.names = !file.exists(equivalency_file), row.names = FALSE)
  write.table(similarity, file = similarity_file, sep = ",", append = TRUE, col.names = !file.exists(similarity_file), row.names = FALSE)

  
  
  ## compute mean niche position and breadth along the first two environmental axes (build-in ecospat version, not in use) ##
  # Convert to dataframes and label
  # species 1
  glob_df0 <- as.data.frame(z0$glob1)
  colnames(glob_df0) <- c("Axis1", "Axis2")
  glob_df0$abundance <- 0  # absence / background
  
  sp_df0 <- as.data.frame(z0$sp)
  colnames(sp_df0) <- c("Axis1", "Axis2")
  sp_df0$abundance <- 1  # presence
  
  # species 2
  glob_df1 <- as.data.frame(z1$glob1)
  colnames(glob_df1) <- c("Axis1", "Axis2")
  glob_df1$abundance <- 0  # absence / background
  
  sp_df1 <- as.data.frame(z1$sp)
  colnames(sp_df1) <- c("Axis1", "Axis2")
  sp_df1$abundance <- 1  # presence
  
  
  # Combine both
  species_env_df0 <- bind_rows(sp_df0, glob_df0)
  species_env_df1 <- bind_rows(sp_df1, glob_df1)
  
  POSNB0<-ecospat.nichePOSNB(species_env_df0, colvar= c(1:2), colfreq = 3)
  POSNB1<-ecospat.nichePOSNB(species_env_df1, colvar= c(1:2), colfreq = 3)
  POSNB = rbind(POSNB0, POSNB1) # dummy because ecospat needs more than 1 species
  rownames(POSNB) = c(sp0, sp1)
  niche_breadth = ecospat.nicheNBmean(POSNB,w=c(pca_all$eig[1:2]))
  niche_stats = cbind(POSNB, niche_breadth)
  niche_stats_file <- "Results/Species/niche_position_breadthsPC1PC2.csv"
  
  write.table(niche_stats, file = niche_stats_file, sep = ",", append = TRUE, col.names = !file.exists(overlap_file), row.names = c(sp0, sp1))
  
  
  ## niche position and breadth (custom to perform statistics) ##
  R = 100 # dimension of gridding of env space
  r = 100 # number of replicates 
  
  niche_list = list()
  for (k in 1:1000){
    
    niche <- data.frame(matrix(ncol=10,nrow=1, dimnames=list(NULL, c("SpeciesA", "posA1", "breadthA1", "posA2", "breadthA2", "SpeciesB", "posB1", "breadthB1", "posB2", "breadthB2"))))
    scores.df = data.frame(matrix(ncol = 3, nrow = 2*r)) # length is number of samples drawn
    colnames(scores.df) = c("Species", "ScoresPC1", "ScoresPC2")
    
    
    
    c0 <- sample(1:(R * R), r, prob = values(z0$z.uncor)) #row index of 1000 random pixel weighted by density along PC1 and PC2
    c1 <- sample(1:(R * R), r, prob = values(z1$z.uncor))
    # species 0
    y0 = (c0 %/% R) + 1
    y0 = 100-y0
    x0 = c0 %% R # coordinates of the pixels along CP1 and CP2
    CP.sim0 <- z0$x[x0] # scores of random pixels on CP1
    CP2.sim0 <- z0$y[y0] # scores of random pixels on CP2
    
    niche$SpeciesA = sp0
    niche$posA1 <- median(CP.sim0) # niche position on CP1
    niche$breadthA1 <- sd(CP.sim0) # niche breadth on CP1
    niche$posA2 <- median(CP2.sim0) # niche position on CP2
    niche$breadthA2 <- sd(CP2.sim0) # niche breadth on CP2
    scores.df$Species[1:r] = sp0
    scores.df$ScoresPC1[1:r] = CP.sim0
    scores.df$ScoresPC2[1:r] = CP2.sim0
    
    # species 1
    y1 = (c1 %/% R) + 1
    y1 = 100-y1
    x1 = c1 %% R # coordinates of the pixels along CP1 and CP2
    CP.sim1 <- z1$x[x1] # scores of random pixels on CP1
    CP2.sim1 <- z1$y[y1] # scores of random pixels on CP2
    
    niche$SpeciesB = sp1
    niche$posB1 <- median(CP.sim1) # niche position on CP1
    niche$breadthB1 <- sd(CP.sim1) # niche breadth on CP1
    niche$posB2 <- median(CP2.sim1) # niche position on CP2
    niche$breadthB2 <- sd(CP2.sim1) # niche breadth on CP2
    scores.df$Species[(r+1):(2*r)] = sp1
    scores.df$ScoresPC1[(r+1):(2*r)] = CP.sim1
    scores.df$ScoresPC2[(r+1):(2*r)] = CP2.sim1
    
    
    # exploratory: Levene test on CP1 and CP2
    scores.df$Species = as.factor(scores.df$Species)
    # PC1
    niche$levene_test_df_PC1 = leveneTest(scores.df$ScoresPC1, scores.df$Species, location = "mean")[[1]][1] # Levene test along PC1
    niche$levene_test_stat_PC1 = leveneTest(scores.df$ScoresPC1, scores.df$Species, location = "mean")[[2]][1]
    niche$levene_test_pval_PC1 = leveneTest(scores.df$ScoresPC1, scores.df$Species, location = "mean")[[3]][1] 
    # PC2
    niche$levene_test_df_PC2 = leveneTest(scores.df$ScoresPC2, scores.df$Species, location = "mean")[[1]][1] # Levene test along PC2
    niche$levene_test_stat_PC2 = leveneTest(scores.df$ScoresPC2, scores.df$Species, location = "mean")[[2]][1]
    niche$levene_test_pval_PC2 = leveneTest(scores.df$ScoresPC2, scores.df$Species, location = "mean")[[3]][1] 
    
    
    
    # Process and append niche data
    niche_df <- as.data.frame(niche)
    niche_list[[k]] <- niche_df
  }
  
  niche_list_df = do.call(rbind, niche_list)
  combined_niche_file = "Results/Species/niche_resampled.csv"
  write.table(niche_list_df, file = combined_niche_file, sep = ",", append = TRUE, col.names = !file.exists(combined_niche_file), row.names = FALSE)
  
  
  # perform Welchs's t test to test for mean differences in niche positions and breadths (not in use, instead ANOVA is used in the follow up script to test all species)
  niche_long <- niche_list_df %>%
    select(
      SpeciesA, SpeciesB,
      posA1, breadthA1, posA2, breadthA2,
      posB1, breadthB1, posB2, breadthB2
    ) %>%
    pivot_longer(
      cols = starts_with(c("pos", "breadth")),
      names_to = c("metric", "species", "axis"),
      names_pattern = "(pos|breadth)(A|B)([12])",
      values_to = "value"
    ) %>%
    mutate(
      species_label = ifelse(
        species == "A", SpeciesA, SpeciesB
      ),
      axis = ifelse(axis == "1", "PC1", "PC2")
    )
  
  t_test_results <- niche_long %>%
    group_by(metric, axis) %>%
    summarise(
      SpeciesA = first(SpeciesA),
      SpeciesB = first(SpeciesB),
      t_test = list(t.test(value ~ species_label)),
      .groups = "drop"
    ) %>%
    mutate(
      estimate_diff = sapply(t_test, function(x) diff(x$estimate)),
      t_statistic   = sapply(t_test, function(x) x$statistic),
      df            = sapply(t_test, function(x) x$parameter),
      p_value       = sapply(t_test, function(x) x$p.value),
      conf_low      = sapply(t_test, function(x) x$conf.int[1]),
      conf_high     = sapply(t_test, function(x) x$conf.int[2])
    ) %>%
    select(-t_test)
  
  write.csv(t_test_results, "Results/Species/welch_t_tests_niche_metrics.csv", append = TRUE, col.names = !file.exists(combined_niche_file), row.names = FALSE)
  
  cat(sprintf("Completed comparison: %s vs %s\n", sp0, sp1))
  }





#### 5. Perform RDA ####
#Luzula species presence-absence as response

#### Create response matrix: Luzula presence/absence

# Extract Luzula species
Luzula_group <- case_when(
  grepl("^ALP", data$Species) ~ "ALP",
  grepl("^EXS", data$Species) ~ "EXS",
  grepl("^MUL", data$Species) ~ "MUL",
  TRUE ~ NA_character_
)

luzula_matrix <- model.matrix(~ 0 + Luzula_group)
colnames(luzula_matrix) <- gsub("Luzula_group", "", colnames(luzula_matrix))
rownames(luzula_matrix) <- data$Site


#### Create explanatory matrix: environmental data
env_matrix <- data %>%
  dplyr::select(all_of(vars))
rownames(env_matrix) = data$Site

env_matrix <- env_matrix %>%
  dplyr::mutate(across(everything(), as.numeric))

# replace NAs by column means and scale predictors
env_matrix_clean <- env_matrix %>%
  mutate(across(everything(), ~ ifelse(is.na(.), mean(., na.rm = TRUE), .)))
env_matrix_scaled <- as.data.frame(scale(env_matrix_clean))

explanatory_matrix <- env_matrix_scaled

#### Align matrices
common_rows <- intersect(rownames(luzula_matrix), rownames(explanatory_matrix))
luzula_matrix <- luzula_matrix[common_rows, , drop = FALSE]
explanatory_matrix <- explanatory_matrix[common_rows, , drop = FALSE]

stopifnot(all(rownames(luzula_matrix) == rownames(explanatory_matrix)))

#### Run RDA
rda_full <- rda(luzula_matrix ~ ., data = as.data.frame(explanatory_matrix))

#### Stepwise AIC model selection
rda_null <- rda(luzula_matrix ~ 1, data = as.data.frame(explanatory_matrix))
rda_step <- ordistep(rda_null, scope = formula(rda_full), direction = "forward", trace = FALSE)

#### Compare adjusted R2
R2adj_full <- RsquareAdj(rda_full)$adj.r.squared
R2adj_opt  <- RsquareAdj(rda_step)$adj.r.squared

cat("Adjusted R² (Full):", R2adj_full, "\n")
cat("Adjusted R² (Optimized):", R2adj_opt, "\n")

#### Collinearity (VIF)
vif_values <- vif.cca(rda_step)
print(vif_values)

#### ANOVA
anova_full  <- anova(rda_step)                 # overall model
anova_axis  <- anova(rda_step, by = "axis")    # by axis
anova_terms <- anova(rda_step, by = "terms")   # by variable

#### Save results
sink("rda_Luzula_presence_absence_env_preds_results.txt")

cat("### RDA Summary (Luzula presence–absence) ###\n\n")
print(summary(rda_step))

cat("\n\n### Adjusted R² ###\n")
cat("Full:", R2adj_full, "\nOptimized:", R2adj_opt, "\n")

cat("\n\n### VIF ###\n")
print(vif_values)

cat("\n\n### ANOVA: Overall ###\n")
print(anova_full)

cat("\n\n### ANOVA: By Axis ###\n")
print(anova_axis)

cat("\n\n### ANOVA: By Variables ###\n")
print(anova_terms)

sink()

#### Plot RDA 
site_scores <- scores(rda_step, display = "sites", scaling = 2)
species_scores <- scores(rda_step, display = "species", scaling = 2)
env_scores <- scores(rda_step, display = "bp", scaling = 2)

site_df <- as.data.frame(site_scores)
site_df$Luzula_species <- data[match(rownames(site_scores), data$Site), "Species"]
species_df <- as.data.frame(species_scores)
env_df <- as.data.frame(env_scores)

RDA_plot_env_preds <- ggplot() +
  geom_point(data = site_df, aes(x = RDA1, y = RDA2, color = Luzula_species), size = 4) +
  scale_color_manual(values = c("ALP" = "#D75452",
                                "EXS" = "#e1b22c",
                                "MUL" = "#31588E")) +
  geom_segment(data = env_df, aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
               arrow = arrow(length = unit(0.2, "cm")), color = "black") +
  geom_text(data = env_df, aes(x = RDA1, y = RDA2, label = rownames(env_df)),
            color = "black", vjust = -0.5, size = 5) +
  labs(x=paste("RDA1 (", round(rda_step$CCA$eig[1]*100, 1),"%)", sep = ""), y =paste("RDA2 (",round(rda_step$CCA$eig[2]*100,1),"%)",  sep = "")) +
  
  theme_bw() +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        axis.text = element_text(color = "black", size = 12),
        axis.title = element_text(color = "black", size = 14),
        axis.ticks = element_line(color = "black"))

ggsave("RDA_Luzula_presence_absence_env_preds_clim.pdf", RDA_plot_env_preds, width = 6, height = 6)
