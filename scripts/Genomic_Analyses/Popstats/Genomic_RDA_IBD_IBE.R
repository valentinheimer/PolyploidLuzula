## ===============================
## Libraries
## ===============================
library(vcfR)
library(vegan)
library(dplyr)
library(terra)
library(ggplot2)
library(raster)

## ===============================
## Global settings
## ===============================
set.seed(1234)
setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/Private_alleles")
species <- c("ALP", "EXS", "MUL")

rda.res <- matrix(
  nrow = length(species),
  ncol = 3,
  dimnames = list(species, c("geo", "eco", "eco*geo"))
)

## ===============================
## Environmental data
## ===============================
env_stack <- rast(
  "/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Niche_modelling/env/env_stack_cropped.tif"
)
env_stack <- project(env_stack, "EPSG:4326")

## ===============================
## Metadata
## ===============================
name_map_file <- "/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Samples/Samples_old_and_new_names.csv"
meta_file     <- "/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Samples/Samples_noOG.csv"

name_map <- read.csv(name_map_file, stringsAsFactors = FALSE)[, 1:3]
colnames(name_map) <- c("Lab.ID", "Sample.ID", "Species")

meta <- read.csv(meta_file, stringsAsFactors = FALSE) %>%
  left_join(name_map[, c("Lab.ID", "Sample.ID")], by = "Lab.ID")

## ===============================
## Population coordinates
## ===============================
pop_coords <- meta %>%
  group_by(Site) %>%
  summarise(
    Species = first(Species.abbreviation),
    Longitude = mean(Longitude, na.rm = TRUE),
    Latitude  = mean(Latitude,  na.rm = TRUE),
    .groups = "drop"
  )

## ===============================
## Genotype processing (VCF to pop allele frequencies)
## ===============================
read_genotypes <- function(spec) {
  
  vcf_file <- paste0(
    "/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/piawka/",
    spec, "_minDP8_maxDP200_R80var_LD.vcf.gz"
  )
  
  vcf <- read.vcfR(vcf_file, verbose = FALSE)
  gt  <- extract.gt(vcf, element = "GT")
  
  geno_counts <- t(apply(gt, 2, function(g) {
    sapply(g, function(x) {
      if (is.na(x) || x %in% c(".", "./.", ".|.")) return(NA_integer_)
      alleles <- strsplit(x, "[/|]")[[1]]
      if (all(alleles %in% c("0", "1"))) sum(as.integer(alleles)) else NA_integer_
    })
  }))
  
  rownames(geno_counts) <- colnames(gt)
  geno_counts
}

## ===============================
## MAIN LOOP
## ===============================
for (spec in species) {
  
  message("Processing species: ", spec)
  
  ## ---- Genotypes
  geno_counts <- read_genotypes(spec)
  
  meta_sp <- meta %>%
    filter(Sample.ID %in% rownames(geno_counts),
           Species.abbreviation == spec)
  
  meta_sp$Site <- factor(meta_sp$Site)
  
  ## ---- Population allele frequencies
  geno_pop <- apply(geno_counts, 2, function(snp) {
    sapply(levels(meta_sp$Site), function(pop) {
      idx <- meta_sp$Site == pop
      sum(snp[idx], na.rm = TRUE) / sum(meta_sp$Ploidy[idx])
    })
  }) |> as.data.frame()
  
  rownames(geno_pop) <- levels(meta_sp$Site)
  
  ## ---- Population coordinates (species-specific)
  occ_all <- pop_coords %>%
    filter(Species == spec, Site %in% rownames(geno_pop))
  
  rownames(occ_all) <- occ_all$Site
  
  ## ---- Extract climate
  clim_sites <- terra::extract(
    env_stack,
    occ_all[, c("Longitude", "Latitude")]
  )[, -1]
  
  clim_sites <- clim_sites[, apply(clim_sites, 2, sd, na.rm = TRUE) > 0]
  clim_scaled <- scale(clim_sites)
  
  ## ---- PCA
  env_pca <- prcomp(clim_scaled, center = TRUE, scale. = TRUE)
  pca_scores <- as.data.frame(env_pca$x[, 1:2])
  rownames(pca_scores) <- rownames(occ_all)
  
  ## ---- RDA matrices
  geno <- geno_pop[rownames(pca_scores), ]
  geo  <- as.matrix(occ_all[, c("Longitude", "Latitude")])
  eco  <- as.matrix(pca_scores)
  
  ## ---- RDAs
  rda_geo <- rda(geno ~ geo)
  rda_eco <- rda(geno ~ eco)
  rda_par <- rda(geno ~ eco + Condition(geo))
  
  a1 <- anova.cca(rda_geo, permutations = 20000)
  a2 <- anova.cca(rda_eco, permutations = 20000)
  a3 <- anova.cca(rda_par, permutations = 20000)
  
  rda.res[spec, "geo"]     <- sprintf("%.3f (%.4f)", a1$F[1], a1$`Pr(>F)`[1])
  rda.res[spec, "eco"]     <- sprintf("%.3f (%.4f)", a2$F[1], a2$`Pr(>F)`[1])
  rda.res[spec, "eco*geo"] <- sprintf("%.3f (%.4f)", a3$F[1], a3$`Pr(>F)`[1])
}

## ===============================
## Output
## ===============================
print(rda.res)
write.table(rda.res, "rda_tests.txt", quote = FALSE, sep = "\t")
