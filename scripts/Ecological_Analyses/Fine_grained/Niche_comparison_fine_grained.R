### Valentin Heimer, February 2026

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
######### 0. Setup ###########
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#devtools::install_github("jarioksa/twinspan")
library(ade4)
library(cowplot)
library(corrplot)
library(cultevo)
library(data.table)
library(dplyr)
library(rstatix)
library(ecospat)
library(forcats)
library(ggplot2)
library(ggpubr)
library(ggsci)
library(ggspatial)
library(grid)
library(gridExtra)
#library(plyr)
library(raster)
library(raster)
library(readxl)
library(rio)
library(rnaturalearth)
library(phangorn)
library(sf)
library(stringr)
library(terra)
library(tidyterra)
library(tidyverse)
library(tidyverse)
library(usedist)
library(vegan)
 library(viridis)
library(ggExtra)
library(ggside)
library(twinspan)
library(indicspecies)
library(ggforce)
library(akima)
library(metR)
library(car)
library(factoextra)
library(FactoMineR)
require(missMDA)
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
######### Setup ######### 
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
set.seed(123)
setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Niche_comparison/Karrer")

my_cols = c("#D75452", "#e1b22c","#31588E")
my_cols_ordered = c("#e1b22c", "#31588E","#D75452")
my_labs = c("ALP", "EXS", "MUL")

### useful definitions for later
ploidy_per_spec = as.data.frame(matrix(nrow = 3, ncol = 2))
ploidy_per_spec[,1] = c("ALP", "MUL", "EXS")
ploidy_per_spec[,2] = c(4, 4, 2)
colnames(ploidy_per_spec) = c("species", "ploidy")

# define groups for later selection
all_species = c("ALP", "MUL", "EXS")

# outlier samples (outlying plant communities to exclude)
exclude_list = c("EXS_20363_02")
#exclude_list = c("ALP_20922_01", "ALP_20561_01", "EXS_20363_02", "ALP_20693_01") # in addition, 4 samples wihtout relevee were excluded (Lexs_20682_01, Lexs_20682_02, Lexs_20682_03, Lexs_20682_04)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
######### 1. Data import ###########
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
###### 1.0  Environmental and Map data ###### 
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# use 30m DEM for slope and northness and eastness
env_stack_cropped <- rast("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Niche_modelling/env/env_stack_cropped.tif")
crs(env_stack_cropped)
env_stack_cropped_proj = project(env_stack_cropped, "EPSG:4326")


# Map data
dem_raw = terra::rast("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Fieldwork/Maps/gtopo_1km/hdr.tif") #load uncropped dem
crs(dem_raw) <- "epsg:4326"  # set crs
extend = ext(8.5, 18, 45, 50.5)
dem = crop(dem_raw, extend)

## borders
my_bbox <- sf::st_bbox(c(xmin = -10, xmax = 60, ymax = 60, ymin = 34),
                       crs = sf::st_crs(4326))
# # borders from naturalearth data
sf_use_s2(FALSE)
my_borders_crop <- rnaturalearth::ne_countries(scale = 10, returnclass = 'sf')|>
  filter(name %in% c("Austria", "Croatia", "Czechia",
                     "France", "Slovakia", "Poland",
                     "Germany","Hungary","Italy",
                     "Slovenia", "Liechtenstein", "Switzerland"))|>
  sf::st_crop(my_bbox)


# lakes
options("download.file.method" = "libcurl")
l1 <- ne_download(scale = 10, type = "lakes", category = "physical", returnclass = 'sf') #|> sf::st_crop(my_bbox)
l2 <- ne_download(scale = 10, type = "lakes_europe", category = "physical", returnclass = 'sf')# |> sf::st_crop(my_bbox)

## ocean
m1 <- ne_download(scale = 10, type = "ocean", category = "physical", returnclass = 'sf')

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
###### 1.1  Vegetation data ###### 
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# samples
inds_all = read.csv("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Niche_comparison/Karrer/Headerdata.csv", sep = ";") # individual locations and head data (rock cover, slope, etc.)

# relevees
relevee_all = read.csv("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Niche_comparison/Karrer/Vegetationdata.csv", sep = ";") # individual vegetation surveys

# Karrer indicators (Austria incl. modified Landolt values for species outside Austria)
karrer = read.csv("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Niche_comparison/Karrer/Karrer_indicator_extended_LUZALP.csv", sep = ";")


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### 1.2 Define dataset and get summary statistics ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

## double check to only keep samples used for ALP-MUL-EXS
AME = read.csv("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Samples/Samples_noOG.csv", sep =",")
inds = subset(inds_all, inds_all$Sample %in% AME$Sample)

# keep only non-hybrids
AME = subset(AME, AME$Species.abbreviation %in% c("ALP", "EXS", "MUL"))

# remove samples with >50% missing data in RADseq
missing = c("EXS_21971_01", "ALP_21041_06")
AME = subset(AME, !(AME$Sample %in% missing))

# remove outgroup
AME = subset(AME, !(AME$Species.abbreviation %in% c("CAM"))) 

# remove one ecological outliers
AME = AME[!(AME$Sample %in% exclude_list), ]

# subset original dataset
inds = subset(inds, inds$Sample %in% AME$Sample)
inds$Species = AME[match(inds$Sample, AME$Sample), "Species.abbreviation"]
inds$Site = AME[match(inds$Sample, AME$Sample), "Site"]
relevee = subset(relevee_all, relevee_all$Sample %in% inds$Sample)


length(unique(relevee$Sample))

# # in total removed:
# 2 samples with >50% missing data
# 7 putative hybrids
# 4 samples without relevee
# 1 samples that are ecological outliers:
#   
#   remaining samples: 505

write.csv(file = "AME.csv", AME)

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### 1.3 Data preparation ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%# 

# unify column names
names(inds)[names(inds) == "ele"] = "Elevation"
inds_all = inds # backup

# use 30m DEM for slope and northness and eastness
inds$Slope <- data.frame(terra::extract(env_stack_cropped_proj, inds[,c("lon", "lat")]))[, c("slope")]
inds$Northness <- data.frame(terra::extract(env_stack_cropped_proj, inds[,c("lon", "lat")]))[, c("northness")]
inds$Slope[is.na(inds$Slope)] <- 0 # no slope if flat
inds$Northness[is.na(inds$Northness)] <- 0 # no slope if flat


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
###### 1.4  Remove duplicates in vegetation surveys ###### 
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
relevee_clean = relevee

# identify duplicate entries and remove manually  in DB
(dups = {relevee_clean} %>%
  dplyr::group_by(Sample, Species_Karrer) %>%
  dplyr::summarise(n = dplyr::n(), .groups = "drop") %>%
  dplyr::filter(n > 1L))
duplicates = matrix(nrow = nrow(dups), ncol =4) # no  duplicates
colnames(duplicates) = c("Sample", "Species_Karrer", "Coverage1", "Coverage2")
#uncomment for new dataset!
# for (i in 1:nrow(dups)) {
#   duplicates[i, 1] =  as.character(dups$Sample[i])
#   duplicates[i, 2] =  unlist(relevee_clean[relevee_clean$Sample == dups$Sample[i] & relevee_clean$Species_Landolt == dups$Species_Landolt[i], 2])[1]
#   duplicates[i, 3] =  unlist(relevee_clean[relevee_clean$Sample == dups$Sample[i] & relevee_clean$Species_Landolt == dups$Species_Landolt[i], 3])[1]
#   duplicates[i, 4] =  unlist(relevee_clean[relevee_clean$Sample == dups$Sample[i] & relevee_clean$Species_Landolt == dups$Species_Landolt[i], 3])[2]
# }

# save for documentation (if there were really two entries in the fieldbooks, the one with higher coverage was kept (assuming that the apparent second "finding" of a smaller number of individuals of the same species can be reasonably lumped together with the first "larger" and thus more obvious occurence
# write.csv(duplicates, file ="Duplicate_Species_entries_removed_fromDB_Spela.csv") ### don't overwrite!

# check if there are entries in individuals which have no entry in relevee
(no_relevee = inds[!(inds$Sample %in% relevee_clean$Sample), ]) 
nrow(no_relevee) # 4 samples without relevee -> remove
relevee_clean = relevee_clean[!(relevee_clean$Sample %in% no_relevee$Sample), ] # remove individuals without relevee
length(unique(relevee_clean$Sample)) # 505 samples with relevee retained

# remove Luzula sect. Luzula species from list of accompanying plant species
unique(relevee_clean[startsWith(relevee_clean$Species_Karrer, "Luzula"), "Species_Karrer"])
exclude = c("Luzula alpina", "Luzula campestris", "Luzula campestris agg.", "Luzula cf divulgatiformis", "Luzula cf. alpina", "Luzula cf. campestris", "Luzula cf. divulgatiformis", "Luzula cf. exspectata", "Luzula cf. multiflora", "Luzula cf. sudetica", "Luzula divulgata", "Luzula divulgatiformis", "Luzula exspectata", "Luzula multiflora", "Luzula pallescens", "Luzula pallidula", "Luzula sudetica","Luzula campestris aggr.")
relevee_clean = relevee_clean[!(relevee_clean$Species_Karrer %in% exclude), ]
# check
unique(relevee_clean[startsWith(relevee_clean$Species_Karrer, "Luzula"), "Species_Karrer"])


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
###### 1.5 Taxonomic cleanup ######
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# check taxa (raw)
taxa = data.frame(unique(as.factor(relevee_clean$Species_Karrer)))
nrow(taxa) # 414

# remove unidentified taxa (cf, sp., genus only)
ambiguous <- c(" sp\\.", "cf", " cf", "unknown", "unbekannt", "\\/", "\\?", "Apiaceae, gelb")
taxa_det <- subset(taxa, !grepl(paste(ambiguous, collapse = "|"), taxa$unique.as.factor.relevee_clean.Species_Karrer.., ignore.case = TRUE))
nrow(taxa_det) # 393
taxa_det # check
relevee_clean = relevee_clean[relevee_clean$Species_Karrer %in% taxa_det$unique.as.factor.relevee_clean.Species_Karrer.., ] # 5973 entries with valid determination


# remove surveys without coverage data
relevee_clean$Coverage = as.numeric(relevee_clean$Coverage) # 2 entries without coverage
relevee_clean$Sample = as.factor(relevee_clean$Sample)
relevee_clean = relevee_clean[complete.cases(relevee_clean$Coverage),] # remove 2 entries without coverage
taxa = data.frame(unique(as.factor(relevee_clean$Species_Karrer)))
nrow(taxa) # 393


write.csv(file = "relevee_clean.csv", relevee_clean)
# retained (total dataset before computing Karrer EIVs): 
# 393 taxa
# 5969 vegetation entries



#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
########### 2. Compute EIVs and Diversity Indices ###########
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
###### 2.1 Compute Diversity Indices ######
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

# compute relative cover:
relevee_analysis = relevee_clean # backup
relevee_analysis$Sample = as.factor(relevee_analysis$Sample)
relevee_analysis$Coverage = as.numeric(relevee_analysis$Coverage)
total_cover = aggregate(Coverage ~ Sample, relevee_analysis, sum)
colnames(total_cover) = c("Sample", "TotCover")
relevee_analysis = merge(relevee_analysis, total_cover)
relevee_analysis$RelCover = relevee_analysis$Cover/relevee_analysis$TotCover
hist(relevee_analysis$RelCover)


# compute species richness
richness_ind = data.table::setDT(relevee_analysis)[ , .N, keyby = Sample] 
colnames(richness_ind) = c("Sample", "richness")
relevee_analysis = merge(relevee_analysis, richness_ind)
(richness_median = median(relevee_analysis$richness)) #median species richness of 13 per Luzula individual
hist(relevee_analysis$richness)
abline(v = richness_median, col = "red")

# pivot wider for diversity matrix using relative cover
relevee_div = pivot_wider(relevee_analysis, id_cols = Sample, names_from  = Species_Karrer, values_from = RelCover, values_fill = 0)


### Diversity indices per Individual ###
shannon_ind = vegan::diversity(relevee_div[,-1], index = "shannon")
simpson_ind = vegan::diversity(relevee_div[,-1], index = "simpson")
Div = cbind(relevee_div[,1], shannon_ind, simpson_ind)
colnames(Div) = c("Sample", "shannon", "simpson")
# merge individual specific metrics (total cover, richness, diversity indices)
x = merge(total_cover, richness_ind, by = "Sample")
Div = merge(x, Div, by ="Sample")

# compute evenness
Div$evenness = Div$shannon/log(Div$richness)
sum(is.na(Div$evenness)) #1 sample without evenness (only 1 species registered)
evenness_mean = Div$evenness %>% mean()
hist(Div$evenness)
abline(v = evenness_mean, col = "red")

# add Luzula species
Div = merge(Div, inds)


# Produce boxplots
Div_long <- Div %>% 
  pivot_longer(
    cols = c(richness, shannon, simpson, evenness),
    names_to = "Metric",
    values_to = "Value"
  )

# run Kruskal Wallis test for each variable
kw_stats <- Div_long %>%
  group_by(Metric) %>%
  kruskal_test(Value ~ Species)
dunn_stats <- Div_long %>%
  group_by(Metric) %>%
  dunn_test(
    Value ~ Species,
    p.adjust.method = "bonferroni"
  ) %>%
  add_xy_position(x = "Species", scales = c("free_y"))

# Define species pairs
my_comparisons <- list(
  c("ALP", "EXS"),
  c("ALP", "MUL"),
  c("EXS", "MUL")
)

diversity_indices_boxplots <-
  ggplot(
    Div_long,
    aes(x = Species, y = Value, fill = Species)
  ) +
  
  geom_boxplot(outlier.size = 0.5) +
  
  scale_fill_manual(values = my_cols, labels = my_labs) +
  
  facet_wrap(~ Metric, scales = "free_y") +
  
  stat_pvalue_manual(
    dunn_stats,
    label = "p.adj.signif",
    hide.ns = FALSE,
    size = 3,
    inherit.aes = FALSE   
  ) +
  
  labs(x = "Species") +
  
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  
  theme_bw() +
  theme(
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(color = "black", size = 18),
    axis.title.y = element_blank(),
    legend.position = "none"
  )

ggsave(file = "Boxplots_diversity_indices.pdf", diversity_indices_boxplots, width = 6, height= 8)  




#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
###### 2.2 Compute Karrer indicator values ######
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#

###### 2.2.1 Unweighted ###### 
Karrers = c("L",	"T",	"K",	"F",	"R",	"N") # don't use salinity
karrer = dplyr::select(karrer, Taxon, all_of(Karrers)) # select relevant columns

# get population ID and Luzula species
# select columns to merge with relevee
inds_merge = dplyr::select(inds,
                           Sample,
                           Site,
                           Species)

relevee2 = merge(relevee_analysis, inds_merge, by="Sample")
relevee2_og = relevee2
write.csv(relevee2_og, file = "Relevee_preKarrer.csv") # save as table (5971 entries)

# get Karrer indicator values
names(relevee2)[names(relevee2) == "Species_Karrer"] = "Taxon" # rename to match Karrer table
relevee3 = merge(relevee2, karrer, by = "Taxon") 
nrow(relevee3) # 5799 entries with Karrer indicators (including the adapted Landolts)
taxa_Karrer = data.frame(unique(relevee3$Taxon))
# Assuming both have a column called "species"
taxa_noKarrer <- unique(taxa_det[!taxa_det$unique.as.factor.relevee_clean.Species_Karrer.. %in% taxa_Karrer$unique.relevee3.Taxon., "unique.as.factor.relevee_clean.Species_Karrer.."])
length(taxa_noKarrer)  # 3 taxa without Karrer values (Alchemilla alpina agg., Alchemilla vulgaris agg., Hieracium pilosella agg.)
taxa_noKarrer_All = taxa_noKarrer
taxa_noKarrer_All

write.csv(relevee3, file = "relevee_Karrer.csv") # save as table 
relevee_clean2 = read.csv("relevee_Karrer.csv")

# Convert selected columns to numeric (after replacing "i" with NA)
relevee_clean2[Karrers] <- lapply(relevee_clean2[Karrers], function(x) as.numeric(as.character(x)))

# Reshape to long format
relevee_clean2_long <- relevee_clean2 %>%
  pivot_longer(cols = all_of(Karrers), names_to = "Variable", values_to = "Value")

# Plot histograms (raw Karrer values)
ggplot(relevee_clean2_long, aes(x = Value)) +
  geom_histogram(binwidth = 0.5, fill = "skyblue", color = "black") +
  facet_wrap(~ Variable, scales = "free_y") +
  theme_minimal()

# compute mean Karrer values
Karrer_means <- relevee_clean2 %>%
  group_by(Sample) %>%
  dplyr::summarise(
    Ind_lab = unique(Sample),
    Site = unique(Site),
    Species = unique(Species),
    across(all_of(Karrers), ~ mean(.x, na.rm = TRUE), .names = "mean_{.col}")
  )

Karrer_means_long <- Karrer_means %>%
  pivot_longer(cols = all_of(colnames(Karrer_means)[grepl("mean", colnames(Karrer_means))]), names_to = "Variable", values_to = "Value")

# Plot histograms (raw Karrer values)
ggplot(Karrer_means_long, aes(x = Value)) +
  geom_histogram(binwidth = 1, fill = "skyblue", color = "black") +
  facet_wrap(~ Variable, scales = "free_y") +
  theme_minimal()

# boxplot
ggplot(Karrer_means_long, aes(x = Species, y = Value)) +
  geom_boxplot(fill = "skyblue", color = "black") +
  facet_wrap(~ Variable, scales = "free_y") +
  theme_minimal()



###### 2.2.2 Community weigthed mean ###### 
# compute mean Karrer values

Karrer_meansW <- relevee_clean2 %>%
  group_by(Sample) %>%
  dplyr::summarise(
    Sample = unique(Sample),
    Site = unique(Site),
    Species = unique(Species),
    across(
      all_of(Karrers),
      ~ sum(.x * RelCover, na.rm = TRUE),
      .names = "CWM_{.col}"
    ),
    .groups = "drop"
  )

Karrer_meansW_long <- Karrer_meansW %>%
  pivot_longer(cols = all_of(colnames(Karrer_meansW)[grepl("CWM", colnames(Karrer_meansW))]), names_to = "Variable", values_to = "Value")

# Plot histograms (raw Karrer values)
ggplot(Karrer_meansW_long, aes(x = Value)) +
  geom_histogram(binwidth = 1, fill = "skyblue", color = "black") +
  facet_wrap(~ Variable, scales = "free_y") +
  theme_minimal()

# boxplot
ggplot(Karrer_meansW_long, aes(x = Species, y = Value)) +
  geom_boxplot(fill = "skyblue", color = "black") +
  facet_wrap(~ Variable, scales = "free_y") +
  theme_minimal()


#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
#### 3. Combine ecological data and Karrer EIVs ####
#%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%#
# unweighted
ecodat <- left_join(
  Div,
  Karrer_means %>% select(-Site, -Species),
  by = "Sample"
)
# CWM
ecodat <- left_join(
  ecodat,
  Karrer_meansW %>% select(-Site, -Species),
  by = "Sample"
)

write.csv(ecodat, file = "AME_EcoDat.csv")
ecodat = read.csv("AME_EcoDat.csv")
AME_ecodat = ecodat
# 505 samples with ecological data

# full dataset including all taxa (also those without Karrer values) for RDA/Twinspan etc.
AME_relevee = relevee_clean

# how many populations and individuals per species
# only samples with proper sampling for niche analyses
(m = dplyr::count(AME_ecodat, AME_ecodat$Species) ) # individuals per species
# AME_ecodat$Species.abbreviation   n
# 1                             ALP 306
# 2                             EXS 116
# 3                             MUL  83
l = length(unique(AME_ecodat$Site))
l # number of sites # 132
n = length(unique(AME_ecodat$Site))
n # number of sites # 132

# total number of accompanying plant species
length(unique(levels(as.factor(relevee_clean$Species_Karrer)))) #393 plant species/subspecies in total (not all with Karrer values)




###### 4. Boxplots of fine-grained environmental data ######
ecovars_CWM = c("Elevation", "Northness", "Slope", "RockCover", "SoilCover", "OrganicCover", "CryptogamCover", "PlantCover",
            "CWM_L",	"CWM_T",	"CWM_K",	"CWM_F",	"CWM_R",	"CWM_N"
)
AME_ecodat = AME_ecodat %>% select(, "Sample", "Species", "Site", all_of(ecovars_CWM)) # keep only relevant variables
AME_ecodat[ecovars_CWM] = lapply(AME_ecodat[ecovars_CWM], as.numeric)

# mutate longer
AME_ecodat_long_CWM = pivot_longer(AME_ecodat, cols = all_of(ecovars_CWM), names_to = "Variable", values_to = "Value")


# run Kruskal Wallis test for each variable
kw_stats <- AME_ecodat_long_CWM %>%
  group_by(Variable) %>%
  kruskal_test(Value ~ Species)
dunn_stats <- AME_ecodat_long_CWM %>%
  group_by(Variable) %>%
  dunn_test(
    Value ~ Species,
    p.adjust.method = "bonferroni"
  ) %>%
  add_xy_position(x = "Species", scales = c("free_y"))

# Define species pairs
my_comparisons <- list(
  c("ALP", "EXS"),
  c("ALP", "MUL"),
  c("EXS", "MUL")
)


ecodata_boxplots_CWM <-
  ggplot(
    AME_ecodat_long_CWM,
    aes(x = Species, y = Value, fill = Species)
  ) +
  
  geom_boxplot(outlier.size = 0.5) +
  
  scale_fill_manual(values = my_cols, labels = my_labs) +
  
  facet_wrap(~ Variable, scales = "free_y") +
  
  stat_pvalue_manual(
    dunn_stats,
    label = "p.adj.signif",
    hide.ns = FALSE,
    size = 3,
    inherit.aes = FALSE   
  ) +
  
  labs(x = "Species") +
  
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  
  theme_bw() +
  theme(
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(color = "black", size = 18),
    axis.title.y = element_blank(),
    legend.position = "none"
  )


ggsave(file = "Boxplots_ecodat_CWM.pdf", ecodata_boxplots_CWM, width = 10, height= 8)  




###### 5. RDA #####

##### 5.1 Fine-grained ecological data as predicotrs #####
set.seed(1234)
AME = read.csv("AME.csv")
relevee_clean = read.csv("relevee_clean.csv")
AME_relevee = relevee_clean

# Data preparation 
# Create site x species community matrix
comm_matrix <- AME_relevee %>%
  mutate(Coverage = as.numeric(Coverage)) %>%
  select(Sample, Species_Karrer, Coverage) %>%
  pivot_wider(
    names_from = Species_Karrer,
    values_from = Coverage,
    values_fill = list(Coverage = 0)
  ) %>%
  column_to_rownames("Sample")

comm_matrix[is.na(comm_matrix)] <- 0
comm_matrix <- as.matrix(comm_matrix)

#### Create response matrix: Luzula presence/absence
# Extract Luzula species from Ind-Labs
Luzula_group <- case_when(
  grepl("^ALP", rownames(comm_matrix)) ~ "ALP",
  grepl("^EXS", rownames(comm_matrix)) ~ "EXS",
  grepl("^MUL", rownames(comm_matrix)) ~ "MUL",
  TRUE ~ NA_character_
)

luzula_matrix <- model.matrix(~ 0 + Luzula_group)
colnames(luzula_matrix) <- gsub("Luzula_group", "", colnames(luzula_matrix))
rownames(luzula_matrix) <- rownames(comm_matrix)


#### environmental matrix
env_matrix <- AME_ecodat %>%
  select(all_of(ecovars_CWM))

env_matrix <- env_matrix %>%
  mutate(across(everything(), ~ as.numeric(as.character(.))))

# replace NAs by column means and scale predictors
env_matrix_clean <- env_matrix %>%
  mutate(dplyr::across(everything(), ~ ifelse(is.na(.), mean(., na.rm = TRUE), .)))
env_matrix_scaled <- as.data.frame(scale(env_matrix_clean))


#### Explanatory matrix: fine-grained environmental data
explanatory_matrix <- as.matrix(env_matrix_scaled)
rownames(explanatory_matrix) = AME_ecodat$Sample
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
site_df$Luzula_species <- case_when(
  grepl("^ALP", rownames(site_df)) ~ "ALP",
  grepl("^EXS", rownames(site_df)) ~ "EXS",
  grepl("^MUL", rownames(site_df)) ~ "MUL"
)
species_df <- as.data.frame(species_scores)
env_df <- as.data.frame(env_scores)

RDA_plot_env_preds <- ggplot() +
  geom_point(data = site_df, aes(x = RDA1, y = RDA2, color = Luzula_species), size = 3) +
  scale_color_manual(values = c("ALP" = "#D75452",
                                "EXS" = "#e1b22c",
                                "MUL" = "#31588E")) +
  geom_segment(data = env_df, aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
               arrow = arrow(length = unit(0.2, "cm")), color = "black") +
  geom_text(data = env_df, aes(x = RDA1, y = RDA2, label = rownames(env_df)),
            color = "black", vjust = -0.5, size = 3) +
  labs(x=paste("RDA1 (", round(rda_step$CCA$eig[1]*100, 1),"%)", sep = ""), y =paste("RDA2 (",round(rda_step$CCA$eig[2]*100,1),"%)",  sep = "")) +
  
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(color = "black", size = 14),
    legend.position = "none"
  )


ggsave("RDA_Luzula_presence_absence_env_preds.pdf", RDA_plot_env_preds, width = 6, height = 6)







##### 5.2 Accompanying plant species as predictors #####
set.seed(1234)
# Create site x species community matrix
comm_matrix <- AME_relevee %>%
  mutate(Coverage = as.numeric(Coverage)) %>%
  select(Sample, Species_Karrer, Coverage) %>%
  pivot_wider(
    names_from = Species_Karrer,
    values_from = Coverage,
    values_fill = list(Coverage = 0)
  ) %>%
  column_to_rownames("Sample")

comm_matrix[is.na(comm_matrix)] <- 0
comm_matrix <- as.matrix(comm_matrix)

#### Create response matrix: Luzula presence/absence
# Extract Luzula species from Ind-Labs
  Luzula_group <- case_when(
    grepl("^ALP", rownames(comm_matrix)) ~ "ALP",
    grepl("^EXS", rownames(comm_matrix)) ~ "EXS",
    grepl("^MUL", rownames(comm_matrix)) ~ "MUL",
    TRUE ~ NA_character_
  )
  
  luzula_matrix <- model.matrix(~ 0 + Luzula_group)
  colnames(luzula_matrix) <- gsub("Luzula_group", "", colnames(luzula_matrix))
  rownames(luzula_matrix) <- rownames(comm_matrix)


#### Explanatory matrix: other (non-Luzula) species
explanatory_matrix <- comm_matrix

# Hellinger transform explanatory community data
explanatory_matrix_hel <- decostand(explanatory_matrix, method = "hellinger")

#### Align matrices
common_rows <- intersect(rownames(luzula_matrix), rownames(explanatory_matrix_hel))
luzula_matrix <- luzula_matrix[common_rows, , drop = FALSE]
explanatory_matrix_hel <- explanatory_matrix_hel[common_rows, , drop = FALSE]

stopifnot(all(rownames(luzula_matrix) == rownames(explanatory_matrix_hel)))

#### Run RDA
rda_full <- rda(luzula_matrix ~ ., data = as.data.frame(explanatory_matrix_hel))

#### Stepwise AIC model selection
rda_null <- rda(luzula_matrix ~ 1, data = as.data.frame(explanatory_matrix_hel))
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
sink("rda_Luzula_presence_absence_results.txt")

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
site_df$Luzula_species <- case_when(
  grepl("^ALP", rownames(site_df)) ~ "ALP",
  grepl("^EXS", rownames(site_df)) ~ "EXS",
  grepl("^MUL", rownames(site_df)) ~ "MUL"
)
species_df <- as.data.frame(species_scores)
env_df <- as.data.frame(env_scores)

RDA_plot <- ggplot() +
  geom_point(data = site_df, aes(x = RDA1, y = RDA2, color = Luzula_species), size = 4) +
  scale_color_manual(values = c("ALP" = "#D75452",
                                "EXS" = "#e1b22c",
                                "MUL" = "#31588E")) +
  geom_segment(data = env_df, aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
               arrow = arrow(length = unit(0.2, "cm")), color = "black") +
  geom_text(data = env_df, aes(x = RDA1, y = RDA2, label = rownames(env_df)),
            color = "black", vjust = -0.5, size = 1.5) +
  labs(x=paste("RDA1 (", round(rda_step$CCA$eig[1]*100, 1),"%)", sep = ""), y =paste("RDA2 (",round(rda_step$CCA$eig[2]*100,1),"%)",  sep = "")) +
  
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(color = "black", size = 14),
    legend.position = "none"
  )
  

ggsave("RDA_Luzula_presence_absence.pdf", RDA_plot, width = 6, height = 6)




#### 6. DCA ####
set.seed(1234)
comm_matrix_clean <- decostand(comm_matrix, method = "hellinger")
# Perform DCA
dca_result <- decorana(comm_matrix_clean, ira = 0, iweigh = 1) #iweigh: downweighing of rare species (0:no,)

# Extract scores for sites and merge with metadata
dca_sites <- as.data.frame(vegan::scores(dca_result, display = "sites"))
dca_sites$Sample = rownames(dca_sites)
dca_sites_spec = left_join(dca_sites, AME_ecodat, by = "Sample")

# Extract species scores
dca_species <- as.data.frame(vegan::scores(dca_result, display = "species"))
dca_species$species = rownames(dca_species)

# Create DCA plot with sites 
(dca_plot_sites <- ggplot() +
  geom_point(data = dca_sites_spec, aes(x = DCA1, y = DCA2, color = Species), size = 1.8) +
  scale_color_manual(values = my_cols, guide = "none") +
  labs(x=paste("DCA1 (", round(dca_result$evals[1]*100, 1),"%)", sep = ""), y =paste("DCA2 (",round(dca_result$evals[2]*100,1),"%)",  sep = "")) +
  theme(legend.position="none") +
  theme_bw()
)

# Create DCA plot with species
(dca_plot_species <- ggplot() +
    geom_text(data = dca_species, aes(x = DCA1, y = DCA2, label = species), cex = 1.8) +
    labs(x = "DCA1", y = "DCA2") +
    theme_bw()
)

# Arrange plots side by side
pdf("file = DCA_combined_plots.pdf", width = 12, height = 6)
ggarrange(dca_plot_sites, dca_plot_species, ncol = 2)
dev.off()

# Create DCA plot with sites and species
(dca_plot_sites_species <- ggplot() +
    geom_point(data = dca_sites_spec, aes(x = DCA1, y = DCA2, color = Species), size = 1.8) +
    scale_color_manual(values = my_cols) +
    geom_text(data = dca_sites_spec, aes(x = DCA1, y = DCA2, label = Ind_lab), cex = 3) +
    labs(x=paste("DCA1 (", round(dca_result$evals[1]*100, 1),"%)", sep = ""), y =paste("DCA2 (",round(dca_result$evals[2]*100,1),"%)",  sep = "")) +
    theme(legend.position = "none") + 
    theme_bw()
)



##### 7. TWINSPAN #####
set.seed(123)
tw <- twinspan(comm_matrix, cutlevels = 1:6)
plot(tw, main = "Numeric Label")

pdf("DCA_TWINSPAN_clusters.pdf", width = 10, height = 8)
plot(tw, main = "Numeric Label")
dev.off()

# plot with within group heterogeneity (Rolecek et al. 2009)
plot(tw, height = "chi", main = "Roleček Tree")
image(tw, height="chi", leadingspecies=TRUE, reorder=FALSE)
summary(tw)
# manually produce TWINSPAN_clusters.csv from summary tw (assign each individual to the 2 major TWINSPAN clusters)


# Read TWINSPAN groups
tw_groups = read.csv("TWINSPAN_clusters.csv", sep = ";")
# Characteristic species for cluster level 1
indicator_species_level1 = c("Nardus stricta", "Sesleria caerulea", "Bistorta vivipara", "Carex sempervirens", "Galium anisophyllon", "Trifolium pratense", "Lotus corniculatus")
indicator_species_level2 = c("Nardus stricta", "Sesleria caerulea", "Bistorta vivipara", "Carex sempervirens", "Galium anisophyllon", "Trifolium pratense", "Lotus corniculatus", "Festuca nigrescens", "Vaccinium vitis-idaea",  "Vaccinium myrtillus", "Agrostis capillaris", "Trifolium repens", "Avenella flexuosa", "Potentilla erecta", "Agrostis alpina", "Alchemilla vulgaris agg.")

dca_sites_spec_tw = left_join(dca_sites_spec, tw_groups, by = "Sample") 



#### 8. Combine DCA with TWINSPAN groups #### 
(dca_plot_sites_species_tw_level1 <- ggplot() +
    stat_chull(
      data = dca_sites_spec_tw,
      aes(x = DCA1, y = DCA2, fill = cluster_level1),
      alpha = 0.1,    # transparency
      geom = "polygon"
    ) +
  # points
  geom_point(
    data = dca_sites_spec_tw, 
    aes(x = DCA1, y = DCA2, color = Species, shape = cluster_level1), 
    size = 1.8
  ) +
  scale_color_manual(values = my_cols) +
  scale_fill_manual(values = c("olivedrab", "tan3"),) +
  scale_shape_manual(values = c(1, 16, 0, 15)) +
  labs(x=paste("DCA1 (", round(dca_result$evals[1]*100, 1),"%)", sep = ""), y =paste("DCA2 (",round(dca_result$evals[2]*100,1),"%)",  sep = ""), color = "Species", shape = "Twinspan cluster") +
  theme_bw() +
  theme(legend.position = c(0.7, 0.1),
        legend.byrow = TRUE,
        legend.box = "horizontal", 
        legend.text = element_text(size = 6),
        panel.grid = element_blank()) +
  geom_segment(data = dca_species[dca_species$species %in% indicator_species_level1,], aes(x = 0, y = 0, xend = DCA1, yend = DCA2),
               arrow = arrow(length = unit(0.2, "cm")), color = "black", lwd =.4) +
  geom_text(data = dca_species[dca_species$species %in% indicator_species_level1,], aes(x = DCA1+0.1, y = DCA2+0.1, label = species), cex = 3) 
)
ggsave(file = "DCA_TWINSPAN_level1.pdf", dca_plot_sites_species_tw_level1, width = 7, height= 7)





###### 9. Perform niche comparison #######
# CWM indicator values
set.seed(1234)
AME_ecodat = read.csv("AME_EcoDat.csv")

# Define colors for species pairs
# Species of interest
all_species <- c("MUL", "EXS", "ALP")

# predictor variables
vars <- ecovars_CWM  

# keep only relevant colums 
ecodat = AME_ecodat # only sequenced samples
ecodat_clean = select(ecodat, all_of(vars), Species)


# Add combined group MUL+EXS (to test for expected additivity of allopolyploids)
ecodat_clean$Species.grouped <- ecodat_clean$Species
ecodat_clean$Species.grouped <- as.character(ecodat_clean$Species.grouped)
ecodat_clean$Species.grouped[ecodat_clean$Species %in% c("MUL", "EXS")] <- "MULEXS"
ecodat_clean$Species.grouped <- as.factor(ecodat_clean$Species.grouped)
# Add combined group into species list for comparisons
all_species_grouped <- c(all_species, "MULEXS")

# Define colors for species pairs (add one more for ALP vs MULEXS)
my_cols_list <- list(
  c("#31588E", "#e1b22c"),   # MUL_4x vs EXS
  c("#31588E", "#D75452"),   # MUL_4x vs ALP
  c("#e1b22c", "#D75452"),   # EXS vs ALP
  c("#7FB77E", "#D75452")    # MULEXS vs ALP 
)




# Initialize storage lists
data_list <- list()
pca_list <- list()
pca_scores_list <- list()
screeplot_list <- list()
crcircle_list <- list()

# Use all data (no groups now): "Background" here is defined as the full environemtal space occupied by all three species togethre
bg_dat <- ecodat_clean
bg_dat_preds <- ecodat_clean[, vars]

# PCA on environmental background
# use column means for NAs
bg_dat_preds_imputed <- bg_dat_preds
bg_dat_preds_imputed = as.data.frame(lapply(bg_dat_preds_imputed, as.numeric))
for(i in seq_along(bg_dat_preds_imputed)) {
  bg_dat_preds_imputed[[i]][is.na(bg_dat_preds_imputed[[i]])] <- mean(bg_dat_preds_imputed[[i]], na.rm = TRUE)
}

pca_all <- dudi.pca(bg_dat_preds_imputed, center = TRUE, scale = TRUE, scannf = FALSE, nf = 2)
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
    clim.sp0 <- na.exclude(bg_dat_preds_imputed[ecodat_clean$Species.grouped == sp0, ])
    clim.sp1 <- na.exclude(bg_dat_preds_imputed[ecodat_clean$Species.grouped == sp1, ])
  }
  else {
    clim.sp0 <- na.exclude(bg_dat_preds_imputed[ecodat_clean$Species == sp0, ])
    clim.sp1 <- na.exclude(bg_dat_preds_imputed[ecodat_clean$Species == sp1, ])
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
                                        stability.alternative = "lower", unfilling.alternative = "higher", ncores = 1)
  sim <- ecospat.niche.similarity.test(z0, z1, rep = 1000, rand.type = 1, overlap.alternative = "higher", expansion.alternative = "higher", 
                                       stability.alternative = "lower", unfilling.alternative = "higher", ncores = 1)
  
  
  overlap <- data.frame(Species1 = sp0, Species2 = sp1,
                        D = ecospat.niche.overlap(z0, z1, cor = FALSE)$D,
                        I = ecospat.niche.overlap(z0, z1, cor = FALSE)$I) # uncorrected for prevalence because this is also used in the plots
  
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
  dir.create("results/Species_CWM", showWarnings = FALSE)
  plot_file <- sprintf("results/Species_CWM/%s_vs_%s_combined.pdf", sp0, sp1)
  pdf(plot_file, width = 11, height = 8)
  par(mfrow = c(2, 3))
  
  # niche dynamics (stability, unfilling, expansion)
  dyn_res = ecospat.niche.dyn.index (z0, z1, intersection=0)
  niche_dynamics = cbind(sp0, sp1, as.data.frame(t(dyn_res$dynamic.index.w)), as.data.frame(t(dyn_res$category_quantity)))
  
  dynamics_file <- "results/Species_CWM/species_niche_dynamics.csv"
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
  
  #### with centroids
  plot_file <- sprintf("results/Species_CWM/%s_vs_%s_combined_centroids.pdf", sp0, sp1)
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
  plot_file <- sprintf("results/Species_CWM/uni_overlap_%s_vs_%s.pdf",sp0, sp1)
  pdf(plot_file, width = 14, height = 9)
  par(mfrow = c(4, 5))
  for (k in 1:length(vars)) {
    # sp0
    z0_uni <- ecospat.grid.clim.dyn(glob = bg_dat_preds_imputed[k], glob1 =  bg_dat_preds_imputed[k],
                                    sp = clim.sp0[k],
                                    R = 100, th.sp = 0)
    # sp1
    z1_uni <- ecospat.grid.clim.dyn(glob = bg_dat_preds_imputed[k], glob1 =  bg_dat_preds_imputed[k],
                                    sp = clim.sp1[k],
                                    R = 100, th.sp = 0)    
    
    # also store as grob for later
    ecospat.plot.niche.dyn(z0_uni, z1_uni, 
                           col.unf = unlist(my_cols_list[[j]])[1], 
                           col.exp = unlist(my_cols_list[[j]])[2], 
                           col.stab = "grey", 
                           transparency = 50, 
                           title = paste(vars[k], "overlap", j, sp0, "vs", sp1), 
                           name.axis1 = paste0(vars[k]), 
                           intersection = 0)
    niche_plots_list[[j]][[k]] <- recordPlot()
  }
  dev.off()
  
  
  
  # Save tables
  overlap_file <- "results/Species_CWM/species_overlap.csv"
  equivalency_file <- "results/Species_CWM/species_equivalency.csv"
  similarity_file <- "results/Species_CWM/species_similarity.csv"
  
  write.table(overlap, file = overlap_file, sep = ",", append = TRUE, col.names = !file.exists(overlap_file), row.names = FALSE)
  write.table(equivalency, file = equivalency_file, sep = ",", append = TRUE, col.names = !file.exists(equivalency_file), row.names = FALSE)
  write.table(similarity, file = similarity_file, sep = ",", append = TRUE, col.names = !file.exists(similarity_file), row.names = FALSE)
  

  
  
  # compute mean niche position and breadth along the first two environmental axes (build-in ecospat, not in use)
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
  niche_stats_file <- "results/Species_CWM/niche_position_breadthsPC1PC2.csv"
  
  write.table(niche_stats, file = niche_stats_file, sep = ",", append = TRUE, col.names = !file.exists(overlap_file), row.names = c(sp0, sp1))
  
  
  #### niche position and breadth (custom to perform statistics)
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
  combined_niche_file = "results/Species_CWM/niche_resampled.csv"
  write.table(niche_list_df, file = combined_niche_file, sep = ",", append = TRUE, col.names = !file.exists(combined_niche_file), row.names = FALSE)
  
  
  # perform Welchs's t test to test for mean differences in niche positions and breadths (not in use, instead ANOVA is used in the follow-up script to test between all species)
  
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
  
  write.csv(t_test_results, "results/Species_CWM/welch_t_tests_niche_metrics.csv", append = TRUE, col.names = !file.exists(combined_niche_file), row.names = FALSE)
  
  cat(sprintf("Completed comparison: %s vs %s\n", sp0, sp1))
}

