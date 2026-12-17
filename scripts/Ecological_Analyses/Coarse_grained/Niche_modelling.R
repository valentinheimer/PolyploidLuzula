library(biomod2)
library(ggplot2)
library(raster)
library(dplyr)
library(ecospat)
library(usdm)
library(corrplot)
library(terra)
library(stringr)
library(caret)
library(ade4)
library(sf)
library(rnaturalearth)
library(tidyterra)
library(ggspatial)
library(spThin)
library(gam)
library(factoextra)

#### 0. Setup ####

# CHANGE!
first_run = FALSE

setwd("/Volumes/AG_Botanik/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Niche_modelling")

my_cols <- c("#D75452", "#e1b22c", "#31588E")
my_labs <- c("ALP", "EXS", "MUL")

#### 1. Load and prepare occurrence data  ####
inds <- read.csv("Occurences/Samples_noOG.csv", header = TRUE, sep = ",")

# remove outgroup and hybrid samples
inds = subset(inds, inds$Species.abbreviation %in% c("ALP", "EXS", "MUL"))
# remove samples with >50% missing data
missing = c("EXS_21971_01", "ALP_21041_06")
inds = subset(inds, !(inds$Sample %in% missing))


pres <- inds %>%
  group_by(Species.abbreviation, ID) %>%
  summarise(Latitude = mean(Latitude), Longitude = mean(Longitude)) %>%
  ungroup() %>%
  data.frame()

# occurences per species
nrow(pres[pres$Species.abbreviation == "EXS", ]) #53
nrow(pres[pres$Species.abbreviation == "ALP", ]) #59
nrow(pres[pres$Species.abbreviation == "MUL", ]) #20


# check
ggplot() + geom_point(data = pres, aes(x = Longitude, y = Latitude, col = Species.abbreviation))


# Correct coordinate order
pres_xy <- pres[, c("Latitude", "Longitude")]
pres_vect <- vect(pres_xy, geom = c("Longitude", "Latitude"), crs = "EPSG:4326")

# Reproject to EPSG:3035
prs_3035 <- project(pres_vect, "EPSG:3035")

# Extract coordinates
prs_3035_df <- as.data.frame(prs_3035, geom = "XY")
pres <- cbind(pres[, c("Species.abbreviation", "ID")], prs_3035_df)
colnames(pres) <- c("Species", "Site", "x", "y")


# Helper function
get_cropped_env <- function(data, stack, buffer = 150000) {
  ext <- ext(
    range(data$x) + c(-buffer, buffer),
    range(data$y) + c(-buffer, buffer)
  )
  crop(stack, ext)
}


if(first_run == TRUE) {

#### 2. Load and crop environmental data  ####

## ---- Climate ----
clim_stack <- rast("/Volumes/AG_Botanik/FG_Biodiversität/Valentin/Euphorbia/Eang/Niche_modelling/tmp_biomod_angulata/env/env_stack_cropped.tif")
clim_stack <- project(clim_stack, "EPSG:3035")
clim_stack_cropped <- get_cropped_env(pres, clim_stack)
writeRaster(clim_stack_cropped, "env/clim_stack_cropped.tif", overwrite = TRUE)

## ---- Soil ----
soil_files <- list.files(path = "/Volumes/AG_Botanik/FG_Biodiversität/Valentin/LUZALP/Ecology/Luzula_Diversity/SoilGrids", pattern = "\\.tif$", full.names = TRUE)
soil_stack <- rast(soil_files)
soil_stack <- project(soil_stack, crs(clim_stack))
soil_stack_cropped <- crop(soil_stack, ext(clim_stack_cropped))
soil_stack_cropped <- resample(soil_stack_cropped, clim_stack_cropped)
writeRaster(soil_stack_cropped, "env/soil_stack_cropped.tif", overwrite = TRUE)

## ---- Topography ----
dem <- rast("/Volumes/AG_Botanik/FG_Biodiversität/Valentin/LUZALP/Ecology/Luzula_Diversity/DEM_30m/output_hh.tif")
dem <- project(dem, crs(clim_stack))
dem_cropped <- crop(dem, ext(clim_stack_cropped))

# Compute topographic variables
slope <- terrain(dem_cropped, v = "slope", unit = "degrees")
aspect <- terrain(dem_cropped, v = "aspect", unit = "degrees")
northness <- cos(aspect * pi / 180)
names(northness) <- "northness"
roughness <- terrain(dem_cropped, v = "TRI")

# Aggregate to 1 km resolution
agg_factor <- 1000 / 30
dem_1km <- aggregate(dem_cropped, fact = agg_factor, fun = mean)
slope_1km <- aggregate(slope, fact = agg_factor, fun = mean)
northness_1km <- aggregate(northness, fact = agg_factor, fun = mean)
roughness_1km <- aggregate(roughness, fact = agg_factor, fun = mean)

topo_stack_cropped <- c(dem_1km, slope_1km, northness_1km, roughness_1km)
topo_stack_cropped <- resample(topo_stack_cropped, clim_stack_cropped)
writeRaster(topo_stack_cropped, "env/topo_stack_cropped.tif", overwrite = TRUE, datatype = "FLT4S")

## ---- Geology ----
geo_vec <- vect("/Volumes/AG_Botanik/FG_Biodiversität/Valentin/LUZALP/Ecology/Luzula_Diversity/geology/full_geo_lim_3035_V2.shp")
geo_vec_cropped <- crop(geo_vec, ext(clim_stack_cropped))
geo_proj <- project(geo_vec_cropped, "EPSG:3035")

# Reclassify bedrock categories
map_df <- data.frame(
  cat = c("acid rocks", "claystone", "mafic rocks", "sandstone",
          "intermediate rocks", "gypsum evaporite",
          "mix carbonate rocks", "pure carbonate rocks", "metamorphic rocks", "peat"),
  class = c("siliceous", "siliceous", "mixed", "siliceous",
            "mixed", "calcareous", "calcareous", "calcareous", "mixed", "siliceous")
)
map_df$class_code <- ifelse(map_df$class == "calcareous", 1,
                            ifelse(map_df$class == "siliceous", 2, 3))

geo_proj$class_code <- map_df$class_code[match(geo_proj$litho_irpi, map_df$cat)]
if (any(is.na(geo_proj$class_code))) {
  warning("Some categories did not match the mapping. Check geo_proj$litho_irpi values.")
}

# Rasterize at 100 m resolution
e <- ext(geo_proj)
r_template <- rast(
  xmin = floor(e$xmin / 100) * 100, xmax = ceiling(e$xmax / 100) * 100,
  ymin = floor(e$ymin / 100) * 100, ymax = ceiling(e$ymax / 100) * 100,
  res = 100, crs = crs(geo_proj)
)
r_code <- rasterize(geo_proj, r_template, field = "class_code", touches = TRUE)

# Binary rasters (0/1)
r_cal <- ifel(r_code == 1, 1, 0)
r_sil <- ifel(r_code == 2, 1, 0)
r_mix <- ifel(r_code == 3, 1, 0)

# Aggregate to 1 km (mean * 100)
r_cal_1km <- aggregate(r_cal, fact = 10, fun = mean) * 100
r_sil_1km <- aggregate(r_sil, fact = 10, fun = mean) * 100
r_mix_1km <- aggregate(r_mix, fact = 10, fun = mean) * 100

# Weighted average
litho_prop_cropped <- r_sil_1km * 1 + r_mix_1km * 0.5
litho_prop_cropped <- project(litho_prop_cropped, crs(clim_stack_cropped))
litho_prop_cropped <- resample(litho_prop_cropped, clim_stack_cropped)
names(litho_prop_cropped) <- "BedrockAcidity"
writeRaster(litho_prop_cropped, "env/litho_prop_cropped.tif", overwrite = TRUE)


#### 3. Reload and combine environmental data ####

clim_stack_cropped <- rast("env/clim_stack_cropped.tif")
soil_stack_cropped <- rast("env/soil_stack_cropped.tif")
topo_stack_cropped <- rast("env/topo_stack_cropped.tif")
litho_prop_cropped <- rast("env/litho_prop_cropped.tif")

# Combine all predictors
env_stack_cropped <- c(clim_stack_cropped, soil_stack_cropped, topo_stack_cropped, litho_prop_cropped)

# Rename layers
new_names <- names(env_stack_cropped)
new_names <- gsub("Cation_exchange_capacity_ph7_5_15cm", "CEC", new_names)
new_names <- gsub("Clay_content_5_15cm", "CLA", new_names)
new_names <- gsub("Coarse_fragments_5_15cm", "CRF", new_names)
new_names <- gsub("Nitrogen_5_15cm", "N", new_names)
new_names <- gsub("pH_water_5_15cm", "pH", new_names)
new_names <- gsub("Sand_content_5_15cm", "SAN", new_names)
new_names <- gsub("Silt_content_5_15cm", "SIL", new_names)
new_names <- gsub("Soil_organic_carbon_5_15cm", "SOC", new_names)
new_names <- gsub("output_hh", "elevation", new_names)
new_names <- gsub("BedrockAcidity", "bedrock_acidity", new_names)
names(env_stack_cropped) <- new_names

# Save final combined raster
writeRaster(env_stack_cropped, "env/env_stack_cropped.tif", overwrite = TRUE)
} else {print("Repetition, skipping environmental data processing...")}





#### 4. Load pre-processed ready to go present environmental raster ####
env_stack_cropped = rast("/Volumes/AG_Botanik/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Niche_modelling/env/env_stack_cropped.tif")


# mask the sea for background point selection and modelling
# Get land polygons
land <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
land = st_transform(land, crs = crs(env_stack_cropped))
# Create a raster mask from the first layer the climate raster
land_raster <- rasterize(land, env_stack_cropped[[1]], field = 1)
# Mask the climate rasters
env_stack_cropped <- mask(env_stack_cropped, land_raster)




#### 5. Variable selection #### 
#exploratory: create PCA of all predictors for all occurences
#1. Create SpatVector from occurrence data
occ_points <- prs_3035

# 2. Extract predictor values at occurrence points
occ_env <- terra::extract(env_stack_cropped, occ_points)

# Remove ID column added by `extract()`
occ_env <- occ_env[, -1]
occ_env <- na.omit(occ_env)


# 3. Run PCA
pca_res <- dudi.pca(occ_env, scannf = FALSE, nf = 2, center = TRUE, scale = TRUE)

# 4. Plot PCA (first two components)
# biplot
groups_PCA<-as.factor(pres$Species)
(All_preds_PCA<-fviz_pca_biplot(pca_res, axes=c(1,2), repel = TRUE,labelsize = 4, pointsize=3, geom.ind = "point", pointshape = 21,
                                fill.ind = groups_PCA,
                                palette = my_cols,
                                col.var = "black", # Variables color
                                col.ind = "black",
                                mean.point = FALSE,
                                addEllipses = FALSE, # Concentration ellipses
                                title = NULL,
                                legend.title = "Species",
                                axes.linetype="blank",
                                alpha=1))

pdf(file = "Plots/All_occurences_all_preds_PCA_biplot.pdf", width = 12, height = 12)
All_preds_PCA
dev.off()

# Plot correlation circle
s.corcircle(pca_res$co, clab = 0.5)
pdf(file = "Plots/All_occurences_all_preds_PCA_cor_circle.pdf", width = 12, height = 12)
s.corcircle(pca_res$co, clab = 1)
dev.off()

# exclude variables that have high correlation (r > 0.7) on 10,000 background points (Dormann et al. (2013), Breiner et al. (2015))
# # Sample 10,000 random background points (excluding NA values)
set.seed(123)
if (first_run == TRUE){
bg_points <- spatSample(env_stack_cropped, size = 10000, method = "random", na.rm = TRUE, as.data.frame = TRUE)

# save points for later
write.csv(bg_points, "env/bg_points_10000.csv", row.names = FALSE)
} else {
  bg_points <- read.csv("env/bg_points_10000.csv")
}


cor_matrix <- cor(bg_points, method = "pearson", use = "complete.obs")
corrplot(cor_matrix, method = "color", type = "lower", tl.cex = 0.7)

#spearman
cor_matrix <- cor(bg_points, method = "spearman", use = "complete.obs")
corrplot(cor_matrix, method = "color", type = "lower", tl.cex = 0.7) 

# caret package to remove highly correlated variables
# Get indices of highly correlated variables (threshold = 0.7)
high_corr_idx <- findCorrelation(cor_matrix, cutoff = 0.7, verbose = TRUE)


# select weakly correlated ecologically meaningful variables
vars_to_keep = colnames(cor_matrix)
vars_to_keep = c("bio1", "bio8", "bio12", "bio15", "bedrock_acidity")

# Keep the reduced variable set
reduced_env_stack <- env_stack_cropped[[names(env_stack_cropped) %in% vars_to_keep]]

# have a look at correlations again
cor_matrix_subset = cor_matrix[rownames(cor_matrix) %in% vars_to_keep, colnames(cor_matrix) %in% vars_to_keep]
corrplot(cor_matrix_subset, method = "color", type = "lower", tl.cex = 0.7)
high_corr_idx <- findCorrelation(cor_matrix_subset, cutoff = 0.7, verbose = TRUE)

# get variables that are assumed constant through time to combine with past and future climate data
const_vars <- names(reduced_env_stack)[grep("bio", names(reduced_env_stack), invert = TRUE)]
const_rast <- reduced_env_stack[[const_vars]]



#### 6. Load LGM and future data ####

#### 6.1 Reload pre-processed climate data for LGM and future (only needed layers) ####
### LGM ###
# Directory containing the scaled rasters
scaled_dir <- "/Volumes/AG_Botanik/FG_Biodiversität/Valentin/LUZALP/Ecology/Luzula_Diversity/chelsa_LGM/scaled"

# load glacier and -120m sea level layers for masking
## coast ##
LGM_coast = vect("/Volumes/AG_Botanik/FG_Biodiversität/Valentin/Euphorbia/Eang/Niche_modelling/tmp_biomod_angulata/env/LGM_coastline/LGM_coastline_Europe_120m.shp")
LGM_coast = LGM_coast[LGM_coast$`Sea level` == -120, ] # select -120 m (LGM)
crs(LGM_coast)
LGM_coast = project(LGM_coast, crs(reduced_env_stack))
LGM_coast_raster <- rasterize(LGM_coast, reduced_env_stack[[1]], field = 1)

# Crop the LGM coast raster
LGM_coast_raster_cropped = crop(LGM_coast_raster, ext(reduced_env_stack))


## glacier ##
# Europe
LGM_glacier_Europe = vect("/Volumes/AG_Botanik/FG_Biodiversität/Valentin/Euphorbia/Eang/Niche_modelling/tmp_biomod_angulata/env/lgm_global/lgm_global.shp")
crs(LGM_glacier_Europe)
LGM_glacier_Europe = project(LGM_glacier_Europe, crs(reduced_env_stack))
LGM_glacier_Europe_raster <- rasterize(LGM_glacier_Europe, reduced_env_stack[[1]], field = 1)

# Crop the LGM coast raster
LGM_glacier_Europe_raster_cropped = crop(LGM_glacier_Europe_raster, ext(reduced_env_stack))



# Alps
LGM_glacier_Alps = vect("/Volumes/AG_Botanik/FG_Biodiversität/Valentin/Euphorbia/Eang/Niche_modelling/tmp_biomod_angulata/env/glacial_layer_PK2025/glacial_layer_PK2025.shp")
crs(LGM_glacier_Alps)
LGM_glacier_Alps = project(LGM_glacier_Alps, crs(reduced_env_stack))
LGM_glacier_Alps_raster <- rasterize(LGM_glacier_Alps, reduced_env_stack[[1]], field = 1)

# Crop the LGM coast raster
LGM_glacier_Alps_raster_cropped = crop(LGM_glacier_Alps_raster, ext(env_stack_cropped))



# Get the target variable names from reduced_env_stack
target_vars <- names(reduced_env_stack)  # e.g., c("bio1", "bio5", "bio12", ...)

# Initialize list to store reloaded rasters
LGM_envs <- list()

# Loop over models in the scaled directory
model_dirs <- list.dirs(scaled_dir, recursive = FALSE)

for (model_dir in model_dirs) {
  model_name <- basename(model_dir)
  files <- list.files(model_dir, full.names = TRUE, pattern = "_scaled")
  
  # Extract variable names from filenames
  var_names <- str_extract(basename(files), "bio[0-9]+")
  
  # Subset only the variables present in reduced_env_stack
  selected_files <- files[var_names %in% target_vars]
  
  
  # Load and crop the stack
  stack <- rast(selected_files)
  stack <- project(stack, crs(reduced_env_stack))
  stack <- crop(stack, env_stack_cropped)
  
  
  # add topographic and lithological data
  stack = c(stack,  const_rast)
  
  # Get the names in the correct order
  target_order <- names(reduced_env_stack)
  # Reorder layers in my_stack
  my_stack_reordered <- stack[[target_order]]
  my_stack_reordered <- mask(my_stack_reordered, LGM_coast_raster_cropped) # mask with LGM coastline!
  my_stack_reordered <- mask(my_stack_reordered, LGM_glacier_Europe_raster_cropped, inverse = TRUE) # mask with LGM glaciers Europe!
  my_stack_reordered <- mask(my_stack_reordered, LGM_glacier_Alps_raster_cropped, inverse = TRUE) # mask with LGM glaciers Alps!
  # names(my_stack_reordered) <- str_extract(names(my_stack_reordered), "bio[0-9]+")  # Clean names
  
  # Store in the list
  LGM_envs[[model_name]] <- my_stack_reordered
}


#### 6.2 Future ####
# Path to base directory of saved future rasters
future_dir <- "/Volumes/AG_Botanik/FG_Biodiversität/Valentin/LUZALP/Ecology/Luzula_Diversity/chelsa_2071_2100/cropped"

future_scenarios <- c("ssp126", "ssp370", "ssp585")
future_models <- c("gfdl-esm4", "mpi-esm1-2-hr", "ukesm1-0-ll", "ipsl-cm6a-lr")

# Read the saved file path structure
# Recursive function to replace paths in nested lists (for switching from Linux to macOS)
replace_paths <- function(x, pattern, replacement) {
  if (is.list(x)) {
    lapply(x, replace_paths, pattern, replacement)  # recurse for each element
  } else if (is.character(x)) {
    gsub(pattern, replacement, x)  # replace in character vectors
  } else {
    x  # leave other types unchanged
  }
}

future_env_paths <- readRDS(file.path(future_dir, "future_env_paths.rds"))

future_env_paths <- replace_paths(future_env_paths, "/mnt/zidshare", "/Volumes/AG_Botanik")


# Get variables to retain
target_vars <- names(reduced_env_stack)  # e.g., c("bio1", "bio5", "bio12", ...)

# Initialize list
future_envs_list <- list()

# Loop through scenarios and models
for (scenario in names(future_env_paths)) {
  future_envs_list[[scenario]] <- list()
  
  for (model in names(future_env_paths[[scenario]])) {
    files <- future_env_paths[[scenario]][[model]]
    
    # Extract variable names from file names
    var_names <- str_extract(basename(files), "bio[0-9]+")
    
    # Filter only required variables
    selected_files <- files[var_names %in% target_vars]
    
    # Load and crop the stack
    stack <- rast(selected_files)
    stack <- project(stack, crs(reduced_env_stack))
    stack <- crop(stack, env_stack_cropped)
    stack <- mask(stack, land_raster)
    
    
    # add topographic and lithological data
    stack = c(stack,  const_rast)
    
    # Get the names in the correct order
    target_order <- names(reduced_env_stack)
    # Reorder layers in my_stack
    my_stack_reordered <- stack[[target_order]]
    #names(my_stack_reordered) <- str_extract(names(my_stack_reordered), "bio[0-9]+")
    
    # Store in nested list
    future_envs_list[[scenario]][[model]] <- my_stack_reordered
  }
}




#### 7. Define projection function ####
project_ensemble_by_climatemodel <- function(env_stacks, esm_model, esm_ensemble, tss_threshold, proj_label) {
  binary_stack_list <- list()
  cont_stack_list <- list()
  
  for (i in seq_along(env_stacks)) {
    model_name <- names(env_stacks)[i]
    
    # Run projection
    proj <- ecospat.ESM.Projection(
      ESM.modeling.output = esm_model,
      new.env = env_stacks[[i]],
      name = paste0("proj_", proj_label, "_", model_name)
    )
    
    # Create ensemble projection (continuous suitability)
    ensemble_proj <- ecospat.ESM.EnsembleProjection(
      ESM.prediction.output = proj,
      ESM.EnsembleModeling.output = esm_ensemble,
      chosen.models = "all"
    )
    
    ## SAVE CONTINUOUS PROJECTION
    writeRaster(
      ensemble_proj,
      paste0("Plots/", spec, "_ESM_Continuous_Ensemble_", model_name, "_", proj_label, ".tif"),
      overwrite = TRUE
    )
    
    pdf(paste0("Plots/", spec, "_ESM_Continuous_Ensemble_", model_name, "_", proj_label, ".pdf"), width = 7, height = 6)
    plot(ensemble_proj,
         main = paste("Continuous Ensemble -", proj_label, "-", model_name),
         col = hcl.colors(20, "YlGn"),
         axes = TRUE)
    dev.off()
    
    ## CONVERT TO BINARY
    binary_proj <- (ensemble_proj > (tss_threshold * 1000)) * 1
    if (nlyr(binary_proj) == 1) {
      names(binary_proj) <- model_name
    } else {
      names(binary_proj) <- paste0(model_name, "_", seq_len(nlyr(binary_proj)))
    }
    
    thr_str <- sprintf("%.2f", tss_threshold)
    
    writeRaster(
      binary_proj,
      paste0("Plots/", spec, "_ESM_Binary_Ensemble_", model_name, "_", proj_label, "_TSS", thr_str[1], ".tif"),
      overwrite = TRUE
    )
    
    pdf(paste0("Plots/", spec, "_ESM_Binary_Ensemble_", model_name, "_", proj_label, "_TSS", thr_str[1], ".pdf"), width = 7, height = 6)
    plot(binary_proj,
         main = paste("Binary Ensemble -", proj_label, "-", model_name, "- TSS", thr_str),
         col = c("lightgray", "darkgreen"),
         axes = TRUE, legend = FALSE)
    legend("topright",
           legend = c("Absence", "Presence"),
           fill = c("lightgray", "darkgreen"),
           bty = "n")
    dev.off()
    
    binary_stack_list[[model_name]] <- binary_proj
    cont_stack_list[[model_name]] <- ensemble_proj
  }
  
  # Combine into final ensemble
  # Continuous mean
  continuous_ensemble <- mean(rast(cont_stack_list), na.rm = TRUE)
  writeRaster(
    continuous_ensemble,
    paste0("Plots/", spec, "_ESM_Continuous_Ensemble_", proj_label, "_finalMean.tif"),
    overwrite = TRUE
  )
  pdf(paste0("Plots/", spec, "_ESM_Continuous_Ensemble_", proj_label, "_finalMean.pdf"), width = 7, height = 6)
  plot(continuous_ensemble,
       main = paste("Continuous Ensemble Mean -", proj_label),
       col = hcl.colors(20, "YlGn"),
       axes = TRUE)
  dev.off()
  
  # Binary ensemble
  binary_stack <- rast(binary_stack_list)
  final_ensemble <- sum(binary_stack) / nlyr(binary_stack)
  final_binary <- ifel(final_ensemble >= 0.5, 1, 0)
  names(final_binary) <- paste0("Ensemble_", proj_label)
  
  thr_str <- sprintf("%.2f", tss_threshold)
  writeRaster(final_binary,
              paste0("Plots/", spec, "_ESM_Binary_Ensemble_", proj_label, "_TSS", thr_str[1], ".tif"),
              overwrite = TRUE)
  save_raster_pdf(final_binary,
                  paste0("Plots/", spec, "_binary_", proj_label, "_TSS", thr_str[1], ".pdf"),
                  paste("Binary Map -", proj_label, "-", spec, "- TSS", thr_str[1]))
  
  return(final_binary)
}

# funtion for saving PDFs

if (!dir.exists("Plots")) dir.create("Plots")
if (!dir.exists("Model_summary")) dir.create("Model_summary")

save_raster_pdf <- function(raster_obj, filename, title) {
  pdf(filename, width = 7, height = 6)
  plot(raster_obj,
       main = title,
       col = c("lightgray", "darkgreen"),
       legend = FALSE,
       axes = TRUE)
  legend("topright",
         legend = c("Absence", "Presence"),
         fill = c("lightgray", "darkgreen"),
         bty = "n")
  dev.off()
}



#### 8. Loop over species and perform modelling ####

species_list <- unique(pres$Species)

species_list <- c("ALP", "MUL")


for (spec in species_list) {

  cat("\nRunning modeling for:", spec, "\n")
  
  # 1. Occurrences
  spec_data <- pres %>%
    filter(Species == spec) %>%
    dplyr::select(Species, x, y) %>%
    mutate(Presence = 1)
  
  # Plot occurrences
  pdf(file = paste0("Plots/", spec, "_occurrences.pdf"))
  plot(spec_data$x, spec_data$y,
       main = paste("Occurrences for", spec),
       xlab = "Longitude", ylab = "Latitude",
       pch = 20, col = "blue")
  dev.off()
  
  # 2. Buffer + mask
  pres_sf <- st_as_sf(spec_data, coords = c("x", "y"), crs = "EPSG:3035")
  pres_proj <- pres_sf # already in 3035
  mcp <- st_convex_hull(st_union(pres_proj))
  mcp_buf <- st_buffer(mcp, dist = 50000)
  mcp_buf_vect <- project(vect(mcp_buf), crs(reduced_env_stack))
  env_masked <- terra::mask(reduced_env_stack, mcp_buf_vect)
  writeVector(mcp_buf_vect, "Plots/Training_area_mask.shp", overwrite=TRUE)
  
  # 3. ecospat
  PA.number <- 1000
  set.seed(123)
  formatted_data <- BIOMOD_FormatingData(
    resp.var = spec_data$Presence,
    resp.xy = spec_data[, c("x", "y")],
    resp.name = spec,
    expl.var = env_masked,
    PA.nb.rep = 1,
    PA.nb.absences = PA.number,
    PA.strategy = "random"
    # PA.dist.min = 5000,
    # filter.raster = TRUE
  )
  
  # 4. ESM models
  esm_model <- ecospat.ESM.Modeling(
    data = formatted_data,
    models = c("GLM", "ANN", "RF", "GAM", "MAXENT"),
    tune = FALSE,
    parallel = TRUE,
    NbRunEval = 10,
    DataSplit = 80,
    weighting.score = "AUC",
    modeling.id = paste0("esm_", spec)
  )
  
  # 5. Ensemble
  esm_ensemble <- ecospat.ESM.EnsembleModeling(
    ESM.modeling.output = esm_model,
    weighting.score = "AUC",
    threshold = 0.5
  )
  
  # 6. Evaluation
  my.ESM_evaluations <- ecospat.ESM.EnsembleEvaluation(
    ESM.modeling.output = esm_model,
    ESM.EnsembleModeling.output = esm_ensemble,
    metrics = c("AUC", "MaxTSS"),
    EachSmallModels = FALSE
  )
  print(my.ESM_evaluations$ESM.evaluations)
  write.csv(my.ESM_evaluations$ESM.evaluations,
            paste0("Model_summary/", spec, "_ESM_evaluations.csv"),
            row.names = FALSE)
  
  # 7. Response curves
  pdf(file = paste0("Plots/", spec, "_response_curves.pdf"), width = 12, height = 12)
  ecospat.ESM.responsePlot(esm_ensemble, esm_model, fixed.var.metric = 'median')
  dev.off()
  
  # 8. TSS threshold
  my.ESM_thresholds <- ecospat.ESM.threshold(esm_ensemble)
  thr_str <- sprintf("%.2f", my.ESM_thresholds$TSS.th)
  
  # 9. Projections
  
  ## Current ##
  esm_proj_current <- ecospat.ESM.Projection(
    ESM.modeling.output = esm_model,
    new.env = reduced_env_stack,
    name = paste0("proj_ESM_current_", spec)
  )
  esm_ensemble_projection_current <- ecospat.ESM.EnsembleProjection(
    ESM.prediction.output = esm_proj_current,
    ESM.EnsembleModeling.output = esm_ensemble,
    chosen.models = "all"
  )
  
  # Save continuous
  writeRaster(
    esm_ensemble_projection_current,
    filename = paste0("Plots/", spec, "_ESM_Continuous_Ensemble_current.tif"),
    overwrite = TRUE
  )
  pdf(paste0("Plots/", spec, "_ESM_Continuous_Ensemble_current.pdf"), width = 7, height = 6)
  plot(esm_ensemble_projection_current,
       main = paste("Continuous Ensemble - Current -", spec),
       col = hcl.colors(20, "YlGn"),
       axes = TRUE)
  dev.off()
  
  # Binary
  binary_current <- (esm_ensemble_projection_current > (my.ESM_thresholds$TSS.th * 1000)) * 1
  writeRaster(binary_current,
              filename = paste0("Plots/", spec, "_binary_current_TSS", thr_str[1], ".tif"),
              overwrite = TRUE)
  save_raster_pdf(binary_current,
                  paste0("Plots/", spec, "_binary_current_TSS", thr_str[1], ".pdf"),
                  paste("Binary Map - Current -", spec, "- TSS", thr_str[1]))
  
  ## LGM ##
  esm_LGM_binary <- project_ensemble_by_climatemodel(
    LGM_envs, esm_model, esm_ensemble, my.ESM_thresholds$TSS.th, "LGM"
  )
  
  ## Future (not in use) ##
  # future_ensemble_maps <- list()
  # for (scenario in future_scenarios) {
  #   future_binary <- project_ensemble_by_climatemodel(
  #     future_envs_list[[scenario]], esm_model, esm_ensemble, my.ESM_thresholds$TSS.th, scenario
  #   )
  #   future_ensemble_maps[[scenario]] <- future_binary
  # }
}

