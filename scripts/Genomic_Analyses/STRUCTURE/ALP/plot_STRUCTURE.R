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
library(ggforce)
library(scales)
library(RColorBrewer)
setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/STRUCTURE/ALP")

#### 0 . Setup ####

#Colors

warm=brewer.pal(name = "RdYlBu", n = 11)[1:6]
cold=brewer.pal(name = "RdYlBu", n = 11)[7:11]
my_cols = list()
my_cols[[2]] = c("#800026","#D75452")
my_cols[[3]] = c("#D75452", "#FD9040","#800026")
my_cols[[4]] = c("#D75452", "#800026","#FD9040", "#FECB76")


# for supplement 
warm=brewer.pal(name = "RdYlBu", n = 6)
cold=brewer.pal(name = "RdYlBu", n = 6)
my_cols_All=c(warm[1], cold[5], warm[2], cold[4], warm[3], cold[3], warm[4], cold[2], warm[5], cold[1], warm[6], cold[6])



#### 1. Map ####

#### 1. map ####
dem_raw = terra::rast("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Fieldwork/Maps/gtopo_1km/hdr.tif") #load uncropped dem
crs(dem_raw)
extend = ext(8.366527, 17.2, 44.5, 48.78319)

dem = crop(dem_raw, extend)
plot(dem)
dem = project(dem, "EPSG:3035")  
crs(dem) 


# get projected extend for plotting
r <- rast(ncols=10, nrows=10, xmin=9.2, xmax=16, ymin=44.8, ymax=47.9, crs="EPSG:4326")

# Project raster to EPSG:3035
r_proj <- project(r, "EPSG:3035")

# Get new extent in meters
extend_3035 <- ext(r_proj)
extend_3035


## lakes
#options("download.file.method" = "libcurl")
l1 <- ne_download(scale = 10, type = "lakes", category = "physical", returnclass = 'sf') #|> sf::st_crop(my_bbox) 
l2 <- ne_download(scale = 10, type = "lakes_europe", category = "physical", returnclass = 'sf')# |> sf::st_crop(my_bbox) 
rivers <- ne_download(scale = 10, type = "rivers_lake_centerlines", category = "physical", returnclass = "sf")
## ocean
m1 <- ne_download(scale = 10, type = "ocean", category = "physical", returnclass = 'sf')

m1 <- st_make_valid(m1)

l1 = st_transform(l1, crs = crs(dem))
l2 = st_transform(l2, crs = crs(dem))
m1 = st_transform(m1, crs = crs(dem))
rivers = st_transform(rivers, crs = crs(dem))

# 1. Get bounding box polygon from a reference raster
bbox_poly <- st_as_sfc(st_bbox(dem))      # in dem's CRS? if not, make sure to transform
bbox_sf   <- st_sf(geometry = bbox_poly)  # convert to sf

# 2. Ensure same CRS
m1_proj   <- st_transform(m1, st_crs(bbox_sf))

# 3. Subtract lakes/ocean (m1) from bbox -> inverted polygon
m1 <- st_difference(bbox_sf, st_union(m1_proj))



### Refugia ###
#ref_cal = st_read("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Ecology/Luzula_Diversity/glacial_layer_PK2025/Refugia_Teresa/k_refs_complete.gpkg")
ref_cal = st_read("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Ecology/Luzula_Diversity/glacial_layer_PK2025/Refugia_Teresa/k_refs_complete.gpkg")

crs(ref_cal)
ref_cal = st_transform(ref_cal, crs = crs(dem))
#ref_sil = st_read("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Ecology/Luzula_Diversity/glacial_layer_PK2025/Refugia_Teresa/s_refs_complete.gpkg")
ref_sil = st_read("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Ecology/Luzula_Diversity/glacial_layer_PK2025/Refugia_Teresa/s_refs_complete.gpkg")

crs(ref_sil)
ref_sil = st_transform(ref_sil, crs = crs(dem))



#### 2. Metadata ####
metadat = read.csv("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Samples/Samples_noOG.csv", sep = ",")

# include hybrid samples for mixed populations in maps
metadat_hyb = metadat %>%
  filter(Species.abbreviation == "ALP_MUL" | Species.abbreviation == "ALP") %>%
  mutate(Species.abbreviation = "ALP")


# compute mean population locations
popdat <- metadat_hyb %>%
  #filter(Site %in% popstats_all$Site) %>% # only keep sites for which we have popstats (N > 1)
  group_by(Species.abbreviation, ID) %>%
  summarise(
    Latitude = mean(Latitude, na.rm = TRUE),
    Longitude = mean(Longitude, na.rm = TRUE),
    Site = Site,
    Population.ID = Population.ID,
    .groups = "drop"
  )

ggplot() + 
  geom_point(data = popdat, aes(x = Longitude, y = Latitude, color = Species.abbreviation)) +
  geom_text(data = popdat, aes(x = Longitude, y = Latitude, label = ID)) 

####3. Add private alleles ####
prAl = read.table("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/Private_alleles/ALP_private_allele_counts.txt", header = FALSE)
prAl$Species = "ALP"
max(prAl$V2)
min(prAl$V2)

prAl_MUL = read.table("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/Private_alleles/MUL_private_allele_counts.txt", header = FALSE)
prAl_MUL$Species = "MUL"
max(as.numeric(prAl_MUL$V2))
min(as.numeric(prAl_MUL$V2))

prAl_EXS = read.table("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/Popstats/Private_alleles/EXS_private_allele_counts.txt", header = FALSE)
prAl_EXS$Species = "EXS"
max(as.numeric(prAl_EXS$V2))
min(as.numeric(prAl_EXS$V2))


prAl_all = rbind(prAl, prAl_MUL, prAl_EXS)
colnames(prAl_all) = c("Site", "PrAl", "Species")
colnames(prAl) = c("Site", "PrAl", "Species")

popdat = left_join(popdat, prAl, by = "Site")




#### 4. Barplots ####
# read popmap
popmap = read.delim("popmap.txt", header = FALSE)
colnames(popmap) = c("Sample", "Population.ID")

for (K in 2:4) {
  # input data
  STR = read.delim(paste0("./CLUMPAK_results/K=", K ,"/MajorCluster/CLUMPP.files/ClumppIndFile.output"), header = FALSE, sep = "\t", na.strings = c("NA", ":", ""))
  
  # Remove empty rows
  STR_clean <- STR %>% filter(V1 != "")
  
  # Correct splitting
  STR_split <- STR_clean %>%
    mutate(V1 = str_squish(V1)) %>%
    separate(V1, into = c("V1", "V2", "V3", "Population.ID", "V5", paste0("K", 1:K)), sep = " ")
  
  # Keep only relevant columns
  STR <- STR_split[, c(paste0("K", 1:K))]
  STR$Population.ID = popmap$Population.ID
  STR$Sample  = popmap$Sample
  
  STR = merge(STR, metadat, by = "Sample")
  STR <- STR %>%
    dplyr::arrange(ID)
  
  STR_final <- STR %>%
    # Add dominant cluster for sorting
    mutate(DominantCluster = apply(dplyr::select(., starts_with("K")), 1, which.max)) %>%
    arrange(Species, ID, DominantCluster) %>%
    mutate(Plot_ID = seq_len(n()))
  
  # identify highly admixed individuals
  threshold <- 0.33
  
  # Identify the main cluster for each individual
  STR_final <- STR_final %>%
    rowwise() %>%
    mutate(MainCluster = which.max(c_across(starts_with("K")))) %>%
    ungroup()
  
  # Flag individuals who have any *other* cluster >= threshold
  STR_final <- STR_final %>%
    rowwise() %>%
    mutate(
      HasAdmixture = any(
        c_across(starts_with("K"))[-MainCluster] >= threshold
      )
    ) %>%
    ungroup()
  
  # Extract admixed individuals
  admixed <- STR_final %>% filter(HasAdmixture)
  
  # View key columns
  admixed %>% dplyr::select(ID, Species, starts_with("K"), MainCluster)
  
  
  
  # Reshape the data to long format
  STR_final$Plot_ID <- 1:nrow(STR_final)
  
  
  df_long <- STR_final %>%
    pivot_longer(cols = starts_with("K"), names_to = "K", values_to = "Proportion")
  df_long$Proportion = as.numeric(df_long$Proportion)
  # Check that proportions sum to 1
  check_proportions <- df_long %>%
    group_by(ID) %>%
    summarize(total_proportion = sum(Proportion))
  
  
  # Output a warning if proportions don't sum to 1
  if (any(check_proportions$total_proportion != 1)) {
    warning("Proportions do not sum to 1 for some populations.")
  }
  
  # define population boundaries
  # Extract unique populations and identify their boundaries
  populations <- STR_final$ID  
  
  # Find the indices where each population changes
  population_boundaries <- which(diff(as.numeric(as.factor(populations))) != 0) + 0.5 # + 0.5 to place the border between two pops
  # Add the last boundary for the first final population
  population_boundaries <- c(0.5, population_boundaries)
  population_boundaries <- c(population_boundaries, length(populations) + 0.5)
  # wrap in a dataframe
  population_df <- data.frame(
    ID = c(NA, STR_final %>%
             dplyr::distinct(Species, ID, .keep_all = TRUE) %>%
             dplyr::pull(ID)),
    x = population_boundaries,
    xend = population_boundaries,
    y = 0,
    yend = 1
  )
  
  # compute mean positions of pops to add labels
  xmean <- (head(population_boundaries, -1) + tail(population_boundaries, -1)) / 2
  population_labels_df = data.frame(
    ID = c(STR_final %>%
             dplyr::distinct(Species, ID, .keep_all = TRUE) %>%
             dplyr::pull(ID)),
    xmean = xmean
  )
  
  
  # --- Base ggplot ---
  barplot_K <- ggplot(df_long, aes(x = factor(Plot_ID), y = Proportion, fill = K)) +
    geom_bar(stat = "identity", width = 1) +
    scale_fill_manual(values = my_cols[[K]]) +
    ggnewscale::new_scale_fill() +
    geom_segment(data = population_df, 
                 aes(x = x, xend = xend, y = y, yend = yend), 
                 color = "black", linewidth = 0.5, inherit.aes = FALSE) + # to add borders around populations
    geom_segment(data = population_df, 
                 aes(x = 0.5, xend = max(xend), y = 0, yend = 0), 
                 color = "black", linewidth = 0.5, inherit.aes = FALSE) + # add bottom border
    geom_segment(data = population_df, 
                 aes(x = 0.5, xend = max(xend), y = max(yend), yend = max(yend)), 
                 color = "black", linewidth = 0.5, inherit.aes = FALSE) + # add top  border
    theme_minimal() +
    coord_cartesian(ylim = c(-0.2, 1), clip = "off") + # avoid clipping
    theme(
      panel.background = element_blank(),
      panel.grid = element_blank(),
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "none"
      #plot.margin = margin(0.2, 0.2, 0.2, 0.2)
    ) +
    geom_text(
      data = population_labels_df,
      aes(x = xmean, y = -0.18, label = ID),
      inherit.aes = FALSE,
      angle = 90,
      size = 5,
      hjust = 0.5
    )
  
  
  
  pdf(file = paste0("./Plots/Individuals/STRUCTURE_K", K, "_barplot.pdf"), width = 1800/100, height = 180/100)  # convert pixels to inches using res = 300
  print(barplot_K)
  dev.off()
  
  png(file = paste0("./Plots/Individuals/STRUCTURE_K", K, "_barplot.png"), width = 4000, height = 400, res = 300)
  print(barplot_K)
  dev.off()
  
  
}



####4.1 Combine all barplots for supplementary ####
all_plots <- list()  # Initialize a list to store individual plots
maxK = 12
for (K in 2:maxK) {
  
  # input data
  STR = read.delim(paste0("./CLUMPAK_results/K=", K ,"/MajorCluster/CLUMPP.files/ClumppIndFile.output"), header = FALSE, sep = "\t", na.strings = c("NA", ":", ""))
  
  # Remove empty rows
  STR_clean <- STR %>% filter(V1 != "")
  
  # Correct splitting
  STR_split <- STR_clean %>%
    mutate(V1 = str_squish(V1)) %>%
    separate(V1, into = c("V1", "V2", "V3", "Population.ID", "V5", paste0("K", 1:K)), sep = " ")
  
  # Keep only relevant columns
  STR <- STR_split[, c(paste0("K", 1:K))]
  STR$Population.ID = popmap$Population.ID
  STR$Sample  = popmap$Sample
  
  STR = merge(STR, metadat, by = "Sample")
  
  STR_final <- STR %>%
    dplyr::arrange(ID)
  # Reshape the data to long format
  STR_final$Plot_ID <- 1:nrow(STR_final)
  
  
  df_long <- STR_final %>%
    pivot_longer(cols = starts_with("K"), names_to = "K", values_to = "Proportion")
  df_long$Proportion = as.numeric(df_long$Proportion)
  # Check that proportions sum to 1
  check_proportions <- df_long %>%
    group_by(ID) %>%
    summarize(total_proportion = sum(Proportion))
  
  
  # Output a warning if proportions don't sum to 1
  if (any(check_proportions$total_proportion != 1)) {
    warning("Proportions do not sum to 1 for some populations.")
  }
  
  # define population boundaries
  # Extract unique populations and identify their boundaries
  populations <- STR_final$ID  
  
  # Find the indices where each population changes
  population_boundaries <- which(diff(as.numeric(as.factor(populations))) != 0) + 0.5 # + 0.5 to place the border between two pops
  # Add the last boundary for the first final population
  population_boundaries <- c(0.5, population_boundaries)
  population_boundaries <- c(population_boundaries, length(populations) + 0.5)
  # wrap in a dataframe
  population_df <- data.frame(
    ID = c(NA, STR_final %>%
             dplyr::distinct(Species, ID, .keep_all = TRUE) %>%
             dplyr::pull(ID)),
    x = population_boundaries,
    xend = population_boundaries,
    y = 0,
    yend = 1
  )
  
  # compute mean positions of pops to add labels
  xmean <- (head(population_boundaries, -1) + tail(population_boundaries, -1)) / 2
  population_labels_df = data.frame(
    ID = c(STR_final %>%
             dplyr::distinct(Species, ID, .keep_all = TRUE) %>%
             dplyr::pull(ID)),
    xmean = xmean
  )
  
  
  # --- Base ggplot ---
  barplot_K <- ggplot(df_long, aes(x = factor(Plot_ID), y = Proportion, fill = K)) +
    geom_bar(stat = "identity", width = 1) +
    scale_fill_manual(values = my_cols_All[1:K]) +
    ggnewscale::new_scale_fill() +
    geom_segment(data = population_df, 
                 aes(x = x, xend = xend, y = y, yend = yend), 
                 color = "black", linewidth = 0.5, inherit.aes = FALSE) + # to add borders around populations
    geom_segment(data = population_df, 
                 aes(x = 0.5, xend = max(xend), y = 0, yend = 0), 
                 color = "black", linewidth = 0.5, inherit.aes = FALSE) + # add bottom border
    geom_segment(data = population_df, 
                 aes(x = 0.5, xend = max(xend), y = max(yend), yend = max(yend)), 
                 color = "black", linewidth = 0.5, inherit.aes = FALSE) + # add top  border
    theme_minimal() +
    coord_cartesian(ylim = c(-0.2, 1), clip = "off") + # avoid clipping
    theme(
      panel.background = element_blank(),
      panel.grid = element_blank(),
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "none"
      #plot.margin = margin(0.2, 0.2, 0.2, 0.2)
    ) +
    # Only add population labels for the last K
    {if (K == maxK) 
      geom_text(
        data = population_labels_df,
        aes(x = xmean, y = -0.3, label = ID),
        inherit.aes = FALSE,
        angle = 90,
        size = 5,
        hjust = 0.5
      )
    }
  
  # Add the title rotated to the left using cowplot
  barplot_K_with_title <- cowplot::plot_grid(
    ggplot() + 
      theme_void() +
      #theme(plot.margin = margin(0, 0, 2, 0)) + 
      labs(title = paste0("K = ", K)) +
      theme(
        plot.title = element_text(angle = 90, hjust = -2, vjust = 0.25, size = 14)
      ), 
    barplot_K, 
    ncol = 2, 
    rel_widths = c(0.05, 1)  # Adjust the space for the title vs. the plot
  )
  
  
  # Store the combined plot in the list
  all_plots[[K-1]] <- barplot_K_with_title
}

# Combine all plots into a single vertical layout
combined_plot <- patchwork::wrap_plots(all_plots, ncol = 1, heights = c(rep(1, maxK-1), 1.1))

# Save the combined plot#
ggsave("./Plots/Individuals/STRUCTURE_combined_barplot_with_titles.png", combined_plot, width = 16, height = 10, dpi = 300)
ggsave("./Plots/Individuals/STRUCTURE_combined_barplot_with_titles.pdf", combined_plot, width = 16, height = 11)



#### 5. Maps  ####
my_cols[[2]] = c("#D75452","#800026")
for (K in 2:3) {
  # input data

  STR = read.delim(paste0("./CLUMPAK_results/K=", K ,"/MajorCluster/CLUMPP.files/ClumppPopFile"), header = FALSE, sep = "\t", na.strings = c("NA", ":", ""))
  
  # Remove empty rows
  STR_clean <- STR %>% filter(V1 != "")
  
  # Correct splitting
  STR_split <- STR_clean %>%
    mutate(V1 = str_squish(V1)) %>%
    separate(V1, into = c("Pop_ID", paste0("K", 1:K), "V2"), sep = " ")
  # remove colos
  STR_split$Pop_ID = gsub(":", "", STR_split$Pop_ID)
  
  # Keep only relevant columns
  STR <- STR_split[, c("Pop_ID", paste0("K", 1:K))]
  
  
  pops = unique(popmap$Population.ID)
  # add species info to STRUCTURE result
  STR$Pop_ID = pops
  STR$Species = metadat[match(STR$Pop_ID, metadat$Site), "Species.abbreviation"]
  STR_final <- STR %>%
    # Add dominant cluster for sorting
    mutate(DominantCluster = apply(dplyr::select(., starts_with("K")), 1, which.max)) %>%
    arrange(Species, Pop_ID, DominantCluster) %>%
    mutate(Plot_ID = seq_len(n()))
  
  # merge STRUCTURE and location data
  STR_plot_dat = merge(STR_final, popdat, by.x = "Pop_ID", by.y = "Site")
  
  
  # make all plotting data numeric
  for (i in 1:K) {
    column_name <- paste0("K", i)  # Construct the column name like "K1", "K2", etc.
    STR_plot_dat[[column_name]] <- as.numeric(STR_plot_dat[[column_name]])
  }
  
  
  plot_dat_xy = STR_plot_dat[,c("Longitude", "Latitude")]
  plot_dat_vect <- vect(plot_dat_xy, geom = c("Longitude", "Latitude"), crs = "EPSG:4326")
  
  # Reproject to EPSG:3035
  plot_dat_3035 <- project(plot_dat_vect, "EPSG:3035")
  
  # Extract coordinates
  plot_dat_3035_df <- as.data.frame(plot_dat_3035, geom = "XY")
  plot_dat_proj <- cbind(STR_plot_dat, plot_dat_3035_df)
  
  
  ## Private alleles ###
  plot_dat_proj <- plot_dat_proj |>
    dplyr::mutate(alpha_val = if_else(is.na(PrAl), 0.4, 1))
  
  plot_dat_proj$PrAl[is.na(plot_dat_proj$PrAl)] = 2*min(prAl_all[!prAl_all$PrAl %in% c(NA, 0), "PrAl"]) # set to minimum amount for plotting (differentiated through alpha)
  
  
  # convert private alleles to radius
  meters_per_allele <- 1300  # tune visually
  
  plot_dat_proj <- plot_dat_proj |>
    mutate(radius_m = sqrt(PrAl+1) * meters_per_allele)
  
  max(plot_dat_proj$PrAl)
  max(plot_dat_proj$radius_m)
  
  plot_prAl = ggplot() +
    # DEM background
    tidyterra::geom_spatraster(data = dem, inherit.aes = FALSE, maxcell = 500000) + #500000
    scale_fill_gradientn(
      colors = gray.colors(200, start = 0.6, end = 1, rev = TRUE),
      na.value = "white", guide = "none"
    ) +
    ggnewscale::new_scale_fill() +
    ggnewscale::new_scale_color() +
    tidyterra::geom_spatvector(data = rivers,
                               color = "lightskyblue3", 
                               linewidth = 0.7) +
    ggnewscale::new_scale_fill() +
    ggnewscale::new_scale_color() +
    tidyterra::geom_spatvector(data = rivers,
                               color = "#C2E6F1", 
                               linewidth = 0.5) +
    ggnewscale::new_scale_fill() +
    tidyterra::geom_spatvector(data = l1,
                               fill = "#C2E6F1",
                               color = "lightskyblue3",
                               linewidth = .02,
                               alpha = 1) +
    ggnewscale::new_scale_fill() +   # ggnewscale::new_scale_fill() +
    tidyterra::geom_spatvector(data = l2,
                               fill = "#C2E6F1",
                               color = "lightskyblue3",
                               linewidth = .02,
                               alpha = 1) +
    ggnewscale::new_scale_fill() +
    tidyterra::geom_spatvector(data = m1,
                               color = "lightskyblue3", 
                               fill = "#C2E6F1", 
                               linewidth = .02,
                               alpha = 0.8) +
    ggnewscale::new_scale_fill() +
    ggnewscale::new_scale_color() +
    tidyterra::geom_spatvector(data = ref_cal,,
                               color = "lightsteelblue4", 
                               fill = "lightsteelblue1", 
                               linewidth = .05,
                               alpha = 1) +
    ggnewscale::new_scale_fill() +
    tidyterra::geom_spatvector(data = ref_sil,
                               color = "lightsalmon4", 
                               fill = "lightsalmon", 
                               linewidth = .05, 
                               alpha = 0.8) +
    ggnewscale::new_scale_color() +   # outer black ring
    ggnewscale::new_scale_fill() +   # add circles to create outline for piecharts
    # black outline (true radius, no fill)
    geom_circle(
      data = plot_dat_proj,
      aes(
        x0 = x, 
        y0 = y, 
        r = radius_m,
        color = "black"),
      linewidth = 1,
      fill = NA
    ) +
    scale_color_manual(values = c("black", "white")) +
    # pies on top, no borders
    geom_scatterpie(
      data = plot_dat_proj,
      aes(x = x, y = y, r = radius_m, alpha = 1),
      cols = paste0("K", 1:K),
      color = NA
    ) +
    scale_fill_manual(values = my_cols[[K]], guide = "none") +
    scale_alpha_identity(guide = "none") +
    geom_point(data = plot_dat_proj %>% filter(alpha_val != 1), aes(x = x, y = y), pch = 21, size = 2, fill = "white", color = "black") +  # center point)
    guides(color = "none", radius = "none", fill = "none", alpha = "none") + 
    geom_text(data = plot_dat_proj, aes(x = x, y = y, label = ID), cex = 3, color = "black", nudge_x = 9000, nudge_y = 9000, position = "nudge") +
    annotation_scale(location = "bl", width_hint = 0.1, height = unit(0.2, "cm"), 
                     pad_x = unit(0.7, "cm"), pad_y = unit(0.7, "cm"), text_cex = 1.2) +
    coord_sf(xlim = c(xmin(extend_3035), xmax(extend_3035)), ylim = c(ymin(extend_3035)+60000, ymax(extend_3035)), crs = 3035, datum = sf::st_crs(3035)) +
    theme_bw() +
    theme(
      strip.text = element_blank(),
      axis.title = element_blank(),
      axis.text = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "none"
    )
  plot_prAl
  
  #### add legend for private alleles
  plot_prAl_legend = plot_prAl +
    # invisible dummy points to generate a legend for radius
    geom_point(
      data = plot_dat_proj,
      aes(
        x = x, 
        y = y, 
        size = radius_m
      ),
      shape = 21,        # circle
      fill = NA,         # no fill
      color = "black",   # border color for legend
      stroke = 0.4,      # thickness of circle border
      alpha = 0           # invisible in plot
    ) +
    scale_size_continuous(
      name = "Private alleles",  # legend title
      breaks = c(sqrt(10+1)*meters_per_allele, sqrt(50+1)*meters_per_allele, sqrt(100+1)*meters_per_allele, sqrt(150+1)*meters_per_allele),  # example radii for legend
      labels = c("10", "50", "100", "150"),     # how you want them labeled
      range = c(3, 12),               # adjust so it visually matches pie sizes
      guide = guide_legend(
        override.aes = list(
          fill = NA,
          color = "black",
          stroke = 0.4,
          alpha = 1   # make the circles visible in legend
        )
      )
    ) +
    theme(
      legend.position = c(0.92, 0.115),    # adjust legend location
      legend.background = element_rect(fill = "white", color = "black", size = 0.2),
      legend.key = element_blank(),
      legend.title = element_text(size = 16),
      legend.text = element_text(size = 14)
    )
  #plot_prAl_legend
  
  ggsave(plot = plot_prAl_legend, filename = paste0("./Plots/Maps/STRUCTURE_private_alleles_K", K, "_map.pdf"), height =20, width = 33, units = "cm")  # save it (horizontal A4)
}



### create inset map of Europe for overview ###
extend_europe = ext(-12, 40, 35, 65)

dem_europe = crop(dem_raw, extend_europe)

dem_europe_proj = project(dem_europe, "EPSG:3035")  
crs(dem) 
plot(dem_europe_proj)
ext(dem_europe_proj)
extend_europe_proj = ext(2400000, 5700000, 1480000, 4500000)
dem_europe_proj_final = crop(dem_europe_proj, extend_europe_proj)
plot(dem_europe_proj_final)


# extend of original map
extend_3035


# add rectangle of inset map
# Sites
xmin <- xmin(extend_3035)
xmax <- xmax(extend_3035)
ymin <- ymin(extend_3035)
ymax <- ymax(extend_3035)


(europe_map <- ggplot() +
    tidyterra::geom_spatraster(data = dem_europe_proj_final, inherit.aes = FALSE, maxcell = 500000) +
    scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = TRUE), na.value = "white", guide = "none") +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    theme_bw() +
    theme(
      axis.text.x = element_blank(),  # Remove x-axis tick labels
      axis.text.y = element_blank(),  # Remove y-axis tick labels
      axis.ticks.x = element_blank(), # Remove x-axis tick marks
      axis.ticks.y = element_blank(), # Remove y-axis tick marks
      panel.grid.major = element_blank(), # Remove grid lines
      panel.grid.minor = element_blank(), # Remove minor grid lines
      plot.background = element_blank() # Remove white background of theme_bw()
    ) +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), plot.margin = unit(c(0, 0, 0, 0), "cm")) +
    annotate("rect", xmin = xmin, xmax = xmax, ymin = ymin+60000, ymax = ymax, alpha = 0.2, color = "black", fill = NA, lwd = 0.5, linetype = "solid") +
    coord_sf(xlim = c(xmin(extend_europe_proj), xmax(extend_europe_proj)), ylim = c(ymin(extend_europe_proj), ymax(extend_europe_proj)), crs = 3035, datum = sf::st_crs(3035))
)

ggsave(plot = europe_map, filename = "Europe_map.pdf",
       height =6, width = 6, units = "cm")  # save it (horizontal A4)

png(filename = "Europe_map.png", width = 800, height = 1000, res = 300)
europe_map
dev.off()




#### 6. Plot STRUCTURE on NN ####
# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# 
# BiocManager::install("tanggle")
library(tanggle)
library(phangorn)
library(ggtree)
library(tanggle)
library(stringr)
library(ggplot2)
library(dplyr)
library(ggnewscale)
my_cols[[2]] = c("#D75452","#800026")

spl <- phangorn::read.nexus.splits("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Genomics/NN/ALP/aa.indiv_Neis_distance_clean.phy.dst.nex") # produced in 

Nnet <- as.networx(spl) # convert to networx object
Nnet2 = Nnet # backup
plot(Nnet)



# get tip labels to merge with metadata
tips = Nnet$tip.label 
tips = sub("^(.{3})", "\\1_", tips) # add underscore back in
Nnet$tip.label = tips

# get sample metadata
samples = metadat[metadat$Sample %in% tips, ]
samples = samples[order(match(samples$Sample, tips)),]


# merge tree data and sample metadata
tree_data <- ggsplitnet(Nnet)$data %>%
  left_join(samples, by = c("label" = "Sample"))

print(tree_data) # check treedata
tail(tree_data)


# one individual per pop for piechart
rep_samples <- samples %>%
  group_by(Population.ID) %>%
  slice(1) %>%            # choose first individual per population
  ungroup()

rep_tips <- tree_data %>%
  filter(label %in% rep_samples$Sample) %>%
  left_join(rep_samples, by = c("label" = "Sample"))


K = 2
  # input data STRUCTURE
    STR = read.delim(paste0("./CLUMPAK_results/K=", K ,"/MajorCluster/CLUMPP.files/ClumppPopFile"), header = FALSE, sep = "\t", na.strings = c("NA", ":", ""))
  
  # Remove empty rows
  STR_clean <- STR %>% filter(V1 != "")
  
  # Correct splitting
  STR_split <- STR_clean %>%
    mutate(V1 = str_squish(V1)) %>%
    separate(V1, into = c("Pop_ID", paste0("K", 1:K), "V2"), sep = " ")
  # remove colos
  STR_split$Pop_ID = gsub(":", "", STR_split$Pop_ID)
  
  # Keep only relevant columns
  STR <- STR_split[, c("Pop_ID", paste0("K", 1:K))]
  
  
  pops = unique(popmap$Population.ID)
  # add species info to STRUCTURE result
  STR$Pop_ID = pops
  STR$Species = metadat[match(STR$Pop_ID, metadat$Site), "Species.abbreviation"]
  STR_final <- STR %>%
    # Add dominant cluster for sorting
    mutate(DominantCluster = apply(dplyr::select(., starts_with("K")), 1, which.max)) %>%
    arrange(Species, Pop_ID, DominantCluster) %>%
    mutate(Plot_ID = seq_len(n()))
  
  
STR_pop <- STR_final %>%
  dplyr::select(Pop_ID, starts_with("K"))




pie_dat <- tree_data %>%
  filter(label %in% rep_samples$Sample) %>%   # representative individuals
  left_join(
    STR_pop,
    by = c("Site" = "Pop_ID")   # OR Population.ID — adjust if needed
  ) %>%
  mutate(across(starts_with("K"), as.numeric)) %>%
  filter(rowSums(is.na(across(starts_with("K")))) < K) %>%
  filter(rowSums(across(starts_with("K"))) > 0)


(STRUCTURE_NN = ggsplitnet(Nnet) +
  geom_pie_glyph(
    data = pie_dat,
    aes(
      x = x + 0.002 * x / sqrt(x^2 + y^2),
      y = y + 0.002 * y / sqrt(x^2 + y^2)
    ), 
    slices = paste0("K", 1:K),
    color = "black",
    radius = 0.3   # NN coordinates are small; start tiny
  ) +
  scale_fill_manual(values = my_cols[[K]]) +
  geom_text(
    data = pie_dat,
    aes(
      x = x + 0.004 * x / sqrt(x^2 + y^2),
      y = y + 0.004 * y / sqrt(x^2 + y^2),
      label = ID)
  ) +
    scale_x_reverse() + # to flip horizontally
    scale_y_reverse() + # to flip vertically
  theme_minimal() +
    theme(panel.grid = element_blank(),
          axis.text = element_blank(),
          legend.position = "none")
  
)

ggsave(file = "NN_STRUCTURE_K2.pdf", plot = STRUCTURE_NN, width = 8, height = 6)



