# install.packages("rio")
# install.packages("tidyverse")
# install.packages("terra")
# install.packages("sf")
# install.packages("rnaturalearth")
# install.packages("tidyterra")
# install.packages("ggspatial")
# install.packages("raster")
# install.packages("viridis")
# install.packages("forcats")
# install.packages("grid")
# install.packages("ggsci")
# install.packages("ggplot2")
# install.packages("tidyverse")
# install.packages("scatterpie")
# install.packages("PieGlyph")
#install.packages("svglite")


# install devtools
#install.packages("devtools")

# install BiocManager (if necessary)
#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")

# install SNPRelate using BiocManager
#BiocManager::install("SNPRelate")

# install BITE V2 from source
#devtools::install_local("BITEV2_2.1.2.tar.gz")


library(svglite)
library(rio)  # import/output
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
setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Manuscript/Revision1/Reference_bias/PAL_subset/STRUCTURE")


#### 0 . Setup ####

#Colors
library(scales)
library(RColorBrewer)
#show_col(pal_npg("nrc")(10))
#show_col(pal_npg("nrc")(10))[c(1:6, 9, 7)]
#my_cols_diploids = c(pal_npg("nrc")(10)[c(2:5, 9,7)], "#CC884D", "darkorange")
warm=brewer.pal(name = "RdYlBu", n = 11)[1:6]
cold=brewer.pal(name = "RdYlBu", n = 11)[7:11]
my_cols = list()
my_cols[[2]] = c("#e1b22c","#31588E")
my_cols[[3]] = c("#D75452", "#31588E","#e1b22c")


# for supplement 
warm=brewer.pal(name = "RdYlBu", n = 6)
cold=brewer.pal(name = "RdYlBu", n = 6)
my_cols_All=c(warm[1], cold[5], warm[2], cold[4], warm[3], cold[3], warm[4], cold[2], warm[5], cold[1], warm[6], cold[6])

# 
# #### 1. Map #### 
# # dem
# dem_raw = terra::rast("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Fieldwork/Maps/gtopo_1km/hdr.tif") #load uncropped dem
# crs(dem_raw)
# extend = ext(8.366527, 17.2, 44.5, 48.78319)
# 
# dem = crop(dem_raw, extend)
# plot(dem)
# dem = project(dem, "EPSG:3035")  
# crs(dem) 
# 
# 
# # get projected extend for plotting
# r <- rast(ncols=10, nrows=10, xmin=9.2, xmax=16, ymin=44.8, ymax=47.9, crs="EPSG:4326")
# 
# # Project raster to EPSG:3035
# r_proj <- project(r, "EPSG:3035")
# 
# # Get new extent in meters
# extend_3035 <- ext(r_proj)
# extend_3035
# 
# 
# ## lakes
# #options("download.file.method" = "libcurl")
# l1 <- ne_download(scale = 10, type = "lakes", category = "physical", returnclass = 'sf') #|> sf::st_crop(my_bbox) 
# l2 <- ne_download(scale = 10, type = "lakes_europe", category = "physical", returnclass = 'sf')# |> sf::st_crop(my_bbox) 
# rivers <- ne_download(scale = 10, type = "rivers_lake_centerlines", category = "physical", returnclass = "sf")
# ## ocean
# m1 <- ne_download(scale = 10, type = "ocean", category = "physical", returnclass = 'sf')
# 
# m1 <- st_make_valid(m1)
# 
# l1 = st_transform(l1, crs = crs(dem))
# l2 = st_transform(l2, crs = crs(dem))
# m1 = st_transform(m1, crs = crs(dem))
# rivers = st_transform(rivers, crs = crs(dem))
# 
# # 1. Get bounding box polygon from a reference raster
# bbox_poly <- st_as_sfc(st_bbox(dem))      # in dem's CRS? if not, make sure to transform
# bbox_sf   <- st_sf(geometry = bbox_poly)  # convert to sf
# 
# # 2. Ensure same CRS
# m1_proj   <- st_transform(m1, st_crs(bbox_sf))
# 
# # 3. Subtract lakes/ocean (m1) from bbox -> inverted polygon
# m1 <- st_difference(bbox_sf, st_union(m1_proj))
# 
# 
# 
# ### Refugia ###
# ref_cal = st_read("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Ecology/Luzula_Diversity/glacial_layer_PK2025/Refugia_Teresa/k_refs_complete.gpkg")
# crs(ref_cal)
# ref_cal = st_transform(ref_cal, crs = crs(dem))
# ref_sil = st_read("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Ecology/Luzula_Diversity/glacial_layer_PK2025/Refugia_Teresa/s_refs_complete.gpkg")
# crs(ref_sil)
# ref_sil = st_transform(ref_sil, crs = crs(dem))
# 



#### 2. Metadata ####
metadat = read.csv("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Samples/Samples_noOG.csv", sep = ",")


#### 3. Barplots #### 
# read popmap
popmap = read.delim("popmap.txt", header = FALSE)
colnames(popmap) = c("Sample", "Pop_ID")


metadat= metadat[match(popmap$Sample, metadat$Sample),]

# compute mean population locations
popdat <- metadat %>%
  #filter(Site %in% popstats_all$Site) %>% # only keep sites for which we have popstats (N > 1)
  group_by(Species.abbreviation, ID) %>%
  summarise(
    Latitude = mean(Latitude, na.rm = TRUE),
    Longitude = mean(Longitude, na.rm = TRUE),
    Site = Site,
    Population.ID = Population.ID,
    .groups = "drop"
  )



for (K in 2:3) {
  # input data
  STR = read.delim(paste0("./CLUMPAK_results/K=", K ,"/MajorCluster/CLUMPP.files/ClumppIndFile.output"), header = FALSE, sep = "\t", na.strings = c("NA", ":", ""))
  
  # Remove empty rows
  STR_clean <- STR %>% filter(V1 != "")
  
  # Correct splitting
  STR_split <- STR_clean %>%
    mutate(V1 = str_squish(V1)) %>%
    separate(V1, into = c("V1", "V2", "V3", "Population.ID", "V5", paste0("K", 1:K)), sep = " ")
  
  # Keep only relevant columns
  STR <- STR_split[, c("Population.ID", paste0("K", 1:K))]
  STR$Population.ID = as.numeric(STR$Population.ID)

  # assign correct pop and ind labels
  STR$Pop_ID = popmap$Pop_ID
  STR$Sample  = popmap$Sample
  
  STR = merge(STR, metadat, by = "Sample")
  STR$Species_num = as.numeric(factor(STR$Species.abbreviation, levels = c("EXS", "MUL", "xALPxMUL", "ALP")))
  
  
  STR <- STR %>%
    dplyr::arrange(Species_num, ID)

  
  STR_final <- STR %>%
    # Add dominant cluster for sorting
    mutate(DominantCluster = apply(dplyr::select(., starts_with("K")), 1, which.max)) %>%
    arrange(Species_num, ID, DominantCluster) %>%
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
  #admixed <- STR_final %>% filter(HasAdmixture)
  # choose the same individuals as in the other datasets
  admixed = STR_final %>% filter(Sample %in% c("MUL_21201_04", "ALP_21401_04", "ALP_21421_05", "MUL_21491_07", "ALP_22151_05", "MUL_21201_05", "ALP_21421_06"))
  
  # View key columns
  admixed %>% dplyr::select(Sample, ID, Species, starts_with("K"), MainCluster)
  
  
  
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
                 dplyr::distinct(Species_num, ID, .keep_all = TRUE) %>%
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
                 dplyr::distinct(Species_num, ID, .keep_all = TRUE) %>%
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
      legend.position = "none",
      plot.margin = margin(0.2, 0.2, 0.2, 0.2)
    ) +
      geom_text(
        data = population_labels_df,
        aes(x = xmean, y = -0.04, label = ID),
        inherit.aes = FALSE,
        angle = 90,
        size = 3,
        hjust = 1
      )
    
  
  
  pdf(file = paste0("./Plots/Individuals/STRUCTURE_K", K, "_barplot.pdf"), width = 3000/100, height = 200/100)  # convert pixels to inches using res = 300
  print(barplot_K)
  dev.off()
  
  png(file = paste0("./Plots/Individuals/STRUCTURE_K", K, "_barplot.png"), width = 6000, height = 600, res = 300)
  print(barplot_K)
  dev.off()
  

}



#### 3.1 Combine all barplots for supplementary #######
all_plots <- list()  # Initialize a list to store individual plots
maxK = 12
for (K in 1:maxK) {
  
  # input data
  STR = read.delim(paste0("./CLUMPAK_results/K=", K ,"/MajorCluster/CLUMPP.files/ClumppIndFile.output"), header = FALSE, sep = "\t", na.strings = c("NA", ":", ""))
  
  # Remove empty rows
  STR_clean <- STR %>% filter(V1 != "")
  
  # Correct splitting
  STR_split <- STR_clean %>%
    mutate(V1 = str_squish(V1)) %>%
    separate(V1, into = c("V1", "V2", "V3", "Population.ID", "V5", paste0("K", 1:K)), sep = " ")
  
  # Keep only relevant columns
  STR <- STR_split[, c("Population.ID", paste0("K", 1:K))]
  STR$Population.ID = as.numeric(STR$Population.ID)
  
  # assign correct pop and ind labels
  STR$Pop_ID = popmap$Pop_ID
  STR$Sample  = popmap$Sample
  
  STR = merge(STR, metadat, by = "Sample")
  STR$Species_num = as.numeric(factor(STR$Species.abbreviation, levels = c("EXS", "MUL", "xALPxMUL", "ALP")))
  
  
  STR <- STR %>%
    dplyr::arrange(Species_num, ID)
  
  
  STR_final <- STR %>%
    # Add dominant cluster for sorting
    mutate(DominantCluster = apply(dplyr::select(., starts_with("K")), 1, which.max)) %>%
    arrange(Species_num, ID, DominantCluster) %>%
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
  admixed %>% dplyr::select(Sample, ID, Species, starts_with("K"), MainCluster)
  
  
  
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
             dplyr::distinct(Species_num, ID, .keep_all = TRUE) %>%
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
             dplyr::distinct(Species_num, ID, .keep_all = TRUE) %>%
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
      legend.position = "none",
      plot.margin = margin(0.2, 0.2, 0.2, 0.2),  # extra bottom space
      #plot.margin = margin(5, 5, 20, 5),         # even more space if needed
      clip = "off"
    )+
    # Only add population labels for the last K
    {if (K == maxK) 
      geom_text(
        data = population_labels_df,
        aes(x = xmean, y = -0.02, label = ID),
        inherit.aes = FALSE,
        angle = 90,
        size = 2,
        hjust = 1
      )
    }
  
  # Add the title rotated to the left using cowplot
  barplot_K_with_title <- cowplot::plot_grid(
    ggplot() + 
      theme_void() +
      theme(plot.margin = margin(0, 0, 2, 0)) + 
      labs(title = paste0("K = ", K)) +
      theme(
        plot.title = element_text(angle = 90, hjust = -2, vjust = 0.25, size = 14)
      ), 
    barplot_K, 
    ncol = 2, 
    rel_widths = c(0.05, 1)  # Adjust the space for the title vs. the plot
  )
  
  
  # Store the combined plot in the list
  all_plots[[K]] <- barplot_K_with_title
}

# Combine all plots into a single vertical layout
combined_plot <- patchwork::wrap_plots(all_plots, ncol = 1, heights = c(rep(1, maxK-1), 1.1))

# Save the combined plot#
ggsave("./Plots/Individuals/STRUCTURE_combined_barplot_with_titles.png", combined_plot, width = 16, height = 10, dpi = 300)
ggsave("./Plots/Individuals/STRUCTURE_combined_barplot_with_titles.pdf", combined_plot, width = 16, height = 11)





#### 4. Maps #### 
for (K in 4:5) {
# input data
STR = read.delim(paste0("out_harvester/K", K, ".pop.out"), header = FALSE, sep = "\t", na.strings = c("NA", ":", ""))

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


pops = unique(popmap$Pop_ID)
# add species info to STRUCTURE result
STR$Pop_ID = pops
STR$Species = metadat[match(STR$Pop_ID, metadat$Site), "Species.abbreviation"]
STR_final <- STR %>%
  # Add dominant cluster for sorting
  mutate(DominantCluster = apply(dplyr::select(., starts_with("K")), 1, which.max)) %>%
  arrange(Species, Pop_ID, DominantCluster) %>%
  mutate(ID = seq_len(n()))

   # merge STRUCTURE and location data
  STR_plot_dat = merge(STR_final, popdat, by.x = "Pop_ID", by.y = "Site")

  # make all plotting data numeric
  for (i in 1:K) {
    column_name <- paste0("K", i)  # Construct the column name like "K1", "K2", etc.
    STR_plot_dat[[column_name]] <- as.numeric(STR_plot_dat[[column_name]])
  }

  # create map
  (STR_plot = ggplot() +
      tidyterra::geom_spatraster(data = dem,inherit.aes = F, maxcell = 500000)+  
      scale_fill_gradientn(colors = gray.colors(n = 200,
                                                start = 0,
                                                end = .9, rev = T), na.value = "white", guide = "none") +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = m1,
                                 color = "white",
                                 fill = "white",
                                 linewidth = .2) +
      ggnewscale::new_scale_color() +   # outer black ring
      ggnewscale::new_scale_fill() +   # add circles to create outline for piecharts
      geom_pie_glyph(aes(x = Longitude, y = Latitude), color = "black", data = STR_plot_dat, slices = c( paste0("K", rep(1:K))), radius = 0.25 ) +
      scale_fill_manual(values = my_cols[[K]]) +
      theme_classic() +
      ylab("Latitude") +
      xlab("Longitude")+
      annotation_scale(location = "br", width_hint = 0.1) +
      annotation_north_arrow(location = "br", which_north = "true",
                             pad_x = unit(0.5, "in"), pad_y = unit(0.3, "in"),
                             style = north_arrow_orienteering, height = unit(0.5, "in"), width = unit(0.3, "in"))+
      theme_bw() +
      coord_sf(xlim = c(8.74, 16.2), ylim = c(44.965, 48.5), crs = 4326) +
      theme(strip.text= element_text(size = 12),
            legend.position = "none")
  )

  ggsave(plot = STR_plot, filename = paste0("./Plots/Maps/STRUCTURE_K", K, "_map.pdf"), height =21, width = 29.7, units = "cm")  # save it (horizontal A4)
}





#### 5. Find unadmixed individuals for hybrid index #### 

# read popmap
popmap = read.delim("popmap.txt", header = FALSE)
colnames(popmap) = c("Ind_lab", "Pop_ID")

K = 3 
  
  # input data
  STR = read.delim(paste0("./CLUMPAK_results/K=", K ,"/MajorCluster/CLUMPP.files/ClumppIndFile.output"), header = FALSE, sep = "\t", na.strings = c("NA", ":", ""))
  
  # Remove empty rows
  STR_clean <- STR %>% filter(V1 != "")
  
  # Correct splitting
  STR_split <- STR_clean %>%
    mutate(V1 = str_squish(V1)) %>%
    separate(V1, into = c("V1", "V2", "V3", "Pop_ID", "V5", paste0("K", 1:K)), sep = " ")
  
  # Keep only relevant columns
  STR <- STR_split[, c("Pop_ID", paste0("K", 1:K))]
  STR$Pop_ID = as.numeric(STR$Pop_ID)
  
  # assign correct pop and ind labels
  STR$Pop_ID = popmap$Pop_ID
  STR$Ind_lab  = popmap$Ind_lab
  
  # add species info to STRUCTURE result
  STR$Species = metadat[match(STR$Ind_lab, metadat$Sample), "Species.abbreviation"]
  
  STR_final <- STR %>%
    # Add dominant cluster for sorting
    mutate(DominantCluster = apply(dplyr::select(., starts_with("K")), 1, which.max)) %>%
    arrange(Species, Pop_ID, DominantCluster) %>%
    mutate(ID = seq_len(n()))
  
  # identify admixed individuals (>5%)
  threshold <- 0.05
  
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
  admixed %>% dplyr::select(Ind_lab, Pop_ID, Species, starts_with("K"), MainCluster)
  
  # only relevant for parental species
  admixed = admixed %>% filter(Species %in% c("EXS", "MUL"))
  
  no_admixture = STR_final %>% filter(!Ind_lab %in% admixed$Ind_lab)
  
  samples_noadmixture = no_admixture$Ind_lab
  
  write.table(samples_noadmixture, file = "samples_noadmixture.txt", row.names = FALSE,  col.names = FALSE, quote = FALSE)
  
  # Reshape the data to long format
  no_admixture$ID <- 1:nrow(no_admixture)
  
  
  df_long <- no_admixture %>%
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
  populations <- no_admixture$Pop_ID  
  
  # Find the indices where each population changes
  population_boundaries <- which(diff(as.numeric(as.factor(populations))) != 0) + 0.5 # + 0.5 to place the border between two pops
  # Add the last boundary for the first final population
  population_boundaries <- c(0.5, population_boundaries)
  population_boundaries <- c(population_boundaries, length(populations) + 0.5)
  # wrap in a dataframe
  population_df <- data.frame(
    Pop_ID = c(NA, no_admixture %>%
                 dplyr::distinct(Species, Pop_ID, .keep_all = TRUE) %>%
                 dplyr::pull(Pop_ID)),
    x = population_boundaries,
    xend = population_boundaries,
    y = 0,
    yend = 1
  )
  
  # compute mean positions of pops to add labels
  xmean <- (head(population_boundaries, -1) + tail(population_boundaries, -1)) / 2
  population_labels_df = data.frame(
    Pop_ID = c(no_admixture %>%
                 dplyr::distinct(Species, Pop_ID, .keep_all = TRUE) %>%
                 dplyr::pull(Pop_ID)),
    xmean = xmean
  )
  
  
  # --- Base ggplot ---
  barplot_K <- ggplot(df_long, aes(x = factor(ID), y = Proportion, fill = K)) +
    geom_bar(stat = "identity", width = 1) +
    scale_fill_manual(values = my_cols[[K]]) +
    ggnewscale::new_scale_fill() +
    geom_segment(data = population_df, 
                 aes(x = x, xend = xend, y = y, yend = yend), 
                 color = "black", linewidth = 0.1, inherit.aes = FALSE) + # to add borders around populations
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
      legend.position = "none",
      plot.margin = margin(0.2, 0.2, 0.2, 0.2)
    ) +
    geom_text(
      data = population_labels_df,
      aes(x = xmean, y = -0.02, label = Pop_ID),
      inherit.aes = FALSE,
      angle = 90,
      size = 2,
      hjust = 1
    )
  
  
  
  pdf(file = paste0("./Plots/Individuals/STRUCTURE_K", K, "_barplot_noadmixture.pdf"), width = 6000/100, height = 600/100)  # convert pixels to inches using res = 300
  print(barplot_K)
  dev.off()
  
  png(file = paste0("./Plots/Individuals/STRUCTURE_K", K, "_barplot_noadmixture.png"), width = 6000, height = 600, res = 300)
  print(barplot_K)
  dev.off()
  
  


