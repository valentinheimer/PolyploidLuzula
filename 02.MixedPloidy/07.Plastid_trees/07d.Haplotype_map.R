### Haplotype Maps
### VH 20250212


### 0. setup ----
## packages
library(rio)  # import/output
library(tidyverse)
library(terra)
library(sf)
library(rnaturalearth)
library(tidyterra)
library(ggspatial)
library(raster)
library(ggrepel)
library(RColorBrewer)
library(MetBrewer)
library(cowplot)
#library(reticulate)

# set working directory
setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Genomics/Plastid/CORE/Concatenated/reduced_to_samples_present_in_both_regions/gapcoding/TCS/CORE")


### 1. data  ----
metadat = read.csv("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Manuscripts/01_Polyploids/Supplementary/Data_cleanup/Supplementary_Table1_Inds_clean.csv", sep = ";") # metadata
haps = read.csv("CORE_Haplotypes_new.csv", sep =",") # haplotypes
# combine metadata and haplotypes
data = left_join(haps, metadat, by = c("Sample" = "Ind_lab_old"))

# check if same populations have more than 1 sample, and if so, if they also have multiple haplotypes
data$Pop_ID = as.factor(data$Pop_ID)
data$Haplotype = as.factor(data$Haplotype)
data$Species = as.factor(data$Species)
(haps_counts = data %>%
  group_by(Pop_ID) %>%
  summarize(count = n(), unique_haplotypes = n_distinct(Haplotype)) %>%
  filter(unique_haplotypes > 1))
  #filter(count > 1) 

# a few populations have 2 or three haplotypes
data$Pop_ID = as.character(data$Pop_ID)
data[data$Sample == "Ldif_10931_01", "Pop_ID"] = "10931a"
data[data$Sample == "Lalp_21421_01", "Pop_ID"] = "21421a"
data[data$Sample == "Lalp_21491_06", "Pop_ID"] = "21491a"
data[data$Sample == "Lalp_21581_01", "Pop_ID"] = "21581a"
data[data$Sample == "Lalp_21701_01", "Pop_ID"] = "21701a"
data[data$Sample == "Lalp_21811_02", "Pop_ID"] = "21811a"
data[data$Sample == "Lalp_21811_06", "Pop_ID"] = "21811b" # 3 haplotypes
data[data$Sample == "Lalp_20221_06", "Pop_ID"] = "20221a"
data[data$Sample == "Lalp_20281_05", "Pop_ID"] = "20281a"
data[data$Sample == "Lalp_20281_03", "Pop_ID"] = "20281b" # 3 haplotypes
data[data$Sample == "Ltau_32921_01", "Pop_ID"] = "32921a"
data[data$Sample == "Lexs_20372_07", "Pop_ID"] = "20372a"
data[data$Sample == "Lexs_20552_01", "Pop_ID"] = "20552a"
data[data$Sample == "Lalp_21012_04", "Pop_ID"] = "21012a"
data[data$Sample == "Lalp_21021_04", "Pop_ID"] = "21021a"
data[data$Sample == "Lalp_21071_05", "Pop_ID"] = "21071a"
data[data$Sample == "Lsud_21151_01", "Pop_ID"] = "21151a"
data[data$Sample == "Lalp_21212_03", "Pop_ID"] = "21212a"
data[data$Sample == "Lalp_21301_04", "Pop_ID"] = "21301a"
data[data$Sample == "Lmul_21342_02", "Pop_ID"] = "21342a"
data[data$Sample == "Lmul_21351_02", "Pop_ID"] = "21351a"

data$Pop_ID = as.factor(data$Pop_ID)
#data$Haplotype = as.factor(sample(1:10, size = nrow(data), replace = TRUE))  # placeholder for now (random haplotypes)


# compute mean lon and lat per population
data_clean = data %>% group_by(Pop_ID) %>% summarise(lon_mean = mean(Longitude), lat_mean = mean(Latitude), Species = first(Species_abbreviation), Haplotype = first(Haplotype))

#### 2. map ####
## load precropped dems ##
dem = terra::rast("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Manuscripts/01_Polyploids/Figures/Figure1/dem_cropped.tif")
dem_ext = terra::rast("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Manuscripts/01_Polyploids/Figures/Figure1/dem_cropped_ext.tif")
dem_b = terra::rast("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Manuscripts/01_Polyploids/Figures/Figure1/dem_cropped_ext_balkan.tif")
dem_europe = terra::rast("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Manuscripts/01_Polyploids/Figures/Figure1/dem_cropped_ext_europe.tif")
dem_small = terra::rast("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Manuscripts/01_Polyploids/Figures/Figure1/dem_small.tif")

crs(dem) <- "epsg:4326"  # set crs
crs(dem_small) <- "epsg:4326"
crs(dem_b) <- "epsg:4326"
## dem
#dem_raw = terra::rast("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Fieldwork/Maps/gtopo_1km/hdr.tif") #load uncropped dem
#crs(dem_raw) <- "epsg:4326"  # set crs
#extend = ext(8.5, 18, 45, 50.5)
#dem = crop(dem_raw, extend)
#plot(dem)

#writeRaster(dem, filename = "dem_cropped.tif")

#extended dem to fit the legend
extend_ext= ext(8, 18.5, 44.2, 50.5)
#dem_ext = crop(dem_raw, extend_ext)
#writeRaster(dem_ext, filename = "dem_cropped_ext.tif", overwrite=TRUE)

## borders - not perfect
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
#plot(my_borders_crop)
#save shapefile
#writeVector(vect(my_borders_crop), "borders.shp", overwrite = T)

#my_borders_crop <- terra::vect("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Fieldwork/Maps/borders.shp")  # load cropped borders

## lakes
#options("download.file.method" = "libcurl")
l1 <- ne_download(scale = 10, type = "lakes", category = "physical", returnclass = 'sf') #|> sf::st_crop(my_bbox) 
l2 <- ne_download(scale = 10, type = "lakes_europe", category = "physical", returnclass = 'sf')# |> sf::st_crop(my_bbox) 

## ocean
m1 <- ne_download(scale = 10, type = "ocean", category = "physical", returnclass = 'sf')

####### Prepare smaller DEM for supplement (only Alps) #######
extend_small = ext(8.5, 18.5, 44.2, 49)
#dem_small = crop(dem, extend_small)
#writeRaster(dem_small, filename = "dem_small.tif", overwrite=TRUE)


####### Create inset for L. taurica on the Balkans ########
# Balkan dem for taurica
extend_b = ext(17, 24.5, 40, 44.5)
#dem_b = crop(dem_raw, extend_b)
crs(dem_b) <- "epsg:4326"
#plot(dem_b)
#writeRaster(dem_b, filename = "dem_cropped_ext_balkan.tif", overwrite=TRUE)

## borders - not perfect
my_bbox_b <- sf::st_bbox(c(xmin = 17, xmax = 25, ymax = 40.3, ymin = 44),
                         crs = sf::st_crs(4326))
# # borders from naturalearth data
sf_use_s2(FALSE)
my_borders_crop_b <- rnaturalearth::ne_countries(scale = 10, returnclass = 'sf')|>
  filter(name %in% c("Greece", "Croatia", "Serbia","North Macedonia",
                     "Kosovo", "Montenegro", "Albania",
                     "Bosnia and Herz.","Italy",
                     "Slovenia", "Bulgaria", "Romania"))|>
  sf::st_crop(my_bbox_b)
#plot(my_borders_crop_b)
#save shapefile
#writeVector(vect(my_borders_crop_b), "borders_balkan.shp", overwrite = T)

#my_borders_crop_b <- terra::vect("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Fieldwork/Maps/borders_balkan.shp")  # load cropped borders

## lakes
#options("download.file.method" = "libcurl")
l1_b <- ne_download(scale = 10, type = "lakes", category = "physical", returnclass = 'sf') #|> sf::st_crop(my_bbox_b) 
l2_b <- ne_download(scale = 10, type = "lakes_europe", category = "physical", returnclass = 'sf')# |> sf::st_crop(my_bbox_b) 




#### split data into subsets for different symbols (with and without fill)
data_no_fill = data_clean
data_fill = data_clean



my_cols = c("#d75452ff", "#e31a1cff", "#ff6960ff", "#ff9e98ff", "#ffe1dfff", "#ae143aff", "#b51963ff", "#93090aff", "#FF2400", "#E34234", "#E3735E", "#770737", "#fee2b6ff", "#f57600ff", "#ffa221ff", "#ffd399ff", "#ff9736ff", "#fed188ff", "#f4e5cfff","#c6661cff" , "#e1b22cff", "#f7e189ff", "#ffcf0eff", "#fff603ff", "#fffca6ff", "#FBCEB1" , "#EEDC82", "#c2b280ff" ,"#9a5e30ff",  "#6c4222ff", "#57dadaff", "#00b4c5ff", "#abd9e9ff", "#b6b6b6ff", "#959595ff", "#2561b5ff", "#628bffff", "#0003beff", "#af13ccff",  "#f194b8ff" , "#ec6eebff" , "#EC5800", "#A0522D", "#DAA06D", "#4CBB17", "#60b960ff", "#AFE1AF", "#e3ffccff", "#93C572", "#7cef0dff", "#808000", "#b4c424ff" , "#C4B454", "#6b8e23ff",  "#8A9A5B", "#088F8F","#3c8e5cff" , "#355E3B", "#005c00ff", "#2E8B57", "#00A36C", "#40b59cff", "#9FE2BF",    "#85f9d2ff", "#25daa6ff" , "#DFFF00" , "#AAFF00" )
names(my_cols) = levels(data_clean$Haplotype)            

# produce a map for each species
spec = c("CAM", "ALP", "MUL", "DIF", "DIV", "EXS", "PAL", "MUL_6x", "SUD", "TAU")
for (i in spec){
  SPEC_DAT = data_clean %>%  filter(., Species == i)

## plot all samples

(Haps_plot <- ggplot() +
    tidyterra::geom_spatraster(data = dem, inherit.aes = F, maxcell = 5000) +  
    scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = T), 
                         na.value = "white", guide = "none") +
    tidyterra::geom_spatvector(data = my_borders_crop, color = "black", fill = NA, linewidth = .05) +
    ggnewscale::new_scale_fill() +
    tidyterra::geom_spatvector(data = l1, fill = "white", color = "black", linewidth = .1) +
    ggnewscale::new_scale_fill() +
    tidyterra::geom_spatvector(data = l2, fill = "white", color = "black", linewidth = .1) +
    ggnewscale::new_scale_fill() +
    tidyterra::geom_spatvector(data = m1, color = "white", fill = "white", linewidth = .2) +
    ggnewscale::new_scale_fill() +
    
    # Plot all species
    geom_point(data = SPEC_DAT, aes(
      lon_mean, lat_mean, 
      #      color = Haplotype, 
      fill = Haplotype,
      shape = Species), 
      size = 3) +
    scale_fill_manual(values = my_cols) +
    scale_color_manual(values = my_cols) +
    scale_shape_manual(values = c("CAM" = 8, "DIF" = 22, "EXS" = 23, 
                                  "TAU" = 24, "PAL" = 25, "SUD" = 4, 
                                  "ALP" = 21, "MUL" = 25,  "MUL_6x" = 9, "DIV" = 13)) +
    
    
    # Add population IDs (optional)
    # geom_label_repel(data = data_clean, aes(lon_mean, lat_mean, label = Pop_ID),  
    #                  size = 1, fill = "white", color = "black", label.padding = 0.1, label.size = 0.25, 
    #                  max.overlaps = 200, min.segment.length = 0, segment.size = 0.1) +
    
    # Add the title inside the plot using geom_label
    labs(x = "Longitude", y = "Latitude") +
    # theme_bw() +  
    annotation_scale(location = "br", width_hint = 0.15, height = unit(0.2, "cm"), 
                     pad_x = unit(0.647, "cm"), pad_y = unit(0.7, "cm"), text_cex = 0.8) +
    annotation_north_arrow(location = "br", which_north = "true", 
                           pad_x = unit(1.9, "cm"), pad_y = unit(1.2, "cm"),
                           style = north_arrow_orienteering, height = unit(1, "cm"), width = unit(0.7, "cm")) +
    coord_sf(xlim = c(8, 18.5), ylim = c(44.2, 50.5), crs = 4326) +
    theme(strip.text = element_text(size = 12))
)


ggsave(plot = Haps_plot, filename = paste0("Haplotype_map_", i, ".pdf"),
       height =21, width = 29.7, units = "cm")  # save it (horizontal A4)

}


###########################################################################
#### Create a seperate map for each species for supplementary material ####
###########################################################################
species = c("ALP", "MUL","CAM","DIF","DIV","EXS","MUL_6x","PAL","SUD","TAU")
plot_list = list()
for (i in 1:length(species)){

  if(species[i] == "TAU"){
    ##### Different plot for L. taurica #####
    plot_list[[i]] <- ggplot() +
      tidyterra::geom_spatraster(data = dem_b, inherit.aes = F, maxcell = 500000) +  
      scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = T), 
                           na.value = "white", guide = "none") +
      tidyterra::geom_spatvector(data = my_borders_crop_b, color = "black", fill = NA, linewidth = .05) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = l1_b, fill = "white", color = "black", linewidth = .1) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = l2_b, fill = "white", color = "black", linewidth = .1) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = m1, color = "white", fill = "white", linewidth = .2) +
      ggnewscale::new_scale_fill() +
      # Plot adjusted points
      geom_point(data = data_clean %>% filter(., Species == species[i]), aes(x = lon_mean, y = lat_mean, fill = Haplotype), color = "black", 
                 size = 2, pch = 21) +
      scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == species[i]) %>% pull(Haplotype))]) +
      labs(x = "Longitude", y = "Latitude") +
      # Add popuLatitudeion IDs
      geom_label_repel(data = data_clean %>% filter(., Species == species[i]), aes(lon_mean, lat_mean, label = Pop_ID),  
                       size = 2, fill = "white", color = "black", label.padding = 0.1, label.size = 0.25, max.overlaps = 200, min.segment.length = 0) +
      # Add the title inside the plot using geom_label
      geom_label(
        data = data.frame(x = 17.5, y = 41.5, label = species[i]),
        aes(x = 17.5, y = 41.5, label = label), 
        hjust = 0, vjust = 1, size = 5, fontface = "bold",
        fill = "white", color = "black", label.size = 0.5
      ) +
      theme_bw() +  
      annotation_scale(location = "bl", width_hint = 0.15, height = unit(0.15, "cm"), pad_x = unit(0.5, "cm"), pad_y = unit(0.4, "cm"), text_cex = 0.7) +
      # annotation_north_arrow(location = "bl", which_north = "true", 
      #                        pad_x = unit(0.5, "cm"), pad_y = unit(1, "cm"),
      #                        style = north_arrow_orienteering, height = unit(0.5, "cm"), width = unit(0.3, "cm")) +
      coord_sf(xlim = c(17.5, 23.8), ylim = c(40.6, 43.8), crs = 4326) +
      theme(strip.text = element_text(size = 12))
    
  } else if(species[i] == "PAL" | species[i] == "DIV") {
    ##### Different plot for L. pallescens #####
    plot_list[[i]] <- ggplot() +
      tidyterra::geom_spatraster(data = dem, inherit.aes = F, maxcell = 500000) +  
      scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = T), 
                           na.value = "white", guide = "none") +
      tidyterra::geom_spatvector(data = my_borders_crop, color = "black", fill = NA, linewidth = .05) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = l1, fill = "white", color = "black", linewidth = .1) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = l2, fill = "white", color = "black", linewidth = .1) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = m1, color = "white", fill = "white", linewidth = .2) +
      ggnewscale::new_scale_fill() +
      # Plot populations 
      geom_point(data = data_clean %>% filter(., Species == species[i]), aes(x = lon_mean, y = lat_mean, fill = Haplotype), color = "black", 
                 size = 2, pch = 21) +
      scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == species[i]) %>% pull(Haplotype))]) +
      labs(x = "Longitude", y = "Latitude") +
      # Add popuLatitudeion IDs
      geom_label_repel(data = data_clean %>% filter(., Species == species[i]), aes(lon_mean, lat_mean, label = Pop_ID),  
                       size = 2, fill = "white", color = "black", label.padding = 0.1, label.size = 0.25, max.overlaps = 200, min.segment.length = 0) +
      # Add the title inside the plot using geom_label
      geom_label(
        data = data.frame(x = 9.3, y = 50, label = species[i]),
        aes(x = 9.3, y = 50, label = label), 
        hjust = 0, vjust = 1, size = 5, fontface = "bold",
        fill = "white", color = "black", label.size = 0.5
      ) +
      theme_bw() +  
      annotation_scale(location = "br", width_hint = 0.15, height = unit(0.15, "cm"), pad_x = unit(0.5, "cm"), pad_y = unit(0.4, "cm"), text_cex = 0.7) +
      # annotation_north_arrow(location = "br", which_north = "true", 
      #                        pad_x = unit(0.5, "cm"), pad_y = unit(1, "cm"),
      #                        style = north_arrow_orienteering, height = unit(0.5, "cm"), width = unit(0.3, "cm")) +
      coord_sf(xlim = c(9.1, 17.5), ylim = c(45.25, 50.1), crs = 4326) +
      theme(strip.text = element_text(size = 12))
  } else {
    ##### Standard map ######
    plot_list[[i]] <- ggplot() +
      tidyterra::geom_spatraster(data = dem_small, inherit.aes = F, maxcell = 500000) +  
      scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = T), 
                           na.value = "white", guide = "none") +
      tidyterra::geom_spatvector(data = my_borders_crop, color = "black", fill = NA, linewidth = .05) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = l1, fill = "white", color = "black", linewidth = .1) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = l2, fill = "white", color = "black", linewidth = .1) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = m1, color = "white", fill = "white", linewidth = .2) +
      ggnewscale::new_scale_fill() +
      # Plot populations 
      geom_point(data = data_clean %>% filter(., Species == species[i]), aes(x = lon_mean, y = lat_mean, fill = Haplotype), color = "black", 
                 size = 2, pch = 21) +
      scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == species[i]) %>% pull(Haplotype))]) +
      labs(x = "Longitude", y = "Latitude") +
      # Add popuLatitudeion IDs
      geom_label_repel(data = data_clean %>% filter(., Species == species[i]), aes(lon_mean, lat_mean, label = Pop_ID),  
                       size = 2, fill = "white", color = "black", label.padding = 0.1, label.size = 0.25, max.overlaps = 200, min.segment.length = 0) +
      # Add the title inside the plot using geom_label
      geom_label(
        data = data.frame(x = 9.1, y = 48.5, label = species[i]),
        aes(x = 9.1, y = 48.5, label = label), 
        hjust = 0, vjust = 1, size = 5, fontface = "bold",
        fill = "white", color = "black", label.size = 0.5
      ) +
      theme_bw() +  
      annotation_scale(location = "br", width_hint = 0.15, height = unit(0.15, "cm"), pad_x = unit(0.5, "cm"), pad_y = unit(0.4, "cm"), text_cex = 0.7) +
      # annotation_north_arrow(location = "br", which_north = "true", 
      #                        pad_x = unit(0.5, "cm"), pad_y = unit(1, "cm"),
      #                        style = north_arrow_orienteering, height = unit(0.5, "cm"), width = unit(0.3, "cm")) +
      coord_sf(xlim = c(9.1, 17.5), ylim = c(45.25, 48.5), crs = 4326) +
      theme(strip.text = element_text(size = 12))
    
  }
}

#### combine plots for all species ####
pdf("Haplotype_map_species_combined_all.pdf", width = 21 / 2.54, height = 29.7 / 2.54)  # A4 in inches
print(cowplot::plot_grid(plotlist = plot_list[1:3], ncol = 1, rel_heights = c(1,1,1)))
print(cowplot::plot_grid(plotlist = plot_list[c(4,6,7)], ncol = 1, rel_heights = c(1,1,1)))
print(cowplot::plot_grid(plotlist = plot_list[c(9,5,8)], ncol = 1, rel_heights = c(1,1,1)))
print(cowplot::plot_grid(plotlist = plot_list[c(10)], ncol = 1, rel_heights = c(1,1,1)))
#print(cowplot::plot_grid(plotlist = plot_list[c(9,5,8,10)], ncol = 2, nrow = 2, rel_widths = c(2,2,0.5,0.5)))
dev.off()



### produce the same plot without labels
species = c("ALP", "MUL","CAM","DIF","DIV","EXS","MUL_6x","PAL","SUD","TAU")
plot_list2 = list()
for (i in 1:length(species)){
  
  if(species[i] == "TAU"){
    ##### Different plot for L. taurica #####
    plot_list2[[i]] <- ggplot() +
      tidyterra::geom_spatraster(data = dem_b, inherit.aes = F, maxcell = 500000) +  
      scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = T), 
                           na.value = "white", guide = "none") +
      tidyterra::geom_spatvector(data = my_borders_crop_b, color = "black", fill = NA, linewidth = .05) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = l1_b, fill = "white", color = "black", linewidth = .1) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = l2_b, fill = "white", color = "black", linewidth = .1) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = m1, color = "white", fill = "white", linewidth = .2) +
      ggnewscale::new_scale_fill() +
      # Plot adjusted points
      geom_point(data = data_clean %>% filter(., Species == species[i]), aes(x = lon_mean, y = lat_mean, fill = Haplotype), color = "black", 
                 size = 2, pch = 21) +
      scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == species[i]) %>% pull(Haplotype))]) +
      labs(x = "Longitude", y = "Latitude") +
      # Add popuLatitudeion IDs
      # geom_label_repel(data = data_clean %>% filter(., Species == species[i]), aes(lon_mean, lat_mean, label = Pop_ID),  
      #                  size = 2, fill = "white", color = "black", label.padding = 0.1, label.size = 0.25, max.overlaps = 200, min.segment.length = 0) +
      # Add the title inside the plot using geom_label
      geom_label(
        data = data.frame(x = 17.5, y = 41.5, label = species[i]),
        aes(x = 17.5, y = 41.5, label = label), 
        hjust = 0, vjust = 1, size = 5, fontface = "bold",
        fill = "white", color = "black", label.size = 0.5
      ) +
      theme_bw() +  
      annotation_scale(location = "bl", width_hint = 0.15, height = unit(0.15, "cm"), pad_x = unit(0.5, "cm"), pad_y = unit(0.4, "cm"), text_cex = 0.7) +
      # annotation_north_arrow(location = "bl", which_north = "true", 
      #                        pad_x = unit(0.5, "cm"), pad_y = unit(1, "cm"),
      #                        style = north_arrow_orienteering, height = unit(0.5, "cm"), width = unit(0.3, "cm")) +
      coord_sf(xlim = c(17.5, 23.8), ylim = c(40.6, 43.8), crs = 4326) +
      theme(strip.text = element_text(size = 12))
    
  } else if(species[i] == "PAL" | species[i] == "DIV") {
    ##### Different plot for L. pallescens #####
    plot_list2[[i]] <- ggplot() +
      tidyterra::geom_spatraster(data = dem, inherit.aes = F, maxcell = 500000) +  
      scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = T), 
                           na.value = "white", guide = "none") +
      tidyterra::geom_spatvector(data = my_borders_crop, color = "black", fill = NA, linewidth = .05) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = l1, fill = "white", color = "black", linewidth = .1) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = l2, fill = "white", color = "black", linewidth = .1) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = m1, color = "white", fill = "white", linewidth = .2) +
      ggnewscale::new_scale_fill() +
      # Plot populations 
      geom_point(data = data_clean %>% filter(., Species == species[i]), aes(x = lon_mean, y = lat_mean, fill = Haplotype), color = "black", 
                 size = 2, pch = 21) +
      scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == species[i]) %>% pull(Haplotype))]) +
      labs(x = "Longitude", y = "Latitude") +
      # Add popuLatitudeion IDs
      # geom_label_repel(data = data_clean %>% filter(., Species == species[i]), aes(lon_mean, lat_mean, label = Pop_ID),  
      #                  size = 2, fill = "white", color = "black", label.padding = 0.1, label.size = 0.25, max.overlaps = 200, min.segment.length = 0) +
      # Add the title inside the plot using geom_label
      geom_label(
        data = data.frame(x = 9.3, y = 50, label = species[i]),
        aes(x = 9.3, y = 50, label = label), 
        hjust = 0, vjust = 1, size = 5, fontface = "bold",
        fill = "white", color = "black", label.size = 0.5
      ) +
      theme_bw() +  
      annotation_scale(location = "br", width_hint = 0.15, height = unit(0.15, "cm"), pad_x = unit(0.5, "cm"), pad_y = unit(0.4, "cm"), text_cex = 0.7) +
      # annotation_north_arrow(location = "br", which_north = "true", 
      #                        pad_x = unit(0.5, "cm"), pad_y = unit(1, "cm"),
      #                        style = north_arrow_orienteering, height = unit(0.5, "cm"), width = unit(0.3, "cm")) +
      coord_sf(xlim = c(9.1, 17.5), ylim = c(45.25, 50.1), crs = 4326) +
      theme(strip.text = element_text(size = 12))
  } else {
    ##### Standard map ######
    plot_list2[[i]] <- ggplot() +
      tidyterra::geom_spatraster(data = dem_small, inherit.aes = F, maxcell = 500000) +  
      scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = T), 
                           na.value = "white", guide = "none") +
      tidyterra::geom_spatvector(data = my_borders_crop, color = "black", fill = NA, linewidth = .05) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = l1, fill = "white", color = "black", linewidth = .1) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = l2, fill = "white", color = "black", linewidth = .1) +
      ggnewscale::new_scale_fill() +
      tidyterra::geom_spatvector(data = m1, color = "white", fill = "white", linewidth = .2) +
      ggnewscale::new_scale_fill() +
      # Plot populations 
      geom_point(data = data_clean %>% filter(., Species == species[i]), aes(x = lon_mean, y = lat_mean, fill = Haplotype), color = "black", 
                 size = 2, pch = 21) +
      scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == species[i]) %>% pull(Haplotype))]) +
      labs(x = "Longitude", y = "Latitude") +
      # Add popuLatitudeion IDs
      # geom_label_repel(data = data_clean %>% filter(., Species == species[i]), aes(lon_mean, lat_mean, label = Pop_ID),  
      #                  size = 2, fill = "white", color = "black", label.padding = 0.1, label.size = 0.25, max.overlaps = 200, min.segment.length = 0) +
      # Add the title inside the plot using geom_label
      geom_label(
        data = data.frame(x = 9.1, y = 48.5, label = species[i]),
        aes(x = 9.1, y = 48.5, label = label), 
        hjust = 0, vjust = 1, size = 5, fontface = "bold",
        fill = "white", color = "black", label.size = 0.5
      ) +
      theme_bw() +  
      annotation_scale(location = "br", width_hint = 0.15, height = unit(0.15, "cm"), pad_x = unit(0.5, "cm"), pad_y = unit(0.4, "cm"), text_cex = 0.7) +
      # annotation_north_arrow(location = "br", which_north = "true", 
      #                        pad_x = unit(0.5, "cm"), pad_y = unit(1, "cm"),
      #                        style = north_arrow_orienteering, height = unit(0.5, "cm"), width = unit(0.3, "cm")) +
      coord_sf(xlim = c(9.1, 17.5), ylim = c(45.25, 48.5), crs = 4326) +
      theme(strip.text = element_text(size = 12))
    
  }
}

#### combine plots for all species ####
pdf("Haplotype_map_species_combined_all_no_labs.pdf", width = 21 / 2.54, height = 29.7 / 2.54)  # A4 in inches
print(cowplot::plot_grid(plotlist = plot_list2[1:3], ncol = 1, rel_heights = c(1,1,1)))
print(cowplot::plot_grid(plotlist = plot_list2[c(4,6,7)], ncol = 1, rel_heights = c(1,1,1)))
print(cowplot::plot_grid(plotlist = plot_list2[c(9,5,8)], ncol = 1, rel_heights = c(1,1,1)))
print(cowplot::plot_grid(plotlist = plot_list2[c(10)], ncol = 1, rel_heights = c(1,1,1)))
#print(cowplot::plot_grid(plotlist = plot_list[c(9,5,8,10)], ncol = 2, nrow = 2, rel_widths = c(2,2,0.5,0.5)))
dev.off()



######################################################
### Define custom shapes ####
#### Cross ####
StatCross <- ggproto("StatCross", Stat,
                     compute_group = function(data, scales, width = .1, params) {
                       x <- data$x
                       y <- data$y
                       # Scaling for x if used on maps with crs (adjust accordingly)
                       x_scale <- 1.4
                       
                       # Apply x_scale to widen the cross horizontally
                       new_x <- c(rep(x + x_scale * width, 2),
                                  rep(x + 4 * x_scale * width, 2),
                                  rep(x + x_scale * width, 2),
                                  rep(x - x_scale * width, 2),
                                  rep(x - 4 * x_scale * width, 2),
                                  rep(x - x_scale * width, 2))
                       new_y <- c(y + 4 * width,
                                  rep(y + width, 2),
                                  rep(y - width, 2),
                                  rep(y - 4 * width, 2),
                                  rep(y - width, 2),
                                  rep(y + width, 2),
                                  y + 4 * width)
                       
                       cross_data <- data.frame(x = new_x, y = new_y, group = data$group[1])
                       return(cross_data)
                     },
                     
                     required_aes = c("x", "y")
)

stat_cross <- function(mapping = NULL, data = NULL, geom = "polygon",
                       position = "identity", na.rm = FALSE, show.legend = NA, 
                       inherit.aes = TRUE, width = 0.1, ...) {
  layer(
    stat = StatCross, data = data, mapping = mapping, geom = geom, 
    position = position, show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(na.rm = na.rm, width = width, ...)
  )
}

iris %>% 
  mutate(index = row_number()) %>%
  ggplot(aes(Sepal.Length, Sepal.Width, group = index)) +
  stat_cross(width = .01,  x_scale = 1, fill = "yellow", color = "black")



#### Rotated Cross ####
StatRotatedCross <- ggproto("StatRotatedCross", Stat,
                            compute_group = function(data, scales, width = .1, params) {
                              x <- data$x
                              y <- data$y
                              
                              # Scaling for x if used on maps with crs (adjust accordingly)
                              x_scale <- 1.4 
                              
                              # Define cross relative coordinates
                              rel_x <- c(0,  1,  1,  4,  4,  1,  1,  0, -1, -1, -4, -4, -1, -1,  0) * width
                              rel_y <- c(4,  4,  1,  1, -1, -1, -4, -4, -4, -1, -1,  1,  1,  4,  4) * width
                              
                              # Rotate by 45 degrees using rotation matrix
                              theta <- pi / 4  # 45 degrees in radians
                              new_x <- x + rel_x * cos(theta) * x_scale - rel_y * sin(theta) * x_scale
                              new_y <- y + rel_x * sin(theta) + rel_y * cos(theta)
                              
                              data.frame(x = new_x, y = new_y)
                            },
                            required_aes = c("x", "y")
)

stat_rotated_cross <- function(mapping = NULL, data = NULL, geom = "polygon",
                               position = "identity", na.rm = FALSE, show.legend = NA, 
                               inherit.aes = TRUE, width = 0.1, ...) {
  layer(
    stat = StatRotatedCross, data = data, mapping = mapping, geom = geom, 
    position = position, show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(na.rm = na.rm, width = width, ...)
  )
}
iris %>% 
  mutate(index = row_number()) %>%
  ggplot(aes(Sepal.Length, Sepal.Width, group = index)) +
  stat_rotated_cross(width = .01,  fill = "yellow", color = "black")


#### Star ####
StatStar <- ggproto("StatStar", Stat,
                    compute_group = function(data, scales, width = .1, params) {
                      x <- data$x
                      y <- data$y
                      
                      # Scaling for x if used on maps with crs (adjust accordingly)
                      x_scale <- 1.4 
                      
                      # Define star angles (start at 90 degrees = π/2 rad)
                      angles <- seq(pi / 2, 2 * pi + pi / 2, length.out = 11)[-11]  # 10 points
                      
                      # Define radii (alternating between outer and inner points)
                      radius_outer <- 3 * width
                      radius_inner <- 1.2 * width
                      radii <- rep(c(radius_outer, radius_inner), length.out = 10)
                      
                      # Convert to Cartesian coordinates
                      new_x <- x + radii * cos(angles) * x_scale
                      new_y <- y + radii * sin(angles)
                      
                      data.frame(x = new_x, y = new_y)
                    },
                    required_aes = c("x", "y")
)

stat_star <- function(mapping = NULL, data = NULL, geom = "polygon",
                      position = "identity", na.rm = FALSE, show.legend = NA, 
                      inherit.aes = TRUE, width = 0.1, ...) {
  layer(
    stat = StatStar, data = data, mapping = mapping, geom = geom, 
    position = position, show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(na.rm = na.rm, width = width, ...)
  )
}

iris %>% 
  mutate(index = row_number()) %>%
  ggplot(aes(Sepal.Length, Sepal.Width, group = index)) +
  stat_star(width = .01,  fill = "yellow", color = "black")


#### Pentagon ####
StatPentagon <- ggproto("StatPentagon", Stat,
                        compute_group = function(data, scales, width = .1, params) {
                          x <- data$x
                          y <- data$y
                          
                          # Scaling for x if used on maps with crs (adjust accordingly)
                          x_scale <- 1.4 
                          
                          # Define pentagon angles (start at 90 degrees = π/2 rad)
                          angles <- seq(pi / 2, 2 * pi + pi / 2, length.out = 6)[-6]  # 5 points
                          
                          # Define radius
                          radius <- 3 * width  # Adjust the size
                          
                          # Convert to Cartesian coordinates
                          new_x <- x + radius * cos(angles) * x_scale
                          new_y <- y + radius * sin(angles)
                          
                          data.frame(x = new_x, y = new_y)
                        },
                        required_aes = c("x", "y")
)

stat_pentagon <- function(mapping = NULL, data = NULL, geom = "polygon",
                          position = "identity", na.rm = FALSE, show.legend = NA, 
                          inherit.aes = TRUE, width = 0.1, ...) {
  layer(
    stat = StatPentagon, data = data, mapping = mapping, geom = geom, 
    position = position, show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(na.rm = na.rm, width = width, ...)
  )
}

iris %>% 
  mutate(index = row_number()) %>%
  ggplot(aes(Sepal.Length, Sepal.Width, group = index)) +
  stat_pentagon(width = .01,  fill = "yellow", color = "black")


#### Asterisk ####
StatAsterisk <- ggproto("StatAsterisk", Stat,
                        compute_group = function(data, scales, width = .1, params) {
                          x <- data$x
                          y <- data$y
                          
                          # Scaling for x if used on maps with crs (adjust accordingly)
                          x_scale <- 1.4 
                          
                          # Define angles for an 8-armed asterisk (every 45 degrees)
                          angles <- seq(0, 2 * pi, length.out = 9)[-9]  # 8 arms (spanning 45 degrees apart)
                          
                          # Define radii for alternating points (long & short arms)
                          radius_outer <- 3 * width  # Longer tips
                          radius_inner <- 1.2 * width  # Shorter inner tips
                          radii <- rep(c(radius_outer, radius_inner), length.out = 16)  # Alternating arms
                          
                          # Convert to Cartesian coordinates
                          new_x <- x + radii * cos(angles) * x_scale
                          new_y <- y + radii * sin(angles)
                          
                          # Close the shape by repeating the first point
                          new_x <- c(new_x, new_x[1])
                          new_y <- c(new_y, new_y[1])
                          
                          data.frame(x = new_x, y = new_y)
                        },
                        required_aes = c("x", "y")
)

stat_asterisk <- function(mapping = NULL, data = NULL, geom = "polygon",
                          position = "identity", na.rm = FALSE, show.legend = NA, 
                          inherit.aes = TRUE, width = 0.1, ...) {
  layer(
    stat = StatAsterisk, data = data, mapping = mapping, geom = geom, 
    position = position, show.legend = show.legend, inherit.aes = inherit.aes,
    params = list(na.rm = na.rm, width = width, ...)
  )
}
iris %>% 
  mutate(index = row_number()) %>%
  ggplot(aes(Sepal.Length, Sepal.Width, group = index)) +
  stat_asterisk(width = .01,  fill = "yellow", color = "black")




# Custom Geoms (e.g., cross, star, pentagon, etc.)
# Ensure each custom shape is defined properly and handled correctly in the plot.
geom_cross <- function(mapping = NULL, data = NULL, size = 3, color = "black", ...) {
  stat_cross(data = data, mapping = mapping, size = size, color = color, ...)
}

geom_rotatedcross <- function(mapping = NULL, data = NULL, size = 3, color = "black", ...) {
  stat_rotated_cross(data = data, mapping = mapping, size = size, color = color, ...)
}

geom_star <- function(mapping = NULL, data = NULL, size = 3, color = "black", ...) {
  stat_star(data = data, mapping = mapping, size = size, color = color, ...)
}

geom_pentagon <- function(mapping = NULL, data = NULL, size = 3, color = "black", ...) {
  stat_pentagon(data = data, mapping = mapping, size = size, color = color, ...)
}

geom_asterisk <- function(mapping = NULL, data = NULL, size = 3, color = "black", ...) {
  stat_asterisk(data = data, mapping = mapping, size = size, color = color, ...)
}
#######################################################

data_clean = data_clean %>% 
  mutate(index = row_number())

Haps_plot <- ggplot() +
  tidyterra::geom_spatraster(data = dem, inherit.aes = F, maxcell = 500000) +
  scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = T),
                       na.value = "white", guide = "none") +
  tidyterra::geom_spatvector(data = my_borders_crop, color = "black", fill = NA, linewidth = .05) +
  ggnewscale::new_scale_fill() +
  # NOTE: For obscure reasons, geom_asterisk requires all lake and sea layers to be placed after this geom
  geom_asterisk(data = data_clean %>% filter(Species == "PAL"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.015) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "PAL") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = l1, fill = "white", color = "black", linewidth = .1) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = l2, fill = "white", color = "black", linewidth = .1) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = m1, color = "white", fill = "white", linewidth = .2) +
  ggnewscale::new_scale_fill() +
  
  # Use custom shapes for each species
  geom_jitter(data = data_clean %>% filter(Species == "ALP"), aes(lon_mean, lat_mean, fill = Haplotype), size = 3, shape = 21, width = 0.2) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "ALP") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_jitter(data = data_clean %>% filter(Species == "MUL"), aes(lon_mean, lat_mean, fill = Haplotype), size = 3, shape = 25, width = 0.2) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "MUL") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_jitter(data = data_clean %>% filter(Species == "CAM"), aes(lon_mean, lat_mean, fill = Haplotype), size = 3, shape = 22, width = 0.2) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "CAM") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_jitter(data = data_clean %>% filter(Species == "EXS"), aes(lon_mean, lat_mean, fill = Haplotype), size = 3, shape = 23, width = 0.2) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "EXS") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_jitter(data = data_clean %>% filter(Species == "MUL_6x"), aes(lon_mean, lat_mean, fill = Haplotype), size = 3, shape = 24, width = 0.2) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "MUL_6x") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +

    # custom shapes
  geom_cross(data = data_clean %>% filter(Species == "SUD"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.01) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "SUD") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_star(data = data_clean  %>% filter(Species == "DIF"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.015) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "DIF") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_pentagon(data = data_clean %>% filter(Species == "TAU"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.03) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "TAU") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_rotatedcross(data = data_clean %>% filter(Species == "DIV"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.01) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "DIV") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +

  # Optional: Add population IDs (if you want to label the points)
  # geom_label_repel(data = data_clean, aes(lon_mean, lat_mean, label = Pop_ID),  
  #                  size = 1, fill = "white", color = "black", label.padding = 0.1, label.size = 0.25, 
  #                  max.overlaps = 200, min.segment.length = 0, segment.size = 0.1) +
  # 
  # Title and labels
  labs(x = "Longitude", y = "Latitude") +
  # Add scale, north arrow, and more (keep these as is)
  annotation_scale(location = "br", width_hint = 0.15, height = unit(0.2, "cm"), 
                   pad_x = unit(0.647, "cm"), pad_y = unit(0.7, "cm"), text_cex = 0.8) +
  annotation_north_arrow(location = "br", which_north = "true", 
                         pad_x = unit(1.9, "cm"), pad_y = unit(1.2, "cm"),
                         style = north_arrow_orienteering, height = unit(1, "cm"), width = unit(0.7, "cm")) +
  coord_sf(xlim = c(9, 17.5), ylim = c(45.3, 50.2), crs = 4326) +
  #coord_sf(xlim = c(9, 23.5), ylim = c(39, 50), crs = NULL) +
  theme(strip.text = element_text(size = 12))



ggsave(file = "Hapsplot_combined_all_spec.pdf", Haps_plot, width = 12, height = 8)


# Plot taurica and others separately #
# most species
haps_plot_Alps <- ggplot() +
  tidyterra::geom_spatraster(data = dem_ext, inherit.aes = F, maxcell = 500000) +
  scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = T), 
                       na.value = "white", guide = "none") +
  tidyterra::geom_spatvector(data = my_borders_crop, color = "black", fill = NA, linewidth = .05) +
  ggnewscale::new_scale_fill() +
  # NOTE: For obscure reasons, geom_asterisk requires all lake and sea layers to be placed after this geom
  geom_asterisk(data = data_clean %>% filter(Species == "PAL"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.015) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "PAL") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = l1, fill = "white", color = "black", linewidth = .1) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = l2, fill = "white", color = "black", linewidth = .1) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = m1, color = "white", fill = "white", linewidth = .2) +
  ggnewscale::new_scale_fill() +
  # Use custom shapes for each species
  geom_jitter(data = data_clean %>% filter(Species == "ALP"), aes(lon_mean, lat_mean, fill = Haplotype), size = 1.5, shape = 21, width = 0.2) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "ALP") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_jitter(data = data_clean %>% filter(Species == "MUL"), aes(lon_mean, lat_mean, fill = Haplotype), size = 1.5, shape = 25, width = 0.2) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "MUL") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_jitter(data = data_clean %>% filter(Species == "CAM"), aes(lon_mean, lat_mean, fill = Haplotype), size = 1.5, shape = 22, width = 0.2) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "CAM") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_jitter(data = data_clean %>% filter(Species == "EXS"), aes(lon_mean, lat_mean, fill = Haplotype), size = 1.5, shape = 23, width = 0.2) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "EXS") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_jitter(data = data_clean %>% filter(Species == "MUL_6x"), aes(lon_mean, lat_mean, fill = Haplotype), size = 1.5, shape = 24, width = 0.2) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "MUL_6x") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  
  # custom shapes
  geom_cross(data = data_clean %>% filter(Species == "SUD"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.01) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "SUD") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_star(data = data_clean  %>% filter(Species == "DIF"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.015) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "DIF") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_pentagon(data = data_clean %>% filter(Species == "TAU"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.03) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "TAU") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_rotatedcross(data = data_clean %>% filter(Species == "DIV"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.01) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "DIV") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  
  labs(x = "Longitude", y = "Latitude") +
  theme_bw() +
  theme(legend.position = "rigth", plot.background = element_blank()) +
  annotation_scale(location = "br", width_hint = 0.15, height = unit(0.15, "cm"), 
                   pad_x = unit(1.02, "cm"), pad_y = unit(2.4, "cm"), text_cex = 0.8) +
  annotation_north_arrow(location = "br", which_north = "true", 
                         pad_x = unit(1.85, "cm"), pad_y = unit(2.9, "cm"),
                         style = north_arrow_orienteering, height = unit(0.8, "cm"), 
                         width = unit(0.5, "cm")) +
  coord_sf(xlim = c(8.5, 18), ylim = c(44.7, 50.1), crs = 4326) +
  theme(strip.text = element_text(size = 12))


# taurica
haps_plot_b <- ggplot() +
  tidyterra::geom_spatraster(data = dem_b, inherit.aes = F, maxcell = 500000) +  
  scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = T), 
                       na.value = "white", guide = "none") +
  tidyterra::geom_spatvector(data = my_borders_crop_b, color = "black", fill = NA, linewidth = .05) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = l1_b, fill = "white", color = "black", linewidth = .1) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = l2_b, fill = "white", color = "black", linewidth = .1) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = m1, color = "white", fill = "white", linewidth = .2) +
  ggnewscale::new_scale_fill() +
  # Plot taurica
  geom_pentagon(data = data_clean %>% filter(Species == "TAU"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.03) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "TAU") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  labs(x = "Longitude", y = "Latitude") +
  theme_bw() +  
  theme(legend.position = "none") + # important to remove white border around plot with theme_bw!) 
  # annotation_north_arrow(location = "br", which_north = "true", 
  #                         pad_x = unit(0.5, "in"), pad_y = unit(0.5, "in"),
  #                         style = north_arrow_orienteering, height = unit(1, "in"), width = unit(0.75, "in")) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    plot.background = element_blank() # important to remove white border around plot with theme_bw!
  ) +
  #annotate("rect", xmin = 17.5, xmax = 23, ymin = 41, ymax = 43.8, alpha = 0.2, color = "black", fill = NA) +
  coord_sf(xlim = c(17.5, 23.8), ylim = c(40.6, 43.8), crs = 4326) +
  theme(strip.text = element_text(size = 12))




### fuction to get legend (cowplot::get_legend not working with Latitudeest ggplot2)
get_legend2 <- function(plot, legend = NULL) {
  if (is.ggplot(plot)) {
    gt <- ggplotGrob(plot)
  } else {
    if (is.grob(plot)) {
      gt <- plot
    } else {
      stop("Plot object is neither a ggplot nor a grob.")
    }
  }
  pattern <- "guide-box"
  if (!is.null(legend)) {
    pattern <- paste0(pattern, "-", legend)
  }
  indices <- grep(pattern, gt$layout$name)
  not_empty <- !vapply(
    gt$grobs[indices], 
    inherits, what = "zeroGrob", 
    FUN.VALUE = logical(1)
  )
  indices <- indices[not_empty]
  if (length(indices) > 0) {
    return(gt$grobs[[indices[1]]])
  }
  return(NULL)
}


# Reorder Haplotype factor to force left-to-right ordering
data_clean$Haplotype <- factor(data_clean$Haplotype, levels = sort(unique(data_clean$Haplotype)))

# custom legend
custom_legend <- ggplot(data_clean, aes(x = lon_mean, y = lat_mean, fill = factor(Haplotype))) +
  geom_point(pch = 21, size = 1.5) +
  scale_fill_manual(
    name = "Haplotype",
    values = my_cols,
    labels = names(my_cols)
  ) +
  guides(fill = guide_legend(nrow = 11, byrow = TRUE))  +
  theme(
    legend.position = "left",
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 6),         
    legend.key.size = unit(4, "mm"),
    legend.key.spacing = unit(2, "mm"),
    legend.key = element_rect(fill = "white", color = NA),
    legend.background = element_rect(
      color = "black", fill = "white", linewidth = 0.2),
    legend.spacing.x = unit(1, "mm"),
    legend.spacing.y = unit(1, "mm")  
  ) 

# get legend
legend = get_legend2(custom_legend)
cowplot::ggdraw(legend)


haps_plot_combined <- ggdraw() +
  # Main background plot
  draw_plot(haps_plot_Alps, 0, 0, 1, 1, hjust = 0., vjust = 0.) + 
  # Balkan
  draw_plot(haps_plot_b, x = -0.011, y = 0.677, height = 0.294) +
  # legend
  draw_plot(legend, x = 1.2, y = -0.2, width = 0.015)


ggsave(file = "Hapsplot_combined_all_spec_Balkan.pdf", haps_plot_combined,  height =14.8, width = 24, units = "cm")



#### Create different plot per ploidy ####
#### Diploids ####

# Plot taurica and others separately #
# most species
haps_plot_Alps_2x <- ggplot() +
  tidyterra::geom_spatraster(data = dem_ext, inherit.aes = F, maxcell = 500000) +
  scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = T), 
                       na.value = "white", guide = "none") +
  tidyterra::geom_spatvector(data = my_borders_crop, color = "black", fill = NA, linewidth = .05) +
  ggnewscale::new_scale_fill() +
  # NOTE: For obscure reasons, geom_asterisk requires all lake and sea layers to be placed after this geom
  geom_asterisk(data = data_clean %>% filter(Species == "PAL"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.025) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "PAL") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = l1, fill = "white", color = "black", linewidth = .1) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = l2, fill = "white", color = "black", linewidth = .1) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = m1, color = "white", fill = "white", linewidth = .2) +
  ggnewscale::new_scale_fill() +
  # Use custom shapes for each species
  geom_jitter(data = data_clean %>% filter(Species == "CAM"), aes(lon_mean, lat_mean, fill = Haplotype), size = 2, shape = 22, width = 0.2, stroke = 0.4) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "CAM") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_jitter(data = data_clean %>% filter(Species == "EXS"), aes(lon_mean, lat_mean, fill = Haplotype), size = 2, shape = 23, width = 0.2, stroke = 0.4) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "EXS") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  # custom shapes
  geom_cross(data = data_clean %>% filter(Species == "SUD"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.015) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "SUD") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_star(data = data_clean  %>% filter(Species == "DIF"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.03) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "DIF") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  labs(y = "Latitude") +
  geom_label(
    data = data.frame(x = 12.8, y = 50.2, label = "2x"),
    aes(x = 12.8, y = 50.2, label = label), 
    hjust = 0, vjust = 1, size = 5, fontface = "bold",
    fill = "white", color = "black", label.size = 0.5
  ) +
  theme_bw() +
  theme(legend.position = "rigth", plot.background = element_blank(), axis.text.x = element_blank(), axis.title.x = element_blank(), axis.ticks.x = element_blank()) +
  annotation_scale(location = "br", width_hint = 0.15, height = unit(0.15, "cm"), 
                   pad_x = unit(0.5, "cm"), pad_y = unit(0.5, "cm"), text_cex = 0.8) +
  annotation_north_arrow(location = "br", which_north = "true", 
                         pad_x = unit(1, "cm"), pad_y = unit(1, "cm"),
                         style = north_arrow_orienteering, height = unit(0.8, "cm"), 
                         width = unit(0.5, "cm")) +
  coord_sf(xlim = c(8.5, 18), ylim = c(45.3, 50.1), crs = 4326) +
  theme(strip.text = element_text(size = 12))


# taurica
haps_plot_b <- ggplot() +
  tidyterra::geom_spatraster(data = dem_b, inherit.aes = F, maxcell = 500000) +  
  scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = T), 
                       na.value = "white", guide = "none") +
  tidyterra::geom_spatvector(data = my_borders_crop_b, color = "black", fill = NA, linewidth = .05) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = l1_b, fill = "white", color = "black", linewidth = .1) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = l2_b, fill = "white", color = "black", linewidth = .1) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = m1, color = "white", fill = "white", linewidth = .2) +
  ggnewscale::new_scale_fill() +
  # Plot taurica
  geom_pentagon(data = data_clean %>% filter(Species == "TAU"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.04) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "TAU") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  labs(x = "Longitude", y = "Latitude") +
  theme_bw() +  
  theme(legend.position = "none") + # important to remove white border around plot with theme_bw!) 
  # annotation_north_arrow(location = "br", which_north = "true", 
  #                         pad_x = unit(0.5, "in"), pad_y = unit(0.5, "in"),
  #                         style = north_arrow_orienteering, height = unit(1, "in"), width = unit(0.75, "in")) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    plot.background = element_blank() # important to remove white border around plot with theme_bw!
  ) +
  #annotate("rect", xmin = 17.5, xmax = 23, ymin = 41, ymax = 43.8, alpha = 0.2, color = "black", fill = NA) +
  coord_sf(xlim = c(17.5, 23.8), ylim = c(40.6, 43.8), crs = 4326) +
  theme(strip.text = element_text(size = 12))




#### tetraploids ####
haps_plot_Alps_4x <- ggplot() +
  tidyterra::geom_spatraster(data = dem_ext, inherit.aes = F, maxcell = 500000) +
  scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = T), 
                       na.value = "white", guide = "none") +
  tidyterra::geom_spatvector(data = my_borders_crop, color = "black", fill = NA, linewidth = .05) +
  ggnewscale::new_scale_fill() +
  # NOTE: For obscure reasons, geom_asterisk requires all lake and sea layers to be placed after this geom
  tidyterra::geom_spatvector(data = l1, fill = "white", color = "black", linewidth = .1) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = l2, fill = "white", color = "black", linewidth = .1) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = m1, color = "white", fill = "white", linewidth = .2) +
  ggnewscale::new_scale_fill() +
  # Use custom shapes for each species
  geom_jitter(data = data_clean %>% filter(Species == "ALP"), aes(lon_mean, lat_mean, fill = Haplotype), size = 2, shape = 21, width = 0.2, stroke = 0.4) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "ALP") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_jitter(data = data_clean %>% filter(Species == "MUL"), aes(lon_mean, lat_mean, fill = Haplotype), size = 2, shape = 25, width = 0.2, stroke = 0.4) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "MUL") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  geom_rotatedcross(data = data_clean %>% filter(Species == "DIV"), aes(x = lon_mean, y = lat_mean, group = index, fill = Haplotype), size = 0.2, width = 0.02) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "DIV") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  
  labs(y = "Latitude") +
  geom_label(
    data = data.frame(x = 8.5, y = 48.8, label = "4x"),
    aes(x = 8.5, y = 48.8, label = label), 
    hjust = 0, vjust = 1, size = 5, fontface = "bold",
    fill = "white", color = "black", label.size = 0.5
  ) +
  theme_bw() +
  theme(legend.position = "rigth", plot.background = element_blank(), axis.text.x = element_blank(), axis.title.x = element_blank(), axis.ticks.x = element_blank()) +
  annotation_scale(location = "br", width_hint = 0.15, height = unit(0.15, "cm"), 
                   pad_x = unit(0.5, "cm"), pad_y = unit(0.3, "cm"), text_cex = 0.8) +

  coord_sf(xlim = c(8.5, 18), ylim = c(45.7, 48.9), crs = 4326) +
  theme(strip.text = element_text(size = 12))



#### hexaploids ####
haps_plot_Alps_6x <- ggplot() +
  tidyterra::geom_spatraster(data = dem_ext, inherit.aes = F, maxcell = 500000) +
  scale_fill_gradientn(colors = gray.colors(n = 200, start = 0, end = .9, rev = T), 
                       na.value = "white", guide = "none") +
  tidyterra::geom_spatvector(data = my_borders_crop, color = "black", fill = NA, linewidth = .05) +
  ggnewscale::new_scale_fill() +
  # NOTE: For obscure reasons, geom_asterisk requires all lake and sea layers to be placed after this geom
  tidyterra::geom_spatvector(data = l1, fill = "white", color = "black", linewidth = .1) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = l2, fill = "white", color = "black", linewidth = .1) +
  ggnewscale::new_scale_fill() +
  tidyterra::geom_spatvector(data = m1, color = "white", fill = "white", linewidth = .2) +
  ggnewscale::new_scale_fill() +
  # Use custom shapes for each species
  geom_jitter(data = data_clean %>% filter(Species == "MUL_6x"), aes(lon_mean, lat_mean, fill = Haplotype), size = 2, shape = 24, width = 0.2, stroke = 0.4) +
  scale_fill_manual(values = my_cols[names(my_cols) %in% unique(data_clean %>% filter(Species == "MUL_6x") %>% pull(Haplotype))]) +
  ggnewscale::new_scale_fill() +
  
  labs(x = "Longitude", y = "Latitude") +
  geom_label(
    data = data.frame(x = 8.5, y = 48.8, label = "6x"),
    aes(x = 8.5, y = 48.8, label = label), 
    hjust = 0, vjust = 1, size = 5, fontface = "bold",
    fill = "white", color = "black", label.size = 0.5
  ) +
  theme_bw() +
  theme(legend.position = "rigth", plot.background = element_blank()) +
  annotation_scale(location = "br", width_hint = 0.15, height = unit(0.15, "cm"), 
                   pad_x = unit(0.5, "cm"), pad_y = unit(0.3, "cm"), text_cex = 0.8) +
  coord_sf(xlim = c(8.5, 18), ylim = c(45.7, 48.9), crs = 4326) +
  theme(strip.text = element_text(size = 12))




### Combine all plots ####
# combine main plots
main_plots <- plot_grid(
  haps_plot_Alps_2x,  # First plot with inset
  haps_plot_Alps_4x, 
  haps_plot_Alps_6x, 
  ncol = 1, 
  align = "v", 
  axis = "l",   # Align left to ensure equal width
  rel_heights = c(1.48, 1, 1.13)  # Adjust heights proportionally
)
  # legend
  draw_plot(legend, x = 1.2, y = -0.2, width = 0.015)
# Overlay the inset for taurica on the final combined plot
final_plot <- ggdraw(main_plots) +
  draw_plot(haps_plot_b, 0.2, 0.66, 0.3, 0.3)  # Adjust position & size

# Combine the main plot with the legend on the right side
final_plot_with_legend <- plot_grid(
  final_plot, legend, 
  ncol = 2,  # Place plots side by side
  rel_widths = c(1, 0.3),  # Adjust width ratio (keep the plot area larger)
  align = "v",  # Align vertically
  axis = "l"    # Align axis labels
)


ggsave("Haplotype_map_per_ploidy_combined.pdf", final_plot_with_legend, width = 12, height = 9)


