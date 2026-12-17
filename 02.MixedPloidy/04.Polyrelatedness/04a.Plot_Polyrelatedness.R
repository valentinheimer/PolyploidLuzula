#### Script to visualize Polyrelatedness results (Valentin Heimer, 04.2025) ####

#install.packages("pheatmap")
# if (!requireNamespace("BiocManager", quietly=TRUE))
#   install.packages("BiocManager")
# BiocManager::install("ComplexHeatmap")
# library(devtools)
# install_github("jokergoo/ComplexHeatmap")


library(gplots)
library(pheatmap)
library(grid)
library(ComplexHeatmap)
library(circlize)  # for colorRamp2
library(dplyr)
library(tidyverse)
library(ggplot2)
library(ggpubr)
library(RColorBrewer)
library(gridExtra)
library(scales)
library(ggrepel)


setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Genomics/3RAD/Analysis/00_NEW/Core/All/Polyrelatedness/R50") 
  
# Labels for each polyploid dataset
my_labels = list(
  Lalp = c("CAM", "DIF", "DIV", "EXS", "MUL (4x)", "MUL (6x)", "PAL", "SUD", "TAU"),
  Ldiv = c("ALP", "CAM", "DIF", "EXS", "MUL (4x)", "MUL (6x)", "PAL", "SUD", "TAU"),
  Lmul = c("ALP", "CAM", "DIF", "DIV", "EXS", "MUL (6x)", "PAL", "SUD", "TAU"),
  Lmul_6x = c("ALP", "CAM", "DIF", "DIV", "EXS", "MUL (4x)", "PAL", "SUD", "TAU")
)

# colors
my_colors = list(
  ALP = "#D75452",
  CAM = "#60B960",
  DIF = "#c6661d",
  DIV = "#8073AC",
  EXS = "#fee4bb",
  MUL_4x = "#31588E", 
  MUL_6x = "#3C8E5C",
  PAL = "#559cbf",
  SUD = "#ABD9E9", 
  TAU = "#e1b22c"
)



#### 1. Produce heatmap of relatedness coefficients #### 
relatedness<- read.table("rel_ind_out_noheader.txt")#, header = TRUE)
relatedness<-as.matrix(relatedness)

pdf("heatmap_sp.pdf")
#needs to be sorted in a meaningful way!
# Create the color palette similar to pheatmap's default (blue-white-red)
pheatmap_colors <- colorRamp2(c(-0.5, -0.25, 0, 0.25, 0.5, 0.75), rev(brewer.pal(n = 6, name = "RdYlBu")))

# Custom color function to handle the case where values == 1
custom_col_fun <- function(x) {
  ifelse(x == 1, "#5B009F", pheatmap_colors(x))  # Dark purple for 1, color ramp otherwise
}
Heatmap(
  relatedness, 
  show_column_dend = FALSE, 
  show_row_dend = FALSE,
  row_names_gp = gpar(fontsize = 2),     # Adjust font size for row labels
  column_names_gp = gpar(fontsize = 2),  # Adjust font size for column labels
  col = custom_col_fun
)
dev.off()


#### 2. Violin plots of relatedness coefficients ####
rel_all<- read.csv("rel_violin.csv",header = TRUE, sep = ";") # modified Polyrelatedness output with species and population IDs added

# add unified species assignments
spec_per_ind = read.csv("Dsuite_samples_speciesmap.txt", sep = "\t", header = FALSE) # get consensus species assignments (also for tetraploids)
matched_species <- spec_per_ind[,2][match(rel_all$X, spec_per_ind[,1])] # match indivduals with species
rel_all$spec = matched_species

rel_all$pop = as.factor(rel_all$pop )
rel_all$sp = as.factor(rel_all$spec)


# all species
spec=levels(as.factor(rel_all$sp))

#compute average relatedness for each species
for (i in spec) {
  print(i)
  # find species columns
  cols = spec_per_ind[spec_per_ind[,2] == i, 1]
  cols <- cols[!is.na(cols)] # remove NAs
  if (length(cols) > 1) {
    # If multiple columns are found, calculate row-wise means
    rel_all[[paste0(i, "_mean")]] <- rowMeans(rel_all[, cols], na.rm = TRUE)
  } else if (length(cols) == 1) {
    # If only one column is found, assign that column as the mean (since it's the only value)
    rel_all[[paste0(i, "_mean")]] <- rel_all[[cols]]
  } else {
    # If no columns are found, create an NA column
    rel_all[[paste0(i, "_mean")]] <- NA
  }
}


# Loop through each polyploid species and create a plot
spec=c("ALP", "DIV", "MUL_4x", "MUL_6x")
all_data <- list()
outlier_list <- list()
# define karyologically impossible progenitors
no_progenitors_ALP = c("SUD")
no_progenitors_DIV = c("ALP", "DIF", "EXS", "SUD")
no_progenitors_MUL_4x = c("ALP", "DIF", "EXS", "SUD")
no_progenitors_MUL_6x = c("ALP", "DIF", "EXS", "SUD")
no_progenitors = list(ALP = no_progenitors_ALP, DIV = no_progenitors_DIV, MUL_4x = no_progenitors_MUL_4x, MUL_6x = no_progenitors_MUL_6x)

# reshape data into long format for facetting
for (i in spec) {
  # Dynamically create the variable name
  var_name <- paste0("rel", i)
  
  # Dynamically assign the value to the variable
  assign(var_name, rel_all[!(rel_all$sp %in% paste0(i)), ])
  
  # Retrieve the variable created by assign() using get()
  df <- get(var_name)
  
  # Identify outliers
  outlier_list[[i]] <- head(df[order(-df[[paste0(i, "_mean")]]), "X"], 20)
  
  # Add species and relatedness column for faceting
  df <- df %>%
    mutate(Species = i, Relatedness = .data[[paste0(i, "_mean")]])
  
  # Add a new column to indicate if the species is in no_progenitors
  df <- df %>%
    mutate(is_no_progenitor = ifelse(spec %in% no_progenitors[[i]], TRUE, FALSE))
  
    # compute mean and SD relatedness and save data
  df_ext = df %>% group_by(sp) %>% summarise(mean_rel = mean(Relatedness), sd_rel = sd(Relatedness))
  write.csv(df_ext, paste0(i, "_relatedness_mean_SD.csv"))
  
  all_data[[i]] <- df  # Store in list for later combination
}

# Combine all dataframes into one
all_data_combined <- do.call(rbind, all_data)

# Modify the dataset to correctly flag "no_progenitors" within each species facet
all_data_combined <- all_data_combined %>%
  group_by(Species) %>%
  mutate(is_no_progenitor = sp %in% no_progenitors[[unique(Species)[1]]]) %>%
  ungroup()

# Plot potentila progenitors first
all_data_combined$plot_order = paste0(all_data_combined$is_no_progenitor, "_", all_data_combined$sp)

all_data_combined <- all_data_combined %>%
  group_by(Species) %>%
  mutate(
    is_no_progenitor = sp %in% no_progenitors[[unique(Species)[1]]],
    sp = factor(sp, levels = c(setdiff(unique(sp), no_progenitors[[unique(Species)[1]]]), 
                               no_progenitors[[unique(Species)[1]]])) # Potential progenitor species first, then no_progenitors
  ) %>%
  ungroup()


# Calculate x-position for vertical dashed line within each species facet
vline_data <- all_data_combined %>%
  group_by(Species) %>%
  summarise(x_pos = max(length(levels(as.factor(plot_order)))) - max(length(grep("TRUE", levels(as.factor(plot_order))))) + 0.5, .groups = "drop")

grey_box_data = all_data_combined %>%
  group_by(Species) %>%
  summarise(x_min = max(length(levels(as.factor(plot_order)))) - max(length(grep("TRUE", levels(as.factor(plot_order))))) + 0.5, .groups = "drop", x_max = max(length(levels(as.factor(plot_order)))))

# y axis limits
y_min <- -0.12
y_max <- 0.2

# Define grey rectangle for "no progenitor" species group
grey_box_data <- all_data_combined %>%
  group_by(Species) %>%
  summarise(
    x_min = max(length(levels(as.factor(plot_order)))) - max(length(grep("TRUE", levels(as.factor(plot_order))))) + 0.5,
    x_max = max(length(levels(as.factor(plot_order)))) + 0.5,
    y_min = y_min,
    y_max = y_max,
    .groups = "drop"
  )


# Create the facetted plot
facetted_plot <- ggplot(all_data_combined, aes(x = plot_order, y = Relatedness, fill = sp, stroke = 0.2)) +
  geom_rect(data = grey_box_data, inherit.aes = FALSE, 
            aes(xmin = x_min, xmax = x_max, ymin = y_min, ymax = y_max, group = Species), 
            fill = "grey", alpha = 0.2) +
  geom_jitter(cex = 0.08, fill = "grey", alpha = 0.2) +
  geom_violin(lwd = 0.1, aes(alpha = is_no_progenitor)) +
  geom_boxplot(width = 0.15, outlier.shape = NA, fill = "white", lwd = 0.1, size = 0.1) +
  scale_fill_manual(values = unlist(my_colors)) +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = 1)) +  # Reduce opacity for no_progenitors
  scale_y_continuous(lim = c(y_min, y_max), breaks = c(-0.1, 0.0, 0.1, 0.2)) +
  facet_wrap(~Species, scales = "free_x", ncol = 4) +
  theme_bw() +
  labs(y = "Relatedness coefficient") +
  theme(
    axis.title.y = element_text(size = 10),
    axis.title.x = element_blank(),
    axis.text.x = element_text(color = "black", angle = 50, hjust = 1, size = 6),
    legend.position = "none",
    strip.background = element_rect(fill = "grey90"),
    strip.text = element_text(face = "bold", size = 8),
    plot.margin = margin(5, 5, 5, 5)
  ) +
  geom_vline(data = vline_data, aes(xintercept = x_pos), 
             linetype = "dashed", color = "black", lwd = 0.2) 

print(facetted_plot)

ggsave("Polylrelatedness_all_comparisons_faceted_potential_progenitors.pdf", plot = facetted_plot, width = 20, height = 6, units = "cm")



#### 3. Wilcoxon test ####

# all species (including diploids)
spec=levels(as.factor(rel_all$sp))

# Create a list to store subsets for each species and p values
rel_details <- list()
p_values_list <- list()

# Create subsets for each species
for (i in spec) {
  rel_details[[i]] <- rel_all %>% filter(spec == i)
}

# Loop over each species (i) to compare it with others (j, k)
for (i in spec) {
  p_values_matrix <- matrix(NA, nrow = length(spec), ncol = length(spec))
  rownames(p_values_matrix) <- spec
  colnames(p_values_matrix) <- spec
  
  for (j in spec) {
    for (k in spec) {
      if (j != k) {
        # Access the subsets for species j and k from the list
        df_j <- rel_details[[j]]
        df_k <- rel_details[[k]]
        
        # Perform the Wilcoxon test for the relatedness mean column
        result <- wilcox.test(df_j[[paste0(i, "_mean")]], df_k[[paste0(i, "_mean")]])
        
        # Store the p-value in the matrix
        p_values_matrix[j, k] <- result$p.value
      }
    }
  }
  # Store the p-value matrix for species i
  p_values_list[[i]] <- p_values_matrix
}

# produce heat maps of p values
# Convert each p-value matrix to long format
heatmap_data_list <- lapply(names(p_values_list), function(i) {
  p_values_matrix <- p_values_list[[i]]
  
  # Convert the matrix to a dataframe and then into long format
  p_values_df <- as.data.frame(as.table(p_values_matrix))
  colnames(p_values_df) <- c("Species1", "Species2", "p_value")
  
  # Add the species as a column
  p_values_df$Species <- i
  return(p_values_df)
})

# Combine all data frames into one
heatmap_data <- bind_rows(heatmap_data_list)


# Create a heatmap for each species
heatmap_plots <- list()
for (i in spec) {
  # Filter the data for the current species
  plot_data <- heatmap_data %>% filter(Species == i)
  
  # save p values
  write.csv(plot_data, paste0(i, "_p_values.csv"))
  
  # Create a new column to categorize the p-value (<= 0.05 or > 0.05)
  plot_data$p_value_category <- ifelse(plot_data$p_value <= 0.05, "significant", "not_significant")
  
  # Create the heatmap plot
  heatmap_plots[[i]] <- ggplot(plot_data, aes(x = Species1, y = Species2, fill = p_value_category)) +
    geom_tile() +
    geom_text(aes(label = round(p_value, 6)), color = "black", size = 3) +
    scale_fill_manual(values = c("significant" = "red", "not_significant" = "lightgrey")) +  # Color cells based on p-value
    theme_minimal() +
    labs(title = paste("Pairwise Wilcoxon Test p-values for", i), fill = "p-value") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))  # Adjust the angle of x-axis labels
}


# Combine all heatmaps into a single plot grid
pdf(file ="Wilcoxon_heatmaps.pdf", width = 30, height = 20)
grid.arrange(grobs = heatmap_plots, ncol = 3) 
dev.off()
