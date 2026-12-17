### Script to retrieve the frequency of pairings of the polarized polyploid with other taxa/Clades across gene trees inferred with IQtree after polarization of the Polyploid sequence (Leal et al., 2023)
# Valentin Heimer, 12.2024
# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
# 
# BiocManager::install("ggtreeExtra")

library(ape)
library(ggtree)
library(ggplot2)
library(dplyr)
library(cowplot)
library(ggtreeExtra)
library(grid)
library(patchwork)
library(gridExtra)
library(tidyverse)
library(stringr)
#library(ggimage)

setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/Genomics/3RAD/Analysis/00_NEW/Core/All/Polyploids_polarization/STRICT_Lniv/")


SPECIES_LIST=c( rep("ALP_DIPLOID", 4), rep("DIV_DIPLOID", 4), rep("MUL_DIPLOID", 4))
LABEL_LIST=c( rep("ALP", 4), rep("DIV", 4), rep("MUL_4x", 4))
SAMPLE_LIST=c(rep("LALP_20782_01", 4),rep("LDIV_12511_02", 4), rep("LALP_22262_05", 4))
REF_LIST=c( #ALP_MUL
           "LCAM_11371_01",
           "LEXS_21921_01", 
           "LTAU_32742_01", 
           "LEXS_21921_01", 
            #DIV_MUL
           "LCAM_11371_01",
           "LTAU_32742_01",
           "LPAL_12561_01",
           "LTAU_32742_01",
            #MUL_DIV
           "LCAM_11371_01",
           "LPAL_12561_01",
           "LTAU_32742_01",
           "LPAL_12561_01"
)

ITERATION_LIST=c(rep(c("IT1", "IT2", "IT3", "IT4"), 10))

#i <- "MUL_MUL6x"
#j <- "LALP_22262_05"
#k <- "LTAU_32742_01"
#IT="IT2"
pdf("Plots/Diploids/ALL_TREES.pdf", width  = 30, height = 30)
par(mfrow = c(7, 7))

for (n in 1:length(SPECIES_LIST)) {
  i = SPECIES_LIST[n]
  j = SAMPLE_LIST[n]
  k = REF_LIST[n]
  IT = ITERATION_LIST[n]
  q = LABEL_LIST[n]

  ## Read tree to define Clades ##
  tree_file <- paste0("20c_ALT1_ASTRAL/", i, "/", IT, "_", k, "/", "ASTRAL.genes_trimN-ALT.fasta_UFBoot_MFP_ModelFinder-BS20.quartet.t8.newick")
  tree <- read.tree(tree_file) %>% ladderize()
  #tree_rooted <- root(tree, "LNIV_40881_01", resolve.root = TRUE) # trees already rooted in ASTRAL
  tree_rooted = tree 
  
  # Plot each tree
  plot(tree_rooted, pch = 5)
  title(main = paste0(i, " ", IT, "_", k))
}

# Close the PDF after the loop
dev.off()


# Define Clades with species names as labels (defined manually from plot above)
Clades <- list(
  #ALP_MUL LALP_20782_01 IT1_LCAM_11371_01
  list(
    "EXS" = c("LEXS_21921_01"),
    "DIF" = c("LDIF_11841_04"),
    "TAU" = c("LTAU_32742_01"),
    "DET" = c("LEXS_21921_01", "LDIF_11841_04", "LTAU_32742_01"),
    "PAL" = c("LPAL_12561_01"),
    "CAM" = c("LCAM_11371_01")
    ),
  #ALP_MUL LALP_20782_01 IT2_LEXS_21921_01
  list(
    "EXS" = c("LEXS_21921_01"),
    "DIF" = c("LDIF_11841_04"),
    "TAU" = c("LTAU_32742_01"),
    "DET" = c("LEXS_21921_01", "LDIF_11841_04", "LTAU_32742_01"),
    "PAL" = c("LPAL_12561_01"),
    "CAM" = c("LCAM_11371_01")
    ),
  #ALP_MUL LALP_20782_01 IT3_LALP_22262_05
  list(
    "EXS" = c("LEXS_21921_01"),
    "DIF" = c("LDIF_11841_04"),
    "TAU" = c("LTAU_32742_01"),
    "DET" = c("LEXS_21921_01", "LDIF_11841_04", "LTAU_32742_01"),
    "PAL" = c("LPAL_12561_01"),
    "CAM" = c("LCAM_11371_01")
    ),
  #ALP_MUL LALP_20782_01 IT4_LEXS_21921_01
  list(
    "EXS" = c("LEXS_21921_01"),
    "DIF" = c("LDIF_11841_04"),
    "TAU" = c("LTAU_32742_01"),
    "DET" = c("LEXS_21921_01", "LDIF_11841_04", "LTAU_32742_01"),
    "PAL" = c("LPAL_12561_01"),
    "CAM" = c("LCAM_11371_01")
    ),
  #DIV_MUL LDIV_12511_02 IT1_LCAM_11371_01
  list(
    "EXS" = c("LEXS_21921_01"),
    "DIF" = c("LDIF_11841_04"),
    "TAU" = c("LTAU_32742_01"),
    "DET" = c("LEXS_21921_01", "LDIF_11841_04", "LTAU_32742_01"),
    "PAL" = c("LPAL_12561_01"),
    "CAM" = c("LCAM_11371_01")
    ),
  #DIV_MUL LDIV_12511_02 IT2_LTAU_32742_01
  list(
    "EXS" = c("LEXS_21921_01"),
    "DIF" = c("LDIF_11841_04"),
    "TAU" = c("LTAU_32742_01"),
    "DET" = c("LEXS_21921_01", "LDIF_11841_04", "LTAU_32742_01"),
    "PAL" = c("LPAL_12561_01"),
    "CAM" = c("LCAM_11371_01")
    ),
  #DIV_MUL LDIV_12511_02 IT3_LPAL_12561_01
  list(
    "EXS" = c("LEXS_21921_01"),
    "DIF" = c("LDIF_11841_04"),
    "TAU" = c("LTAU_32742_01"),
    "DET" = c("LEXS_21921_01", "LDIF_11841_04", "LTAU_32742_01"),
    "PAL" = c("LPAL_12561_01"),
    "CAM" = c("LCAM_11371_01")
    ),
  #DIV_MUL LDIV_12511_02 IT4_LTAU_32742_01
  list(
    "EXS" = c("LEXS_21921_01"),
    "DIF" = c("LDIF_11841_04"),
    "TAU" = c("LTAU_32742_01"),
    "DET" = c("LEXS_21921_01", "LDIF_11841_04", "LTAU_32742_01"),
    "PAL" = c("LPAL_12561_01"),
    "CAM" = c("LCAM_11371_01")
    ),
  #MUL_DIV LALP_22262_05 IT1_LCAM_11371_01
  list(
    "EXS" = c("LEXS_21921_01"),
    "DIF" = c("LDIF_11841_04"),
    "TAU" = c("LTAU_32742_01"),
    "DET" = c("LEXS_21921_01", "LDIF_11841_04", "LTAU_32742_01"),
    "PAL" = c("LPAL_12561_01"),
    "CAM" = c("LCAM_11371_01")
    ),
  #MUL_DIV LALP_22262_05 IT2_LPAL_12561_01
  list(
    "EXS" = c("LEXS_21921_01"),
    "DIF" = c("LDIF_11841_04"),
    "TAU" = c("LTAU_32742_01"),
    "DET" = c("LEXS_21921_01", "LDIF_11841_04", "LTAU_32742_01"),
    "PAL" = c("LPAL_12561_01"),
    "CAM" = c("LCAM_11371_01")
    ),
  #MUL_DIV LALP_22262_05 IT3_LTAU_32742_01
  list(
    "EXS" = c("LEXS_21921_01"),
    "DIF" = c("LDIF_11841_04"),
    "TAU" = c("LTAU_32742_01"),
    "DET" = c("LEXS_21921_01", "LDIF_11841_04", "LTAU_32742_01"),
    "PAL" = c("LPAL_12561_01"),
    "CAM" = c("LCAM_11371_01")
    ),
  #MUL_DIV LALP_22262_05 IT4_LPAL_12561_01
  list(
    "EXS" = c("LEXS_21921_01"),
    "DIF" = c("LDIF_11841_04"),
    "TAU" = c("LTAU_32742_01"),
    "DET" = c("LEXS_21921_01", "LDIF_11841_04", "LTAU_32742_01"),
    "PAL" = c("LPAL_12561_01"),
    "CAM" = c("LCAM_11371_01")
    )
)



# Function to check if a row's `sister_ID` contains only species from the Clade
is_subset_of_Clade <- function(sister_id, Clade, exact_match = FALSE) {
  species <- unlist(strsplit(sister_id, "_(?=[A-Z])", perl = TRUE))
  if (exact_match) {
    return(all(species %in% Clade) && all(Clade %in% species))
  } else {
    return(all(species %in% Clade) && !any(!species %in% Clade))
  }
}

# Function to create a pie chart grob
create_pie_grob <- function(data) {
  pie <- ggplot(data, aes(x = "", y = Value, fill = Quartet)) +
    geom_bar(stat = "identity", width = 4, color = "black") +
    coord_polar("y", start = 0) +
    theme_void() +
    scale_fill_manual(values =c("#FDE725FF", "#35B779FF", "#482878FF")) + # viridis
    theme(legend.position = "none")
  
  # Convert to grob (graphic object)
  ggplotGrob(pie)
}


# uncomment to test with single tree
#SPECIES_LIST=c("ALP_DIPLOID")
#SAMPLE_LIST=c("LALP_20782_01")
#REF_LIST=c("LCAM_11371_01")
#ITERATION_LIST=c("IT1")
all_combined_plots <- list()
all_combined_plots_clean <- list()

#### loop over all analyses and process Clade frequencies ####
for (n in 1:length(SPECIES_LIST)) {
  i = SPECIES_LIST[n]
  j = SAMPLE_LIST[n]
  k = REF_LIST[n]
  IT = ITERATION_LIST[n]
  q = LABEL_LIST[n]

## Read tree
tree_file <- paste0("20c_ALT1_ASTRAL/", i, "/", IT, "_", k, "/", "ASTRAL.genes_trimN-ALT.fasta_UFBoot_MFP_ModelFinder-BS20.quartet.t8.newick")
tree <- read.tree(tree_file) %>% ladderize()
#tree_rooted <- root(tree, "LNIV_40881_01", resolve.root = TRUE)
tree_rooted = tree

# ensure the same order of tips for each tree (needs adjustment in 2 cases)
node_id <- getMRCA(tree_rooted, c("LDIF_11841_04", "LEXS_21921_01"))
tree_rooted <- ape::rotate(tree_rooted, node = node_id) # rotate to have always EXS at the top


# Read pairings
pairings <- read.csv(paste0("20c_ALT1_ASTRAL/", i, "/", IT, "_", k, "/", "sister_ID_analysis_GENE_TREES.txt"), sep = "\t")
  



# Process frequencies for stacked barplots
Clade_frequencies <- data.frame()
for (Clade_name in names(Clades[[n]])) {
  Clade <- Clades[[n]][[Clade_name]]
  
    # Subset frequencies for individual species
    if (length(Clade) > 1) {
     for (species in Clade) {
         pairings_for_species <- pairings[sapply(pairings$sister_ID, is_subset_of_Clade, Clade = species, exact_match = TRUE), ]
         species_freq_norm <- sum(pairings_for_species$Freq_norm, na.rm = TRUE)
         label <- species # for plotting
         Clade_frequencies <- rbind(Clade_frequencies, data.frame(Clade = Clade_name, Species = species, Frequency = species_freq_norm, Label = label))
       }
    }
    # Group frequencies for subsets/full Clade
    pairings_for_Clade <- pairings[sapply(pairings$sister_ID, is_subset_of_Clade, Clade = Clade, exact_match = FALSE), ]
    Clade_freq_norm <- sum(pairings_for_Clade$Freq_norm, na.rm = TRUE) - sum(Clade_frequencies$Frequency[Clade_frequencies$Clade == Clade_name], na.rm = TRUE)
    label <- Clade_name
    Clade_frequencies <- rbind(Clade_frequencies, data.frame(Clade = Clade_name, Species = "Clade", Frequency = Clade_freq_norm, Label = label))

  ## remove species specific pairings within a clade (already represented by seperate bar)
    Clade_frequencies <- Clade_frequencies[Clade_frequencies$Species == "Clade", ]
}

# # Add "Others" category
# total_other_freq <- 1 - sum(Clade_frequencies$Frequency, na.rm = TRUE)
# Clade_frequencies <- rbind(Clade_frequencies, data.frame(Clade = "Others", Species = "Others", Frequency = total_other_freq, Label = "Others"))


# Species labels
Clade_frequencies$Species[Clade_frequencies$Species == "LCAM_11371_01"] <- "CAM"
Clade_frequencies$Species[Clade_frequencies$Species == "LPAL_12561_01"] <- "PAL"
Clade_frequencies$Species[Clade_frequencies$Species ==  "LNIV_40881_01"] <- "NIV"
Clade_frequencies$Species[Clade_frequencies$Species == "LEXS_21921_01"] <- "EXS"
Clade_frequencies$Species[Clade_frequencies$Species ==  "LTAU_32742_01"] <- "TAU"
Clade_frequencies$Species[Clade_frequencies$Species ==  "LDIF_11841_04"] <- "DIF"

# Plotting labels
Clade_frequencies$Label[Clade_frequencies$Species == "CAM"] <- "CAM"
Clade_frequencies$Label[Clade_frequencies$Species == "PAL"] <- "PAL"
Clade_frequencies$Label[Clade_frequencies$Species ==  "NIV"] <- "NIV"
Clade_frequencies$Label[Clade_frequencies$Species == "EXS"] <- "EXS"
Clade_frequencies$Label[Clade_frequencies$Species ==  "TAU"] <- "TAU"
Clade_frequencies$Label[Clade_frequencies$Species ==  "DIF"] <- "DIF"

# assign "Clade" label to all clades not corresponding to a single species
species = c("CAM", "PAL", "NIV", "EXS", "TAU", "DIF")
Clade_frequencies$Label[!(Clade_frequencies$Label %in%  species)] <- "Clade"


# Modify tip labels
tree_rooted$tip.label[tree_rooted$tip.label == "LCAM_11371_01"] <- "CAM"
tree_rooted$tip.label[tree_rooted$tip.label == "LPAL_12561_01"] <- "PAL"
tree_rooted$tip.label[tree_rooted$tip.label == "LNIV_40881_01"] <- "NIV"
tree_rooted$tip.label[tree_rooted$tip.label == "LEXS_21921_01"] <- "EXS"
tree_rooted$tip.label[tree_rooted$tip.label == "LTAU_32742_01"] <- "TAU"
tree_rooted$tip.label[tree_rooted$tip.label == "LDIF_11841_04"] <- "DIF"
tree_rooted$tip.label[tree_rooted$tip.label == "LDIV_12511_02"] <- "DIV"
tree_rooted$tip.label[tree_rooted$tip.label == "LALP_22262_05"] <- "MUL (4x)"
tree_rooted$tip.label[tree_rooted$tip.label == "LALP_20782_01"] <- "ALP"
tree_rooted$tip.label[tree_rooted$tip.label == "LMUL_21351_01"] <- "MUL (6x)"

# Get the plotted tip order (as in the postorder traversal used for plotting)
tip_order <- tree_rooted$tip.label[tree_rooted$edge[tree_rooted$edge[,2] <= Ntip(tree_rooted), 2]]

# Perform partial matching
matched_Clades <- sapply(tip_order, function(tip) {
  match <- grep(tip, names(Clades[[n]]), value = TRUE)
  if (length(match) > 0) {
    return(match)
  } else {
    return(NA)
  }
})

# Remove NA values and duplicates (if necessary)
matched_Clades <- as.vector(matched_Clades[!is.na(matched_Clades) & !duplicated(matched_Clades)])
# add "DET"
order = c(rev(matched_Clades), "DET")

# Reorder Clades based on the tree tips
Clade_frequencies_ordered = Clade_frequencies
Clade_frequencies_ordered$Clade <- factor(Clade_frequencies$Clade, levels = order)
Clade_frequencies_ordered <- Clade_frequencies_ordered %>%
  group_by(Clade) %>%
  arrange(Clade, Frequency) %>%  # Optional: Sort by frequency within each Clade
  mutate(Cumulative_Frequency = cumsum(Frequency)) %>%
  ungroup()  # Ungroup after mutation to return to normal dataframe

            

# Set custom colors for species and "Clade"
species_colors <- c("grey", "#60B960", "#c6661d", "#fee4bb", "#559cbf","#ABD9E9", "#e1b22c")
names(species_colors) <- unique(c("Clade", "CAM", "DIF", "EXS", "PAL", "SUD", "TAU"))

# species_colors <- c("grey", "lightblue", RColorBrewer::brewer.pal(10, "Set3"))
# names(species_colors) <- unique(c("Others", "Basal", "Clade", Clade_frequencies$Species))


# Plot tree
tree_rooted$data <-  ggtree(tree_rooted)$data %>%
  mutate(label_style = ifelse(label == q, "bold", "plain"))  # Highligth polyploid

tree_plot <- ggtree(tree_rooted) +
  geom_tiplab(data = tree_rooted$data, aes(label = label, fontface = label_style), size = 6, hjust = 0) +  # Apply bold dynamically
  geom_nodelab() +
  theme(
    legend.position = "none",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title.x = element_blank()
  )

# Extract quartet scores from node labels and add piecharts
# Plot tree
node.label = tree_plot$data$label
quartet_labels <- node.label[grepl("q1=", node.label)]
quartet_scores <- str_match(quartet_labels, "q1=([0-9.]+);q2=([0-9.]+);q3=([0-9.]+)")

quartet_df <- data.frame(
  node = tree_plot$data$node[tree_plot$data$label %in% quartet_labels] ,  # Internal node numbers
  q1 = as.numeric(quartet_scores[,2]),
  q2 = as.numeric(quartet_scores[,3]),
  q3 = as.numeric(quartet_scores[,4])
)

# Transform to long format for pie chart plotting
quartet_long <- quartet_df %>%
  pivot_longer(cols = c(q1, q2, q3), names_to = "Quartet", values_to = "Value") %>% as.data.frame()


# Get node positions from tree
node_positions <- tree_plot$data %>%
  filter(node %in% quartet_df$node)  # Get only nodes with quartet scores

# Overlay pie charts onto the nodes
for (NODE in 1:nrow(node_positions)) {
  node <- node_positions$node[NODE]
  x <- node_positions$x[NODE]
  y <- node_positions$y[NODE]
  
  # Correct filtering: Get data only for the specific node
  node_data <- quartet_long %>% filter(node == !!node)  
  
  # Generate the pie chart only if there's valid data
  if (nrow(node_data) > 0) {
    pie_grob <- create_pie_grob(node_data)
    
    tree_plot <- tree_plot + annotation_custom(pie_grob, xmin = x - 0.5, xmax = x + 0.5, ymin = y - 0.5, ymax = y + 0.5)
  }
}


# Plot stacked barplot
bar_plot <- ggplot(Clade_frequencies_ordered, aes(x = Clade, y = Frequency, fill = Label)) +
  geom_bar(stat = "identity", color = "black") +
  geom_text(data = Clade_frequencies_ordered, aes(x = Clade, y = Cumulative_Frequency-Frequency/2), label = round(Clade_frequencies_ordered$Frequency, 2), angle = -90, size = 4) +
  scale_fill_manual(values = species_colors) +
  scale_y_continuous(limits = c(0, 0.35)) +
  coord_flip() +
  theme_minimal() +
  theme(axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 14, color = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14),
        axis.line.x = element_line(),
        panel.grid.minor = element_blank(),
        plot.background = element_blank()) + # Remove white background of theme_bw())
  xlab("") +
  ylab("Frequency of Pairings")
bar_plot

# Combine tree and barplot
combined_plot <- plot_grid(
  tree_plot, 
  bar_plot, 
  align = "v", 
  nrow = 1,
  ncol = 2,
  scale = 1,
  rel_widths = c(0.3, 0.4)
)
combined_plot

# Save and display the final plot
pdf(file = paste0("Plots/Diploids/Polyploid_pairings_", i, "_", IT, "_", k, ".pdf"), width = 22, height = 12)
print(combined_plot)
dev.off()

# Save results table
write.csv(Clade_frequencies_ordered, file = paste0("20c_ALT1_ASTRAL/", i, "/", IT, "_", k, "/", "Clade_frequencies_", i, "_", IT, "_", k, ".txt"))




###### Create additional plots to combine them later ########
# Plot tree
tree_plot_grid <- ggtree(tree_rooted) +
  geom_tiplab(data = tree_rooted$data, aes(label = label, fontface = label_style), size = 6, hjust = 0) +  # Apply bold dynamically
  theme(
    legend.position = "none",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),   
    axis.title.x = element_blank()   
  )

# Extract quartet scores from node labels and add piecharts
# Plot tree
node.label = tree_plot_grid$data$label
quartet_labels <- node.label[grepl("q1=", node.label)]
quartet_scores <- str_match(quartet_labels, "q1=([0-9.]+);q2=([0-9.]+);q3=([0-9.]+)")

quartet_df <- data.frame(
  node = tree_plot_grid$data$node[tree_plot_grid$data$label %in% quartet_labels] ,  # Internal node numbers
  q1 = as.numeric(quartet_scores[,2]),
  q2 = as.numeric(quartet_scores[,3]),
  q3 = as.numeric(quartet_scores[,4])
)

# Transform to long format for pie chart plotting
quartet_long <- quartet_df %>%
  pivot_longer(cols = c(q1, q2, q3), names_to = "Quartet", values_to = "Value") %>% as.data.frame()


# Get node positions from tree
node_positions <- tree_plot_grid$data %>%
  filter(node %in% quartet_df$node)  # Get only nodes with quartet scores

# Overlay pie charts onto the nodes
for (NODE in 1:nrow(node_positions)) {
  node <- node_positions$node[NODE]
  x <- node_positions$x[NODE]
  y <- node_positions$y[NODE]
  
  # Correct filtering: Get data only for the specific node
  node_data <- quartet_long %>% filter(node == !!node)  
  
  # Generate the pie chart only if there's valid data
  if (nrow(node_data) > 0) {
    pie_grob <- create_pie_grob(node_data)
    
    tree_plot_grid <- tree_plot_grid + annotation_custom(pie_grob, xmin = x - 0.5, xmax = x + 0.5, ymin = y - 0.5, ymax = y + 0.5)
  }
}


# Plot stacked barplot
bar_plot_grid <- ggplot(Clade_frequencies_ordered, aes(x = Clade, y = Frequency, fill = Label)) +
  geom_bar(stat = "identity", color = "black") +
  geom_text(data = Clade_frequencies_ordered, aes(x = Clade, y = Cumulative_Frequency-Frequency/2), label = round(Clade_frequencies_ordered$Frequency, 2), angle = -90, size = 4) +
  scale_fill_manual(values = species_colors) +
  scale_y_continuous(limits = c(0, 0.35)) +
  coord_flip() +
  theme_minimal() +
  theme(axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 14, color = "black"),
        legend.text = element_text(size = 14),
        legend.title = element_text(size = 14),
        axis.line.x = element_line(),
        panel.grid.minor = element_blank()) +
  xlab("") +
  ylab("Frequency of Pairings")
bar_plot

# Combine tree and barplot
combined_plot_grid <- plot_grid(
  tree_plot_grid, 
  NULL,
  bar_plot_grid, 
  align = "v", 
  nrow = 1,
  ncol = 3,
  #scale = 1,
  rel_widths = c(0.5, 0.05, 0.5),
  # Reduce the gap between plots by adjusting the plot margins
  theme = theme(plot.margin = margin(0.1, 0, 0.1, 0))  # No space between plots
)


# Append the combined plot to the list to combine them later
all_combined_plots[[n]] <- combined_plot_grid









###### Create additional CLEAN plots to combine them later ########
# Plot tree
tree_plot_grid_clean <- ggtree(tree_rooted) +
  geom_tiplab(data = tree_rooted$data, aes(label = label, fontface = label_style), size = 6, hjust = 0.1) +  # Apply bold dynamically
  theme(
    plot.background = element_blank(),
    panel.background = element_blank(),
    legend.position = "none",
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),   
    axis.title.x = element_blank(),
    plot.margin = unit(c(0, 0, 0, 0), "cm")  # Increased right margin for labels
  ) 

# Extract quartet scores from node labels and add piecharts
# Plot tree
node.label = tree_plot_grid_clean$data$label
quartet_labels <- node.label[grepl("q1=", node.label)]
quartet_scores <- str_match(quartet_labels, "q1=([0-9.]+);q2=([0-9.]+);q3=([0-9.]+)")

quartet_df <- data.frame(
  node = tree_plot_grid_clean$data$node[tree_plot_grid_clean$data$label %in% quartet_labels] ,  # Internal node numbers
  q1 = as.numeric(quartet_scores[,2]),
  q2 = as.numeric(quartet_scores[,3]),
  q3 = as.numeric(quartet_scores[,4])
)

# Transform to long format for pie chart plotting
quartet_long <- quartet_df %>%
  pivot_longer(cols = c(q1, q2, q3), names_to = "Quartet", values_to = "Value") %>% as.data.frame()


# Get node positions from tree
node_positions <- tree_plot_grid_clean$data %>%
  filter(node %in% quartet_df$node)  # Get only nodes with quartet scores

# Overlay pie charts onto the nodes
for (NODE in 1:nrow(node_positions)) {
  node <- node_positions$node[NODE]
  x <- node_positions$x[NODE]
  y <- node_positions$y[NODE]
  
  # Correct filtering: Get data only for the specific node
  node_data <- quartet_long %>% filter(node == !!node)  
  
  # Generate the pie chart only if there's valid data
  if (nrow(node_data) > 0) {
    pie_grob <- create_pie_grob(node_data)
    
    tree_plot_grid_clean <- tree_plot_grid_clean + annotation_custom(pie_grob, xmin = x - 0.5, xmax = x + 0.5, ymin = y - 0.5, ymax = y + 0.5) + theme(plot.background = element_blank())
  }
}


# Plot stacked barplot
bar_plot_grid_clean <- ggplot(Clade_frequencies_ordered, aes(x = Clade, y = Frequency, fill = Label)) +
  geom_bar(stat = "identity", color = "black") +
  scale_fill_manual(values = species_colors) +
  scale_y_continuous(limits = c(0, 0.35)) +
  coord_flip() +
  theme_minimal() +
  theme(axis.text = element_text(size = 14, color = "black"),
        axis.title = element_text(size = 14, color = "black"),
        legend.position = "none",
        legend.title = element_text(size = 14),
        axis.line.x = element_line(),
        panel.grid.minor = element_blank()) +
  xlab("") +
  ylab("Frequency of Pairings")



# Combine tree and barplot
combined_plot_grid_clean <- plot_grid(
  tree_plot_grid_clean, 
  NULL,
  bar_plot_grid_clean, 
  nrow = 1,
  ncol = 3,
  #scale = 1,
  rel_widths = c(0.3, 0.02, 0.4),  # Increased width for the tree plot to fit the labels
  theme = theme(plot.margin = margin(0.1, 0.1, 0.1, 0))  # Reduce the gap between plots
)

# Append the combined plot to the list to combine them later
all_combined_plots_clean[[n]] <- combined_plot_grid_clean

}





# combine all "combined_plots" to a single 4x6 plot with SPECIES_LIST on the left of each row (rotated 90°) and each plot with the appropriate element of REF_LIST as title
# Function to combine each plot with its title and row label
combine_plots <- function(plot, ref_title) {
  # Add reference title to the top of the plot
    plot_with_title <- plot +
    ggtitle(ref_title) +
    theme(plot.title = element_text(vjust = 1, hjust = 0.5, size = 14),
          plot.margin = margin(t = 20, r = 10, b = 10, l = 10))  # Increase top margin)
} 
# Combine all plots with corresponding labels and titles
combined_grid <- NULL  # Initialize with an empty ggplot object

for (row in seq(1, length(all_combined_plots))) {
  # Extract the species label and corresponding plots for the row
  #species_label <- species_grobs[[row]]
  ref_title <- REF_LIST[row] %>% substr(.,2,4)
  plot <- all_combined_plots[[row]]
  
  # Combine plots for the current row
  if (is.null(combined_grid)) {
    combined_grid <- combine_plots(plot, ref_title)
  } else {
    combined_grid <- combined_grid + combine_plots(plot, ref_title)
  }
}


# add row titles
SPECIES_LIST_UNIQ = unique(SPECIES_LIST)
# Create text grobs for the row titles (make sure they are grobs)
row_titles <- list(
  textGrob(SPECIES_LIST_UNIQ[[1]], rot = 90, gp = gpar(fontsize = 18)),
  textGrob(SPECIES_LIST_UNIQ[[2]], rot = 90, gp = gpar(fontsize = 18)),
  textGrob(SPECIES_LIST_UNIQ[[3]], rot = 90, gp = gpar(fontsize = 18))
)


# Arrange everything into a 4x6 grid
final_plot <-  combined_grid + 
  annotation_custom(row_titles[[1]], xmin = -3, xmax = -3, ymin = 1, ymax = 1) +
  annotation_custom(row_titles[[2]], xmin = -3, xmax = -3, ymin = 2, ymax = 2) +
  annotation_custom(row_titles[[3]], xmin = -3, xmax = -3, ymin = 3, ymax = 3) +
  plot_layout(ncol = 4, nrow = 4, widths = c(1), heights = c(rep(1.2, 10)), guides = "collect") +
  plot_annotation(title = "Polyploid Analysis")


# Save the final plot
ggsave("Plots/Diploids/Polarization_final_plot.pdf", final_plot, width = 40, height = 40)




##### Combine all CLEAN plots ########
# combine all "combined_plots" to a single 4x6 plot with SPECIES_LIST on the left of each row (rotated 90°) and each plot with the appropriate elemetn of REF_LIST as title
# Highlight last plots in each row
highlight_positions <- c(4, 8, 12)  # Last plots in each row
for (pos in highlight_positions) {
  all_combined_plots_clean[[pos]] <- all_combined_plots_clean[[pos]] +
    theme(panel.background = element_rect(fill = "grey94", color = "black"))
}

# Function to combine each plot with its title and row label
combine_plots <- function(plot, ref_title) {
  # Add reference title to the top of the plot
  plot_with_title <- plot +
    ggtitle(ref_title) +
    theme(plot.title = element_text(vjust = 1, hjust = 0.58, size = 24),
          plot.margin = margin(t = 25, r = 10, b = 12, l = 10))  # Increase top margin)
} 
# Combine all plots with corresponding labels and titles
combined_grid_clean <- NULL  # Initialize with an empty ggplot object

for (row in seq(1, length(all_combined_plots_clean))) {
  # Extract the species label and corresponding plots for the row
  #species_label <- species_grobs[[row]]
  # title for the reference used
  if (REF_LIST[row] == "LALP_22262_05") {
    ref_title <- "MUL"
  } else if (REF_LIST[row] == "LMUL_21351_01") {
    ref_title <- "MUL (6x)"
  } else {
    ref_title <- substr(REF_LIST[row], 2, 4)
    }
  plot <- all_combined_plots_clean[[row]]
  
  # Combine plots for the current row
  if (is.null(combined_grid_clean)) {
    combined_grid_clean <- combine_plots(plot, ref_title)
  } else {
    combined_grid_clean <- combined_grid_clean + combine_plots(plot, ref_title)
  }
}


# add row titles
LABEL_LIST_UNIQ = rev(unique(LABEL_LIST))
#row_titles = unique(SPECIES_LIST)
# Create text grobs for the row titles (make sure they are grobs)
row_titles <- list(
  textGrob(LABEL_LIST_UNIQ[[1]], rot = 90, gp = gpar(fontsize = 24, fontface = "bold")),
  textGrob(LABEL_LIST_UNIQ[[2]], rot = 90, gp = gpar(fontsize = 24, fontface = "bold")),
  textGrob(LABEL_LIST_UNIQ[[3]], rot = 90, gp = gpar(fontsize = 24, fontface = "bold"))
)

# Create text grobs for the column titles
col_titles <- list(
  textGrob("Iteration 1", gp = gpar(fontsize = 24, fontface = "bold")),
  textGrob("Iteration 2", gp = gpar(fontsize = 24, fontface = "bold")),
  textGrob("Iteration 3", gp = gpar(fontsize = 24, fontface = "bold")),
  textGrob("Iteration 4", gp = gpar(fontsize = 24, fontface = "bold"))
)



# Arrange everything into a 4x3 grid
final_plot_clean <-  combined_grid_clean + 
  plot_annotation(title = "", theme = theme(plot.title = element_text(size = 40))) + # to get some space at the top
  annotation_custom(col_titles[[1]], xmin = -2.7, xmax = -2.7, ymin = 3.9, ymax = 3.9) +
  annotation_custom(col_titles[[2]], xmin = -1.6, xmax = -1.6, ymin = 3.9, ymax = 3.9) +
  annotation_custom(col_titles[[3]], xmin = -0.5, xmax = -0.5, ymin = 3.9, ymax = 3.9) +
  annotation_custom(col_titles[[4]], xmin = 0.5, xmax = 0.5, ymin = 3.9, ymax = 3.9) +
   plot_layout(ncol = 4, nrow = 3, widths = c(1), guides = "collect") 

# Add row labels (a), (b), (c)
row_labels <- list(
  textGrob("(c)", gp = gpar(fontsize = 50, fontface = "bold")),
  textGrob("(b)", gp = gpar(fontsize = 50, fontface = "bold")),
  textGrob("(a)", gp = gpar(fontsize = 50, fontface = "bold"))
)

# Define the starting position and spacing between annotations
starting_y <- 0  # The starting vertical position
spacing <- 1.3     # The spacing between annotations

# Use a loop to set the y positions dynamically
for (i in seq_along(row_titles)) {
  ymin_value <- starting_y + (i - 1) * spacing
  ymax_value <- ymin_value + spacing  # Adjust the height of the box for the label
  
  final_plot_clean <- final_plot_clean + 
    annotation_custom(row_labels[[i]], xmin = -3.1, xmax = -3.1, ymin = ymin_value+spacing/3, ymax = ymax_value+spacing/3) +
    annotation_custom(row_titles[[i]], xmin = -3.1, xmax = -3.1, ymin = ymin_value, ymax = ymax_value)
}





# Save the final plot
ggsave("Plots/Diploids/Polarization_final_plot_clean.pdf", final_plot_clean, width = 35, height = 12)




###### combine all clean plots vertically ####
##### Highlight last plots in each column (previously row) #####
# combine all "combined_plots" to a single 4x6 plot with SPECIES_LIST on the left of each row (rotated 90°) and each plot with the appropriate elemetn of REF_LIST as title
# Highlight last plots in each row
highlight_positions <- c(4, 8, 12)  # Last plots in each row
for (pos in highlight_positions) {
  all_combined_plots_clean[[pos]] <- all_combined_plots_clean[[pos]] +
    theme(panel.background = element_rect(fill = "grey94", color = "black"))
}

# Function to combine each plot with its title and row label
combine_plots <- function(plot, ref_title) {
  # Add reference title to the top of the plot
  plot_with_title <- plot +
    ggtitle(ref_title) +
    theme(plot.title = element_text(vjust = 1, hjust = 0.58, size = 24),
          plot.margin = margin(t = 25, r = 10, b = 12, l = 10))  # Increase top margin)
} 


combined_grid_clean <- NULL  # Initialize with an empty object

for (col in c(1,5,9,2,6,10,3,7,11,4,8,12)) {  # Custom order for vertical arrangement
  # Define reference title
  if (REF_LIST[col] == "LALP_22262_05") {
    ref_title <- "MUL"
  } else if (REF_LIST[col] == "LMUL_21351_01") {
    ref_title <- "MUL_6x"
  } else {
    ref_title <- substr(REF_LIST[col], 2, 4)
  }
  
  # Extract plot
  plot <- all_combined_plots_clean[[col]]
  plot <- combine_plots(plot, ref_title)  # Ensure title is added
  
  # Use `wrap_plots()` from patchwork to arrange plots
  if (is.null(combined_grid_clean)) {
    combined_grid_clean <- plot
  } else {
    combined_grid_clean <- combined_grid_clean / plot  # Stacks vertically
  }
}

# Adjust layout if needed
combined_grid_clean <- combined_grid_clean + plot_layout(ncol = 3, nrow = 4)  


# add column titles
LABEL_LIST_UNIQ = unique(LABEL_LIST)
#row_titles = unique(SPECIES_LIST)
# Create text grobs for the row titles (make sure they are grobs)
col_titles <- list(
  textGrob(LABEL_LIST_UNIQ[[1]], rot = 0, gp = gpar(fontsize = 30, fontface = "bold")),
  textGrob(LABEL_LIST_UNIQ[[2]], rot = 0, gp = gpar(fontsize = 30, fontface = "bold")),
  textGrob(LABEL_LIST_UNIQ[[3]], rot = 0, gp = gpar(fontsize = 30, fontface = "bold"))
)

# Create text grobs for the row titles
row_titles <- list(
  textGrob("Iteration 1", rot = 90, gp = gpar(fontsize = 24, fontface = "bold")),
  textGrob("Iteration 2", rot = 90, gp = gpar(fontsize = 24, fontface = "bold")),
  textGrob("Iteration 3", rot = 90, gp = gpar(fontsize = 24, fontface = "bold")),
  textGrob("Iteration 4", rot = 90, gp = gpar(fontsize = 24, fontface = "bold"))
)



# Arrange everything into a 3x4 grid
final_plot_clean <-  combined_grid_clean + 
  plot_annotation(title = "", theme = theme(plot.title = element_text(size = 40))) + # to get some space at the top
  annotation_custom(row_titles[[1]], xmin = -2.1, xmax = -2.1, ymin = 4.6, ymax = 4.8) +
  annotation_custom(row_titles[[2]], xmin = -2.1, xmax = -2.1, ymin = 2.8, ymax = 3.8) +
  annotation_custom(row_titles[[3]], xmin = -2.1, xmax = -2.1, ymin = 1.5, ymax = 2.2) +
  annotation_custom(row_titles[[4]], xmin = -2.1, xmax = -2.1, ymin = 0, ymax = 1) +
  plot_layout(ncol = 3, nrow = 4, widths = c(1), guides = "collect") 

# Add column labels (a), (b), (c)
col_labels <- list(
  textGrob("a)", gp = gpar(fontsize = 50, fontface = "bold")),
  textGrob("b)", gp = gpar(fontsize = 50, fontface = "bold")),
  textGrob("c)", gp = gpar(fontsize = 50, fontface = "bold"))
)

# Define the starting position and spacing between annotations
starting_x <- -2  # The starting vertical position
spacing <- 1.1     # The spacing between annotations

# Use a loop to set the y positions dynamically
for (i in seq_along(col_titles)) {
  xmin_value <- starting_x + (i - 1) * spacing
  xmax_value <- xmin_value + spacing  # Adjust the height of the box for the label
  
  final_plot_clean <- final_plot_clean + 
    annotation_custom(col_labels[[i]], ymin = 5.4, ymax = 5.4, xmax = xmax_value-spacing/2, xmin = xmin_value-spacing/2) +
    annotation_custom(col_titles[[i]], ymin = 5.4, ymax = 5.4, xmin = xmin_value, xmax = xmax_value)
}


# Save the final plot
ggsave("Plots/Diploids/Polarization_final_plot_clean_vertical.pdf", final_plot_clean, width = 20, height = 14)

