library(ggplot2)
library(patchwork)
library(dplyr)
library(rstatix)
library(multcompView)
        
setwd("/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Niche_comparison/Climate/Results/Species")
my_cols <- c( "#e1b22c", "#31588E","#D75452", "#7FB77E")
my_labs <- c("EXS", "MUL", "ALP", "MULEXS")
data = read.csv("niche_resampled.csv")


####  breadth along PC1 #### 
niche_breadth1_EXS = data.frame(data[data$SpeciesA == "EXS" & data$SpeciesB == "ALP", c("SpeciesA", "breadthA1")]) # take the 1000 replicates from the fist comparison for each species
niche_breadth1_MUL = data.frame(data[data$SpeciesA == "MUL" & data$SpeciesB == "EXS", c("SpeciesA", "breadthA1")]) 
niche_breadth1_ALP = data.frame(data[data$SpeciesA == "MUL" & data$SpeciesB == "ALP", c("SpeciesB", "breadthB1")])
colnames(niche_breadth1_ALP) = colnames(niche_breadth1_MUL)
niche_breadth1_EXSMUL = data.frame(data[data$SpeciesA == "MULEXS" & data$SpeciesB == "ALP", c("SpeciesA", "breadthA1")])

# combine all species
niche_breadth1 = rbind(niche_breadth1_EXS, niche_breadth1_MUL, niche_breadth1_ALP, niche_breadth1_EXSMUL)
colnames(niche_breadth1) = c("Species", "Breadth_PC1")

# add dummy variable for plotting
niche_breadth1 <- niche_breadth1 %>%
  mutate(
    dummy = factor(case_when(
      Species == "EXS" ~ 1,
      Species == "MUL" ~ 2,
      Species == "ALP" ~ 3,
      Species == "MULEXS" ~ 4
    ))
  )


#### breadth along PC2 ####
niche_breadth2_EXS = data.frame(data[data$SpeciesA == "EXS" & data$SpeciesB == "ALP", c("SpeciesA", "breadthA2")]) # take the 1000 replicates from the fist comparison for each species
niche_breadth2_MUL = data.frame(data[data$SpeciesA == "MUL" & data$SpeciesB == "EXS", c("SpeciesA", "breadthA2")]) 
niche_breadth2_ALP = data.frame(data[data$SpeciesA == "MUL" & data$SpeciesB == "ALP", c("SpeciesB", "breadthB2")])
colnames(niche_breadth2_ALP) = colnames(niche_breadth2_MUL)
niche_breadth2_EXSMUL = data.frame(data[data$SpeciesA == "MULEXS" & data$SpeciesB == "ALP", c("SpeciesA", "breadthA2")])

# combine all species
niche_breadth2 = rbind(niche_breadth2_EXS, niche_breadth2_MUL, niche_breadth2_ALP, niche_breadth2_EXSMUL)
colnames(niche_breadth2) = c("Species", "Breadth_PC2")

# add dummy variable for plotting
niche_breadth2 <- niche_breadth2 %>%
  mutate(
    dummy = factor(case_when(
      Species == "EXS" ~ 1,
      Species == "MUL" ~ 2,
      Species == "ALP" ~ 3,
      Species == "MULEXS" ~ 4
    ))
  )

#### combine both PCs for facetting #####
niche_breadth_long <- bind_rows(
  niche_breadth1 %>%
    rename(Breadth = Breadth_PC1) %>%
    mutate(PC = "PC1"),
  
  niche_breadth2 %>%
    rename(Breadth = Breadth_PC2) %>%
    mutate(PC = "PC2")
)



##### new for revision #####

## define function to compute and compare CIs

bootstrap_diff_test <- function(df, value_col){
  
  species <- unique(df$Species)
  
  pairwise_results <- list()
  
  counter <- 1
  
  for(i in 1:(length(species)-1)){
    
    for(j in (i+1):length(species)){
      
      sp1 <- species[i]
      sp2 <- species[j]
      
      x <- df[df$Species == sp1, value_col]
      y <- df[df$Species == sp2, value_col]
      
      # pairwise bootstrap difference
      delta <- x - y
      
      ci <- quantile(delta, c(0.025, 0.975), na.rm = TRUE)
      
      pairwise_results[[counter]] <- data.frame(
        Species1 = sp1,
        Species2 = sp2,
        
        median_difference = median(delta, na.rm = TRUE),
        
        CI_lower = ci[1],
        CI_upper = ci[2],
        
        significant = ifelse(ci[1] > 0 | ci[2] < 0,
                             "yes",
                             "no")
      )
      
      counter <- counter + 1
    }
  }
  
  do.call(rbind, pairwise_results)
}


##################################################
# Niche breadth
##################################################

breadth_PC1_results <- bootstrap_diff_test(
  niche_breadth1,
  "Breadth_PC1"
)

breadth_PC1_results$PC <- "PC1"

breadth_PC2_results <- bootstrap_diff_test(
  niche_breadth2,
  "Breadth_PC2"
)

breadth_PC2_results$PC <- "PC2"

breadth_results <- rbind(
  breadth_PC1_results,
  breadth_PC2_results
)




##### Niche optima #####

####  optima along PC1 #### 
niche_optimum1_EXS = data.frame(data[data$SpeciesA == "EXS" & data$SpeciesB == "ALP", c("SpeciesA", "posA1")]) # take the 1000 replicates from the fist comparison for each species
niche_optimum1_MUL = data.frame(data[data$SpeciesA == "MUL" & data$SpeciesB == "EXS", c("SpeciesA", "posA1")]) 
niche_optimum1_ALP = data.frame(data[data$SpeciesA == "MUL" & data$SpeciesB == "ALP", c("SpeciesB", "posB1")])
colnames(niche_optimum1_ALP) = colnames(niche_optimum1_MUL)
niche_optimum1_EXSMUL = data.frame(data[data$SpeciesA == "MULEXS" & data$SpeciesB == "ALP", c("SpeciesA", "posA1")])

# combine all species
niche_optimum1 = rbind(niche_optimum1_EXS, niche_optimum1_MUL, niche_optimum1_ALP, niche_optimum1_EXSMUL)
colnames(niche_optimum1) = c("Species", "Optimum_PC1")


# add dummy variable for plotting
niche_optimum1 <- niche_optimum1 %>%
  mutate(
    dummy = factor(case_when(
      Species == "EXS" ~ 1,
      Species == "MUL" ~ 2,
      Species == "ALP" ~ 3,
      Species == "MULEXS" ~ 4
    ))
  )


#### Optimum along PC2 ####
niche_optimum2_EXS = data.frame(data[data$SpeciesA == "EXS" & data$SpeciesB == "ALP", c("SpeciesA", "posA2")]) # take the 1000 replicates from the fist comparison for each species
niche_optimum2_MUL = data.frame(data[data$SpeciesA == "MUL" & data$SpeciesB == "EXS", c("SpeciesA", "posA2")]) 
niche_optimum2_ALP = data.frame(data[data$SpeciesA == "MUL" & data$SpeciesB == "ALP", c("SpeciesB", "posB2")])
colnames(niche_optimum2_ALP) = colnames(niche_optimum2_MUL)
niche_optimum2_EXSMUL = data.frame(data[data$SpeciesA == "MULEXS" & data$SpeciesB == "ALP", c("SpeciesA", "posA2")])

# combine all species
niche_optimum2 = rbind(niche_optimum2_EXS, niche_optimum2_MUL, niche_optimum2_ALP, niche_optimum2_EXSMUL)
colnames(niche_optimum2) = c("Species", "Optimum_PC2")


# add dummy variable for plotting
niche_optimum2 <- niche_optimum2 %>%
  mutate(
    dummy = factor(case_when(
      Species == "EXS" ~ 1,
      Species == "MUL" ~ 2,
      Species == "ALP" ~ 3,
      Species == "MULEXS" ~ 4
    ))
  )

#### combine both PCs for facetting #####
niche_optimum_long <- bind_rows(
  niche_optimum1 %>%
    rename(Optimum = Optimum_PC1) %>%
    mutate(PC = "PC1"),
  
  niche_optimum2 %>%
    rename(Optimum = Optimum_PC2) %>%
    mutate(PC = "PC2")
)


##################################################
# Niche optima
##################################################

optimum_PC1_results <- bootstrap_diff_test(
  niche_optimum1,
  "Optimum_PC1"
)

optimum_PC1_results$PC <- "PC1"

optimum_PC2_results <- bootstrap_diff_test(
  niche_optimum2,
  "Optimum_PC2"
)

optimum_PC2_results$PC <- "PC2"

optimum_results <- rbind(
  optimum_PC1_results,
  optimum_PC2_results
)



##################################################
# Save outputs
##################################################

write.csv(
  breadth_results,
  "bootstrap_pairwise_breadth_differences.csv",
  row.names = FALSE
)

write.csv(
  optimum_results,
  "bootstrap_pairwise_optimum_differences.csv",
  row.names = FALSE
)


##### Plots #####

#### breadths ####

boxplot_niche_breadth_facetted <- ggplot(
  niche_breadth_long,
  aes(x = dummy, y = Breadth, fill = dummy)
) +
  geom_boxplot(outlier.size = 0.2) +
  # geom_text(
  #   data = cld_long,
  #   aes(x = dummy, y = y, label = letter),
  #   inherit.aes = FALSE,
  #   size = 4,
  #   fontface = "bold"
  # ) +
  facet_wrap(
    ~ PC,
    scales = "free_y",
    labeller = as_labeller(
      c(
        PC1 = "Niche breadth PC1",
        PC2 = "Niche breadth PC2"
      )
    )
  ) +
  scale_fill_manual(values = my_cols, labels = my_labs, name = "Species") +
  scale_x_discrete(labels = my_labs) +
  theme_bw() +
  theme(
    legend.position = "none",
    panel.grid = element_blank(),
    axis.text = element_text(color = "black", size = 10),
    axis.title = element_blank(),
    axis.text.y = element_text(color = "black")
  )

print(boxplot_niche_breadth_facetted)
ggsave(
  "niche_breadth_PC1_PC2_facetted.pdf",
  boxplot_niche_breadth_facetted,
  width = 6,
  height = 7
)


#### optima ####

boxplot_niche_optima_facetted <- ggplot(
  niche_optimum_long,
  aes(x = dummy, y = Optimum, fill = dummy)
) +
  geom_boxplot(outlier.size = 0.2) +
  # geom_text(
  #   data = cld_long,
  #   aes(x = dummy, y = y, label = letter),
  #   inherit.aes = FALSE,
  #   size = 4,
  #   fontface = "bold"
  # ) +
  facet_wrap(
    ~ PC,
    scales = "free_y",
    labeller = as_labeller(
      c(
        PC1 = "Niche optimum PC1",
        PC2 = "Niche optimum PC2"
      )
    )
  ) +
  scale_fill_manual(values = my_cols, labels = my_labs, name = "Species") +
  scale_x_discrete(labels = my_labs) +
  theme_bw() +
  theme(
    legend.position = "none",
    panel.grid = element_blank(),
    axis.text = element_text(color = "black", size = 10),
    axis.title = element_blank()
  )

print(boxplot_niche_optima_facetted)
ggsave(
  "niche_optima_PC1_PC2_facetted.pdf",
  boxplot_niche_optima_facetted,
  width = 6,
  height = 7
)



##################################################
# Bootstrap summaries
##################################################

breadth_summary <- niche_breadth_long %>%
  group_by(Species, PC) %>%
  summarise(
    median = median(Breadth, na.rm = TRUE),
    CI_lower = quantile(Breadth, 0.025, na.rm = TRUE),
    CI_upper = quantile(Breadth, 0.975, na.rm = TRUE),
    .groups = "drop"
  )

optimum_summary <- niche_optimum_long %>%
  group_by(Species, PC) %>%
  summarise(
    median = median(Optimum, na.rm = TRUE),
    CI_lower = quantile(Optimum, 0.025, na.rm = TRUE),
    CI_upper = quantile(Optimum, 0.975, na.rm = TRUE),
    .groups = "drop"
  )

write.csv(
  breadth_summary,
  "niche_breadth_bootstrap_summary.csv",
  row.names = FALSE
)

write.csv(
  optimum_summary,
  "niche_optimum_bootstrap_summary.csv",
  row.names = FALSE
)


