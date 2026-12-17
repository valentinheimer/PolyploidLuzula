library(tidyverse)
library(rstatix)
library(FactoMineR)
library(factoextra)
library(MASS)
library(corrplot)
library(caret)
library(vegan)
library(ggpubr)
library(patchwork)

#### 0. Setup ####
my_cols <- c("#e1b22c", "#D75452", "#31588E")
my_labs <- c("EXS", "ALP", "MUL")
set.seed(1234)
base_dir <- "/mnt/zidshare/FG_Biodiversität/Valentin/LUZALP/ALP_MUL_EXS/Morphometry"
setwd(base_dir)
dir.create("Results", showWarnings = FALSE)

#### 1. Get data ####
data_og = read.csv("Morphometric_data.csv", check.names = FALSE)
colnames(data_og)

# create dummy variable for plotting
data_og <- data_og %>%
  mutate(
    dummy = factor(case_when(
      Species == "EXS" ~ 1,
      Species == "ALP" ~ 2,
      Species == "xALPxMUL" ~ 3,
      Species == "MUL" ~ 4
    ))
  )

non_morpho = c("Sample", "Species", "Field_ID", "dummy")
seed_chars <- c("Seed_length_[mm]","Seed_width_[mm]","Ratio_length_width_seed", "Elaiosome_length_[mm]")


all_chars <- setdiff(
  colnames(data_og),
  c("Sample", "Species", "Field_ID", "dummy")
)

other_chars <- setdiff(all_chars, seed_chars)


#### 2. Run analysis hybrids ####
# exlcude seven putative backcrosses (too small sample size)
datasets = list(
list(
  name = "no_hybrids/all_characters",
  data = subset(data_og, Species != "xALPxMUL"),
  vars = all_chars
),
list(
  name = "no_hybrids/non_seed_characters",
  data = subset(data_og, Species != "xALPxMUL"),
  vars = other_chars
),
list(
  name = "no_hybrids/seed_characters",
  data = subset(data_og, Species != "xALPxMUL" & complete.cases(data_og[, seed_chars])),
  vars = seed_chars
)
)


### Descriptive statistics and data distributions ###
for (ds in datasets) {

  message("Running analysis: ", ds$name)
  
  outdir <- file.path("Results", ds$name)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  data <- ds$data
  vars <- ds$vars
  
  data <- data %>%
    mutate(
      dummy = factor(case_when(
        Species == "EXS" ~ 1,
        Species == "ALP" ~ 2,
        Species == "MUL" ~ 3
      ))
    )
  
  morpho <- data %>%
    dplyr::select(all_of(vars))
  
  # ensure numeric variables
  morpho <- morpho %>% mutate(across(everything(), ~ as.numeric(gsub(",", ".", .))))
  morpho_data <- cbind(data[non_morpho], morpho)
  
  
    # exploratory
  nrow(morpho_data)
  # 342 total observations without hybrids
  # 292 with seed characters measured
  table(morpho_data$Species)
  #     ALP      EXS      MUL  
  #     201       92       49  
  summary(morpho_data)
  colSums(is.na(morpho))

  
  morpho_data_long <- morpho_data %>%
    pivot_longer(
      cols = -c(Species, Sample, Field_ID, dummy),
      names_to = "variable",
      values_to = "value"
    )
  
  
  
  morpho_data_long$value = as.numeric(morpho_data_long$value)
  morpho_data_long$variable = as.factor(morpho_data_long$variable)
  morpho_data_long$Species = as.factor(morpho_data_long$Species)
  morpho_data_long$dummy = as.factor(morpho_data_long$dummy)
  # boxplots
  ggplot(data = morpho_data_long, aes(x = dummy, y = value, fill = dummy)) +
    geom_boxplot() +
    facet_wrap(~ variable, scales = "free") +
    scale_fill_manual(values = my_cols, labels = my_labs) +
    scale_x_discrete(labels = my_labs, name = "Species") +
    theme_bw() 
  
  # assess normality
  # Compute Shapiro-Wilk p-values per variable and group
  shapiro_results <- morpho_data_long %>%
    filter(Species != "xALPxMUL") %>%  # exclude groups with too few samples
    group_by(Species, variable) %>%
    summarise(
      p_value = shapiro.test(value)$p.value,
      .groups = "drop"
    )
  
  # Add the p-values back to your main data for plotting
  morpho_data_long <- morpho_data_long %>%
    left_join(shapiro_results, by = c("Species", "variable"))
  
  
  # Create histograms and Q-Q plots with p-values per group. For this we loop over each Group and create factetted plots.
  for (i in levels(morpho_data_long$Species)) {
    plot_dat <- morpho_data_long %>% filter(Species == i)
    
    # Histogram
    histogram <- ggplot(plot_dat, aes(x = value)) +
      geom_histogram(bins = 30, fill = "skyblue", color = "black") +
      geom_text(
        data = distinct(plot_dat, variable, p_value),
        aes(x = Inf, y = Inf, label = paste0("p = ", signif(p_value, 3))),
        hjust = 1.1, vjust = 1.5, size = 3, color = "blue"
      ) +
      facet_wrap(~ variable, scales = "free") +
      labs(title = paste("Histograms for Group:", i)) +
      theme_bw()
    
    print(histogram)
    ggsave(plot = histogram, filename = file.path(outdir, paste0("Histogram_", i, ".pdf")), width = 10, height = 8)
    
    # QQ plot
    qqplot <- ggplot(plot_dat, aes(sample = value)) +
      stat_qq() +
      stat_qq_line(color = "red") +
      geom_text(
        data = distinct(plot_dat, variable, p_value),
        aes(label = paste0("p = ", signif(p_value, 3))),
        x = 0, y = Inf,
        vjust = 1.5, hjust = 0, size = 3, color = "blue",
        inherit.aes = FALSE
      ) +
      facet_wrap(~ variable, scales = "free") +
      theme_bw() +
      labs(title = paste("QQ Plots for Group:", i),
           x = "Theoretical quantiles",
           y = "Data quantiles")
    
    print(qqplot)
    ggsave(plot = qqplot, filename = file.path(outdir, paste0("QQplot_", i, ".pdf")), width = 10, height = 8)
  }
  
  # Test for mean differences
  kruskal_results <- morpho_data_long %>%
    group_by(variable) %>%
    kruskal_test(value ~ dummy)
  kruskal_results
  
  dunn_results <- morpho_data_long %>%
    group_by(variable) %>%
    dunn_test(value ~ dummy, p.adjust.method = "bonferroni") %>%
    ungroup()
  dunn_results
  
  # add results of Dunn's test to boxplots
  dunn_plot <- dunn_results %>%
    filter(p.adj < 0.05) # keep only significant p values
  
  dunn_plot <- dunn_plot %>%
    group_by(variable) %>%
    mutate(
      y.position = max(morpho_data_long$value[morpho_data_long$variable == unique(variable)], 
                       na.rm = TRUE) +
        seq(0.05, 0.05 * n(), length.out = n())
    ) %>%
    ungroup()
  
  dunn_plot <- dunn_plot %>%
    mutate(label = p.adj.signif)
  
  boxplot_dunns = ggplot(morpho_data_long, aes(x = dummy, y = value, fill = dummy)) +
    geom_boxplot(outlier.size = 0.2) +
    stat_pvalue_manual(
      dunn_plot,
      label = "label",
      xmin = "group1",
      xmax = "group2",
      y.position = "y.position",
      tip.length = 0.01,
      size = 3,
      inherit.aes = FALSE
    ) +
    facet_wrap(~ variable, scales = "free") +
    scale_fill_manual(values = my_cols, labels = my_labs, name = "Species") +
    scale_x_discrete(labels = my_labs) +
    guides(fill = guide_legend()) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      strip.text = element_text(size = 8),
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.title = element_blank(),
      axis.ticks.length.x = unit(0, "cm")
    )
  
  print(boxplot_dunns)
  ggsave(plot = boxplot_dunns, filename = file.path(outdir, "Boxplot_dunns.pdf"), width = 10, height = 8)
  
  
  
  # Multivariate statistics
  
  # replace missing data by mean values per species
  morpho_data_imp <- morpho_data %>%
    group_by(Species) %>%
    mutate(
      across(
        where(is.numeric),
        ~ ifelse(is.na(.), mean(., na.rm = TRUE), .)
      )
    ) %>%
    ungroup()
  
  
  
  # scaling
  morpho_imp = morpho_data_imp %>% dplyr::select(-all_of(non_morpho))
  morpho_scaled <- scale(morpho_imp)
  
  # correlation
  cor_mat <- cor(morpho_scaled, method = "spearman")
  corrplot(cor_mat, 
           method = "number", 
           type = "upper", 
           tl.cex = 0.6)
  
  pdf(file.path(outdir, "Correlation_Spearman.pdf"), width = 8, height = 8)
  corrplot(cor_mat, 
           method = "number", 
           type = "upper", 
           tl.cex = 0.6)
  dev.off()
  
  # find variables pairs with Spearman's rho > 0.9
  high_corr_idx <- findCorrelation(cor_mat, cutoff = 0.9, verbose = TRUE) # none 
  
  # PCA
  pca <- PCA(morpho_scaled, graph = FALSE,  scale.unit = TRUE)
  species_PCA = as.factor(morpho_data_imp$dummy)
  (PCA_all_char_indplot<-fviz_pca_ind(pca, axes=c(1,2), repel = TRUE,labelsize = 4,pointsize=3, geom.ind = "point", pointshape = 16,
                                      col.var = "black", # Variables color
                                      col.ind = species_PCA,
                                      mean.point = FALSE,
                                      addEllipses = FALSE, # Concentration ellipses
                                      title = NULL,
                                      legend.title = "Species",
                                      axes.linetype="blank",
                                      alpha=1,
                                      xlab=paste("PC1 (",round(pca$eig[1,2], 1),"%)", sep = ""), ylab=paste("PC2 (",round(pca$eig[2,2],1),"%)", sep = "")) +
      scale_color_manual(values = my_cols, labels = my_labs) +
      guides(fill = FALSE, color = FALSE, linetype = FALSE, shape = FALSE) +
      theme_bw() +
      theme(      panel.grid.major = element_blank(),
                  panel.grid.minor = element_blank(),
                  panel.background = element_blank(),
                  axis.title = element_text(size = 12),
                  axis.text = element_text(size = 10, color = "black"),
                  legend.key = element_blank(),
                  legend.text.align = 0,
                  legend.title = element_blank(),
                  legend.text = element_blank(),
                  legend.position  = "none",
                  plot.title = element_blank()
      )
    
  )
  
  ggsave(file = file.path(outdir, "PCA_indplot.pdf"), PCA_all_char_indplot, width = 7, height= 7)  
  
  PCA_var = fviz_pca_var(pca, axes=c(1,2), repel = TRUE,labelsize = 4,pointsize=3,
                         col.var = "black", # Variables color
                         title = NULL,
                         axes.linetype="blank",
                         alpha=1,
                         xlab=paste("PC1 (",round(pca$eig[1,2], 1),"%)", sep = ""), ylab=paste("PC2 (",round(pca$eig[2,2],1),"%)", sep = "")) +
    guides(fill = FALSE, color = FALSE, linetype = FALSE, shape = FALSE) +
    theme_bw() +
    theme(      panel.grid.major = element_blank(),
                panel.grid.minor = element_blank(),
                panel.background = element_blank(),
                axis.title = element_text(size = 12),
                axis.text = element_text(size = 10, color = "black"),
                legend.key = element_blank(),
                legend.text.align = 0,
                legend.title = element_blank(),
                legend.text = element_blank(),
                legend.position  = "none",
                plot.title = element_blank()
    )
  
  ggsave(file = file.path(outdir, "PCA_variables.pdf"), PCA_var, width = 7, height= 7)  
  
  
  # combine scatter and variable plot
  PCA_plot_combined = PCA_all_char_indplot + PCA_var + plot_layout(ncol = 2)
  ggsave(file = file.path(outdir, "PCA_plot_combied.pdf"), PCA_plot_combined, width = 18, height = 9)  
  
 
  # variable contributions
  fviz_pca_var(
    pca,
    col.var = "contrib",
    gradient.cols = c("lightblue", "blue", "darkblue"),
    repel = TRUE
  )
  
  # use PERMANOVA to test for significance of morphological differentiation
  n_axes <- min(4, ncol(pca$ind$coord))
  pc_scores <- as.data.frame(pca$ind$coord[, seq_len(n_axes)])
  PERMANOVA_result = adonis2(pc_scores ~ species_PCA, method = "euclidean")
  print(PERMANOVA_result)
  write.csv(PERMANOVA_result, file = "PERMANOVA_result.csv")
  
  #LDA
  lda_model <- lda(morpho_data_imp$dummy ~ ., data = as.data.frame(morpho_scaled))
  lda_model
  
  # get eigenvalues 
  # Eigenvalues of linear discriminants
  lda_eigenvalues <- lda_model$svd^2
  
  # Proportion of variance explained
  lda_var_explained <- lda_eigenvalues / sum(lda_eigenvalues)
  
  # Optional: show as percentages
  lda_var_explained_percent <- round(lda_var_explained * 100, 1)
  lda_var_explained_percent
  
  lda_pred <- predict(lda_model)
  
  lda_df <- data.frame(
    LD1 = lda_pred$x[,1],
    LD2 = lda_pred$x[,2],
    dummy = morpho_data_imp$dummy
  )
  
  LDA_plot <- ggplot(lda_df, aes(LD1, LD2, color = dummy)) +
    geom_point(size = 3) +
    scale_color_manual(values = my_cols, labels = my_labs) +
    stat_ellipse(level = 0.95) +
    xlab(paste("LD1 (", round(lda_var_explained_percent[1], 1), "%)", sep = "")) +
    ylab(paste("LD2 (", round(lda_var_explained_percent[2], 1), "%)", sep = "")) +
    theme_bw() +  # put theme_bw first or last
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank(),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10, color = "black"),
      legend.key = element_blank(),
      legend.text.align = 0,
      legend.title = element_blank(),
      legend.text = element_blank(),
      legend.position  = "none",
      plot.title = element_blank()
    )
  
  print(LDA_plot)
  ggsave(plot = LDA_plot, filename = file.path(outdir,"LDA_scatterplot.pdf"), width = 7, height = 7)
  
  # leave-one out cross validation
  lda_cv <- lda(morpho_data_imp$dummy ~ ., 
                data = as.data.frame(morpho_scaled),
                CV = TRUE)
  
  table(morpho_data_imp$dummy, lda_cv$class)
  
  accuracy = mean(morpho_data_imp$dummy == lda_cv$class)
  accuracy
  
  write.csv(accuracy, file = file.path(outdir,"LDA_accuracy_CV.csv"))
  
  # Wilks’ Lambda Test of Discriminatory Power
  manova_fit <- manova(
    as.matrix(morpho_scaled) ~ morpho_data_imp$dummy
  )
  
  wilks = summary(manova_fit, test = "Wilks")
  wilks_sum = wilks[4]
  write.csv(wilks_sum, file = file.path(outdir,"LDA_Wilks_lambda.csv"))
  
  # discriminative characters
  lda_loadings <- as.data.frame(lda_model$scaling)
  
  # rank by absolute contribution to LD1
  lda_loadings %>%
    mutate(abs_LD1 = abs(LD1)) %>%
    arrange(desc(abs_LD1))
  
  # PCA constributions
  fviz_contrib(pca, choice = "var", axes = 1, top = 15)
  fviz_contrib(pca, choice = "var", axes = 2, top = 15)
  
  
  # 1D LDA densities
  lda_scores <- as.data.frame(lda_pred$x)
  lda_scores$dummy <- morpho_data_imp$dummy
  colnames(lda_scores)
  
  lda_densities = ggplot(lda_scores, aes(x = LD1, fill = dummy)) +
    geom_density(alpha = 0.5, color = NA) +
    geom_density(aes(color = dummy), fill = NA, linewidth = 0.5) +
    scale_color_manual(values = my_cols, labels = my_labs) +
    scale_fill_manual(values = my_cols, labels = my_labs) +
    theme_classic() +
    labs(
      x = "LD1",
      y = "Density"
    ) +
    theme(
      legend.position = "none",
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10, color = "black")
    )
  print(lda_densities)
  ggsave(plot = lda_densities, filename = file.path(outdir,"LDA_LD1_density.pdf"), width = 6, height = 4)

  ### plot variable contributions
  # Get loadings
  lda_loadings <- as.data.frame(lda_model$scaling)
  
  # Add variable names
  lda_loadings$Variable <- rownames(lda_loadings)
  
  # Take absolute contributions to LD1
  lda_contrib <- lda_loadings %>%
    mutate(LD1_abs = abs(LD1)) %>%
    arrange(desc(LD1_abs))
  
  # Optionally, take top 10 contributors
  top_contrib <- lda_contrib %>% slice_max(LD1_abs, n = 10)
  
  lda_contrib_plot <- ggplot(top_contrib, aes(x = reorder(Variable, LD1_abs), y = LD1_abs)) +
    geom_col(fill = "steelblue") +
    coord_flip() +  # horizontal bars
    labs(x = "", y = "Contribution to LD1 (absolute loadings)") +
    theme_bw() +
    theme(
      axis.text = element_text(size = 12, color = "black"),
      axis.title = element_text(size = 14)
    )
  print(lda_contrib_plot)
  ggsave(plot = lda_contrib_plot, filename = file.path(outdir,"LD1_var_contribution_barplot.pdf"), width = 7, height = 7)
  
  # lda_model$scaling contains coefficients of variables for each LD
  lda_loadings <- as.data.frame(lda_model$scaling)
  lda_loadings$Variable <- rownames(lda_loadings)
  
  # Scale arrows for plotting
  arrow_scale <- 3  # visibility
  lda_loadings <- lda_loadings %>%
    mutate(
      arrow_length = sqrt(LD1^2 + LD2^2) * arrow_scale,
      LD1_arrow = (LD1 / sqrt(LD1^2 + LD2^2)) * arrow_length,
      LD2_arrow = (LD2 / sqrt(LD1^2 + LD2^2)) * arrow_length
    )
  
  
  # plot of loadings
  contributions_plot = ggplot() + 
    geom_segment(
      data = lda_loadings,
      aes(x = 0, y = 0, xend = LD1_arrow, yend = LD2_arrow),
      arrow = arrow(length = unit(0.3, "cm")),
      color = "black"
    ) +
    geom_text(
      data = lda_loadings,
      aes(x = LD1_arrow, y = LD2_arrow, label = Variable),
      hjust = 0.5, vjust = -0.5, inherit.aes = FALSE,
      size = 4
    ) +
    xlab(paste("LD1 (", round(lda_var_explained_percent[1], 1), "%)", sep = "")) +
    ylab(paste("LD2 (", round(lda_var_explained_percent[2], 1), "%)", sep = "")) +
    theme_bw() +
    theme(
      legend.position = "none",
      axis.title = element_text(size = 12),
      panel.grid.major = element_blank(),
      axis.text = element_text(size = 10, color = "black"),
    )
  print(contributions_plot)
  ggsave(plot = contributions_plot, filename = file.path(outdir,"LDA_var_contributions_plot.pdf"), width = 7, height = 7)
  
  
  # combine scatterplot and varibale plot
  LDA_plots_combined = LDA_plot + contributions_plot + plot_layout(ncol = 2)
  ggsave(plot = LDA_plots_combined, filename = file.path(outdir,"LDA_plots_combined.pdf"), width = 18, height = 9)
  
  
  LDA_biplot_vars <- LDA_plot +
    geom_segment(
      data = lda_loadings,
      aes(x = 0, y = 0, xend = LD1_arrow, yend = LD2_arrow),
      arrow = arrow(length = unit(0.3, "cm")),
      color = "black"
    ) +
    geom_text(
      data = lda_loadings,
      aes(x = LD1_arrow, y = LD2_arrow, label = Variable),
      hjust = 0.5, vjust = -0.5, inherit.aes = FALSE,
      size = 4
    ) 
  print(LDA_biplot_vars)
  ggsave(plot = LDA_biplot_vars, filename = file.path(outdir,"LDA_biplot_vars.pdf"), width = 7, height = 7)
  
}





#### 3. Run final analyses for figure ####
name = "Figures"
data = subset(data_og, Species != "xALPxMUL")
vars = other_chars

outdir <- file.path("Results", name)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)


data <- data %>%
  mutate(
    dummy = factor(case_when(
      Species == "EXS" ~ 1,
      Species == "ALP" ~ 2,
      Species == "MUL" ~ 3
    ))
  )

morpho <- data %>%
  dplyr::select(all_of(vars))

# ensure numeric variables
morpho <- morpho %>% mutate(across(everything(), ~ as.numeric(gsub(",", ".", .))))
morpho_data <- cbind(data[non_morpho], morpho)


# exploratory
nrow(morpho_data)
# 347 total observations
table(morpho_data$Species)
#     ALP      EXS      MUL  
#     201       92       49 
summary(morpho_data)
colSums(is.na(morpho))


morpho_data_long <- morpho_data %>%
  pivot_longer(
    cols = -c(Species, Sample, Field_ID, dummy),
    names_to = "variable",
    values_to = "value"
  )



morpho_data_long$value = as.numeric(morpho_data_long$value)
morpho_data_long$variable = as.factor(morpho_data_long$variable)
morpho_data_long$Species = as.factor(morpho_data_long$Species)
morpho_data_long$dummy = as.factor(morpho_data_long$dummy)

#keep relevant predictors (significantly different among species)
morpho_data_long_relevant = morpho_data_long %>%
  filter(variable %in% c("Anther_filament_ratio", "Basal_leaf_width_[mm]", "Perigon_margin_width_[mm]", "Teeth_per_mm_leaf_margin"))
# boxplots
ggplot(data = morpho_data_long_relevant, aes(x = dummy, y = value, fill = dummy)) +
  geom_boxplot() +
  facet_wrap(~ variable, scales = "free") +
  scale_fill_manual(values = my_cols, labels = my_labs) +
  scale_x_discrete(labels = my_labs, name = "Species") +
  theme_bw() 

# Test for mean differences
kruskal_results <- morpho_data_long_relevant %>%
  group_by(variable) %>%
  kruskal_test(value ~ dummy)
kruskal_results

dunn_results <- morpho_data_long_relevant %>%
  group_by(variable) %>%
  dunn_test(value ~ dummy, p.adjust.method = "bonferroni") %>%
  ungroup()
dunn_results

# add results of Dunn's test to boxplots
dunn_plot <- dunn_results %>%
  filter(p.adj < 0.05) # keep only significant p values

dunn_plot <- dunn_plot %>%
  group_by(variable) %>%
  mutate(
    y.position = max(morpho_data_long_relevant$value[morpho_data_long_relevant$variable == unique(variable)], 
                     na.rm = TRUE) +
      seq(0.05, 0.05 * n(), length.out = n())
  ) %>%
  ungroup()

dunn_plot <- dunn_plot %>%
  mutate(label = p.adj.signif)

boxplot_dunns = ggplot(
  morpho_data_long_relevant,
  aes(x = dummy, y = value, fill = dummy)
) +
  geom_boxplot(outlier.size = 0.2) +
  stat_pvalue_manual(
    dunn_plot,
    label = "label",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.01,
    size = 3,
    inherit.aes = FALSE
  ) +
  facet_wrap(~ variable, scales = "free", nrow = 1) +
  scale_fill_manual(values = my_cols, labels = my_labs, name = "Species") +
  scale_x_discrete(labels = my_labs) +
  guides(fill = guide_legend()) +
  theme_bw() +
  theme(
    legend.position = "left",
    strip.text = element_text(size = 9, color = "black"),
    axis.text.y = element_text(color = "black"),
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.title = element_blank(),
    axis.ticks.length.x = unit(0, "cm")
  )

print(boxplot_dunns)
ggsave(plot = boxplot_dunns, filename = file.path(outdir, "Boxplot_dunns.pdf"), width = 8, height = 6)



# Multivariate statistics

# replace missing data by mean values per species
morpho_data_imp <- morpho_data %>%
  group_by(Species) %>%
  mutate(
    across(
      where(is.numeric),
      ~ ifelse(is.na(.), mean(., na.rm = TRUE), .)
    )
  ) %>%
  ungroup()



# scaling
morpho_imp = morpho_data_imp %>% dplyr::select(-all_of(non_morpho))
morpho_scaled <- scale(morpho_imp)

# correlation
cor_mat <- cor(morpho_scaled, method = "spearman")
corrplot(cor_mat, 
         method = "color", 
         type = "upper", 
         tl.cex = 0.6)

pdf(file.path(outdir, "Correlation_Spearman.pdf"), width = 8, height = 8)
corrplot(cor_mat, 
         method = "color", 
         type = "upper", 
         tl.cex = 0.6)
dev.off()

# find variables pairs with Spearman's rho > 0.9
high_corr_idx <- findCorrelation(cor_mat, cutoff = 0.9, verbose = TRUE) # none 

# PCA
pca <- PCA(morpho_scaled, graph = FALSE,  scale.unit = TRUE)
species_PCA = as.factor(morpho_data_imp$dummy)
(PCA_all_char_indplot<-fviz_pca_ind(pca, axes=c(1,2), repel = TRUE,labelsize = 4,pointsize=3, geom.ind = "point", pointshape = 16,
                                    col.var = "black", # Variables color
                                    col.ind = species_PCA,
                                    mean.point = FALSE,
                                    addEllipses = FALSE, # Concentration ellipses
                                    title = NULL,
                                    legend.title = "Species",
                                    axes.linetype="blank",
                                    alpha=1,
                                    xlab=paste("PC1 (",round(pca$eig[1,2], 1),"%)", sep = ""), ylab=paste("PC2 (",round(pca$eig[2,2],1),"%)", sep = "")) +
    scale_color_manual(values = my_cols, labels = my_labs) +
    guides(fill = FALSE, color = FALSE, linetype = FALSE, shape = FALSE) +
    theme_bw() +
    theme(      panel.grid.major = element_blank(),
                panel.grid.minor = element_blank(),
                panel.background = element_blank(),
                axis.title = element_text(size = 12),
                axis.text = element_text(size = 10, color = "black"),
                legend.key = element_blank(),
                legend.text.align = 0,
                legend.title = element_blank(),
                legend.text = element_blank(),
                legend.position  = "none",
                plot.title = element_blank()
    )
  
)

ggsave(file = file.path(outdir, "PCA_indplot.pdf"), PCA_all_char_indplot, width = 7, height= 7)  

PCA_var = fviz_pca_var(pca, axes=c(1,2), repel = TRUE,labelsize = 4,pointsize=3,
                       col.var = "black", # Variables color
                       title = NULL,
                       axes.linetype="blank",
                       alpha=1,
                       xlab=paste("PC1 (",round(pca$eig[1,2], 1),"%)", sep = ""), ylab=paste("PC2 (",round(pca$eig[2,2],1),"%)", sep = "")) +
  guides(fill = FALSE, color = FALSE, linetype = FALSE, shape = FALSE) +
  theme_bw() +
  theme(      panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              panel.background = element_blank(),
              axis.title = element_text(size = 12),
              axis.text = element_text(size = 10, color = "black"),
              legend.key = element_blank(),
              legend.text.align = 0,
              legend.title = element_blank(),
              legend.text = element_blank(),
              legend.position  = "none",
              plot.title = element_blank()
  )

ggsave(file = file.path(outdir, "PCA_variables.pdf"), PCA_var, width = 7, height= 7)  


# combine scatter and variable plot
PCA_plot_combined = PCA_all_char_indplot + PCA_var + plot_layout(ncol = 2)
ggsave(file = file.path(outdir, "PCA_plot_combied.pdf"), PCA_plot_combined, width = 18, height = 9)  

# PCA constributions
fviz_contrib(pca, choice = "var", axes = 1, top = 15)
fviz_contrib(pca, choice = "var", axes = 2, top = 15)



# variable contributions
fviz_pca_var(
  pca,
  col.var = "contrib",
  gradient.cols = c("lightblue", "blue", "darkblue"),
  repel = TRUE
)

# use PERMANOVA to test for significance of morphological differentiation
n_axes <- min(4, ncol(pca$ind$coord))
pc_scores <- as.data.frame(pca$ind$coord[, seq_len(n_axes)])
PERMANOVA_result = adonis2(pc_scores ~ species_PCA, method = "euclidean")
print(PERMANOVA_result)
write.csv(PERMANOVA_result, file = "PERMANOVA_result.csv")



#LDA
lda_model <- lda(morpho_data_imp$dummy ~ ., data = as.data.frame(morpho_scaled))
lda_model

# get eigenvalues 
# Eigenvalues of linear discriminants
lda_eigenvalues <- lda_model$svd^2

# Proportion of variance explained
lda_var_explained <- lda_eigenvalues / sum(lda_eigenvalues)

# Optional: show as percentages
lda_var_explained_percent <- round(lda_var_explained * 100, 1)
lda_var_explained_percent

lda_pred <- predict(lda_model)

lda_df <- data.frame(
  LD1 = lda_pred$x[,1],
  LD2 = lda_pred$x[,2],
  dummy = morpho_data_imp$dummy
)
# leave-one out cross validation
lda_cv <- lda(morpho_data_imp$dummy ~ ., 
              data = as.data.frame(morpho_scaled),
              CV = TRUE)

table(morpho_data_imp$dummy, lda_cv$class)

accuracy = mean(morpho_data_imp$dummy == lda_cv$class)
accuracy

write.csv(accuracy, file = file.path(outdir,"LDA_accuracy_CV.csv"))


# Wilks’ Lambda Test of Discriminatory Power
manova_fit <- manova(
  as.matrix(morpho_scaled) ~ morpho_data_imp$dummy
)

wilks = summary(manova_fit, test = "Wilks")
wilks_sum = wilks[4]
write.csv(wilks_sum, file = file.path(outdir,"LDA_Wilks_lambda.csv"))

# discriminative characters
lda_loadings <- as.data.frame(lda_model$scaling)

# rank by absolute contribution to LD1
lda_loadings %>%
  mutate(abs_LD1 = abs(LD1)) %>%
  arrange(desc(abs_LD1))

LDA_plot <- ggplot(lda_df, aes(LD1, LD2, color = dummy)) +
  geom_point(size = 3) +
  scale_color_manual(values = my_cols, labels = my_labs) +
  stat_ellipse(level = 0.95) +
  xlab(paste("LD1 (", round(lda_var_explained_percent[1], 1), "%)", sep = "")) +
  ylab(paste("LD2 (", round(lda_var_explained_percent[2], 1), "%)", sep = "")) +
  theme_bw() +  # put theme_bw first or last
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 10, color = "black"),
    legend.key = element_blank(),
    legend.text.align = 0,
    legend.title = element_blank(),
    legend.text = element_blank(),
    legend.position  = "none",
    plot.title = element_blank()
  )

print(LDA_plot)
ggsave(plot = LDA_plot, filename = file.path(outdir,"LDA_scatterplot.pdf"), width = 7, height = 7)




# 1D LDA densities
lda_scores <- as.data.frame(lda_pred$x)
lda_scores$dummy <- morpho_data_imp$dummy
colnames(lda_scores)

lda_density_top <- ggplot(lda_scores, aes(x = LD1, fill = dummy, color = dummy)) +
  geom_density(alpha = 0.4, linewidth = 0.6) +
  scale_fill_manual(values = my_cols, labels = my_labs) +
  scale_color_manual(values = my_cols, labels = my_labs) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.title.x = element_blank(),
    panel.grid = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x  = element_blank(),
    axis.text.y  = element_blank(),
    axis.ticks   = element_blank(),
    plot.margin = margin(0, 0, 0, 0)
  )
ggsave(plot = lda_density_top, filename = file.path(outdir,"LDA_LD1_density.pdf"), width = 6, height = 4)

lda_density_right <- ggplot(lda_scores, aes(x = LD2, fill = dummy, color = dummy)) +
  geom_density(alpha = 0.4, linewidth = 0.6) +
  coord_flip() +
  scale_fill_manual(values = my_cols, labels = my_labs) +
  scale_color_manual(values = my_cols, labels = my_labs) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    panel.grid = element_blank(),
    axis.text.x  = element_blank(),
    axis.text.y  = element_blank(),
    axis.ticks   = element_blank(),
    plot.margin = margin(0, 0, 0, 0)
  )
# clean LDA scatterplot
LDA_scatter_clean <- LDA_plot +
  theme(
    plot.margin = margin(0, 0, 0, 0)
  )

LDA_with_marginals <-
  lda_density_top +
  plot_spacer() + 
  LDA_scatter_clean +
  lda_density_right +
  plot_layout(
    ncol = 2,
    nrow = 2,
    widths  = c(5, 1),
    heights = c(1, 5)
  )

print(LDA_with_marginals)

ggsave(
  file.path(outdir, "LDA_scatter_with_marginal_densities.pdf"),
  LDA_with_marginals,
  width = 8,
  height = 8
)



### plot variable contributions
# Get loadings
lda_loadings <- as.data.frame(lda_model$scaling)

# Add variable names
lda_loadings$Variable <- rownames(lda_loadings)

# Take absolute contributions to LD1
lda_contrib <- lda_loadings %>%
  mutate(LD1_abs = abs(LD1)) %>%
  arrange(desc(LD1_abs))

# Optionally, take top 10 contributors
top_contrib <- lda_contrib %>% slice_max(LD1_abs, n = 10)

lda_contrib_plot <- ggplot(top_contrib, aes(x = reorder(Variable, LD1_abs), y = LD1_abs)) +
  geom_col(fill = "steelblue") +
  coord_flip() +  # horizontal bars
  labs(x = "", y = "Contribution to LD1 (absolute loadings)") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 8, color = "black"),
    axis.title = element_text(size = 10)
  )
print(lda_contrib_plot)
ggsave(plot = lda_contrib_plot, filename = file.path(outdir,"LD1_var_contribution_barplot.pdf"), width = 7, height = 7)

# lda_model$scaling contains coefficients of variables for each LD
lda_loadings <- as.data.frame(lda_model$scaling)
lda_loadings$Variable <- rownames(lda_loadings)

# Scale arrows for plotting
arrow_scale <- 3  # visibility
lda_loadings <- lda_loadings %>%
  mutate(
    arrow_length = sqrt(LD1^2 + LD2^2) * arrow_scale,
    LD1_arrow = (LD1 / sqrt(LD1^2 + LD2^2)) * arrow_length,
    LD2_arrow = (LD2 / sqrt(LD1^2 + LD2^2)) * arrow_length
  )


# plot of loadings
contributions_plot = ggplot() + 
  geom_segment(
    data = lda_loadings,
    aes(x = 0, y = 0, xend = LD1_arrow, yend = LD2_arrow),
    arrow = arrow(length = unit(0.3, "cm")),
    color = "black"
  ) +
  geom_text(
    data = lda_loadings,
    aes(x = LD1_arrow, y = LD2_arrow, label = Variable),
    hjust = 0.5, vjust = -0.5, inherit.aes = FALSE,
    size = 4
  ) +
  xlab(paste("LD1 (", round(lda_var_explained_percent[1], 1), "%)", sep = "")) +
  ylab(paste("LD2 (", round(lda_var_explained_percent[2], 1), "%)", sep = "")) +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.title = element_text(size = 12),
    panel.grid = element_blank(),
    axis.text = element_text(size = 10, color = "black"),
  )
print(contributions_plot)
ggsave(plot = contributions_plot, filename = file.path(outdir,"LDA_var_contributions_plot.pdf"), width = 7, height = 7)

# combine scatterplot and varibale plot
LDA_plots_combined = LDA_plot + contributions_plot + plot_layout(ncol = 2)
ggsave(plot = LDA_plots_combined, filename = file.path(outdir,"LDA_plots_combined.pdf"), width = 18, height = 9)


# both on one plot 
LDA_biplot_vars <- LDA_plot +
  geom_segment(
    data = lda_loadings,
    aes(x = 0, y = 0, xend = LD1_arrow, yend = LD2_arrow),
    arrow = arrow(length = unit(0.3, "cm")),
    color = "black"
  ) +
  geom_text(
    data = lda_loadings,
    aes(x = LD1_arrow, y = LD2_arrow, label = Variable),
    hjust = 0.5, vjust = -0.5, inherit.aes = FALSE,
    size = 4
  ) 
print(LDA_biplot_vars)
ggsave(plot = LDA_biplot_vars, filename = file.path(outdir,"LDA_biplot_vars.pdf"), width = 7, height = 7)






### boxplot of relevant seed characters ###
name = "Figures"
data = subset(data_og, Species != "xALPxMUL" & complete.cases(data_og[,seed_chars])) # 292 samples with seed measurements
vars = seed_chars

outdir <- file.path("Results", name)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)


data <- data %>%
  mutate(
    dummy = factor(case_when(
      Species == "EXS" ~ 1,
      Species == "ALP" ~ 2,
      Species == "MUL" ~ 3
    ))
  )

morpho <- data %>%
  dplyr::select(all_of(vars))

# ensure numeric variables
morpho <- morpho %>% mutate(across(everything(), ~ as.numeric(gsub(",", ".", .))))
morpho_data <- cbind(data[non_morpho], morpho)


# exploratory
nrow(morpho_data)
# 292 with seeds
table(morpho_data$Species)
#     ALP      EXS      MUL  
#     169       77       46 
summary(morpho_data)
colSums(is.na(morpho))


morpho_data_long <- morpho_data %>%
  pivot_longer(
    cols = -c(Species, Sample, Field_ID, dummy),
    names_to = "variable",
    values_to = "value"
  )



morpho_data_long$value = as.numeric(morpho_data_long$value)
morpho_data_long$variable = as.factor(morpho_data_long$variable)
morpho_data_long$Species = as.factor(morpho_data_long$Species)
morpho_data_long$dummy = as.factor(morpho_data_long$dummy)

#keep relevant predictors (significantly different among species)
morpho_data_long_relevant = morpho_data_long %>%
  filter(variable %in% c("Elaiosome_length_[mm]", "Seed_length_[mm]"))
# boxplots
ggplot(data = morpho_data_long_relevant, aes(x = dummy, y = value, fill = dummy)) +
  geom_boxplot() +
  facet_wrap(~ variable, scales = "free") +
  scale_fill_manual(values = my_cols, labels = my_labs) +
  scale_x_discrete(labels = my_labs, name = "Species") +
  theme_bw() 

# Test for mean differences
kruskal_results <- morpho_data_long_relevant %>%
  group_by(variable) %>%
  kruskal_test(value ~ dummy)
kruskal_results

dunn_results <- morpho_data_long_relevant %>%
  group_by(variable) %>%
  dunn_test(value ~ dummy, p.adjust.method = "bonferroni") %>%
  ungroup()
dunn_results

# add results of Dunn's test to boxplots
dunn_plot <- dunn_results %>%
  filter(p.adj < 0.05) # keep only significant p values

dunn_plot <- dunn_plot %>%
  group_by(variable) %>%
  mutate(
    y.position = max(morpho_data_long_relevant$value[morpho_data_long_relevant$variable == unique(variable)], 
                     na.rm = TRUE) +
      seq(0.05, 0.05 * n(), length.out = n())
  ) %>%
  ungroup()

dunn_plot <- dunn_plot %>%
  mutate(label = p.adj.signif)

boxplot_dunns_seed = ggplot(
  morpho_data_long_relevant,
  aes(x = dummy, y = value, fill = dummy)
) +
  geom_boxplot(outlier.size = 0.2) +
  stat_pvalue_manual(
    dunn_plot,
    label = "label",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.01,
    size = 3,
    inherit.aes = FALSE
  ) +
  facet_wrap(~ variable, scales = "free", nrow = 1) +
  scale_fill_manual(values = my_cols, labels = my_labs, name = "Species") +
  scale_x_discrete(labels = my_labs) +
  guides(fill = guide_legend()) +
  theme_bw() +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 8, color = "black"),
    axis.text.y = element_text(color = "black"),
    panel.grid = element_blank(),
    axis.text.x = element_blank(),
    axis.title = element_blank(),
    axis.ticks.length.x = unit(0, "cm")
  )

print(boxplot_dunns_seed)
ggsave(plot = boxplot_dunns_seed, filename = file.path(outdir, "Boxplot_dunns_seed.pdf"), width = 8, height = 6)



### combine all relevant plots ###
# reduce plot margins
tight_theme <- theme(
  plot.margin = margin(4, 2, 2, 2),  # top, right, bottom, left
  legend.position = "none"
)

LDA_with_marginals   <- LDA_with_marginals + tight_theme
boxplot_dunns        <- boxplot_dunns  + theme(plot.margin = margin(80, 2, 2, 2), legend.position = "none" )
lda_contrib_plot   <- lda_contrib_plot   + theme(plot.margin = margin(2, 2, 2, 40), legend.position = "none" )
boxplot_dunns_seed   <- boxplot_dunns_seed   + theme(plot.margin = margin(40, 2, 2, 2) )


final_plot <-
  LDA_with_marginals |
  (
    (
      (lda_contrib_plot | boxplot_dunns_seed)
    ) /
    boxplot_dunns
  ) +
  plot_layout(
    widths  = c(1, 1.6),
    heights = c(1, 1)
  )


ggsave(
  file.path("Results", "Figures", "Final_combined_figure.pdf"),
  final_plot,
  width = 20,
  height = 10
)


### for contributions plot

final_plot <-
  LDA_with_marginals |
  (
      (
        (lda_contrib_plot | boxplot_dunns_seed) +
          plot_layout(widths = c(0.7, 1.3))
      )  /
        boxplot_dunns
  ) +
  plot_layout(
    widths  = c(1, 1.6),
    heights = c(1, 1)
  )


ggsave(
  file.path("Results", "Figures", "Final_combined_figure_contributions.pdf"),
  final_plot,
  width = 20,
  height = 10
)


