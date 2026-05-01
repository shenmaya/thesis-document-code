library(igraph)
library(ggplot2)
library(SmCCNet)
library(caret)
library(randomForest)
library(pheatmap)
library(tidyr)
library(RColorBrewer)
library(spls)
library(MASS)

source('functions/sparsityTuning.R')
source('functions/modulePruning.R')
source('functions/evalFeats.R')
source('functions/stblMetrics.R')

# Load data ----
omics.sets=c("protein","phospho","lipid.neg","metabolic.neg","metabolic.pos")
load('data/Multi-Omics-Data-2024-09-19.RData')
omics.pairs <- combn(omics.sets, 2)

dataType <- 'featVar'
ext <- '_default_maxsize1000'
if (dataType == 'featVar') {
  numFeats <- 500
  folder <- paste0('final/fastAuto_featVar', numFeats, ext, '/')
  DATA_DX_feat_list <- readRDS(paste0('final/data/DATA_DXremoved_featVar', numFeats, '_list.rds'))
  feats.list <- readRDS(paste0('final/data/featVar', numFeats, '_list.rds'))
} else if (dataType == 'featImb') {
  propDropVar <- 0.1
  imbRatio <- 2
  folder <- paste0('final/fastAuto_featImb', imbRatio, '_propDrop', propDropVar, ext, '/')
  DATA_DX_feat_list <- readRDS(paste0('final/data/DATA_DXremoved_featImb', imbRatio, '_propDrop', propDropVar, '_list.rds'))
  feats.list <- readRDS(paste0('final/data/featImb', imbRatio, '_propDrop', propDropVar, '_list.rds'))
} else {
  stop('Invalid `dataType`.')
}
dir.create(folder)

feats.df <- stack(feats.list)
colnames(feats.df) <- c('feature', 'omic')
genes.df <- rbind(DATA[['protein']]$DA[, c('FEATURE', 'MASTER.GENE')], DATA[['phospho']]$DA[, c('FEATURE', 'MASTER.GENE')])
colnames(genes.df) <- c('feature', 'genes')
feats.df <- merge(feats.df, genes.df, by='feature', all.x = TRUE)
nrow(feats.df)

# Basic Comparison ----
## fastAuto Consensus Clusters ----
folder <- paste0('final/fastAuto_featVar500_default_maxsize1000/')

## Omics Pairs

for (i in 1:ncol(omics.pairs)) {
  
  omic1 <- sort(omics.pairs[, i])[1]
  omic2 <- sort(omics.pairs[, i])[2]
  
  omics <- c(omic1, omic2)
  
  pair.str <- paste0(paste0(c(omic1, omic2), collapse='-'))
  cat(pair.str, '\n')
  pair.df <- read.csv(paste0(folder, 'OmicsPairs/numSubSmps1000/consens_clusts/average/', pair.str, '_average_seed42.csv'),
                      row.names = 1)
  
  for (subnetwork_j in sort(unique(pair.df$subnetwork))) {
    cat(nrow(pair.df[pair.df$subnetwork == subnetwork_j,]), ' ')
    if (length(table(pair.df[pair.df$subnetwork == subnetwork_j,]$omic)) > 1) {
      cat('multi-omic \n')
    } else {
      cat('not multi-omic \n')
    }
  }
}


## All Omics
all_df <- read.csv(paste0(folder, 'AllOmics/numSubSmps1000/consens_clusts/average/all_average_seed42.csv'), 
                   row.names = 1)
table(all_df$subnetwork)

## Our Method ----

## Omics Pairs
folder <- paste0('final/featVar500_01_05_01_OmicsPairs_CV/')

for (i in 1:ncol(omics.pairs)) {
  
  omic1 <- sort(omics.pairs[, i])[1]
  omic2 <- sort(omics.pairs[, i])[2]
  
  omics <- c(omic1, omic2)
  
  pair.str <- paste0(paste0(c(omic1, omic2), collapse='-'))
  cat(pair.str, '\n')
  pair.df <- read.csv(paste0(folder, 'cores25_run1/tables/', pair.str, '_oneminus_average.csv'),
                      row.names = 1)
  
  for (subnetwork_j in sort(unique(pair.df$subnetwork))) {
    cat(nrow(pair.df[pair.df$subnetwork == subnetwork_j,]), ' ')
    if (length(table(pair.df[pair.df$subnetwork == subnetwork_j,]$omic)) > 1) {
      cat('multi-omic \n')
    } else {
      cat('not multi-omic \n')
    }
  }
}

## All Omics
folder <- paste0('final/featVar500_01_05_01_AllOmics_CV_rand500_discrete/')

all_df <- read.csv(paste0(folder, 'cores25_run1/tables/all_oneminus_average.csv'), 
                   row.names = 1)
table(all_df$subnetwork)

# Overlap ----

for (i in 1:ncol(omics.pairs)) {
  
  omic1 <- sort(omics.pairs[, i])[1]
  omic2 <- sort(omics.pairs[, i])[2]
  
  omics <- c(omic1, omic2)
  
  pair.str <- paste0(paste0(c(omic1, omic2), collapse='-'))
  cat(pair.str, '\n')
  # our method
  pair.df1 <- read.csv(paste0('final/featVar500_01_05_01_OmicsPairs_CV/', 
                              'cores25_run1/tables/', pair.str, '_oneminus_average.csv'),
                      row.names = 1)
  # fastAuto
  pair.df2 <- read.csv(paste0('final/fastAuto_featVar500_default_maxsize1000/', 
                              'OmicsPairs/numSubSmps1000/consens_clusts/average/', pair.str, '_average_seed42.csv'),
                       row.names = 1)
  
  for (subnetwork_j in sort(unique(pair.df1$subnetwork))) {
    subnetwork1 <- pair.df1[pair.df1$subnetwork == subnetwork_j,]$feature
    
    if (nrow(pair.df2) > 0) {
      for (subnetwork_k in sort(unique(pair.df2$subnetwork))) {
        subnetwork2 <- pair.df2[pair.df2$subnetwork == subnetwork_k,]$feature
        
        cat(length(subnetwork1), '// ' , length(intersect(subnetwork1, subnetwork2)), '//', length(subnetwork2), '\n')
      }
    }
  }
}

library(pheatmap)

ours_list <- list()
fast_list <- list()
all_pairs <- c()

# 1. Collect data with safety checks for empty files
for (i in 1:ncol(omics.pairs)) {
  omic1 <- sort(omics.pairs[, i])[1]
  omic2 <- sort(omics.pairs[, i])[2]
  pair.str <- paste0(omic1, "-", omic2)
  
  path1 <- paste0('final/featVar500_01_05_01_OmicsPairs_CV/cores25_run1/tables/', pair.str, '_oneminus_average.csv')
  path2 <- paste0('final/fastAuto_featVar500_default_maxsize1000/OmicsPairs/numSubSmps1000/consens_clusts/average/', pair.str, '_average_seed42.csv')
  
  # Check if files exist AND aren't empty (size > 0)
  exists_1 <- file.exists(path1) && file.info(path1)$size > 10 # 10 bytes to account for just a header
  exists_2 <- file.exists(path2) && file.info(path2)$size > 10
  
  if(exists_1) {
    ours_list[[pair.str]] <- read.csv(path1, row.names = 1)
    
    # Even if fastAuto failed, we still want to show Our Method's clusters
    if(exists_2) {
      fast_list[[pair.str]] <- read.csv(path2, row.names = 1)
    } else {
      # Create a dummy "Empty" dataframe for fastAuto so the pair still shows up
      fast_list[[pair.str]] <- data.frame(feature=character(), subnetwork=numeric())
      cat("Note: fastAuto file is empty for", pair.str, "- showing as blank columns.\n")
    }
    all_pairs <- c(all_pairs, pair.str)
  }
}

# 2. Define Names
all_ours_names <- unlist(lapply(all_pairs, function(p) {
  subs <- unique(ours_list[[p]]$subnetwork)
  if(length(subs) > 0) paste0(p, "_O", subs) else NULL
}))

all_fast_names <- unlist(lapply(all_pairs, function(p) {
  subs <- unique(fast_list[[p]]$subnetwork)
  # If fastAuto is empty, we don't add columns for it specifically, 
  # or we can add one "Fast_None" column to show the contrast.
  if(length(subs) > 0) paste0(p, "_F", subs) else paste0(p, "_None")
}))

# 3. Initialize Master Matrix
master_mtx <- matrix(NA, nrow = length(all_ours_names), ncol = length(all_fast_names))
rownames(master_mtx) <- all_ours_names
colnames(master_mtx) <- all_fast_names

# 4. Fill the Matrix
for (p in all_pairs) {
  df1 <- ours_list[[p]]
  df2 <- fast_list[[p]]
  
  subs1 <- unique(df1$subnetwork)
  subs2 <- unique(df2$subnetwork)
  
  for (s1 in subs1) {
    row_name <- paste0(p, "_O", s1)
    feat1 <- df1[df1$subnetwork == s1, ]$feature
    
    if(length(subs2) > 0) {
      for (s2 in subs2) {
        col_name <- paste0(p, "_F", s2)
        feat2 <- df2[df2$subnetwork == s2, ]$feature
        inter <- length(intersect(feat1, feat2))
        uni   <- length(union(feat1, feat2))
        master_mtx[row_name, col_name] <- ifelse(uni == 0, 0, inter / uni)
      }
    } else {
      # Map to the "None" column with 0 overlap
      master_mtx[row_name, paste0(p, "_None")] <- 0
    }
  }
}

# 5. Plot with gray for NA (cross-pair) and white for 0 (within-pair mismatch)
pdf("final/cluster_overlap_oursVSfastAuto.pdf", width = 9, height = 7.5)
pheatmap(master_mtx, 
         main = "Master Cluster Overlap: Our Method vs fastAuto",
         cluster_rows = FALSE, cluster_cols = FALSE, 
         na_col = "#000000", 
         color = colorRampPalette(c("white", "orange", "red"))(100),
         display_numbers = TRUE,
         fontsize_row = 7, fontsize_col = 7)
dev.off()

# Mean Correlation Comparison ----

downstream_df_ourMethod <- read.csv('final/featVar500_01_05_01_OmicsPairs_CV/cores25_run1/downstream/comb_df_oneminus_average.csv')
downstream_df_fastAuto <- read.csv('final/fastAuto_featVar500_default_maxsize1000/OmicsPairs/numSubSmps1000/consens_clusts/average/downstream/comb_df.csv')

library(ggplot2)
library(dplyr)

# 1. Prepare Data
plot_data <- data.frame(
  AbsCor = c(downstream_df_ourMethod$mean_abscor, 
             downstream_df_fastAuto$mean_abscor),
  Method = c(rep("Our Method", nrow(downstream_df_ourMethod)),
             rep("FastAuto",   nrow(downstream_df_fastAuto)))
)

# 2. Calculate Means and create custom vertical offsets to prevent overlap
mu <- plot_data %>%
  group_by(Method) %>%
  summarize(grp.mean = mean(AbsCor, na.rm = TRUE)) %>%
  mutate(
    label = paste0("Mean: ", round(grp.mean, 3)),
    # Stagger the labels: Our Method at the very top (vjust=2), 
    # FastAuto slightly lower (vjust=3.5)
    text_vjust = ifelse(Method == "Our Method", 1, 3)
  )

# 3. Plot
ggplot(plot_data, aes(x = AbsCor, fill = Method)) +
  geom_histogram(aes(y = after_stat(density)), 
                 position = "identity", 
                 alpha = 0.4, 
                 bins = 15, 
                 color = "white") +
  geom_density(alpha = 0.2, color = NA) +
  
  # Colored Mean lines
  geom_vline(data = mu, aes(xintercept = grp.mean, color = Method),
             linetype = "dashed", linewidth = 1, alpha = 1, show.legend = FALSE) +
  
  # Text Labels anchored to the top (y = Inf) with staggered vertical positions
  geom_text(data = mu, aes(x = grp.mean, y = Inf, label = label, 
                           color = Method, vjust = text_vjust), 
            hjust = -0.1, 
            fontface = "bold", 
            size = 4,
            show.legend = FALSE) +
  
  scale_fill_manual(values = c("Our Method" = "#E41A1C", "FastAuto" = "#377EB8")) +
  scale_color_manual(values = c("Our Method" = "#E41A1C", "FastAuto" = "#377EB8")) +
  labs(
    title = "Comparison of Cluster Cohesion",
    subtitle = paste0("Our Method (n=", nrow(downstream_df_ourMethod), 
                      ") vs FastAuto (n=", nrow(downstream_df_fastAuto), ")"),
    x = "Mean Absolute Pairwise Correlation",
    y = "Density",
    fill = "Method"
  ) +
  # Expand Y limits so the staggered text has plenty of room
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) + 
  theme_minimal() +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )
ggsave('meanabscorr_comp.pdf', units='in', width=7, height=7)

## Round 2 ----

library(ggplot2)
library(dplyr)

mo_only <- T

# 1. Combine data into a long-format dataframe for ggplot
if (mo_only) {
  ours_subset <- downstream_df_ourMethod[downstream_df_ourMethod$multiomic,]
  FA_subset <- downstream_df_fastAuto[downstream_df_fastAuto$multiomic,]
  title_str <- "Comparison of Omics Pairs Cluster Cohesion: Multi-Omic Clusters"
  figpath <- 'meanabscorrMO_comp.pdf'
} else {
  ours_subset <- downstream_df_ourMethod
  FA_subset <- downstream_df_fastAuto
  title_str <- "Comparison of Omics Pairs Cluster Cohesion: All Clusters"
  figpath <- 'meanabscorr_comp.pdf'
}

plot_data <- data.frame(
  AbsCor = c(ours_subset$mean_abscor, FA_subset$mean_abscor),
  Method = c(rep("Our Method", nrow(ours_subset)),
             rep("FA-CC",   nrow(FA_subset)))
)

# 2. Calculate means and set staggered vertical offsets for the text
mu <- plot_data %>%
  group_by(Method) %>%
  summarize(grp.mean = mean(AbsCor, na.rm = TRUE)) %>%
  mutate(
    label = paste0("Mean: ", round(grp.mean, 3)),
    # 'Our Method' is at the very top, 'FastAuto' is pushed slightly lower
    text_vjust = ifelse(Method == "Our Method", 2, 3.8),
    text_hjust = ifelse(Method == "Our Method", -0.1, 1.1)
  )

# 3. Create the Plot
ggplot(plot_data, aes(x = AbsCor, fill = Method)) +
  # Histogram normalized to density
  geom_histogram(aes(y = after_stat(density)), 
                 position = "identity", 
                 alpha = 0.4, 
                 bins = 15, 
                 color = "white") +
  # Smoothing density curve
  geom_density(alpha = 0.2, color = NA) +
  
  # Vertical Mean Lines (Fully opaque for clarity)
  geom_vline(data = mu, aes(xintercept = grp.mean, color = Method),
             linetype = "dashed", linewidth = 1, alpha = 1, show.legend = FALSE) +
  
  # Staggered Labels anchored to the top (y = Inf)
  geom_text(data = mu, aes(x = grp.mean, y = Inf, label = label, 
                           color = Method, vjust = text_vjust, hjust = text_hjust), 
            size = 4,
            show.legend = FALSE) +
  
  # Color palette (Red for ours, Blue for FastAuto)
  scale_fill_manual(values = c("Our Method" = "#E41A1C", "FA-CC" = "#377EB8")) +
  scale_color_manual(values = c("Our Method" = "#E41A1C", "FA-CC" = "#377EB8")) +
  
  labs(
    title = title_str,
    subtitle = paste0("Our Method (n=", nrow(ours_subset), 
                      ") vs FA-CC (n=", nrow(FA_subset), ")"),
    x = "Mean Absolute Pairwise Correlation",
    y = "Density",
    fill = "Algorithm"
  ) +
  
  # Add 20% headroom at the top for the labels
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) + 
  
  theme_minimal() +
  theme(
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 14),
    panel.grid.minor = element_blank()
  )
ggsave(figpath, units='in', width=7, height=7)
