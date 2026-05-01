library(igraph)
library(SmCCNet)
library(caret)
library(randomForest)
library(pheatmap)
library(tidyr)
library(RColorBrewer)
library(spls)
library(MASS)
library(dplyr)

source('functions/sparsityTuning.R')
source('functions/modulePruning.R')
source('functions/runAnalysis.R')
source('functions/downstream.R')
source('functions/egeneMetrics.R')
source('functions/vizNetworks.R')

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

# Omics Pairs ----
# Run fastAutoSmCCNet on each omics pair 
dir.create(paste0(folder, 'OmicsPairs/'))

seed <- 42
# set maximum subnetwork size to be 1000
max_size <- 1000
# set number of subsamples to be recommended 1000
numSubSmp <- 1000
# other arguments are left as default

numsubsmp_folder <- paste0(folder, 'OmicsPairs/numSubSmps', numSubSmp, '/')
dir.create(numsubsmp_folder)

seed <- 1
t0_outer <- Sys.time()
for (run in 1:10) {
  t0 <- Sys.time()
  mainfolder <- paste0(numsubsmp_folder, 'run', run, '/')
  dir.create(mainfolder)
  for (i in 1:ncol(omics.pairs)) {
    
    omic1 <- sort(omics.pairs[, i])[1]
    omic2 <- sort(omics.pairs[, i])[2]
    
    omics <- c(omic1, omic2)
    
    pair.str <- paste0(paste0(c(omic1, omic2), collapse='-'))
    print(pair.str)
    
    folderpath <- paste0(mainfolder, pair.str, '/')
    dir.create(folderpath)
    
    sink(paste0(folderpath,"/", pair.str, "-screen-output-",Sys.Date(),".txt"))
    print(pair.str)
    print(paste0('seed ', seed))
    
    X1 <- DATA[[omic1]]$RES[feats.list[[omic1]], ]
    X2 <- DATA[[omic2]]$RES[feats.list[[omic2]], ]
    
    if ((omic1 == 'lipid.pos') | (omic2 == 'lipid.pos')) {
      samples <- intersect(colnames(X1), colnames(X2))
      X1 <- X1[, samples]
      X2 <- X2[, samples]
      Y <- meta.samples[samples,"DX",drop=F]
    } else {
      Y <- meta.samples[,"DX",drop=F]
    }
    paste0(length(feats.list[[omic1]]), ' + ', length(feats.list[[omic2]]), ' feats')
    
    X <- list()
    X[[paste0('X', omic1)]] <- scale(t(X1))
    X[[paste0('X', omic2)]] <- scale(t(X2))
    # preprocessing done ahead of time so preprocess = FALSE
    
    dir.create(folderpath)
    system.time(result <- fastAutoSmCCNet(X = X, Y = as.factor(as.matrix(Y,drop=F)), 
                                          subSampNum = numSubSmp, DataType=omics,
                                          max_size = max_size,
                                          saving_dir = folderpath,
                                          seed = seed))
    sink()
    save(X,Y,result,folderpath,file=paste0(folderpath, pair.str, "-result-",Sys.Date(),".RData"))
    seed <- seed+1
  }
  t1 <- Sys.time()
  print(t1-t0)
}
t1_outer <- Sys.time()
print(t1_outer-t0_outer)

## Collect subnetworks ----
# t0_outer <- Sys.time()
for (run in 1:10) {
  mainfolder <- paste0(numsubsmp_folder, 'run', run, '/')
  
  omicsModulesPrunedFeats <- list()
  for (i in 1:ncol(omics.pairs)) {
    
    omic1 <- sort(omics.pairs[, i])[1]
    omic2 <- sort(omics.pairs[, i])[2]
    
    omics <- c(omic1, omic2)
    
    pair.str <- paste0(paste0(c(omic1, omic2), collapse='-'))
    print(pair.str)
    
    omicsModulesPrunedFeats[[pair.str]] <- list()
    
    folderpath <- paste0(mainfolder, pair.str, '/')
    
    allfiles <- list.files(folderpath)
    subnetworkfiles <- allfiles[grepl("^size", allfiles)]
    
    if (length(subnetworkfiles) > 0) {
      for (j in 1:length(subnetworkfiles)) {
        subnetworkfile <- subnetworkfiles[j]
        load(paste0(folderpath, subnetworkfile))
        omicsModulesPrunedFeats[[pair.str]][[j]] <- rownames(M)
        cat(length(rownames(M)), ' ')
      }
      cat('\n')
    }
  }
  saveRDS(omicsModulesPrunedFeats, paste0(mainfolder, 'SmCCNetPrunedModulesFeats.rds'))
  
  ## Save tables ----
  omicsModulesPrunedFeats <- readRDS(paste0(mainfolder, 'SmCCNetPrunedModulesFeats.rds'))
  unlist(lapply(omicsModulesPrunedFeats, length))
  dir.create(paste0(mainfolder, 'tables/'))
  
  for (pair.str in names(omicsModulesPrunedFeats)) {
    omic1 <- strsplit(pair.str, '-')[[1]][1]
    omic2 <- strsplit(pair.str, '-')[[1]][2]
    omictypes <- c()
    feats <- c()
    genes <- c()
    subnetwork_idxs <- c()
    if (length(omicsModulesPrunedFeats[[pair.str]]) > 0) {
      for (subnetwork_j in 1:length(omicsModulesPrunedFeats[[pair.str]])) {
        subnetwork <- omicsModulesPrunedFeats[[pair.str]][[subnetwork_j]]
        subnetwork_idxs <- c(subnetwork_idxs, rep(subnetwork_j, length(subnetwork)))
        
        omic1_feats <- intersect(rownames(DATA[[omic1]]$DA), subnetwork)
        omic2_feats <- intersect(rownames(DATA[[omic2]]$DA), subnetwork)
        subnetwork <- c(omic1_feats, omic2_feats)
        feats <- c(feats, subnetwork)
        
        omictypes <- c(omictypes, c(rep(omic1, length(omic1_feats)), rep(omic2, length(omic2_feats))))
        
        genes_pair <- c()
        if (omic1 %in% c('protein', 'phospho')) {
          genes_pair <- c(genes_pair, DATA[[omic1]]$DA[omic1_feats,]$MASTER.GENE)
        } else {
          genes_pair <- c(genes_pair, rep(NA, length(omic1_feats)))
        }
        if (omic2 %in% c('protein', 'phospho')) {
          genes_pair <- c(genes_pair, DATA[[omic2]]$DA[omic2_feats,]$MASTER.GENE)
        } else {
          genes_pair <- c(genes_pair, rep(NA, length(omic2_feats)))
        }
        genes <- c(genes, genes_pair)
      }
      pair.str.df <- data.frame('omic'=omictypes,
                                'feature'=feats,
                                'genes'=genes,
                                'subnetwork'=subnetwork_idxs)
      write.csv(pair.str.df, paste0(mainfolder, 'tables/', pair.str, '.csv'))
    }
  }

  ## Enrichment Analysis ----
  pair.str_tests <- c()
  subnet_tests <- c()
  subnetlen_tests <- c()
  pval_tests <- c()
  oddsratio_tests <- c()
  for (i in 1:ncol(omics.pairs)) {
    omic1 <- sort(omics.pairs[, i])[1]
    omic2 <- sort(omics.pairs[, i])[2]
    
    pair.str <- paste0(c(omic1, omic2), collapse='-')
    print(pair.str)
    
    # omic1.feats <- feats.list[[omic1]]
    # omic2.feats <- feats.list[[omic2]]
    omic1.feats <- rownames(DATA[[omic1]]$RES)
    omic2.feats <- rownames(DATA[[omic2]]$RES)
    pair.feats <- c(omic1.feats, omic2.feats)
    
    omic1.adjpvals <- DATA[[omic1]]$DA[omic1.feats,]$p.fdr
    # names(omic1.adjpvals) <- omic1.feats
    omic2.adjpvals <- DATA[[omic2]]$DA[omic2.feats,]$p.fdr
    # names(omic2.adjpvals) <- omic2.feats
    pair.adjpvals <- c(omic1.adjpvals, omic2.adjpvals)
    pair.adjpvals.signif <- (pair.adjpvals < 0.1)
    pair.adjpvals.signif <- factor(pair.adjpvals.signif, levels = c(TRUE, FALSE))
    
    if (length(omicsModulesPrunedFeats[[pair.str]]) > 0) {
      for (subnetwork_j in 1:length(omicsModulesPrunedFeats[[pair.str]])) {
        subnetwork_j_feats <- omicsModulesPrunedFeats[[pair.str]][[subnetwork_j]]
        if (length(subnetwork_j_feats) > 5) {
          print(paste0('subnetwork ', subnetwork_j, ': ', length(subnetwork_j_feats)))
          pair.feats.subnet <- (pair.feats %in% subnetwork_j_feats)
          pair.feats.subnet <- factor(pair.feats.subnet, levels = c(TRUE, FALSE))
          
          pair.subnet.contmx <- table(pair.feats.subnet, pair.adjpvals.signif)
          print(pair.subnet.contmx)
          fish.test <- fisher.test(pair.subnet.contmx, alternative='greater')
          print(fish.test)
          
          pair.str_tests <- c(pair.str_tests, pair.str)
          subnet_tests <- c(subnet_tests, subnetwork_j)
          subnetlen_tests <- c(subnetlen_tests, length(subnetwork_j_feats))
          pval_tests <- c(pval_tests, fish.test$p.value)
          oddsratio_tests <- c(oddsratio_tests, fish.test$estimate)
        }
      }
    }
    print('============')
  }
  
  fish.df <- data.frame('pair'=pair.str_tests,
                        'subnet'=subnet_tests,
                        'numfeats'=subnetlen_tests,
                        'pval'=round(pval_tests, 4),
                        'OR'=round(oddsratio_tests, 4))
  fish.df
  dir.create(paste0(mainfolder, 'enrichment/'))
  write.csv(fish.df, paste0(mainfolder, 'enrichment/fish_df_fastAuto.csv'))
  
  
  # # Combined
  # comb.df <- cbind(perm.df, fish.df[, c('pval', 'OR')])
  # colnames(comb.df) <- c(colnames(comb.df)[1:3], 'perm_pval', 'perm_stat', 'enrich_pval', 'enrich_OR')
  # comb.df$enrich_pval <- round(comb.df$enrich_pval, 4)
  # comb.df$enrich_OR <- round(comb.df$enrich_OR, 4)
  # dir.create(paste0(mainfolder, 'combined/'))
  # write.csv(comb.df, paste0(mainfolder, 'combined/comb_df_fastAuto.csv'))
  
}
# t1_outer <- Sys.time()
# print(t1_outer - t0_outer)


# All omics ----
# Run fastAutoSmCCNet on all omics
seed <- 42
# set maximum subnetwork size to be 1000
max_size <- 1000
# set number of subsamples to be recommended 1000
numSubSmp <- 1000
# other arguments are left as default

X <- list()
for (omic in omics.sets) {
  X[[paste0('X', omic)]] <- scale(t(DATA[[omic]]$RES[feats.list[[omic]], ]))
}
Y <- meta.samples[,"DX",drop=F]

numSubSmp <- 1000
numsubsmp_folder <- paste0(folder, 'AllOmics/numSubSmps', numSubSmp, '/')
dir.create(paste0(folder, 'AllOmics/'))
dir.create(numsubsmp_folder)

seed <- 1
t0_outer <- Sys.time()
for (run in 1:10) {
  t0 <- Sys.time()
  mainfolder <- paste0(numsubsmp_folder, 'run', run, '/')
  dir.create(mainfolder)
  
  sink(paste0(mainfolder,"/", "all-screen-output-",Sys.Date(),".txt"))
  print(paste0('seed ', seed))
  
  system.time(result <- fastAutoSmCCNet(X = X, Y = as.factor(as.matrix(Y,drop=F)), 
                                        subSampNum = numSubSmp, DataType=omics.sets,
                                        max_size = max_size,
                                        saving_dir = mainfolder,
                                        seed = seed))
  sink()
  save(X,Y,result,mainfolder,file=paste0(mainfolder, 'all', "-result-",Sys.Date(),".RData"))
  seed <- seed+1
  t1 <- Sys.time()
  print(t1-t0)
}
t1_outer <- Sys.time()
print(t1_outer-t0_outer)

## Collect subnetworks ----
for (run in 1:10) {
  cat('run', run, '\n')
  mainfolder <- paste0(numsubsmp_folder, 'run', run, '/')
  
  allfiles <- list.files(mainfolder)
  subnetworkfiles <- allfiles[grepl("^size", allfiles)]
  
  omicsModulesPrunedFeats <- list()
  if (length(subnetworkfiles) > 0) {
    for (j in 1:length(subnetworkfiles)) {
      subnetworkfile <- subnetworkfiles[j]
      load(paste0(mainfolder, subnetworkfile))
      omicsModulesPrunedFeats[['all']][[j]] <- rownames(M)
      cat(length(rownames(M)), ' ')
    }
    cat('\n')
  }
  saveRDS(omicsModulesPrunedFeats, paste0(mainfolder, 'SmCCNetPrunedModulesFeats.rds'))
  
  ## Save tables ----
  omicsModulesPrunedFeats <- readRDS(paste0(mainfolder, 'SmCCNetPrunedModulesFeats.rds'))
  unlist(lapply(omicsModulesPrunedFeats, length))
  dir.create(paste0(mainfolder, 'tables/'))
  
  all.df <- data.frame()
  if (length(omicsModulesPrunedFeats[['all']]) > 0) {
    for (subnetwork_j in 1:length(omicsModulesPrunedFeats[['all']])) {
      subnetwork <- omicsModulesPrunedFeats[['all']][[subnetwork_j]]
      
      subnetwork.df <- feats.df[feats.df$feature %in% subnetwork,]
      subnetwork.df$subnetwork <- rep(subnetwork_j, length(subnetwork))
      subnetwork.df <- subnetwork.df[, c('omic', 'feature', 'genes', 'subnetwork')]
      rownames(subnetwork.df) <- NULL
      print(table(subnetwork.df$omic))
      all.df <- rbind(all.df, subnetwork.df)
    }
    write.csv(all.df, paste0(mainfolder, 'tables/', 'all', '.csv'))
  }
}

# Assess Stability ----
# Metrics: Jaccard, AMI, Pielou's

## Omics Pairs ----
numsubsmp_folder <- paste0(folder, 'OmicsPairs/numSubSmps', numSubSmp, '/')

paths <- paste0(numsubsmp_folder, 'run', 1:10, '/SmCCNetPrunedModulesFeats.rds')

amis <- c()
jaccs <- c()
for (i in 1:ncol(omics.pairs)) {
  
  omic1 <- sort(omics.pairs[, i])[1]
  omic2 <- sort(omics.pairs[, i])[2]
  
  omics <- c(omic1, omic2)
  
  pair.str <- paste0(paste0(c(omic1, omic2), collapse='-'))
  ami <- mean(assessStability(paths, pair.str, metric='AMI'))
  amis <- c(amis, ami)
  jacc <- mean(assessStability(paths, pair.str, metric='Jaccard'))
  jaccs <- c(jaccs, jacc)
}
amis
mean(amis)
jaccs
mean(jaccs)

paths <- paste0(numsubsmp_folder, 'run', 1:10, '/tables/')
bins <- c()
piels <- c()
for (i in 1:ncol(omics.pairs)) {

  omic1 <- sort(omics.pairs[, i])[1]
  omic2 <- sort(omics.pairs[, i])[2]
  
  omics <- c(omic1, omic2)
  
  pair.str <- paste0(paste0(c(omic1, omic2), collapse='-'))
  cat(pair.str, '\n')
  
  bin <- assessComp(paths, pair.str, metric='binary', verbose=T, num_omes = 2, ext='')
  cat(round(mean(bin), 3), ' ')
  bins <- c(bins, bin)
  piel <- assessComp(paths, pair.str, metric='Pielou', verbose=F, num_omes = 2, ext='')
  piels <- c(piels, piel)
  cat(round(mean(piels), 3), '\n')
  cat('========================\n')
}
bins
mean(bins)
piels
mean(piels)

## All Omics ----
numsubsmp_folder <- paste0(folder, 'AllOmics/numSubSmps', numSubSmp, '/')

paths <- paste0(numsubsmp_folder, 'run', 1:10, '/SmCCNetPrunedModulesFeats.rds')
mean(assessStability(paths, 'all', metric='AMI'))
mean(assessStability(paths, 'all', metric='Jaccard'))

paths <- paste0(numsubsmp_folder, 'run', 1:10, '/tables/')
assessComp(paths, 'all', metric='binary', verbose=TRUE, num_omes = 5, ext='')
assessComp(paths, 'all', metric='Pielou', verbose=FALSE, num_omes = 5, ext='')

# Consensus Clustering ----
library(cluster)

feats.df <- stack(feats.list)
colnames(feats.df) <- c('feature', 'omic')
genes.df <- rbind(DATA[['protein']]$DA[, c('FEATURE', 'MASTER.GENE')], DATA[['phospho']]$DA[, c('FEATURE', 'MASTER.GENE')])
colnames(genes.df) <- c('feature', 'genes')
feats.df <- merge(feats.df, genes.df, by='feature', all.x = TRUE)
nrow(feats.df)

## Omics Pairs ----

# Collect subnetworks across runs 
numSubSmp <- 1000
numsubsmp_folder <- paste0(folder, 'OmicsPairs/numSubSmps', numSubSmp, '/')
min_size <- 20
numRuns <- 10 
seed <- 42
linkage_method <- 'average'
ext <- paste0('_', linkage_method, '_seed', seed)

set.seed(seed)
dir.create(paste0(numsubsmp_folder, 'consens_clusts/'))
savefolder <- paste0(numsubsmp_folder, 'consens_clusts/', linkage_method, '/')
if(!dir.exists(savefolder)) dir.create(savefolder, recursive = TRUE)
plotfolder <- paste0(savefolder, 'silh_plots/')
if(!dir.exists(plotfolder)) dir.create(plotfolder, recursive = TRUE)

for (i in 1:ncol(omics.pairs)) {
  
  omic1 <- sort(omics.pairs[, i])[1]
  omic2 <- sort(omics.pairs[, i])[2]
  
  omics <- c(omic1, omic2)
  
  pair.str <- paste0(paste0(c(omic1, omic2), collapse='-'))
  cat(pair.str, '\n')
  
  pair.feats <- c(feats.list[[omic1]], feats.list[[omic2]])
  consens_mx <- matrix(0, nrow=length(pair.feats), ncol=length(pair.feats))
  rownames(consens_mx) <- colnames(consens_mx) <- pair.feats
  
  for (run in 1:numRuns) {
    mainfolder <- paste0(numsubsmp_folder, 'run', run, '/')
    folderpath <- paste0(mainfolder, '/tables/')
    
    subnetworks <- read.csv(paste0(folderpath, pair.str, '.csv'), row.names=1)
    
    for (subnet_i in unique(subnetworks$subnetwork)) {
      subnet <- subnetworks[subnetworks$subnetwork %in% subnet_i,]$feature
      consens_mx[subnet, subnet] <- consens_mx[subnet, subnet] + 1
    }
  }
  nonZeroFeats <- pair.feats[rowSums(consens_mx) != 0]
  consens_mx <- consens_mx[nonZeroFeats, nonZeroFeats]
  
  consens_mx_norm <- consens_mx/numRuns
  # See if this lets average linkage run
  # dist_mx <- sqrt(as.dist(1 - consens_mx_norm))
  
  # Define the initial distance
  dist_mx <- as.dist(1 - consens_mx_norm)
  
  # 1. Convert Consensus to Distance
  # (Using 1 - C ensures that 10/10 agreement = 0 distance)
  dist_obj <- as.dist(1 - consens_mx_norm)
  
  hc <- hclust(dist_obj, method = linkage_method)
  
  # Apply the monotonicity fix to avoid the cutree error
  for (m in 2:length(hc$height)) {
    if (hc$height[m] < hc$height[m-1]) {
      hc$height[m] <- hc$height[m-1]
    }
  }
  
  # 2. Define the range of clusters (K) to test
  # We test from 2 clusters up to a reasonable limit (e.g., 20 or N/2)
  max_k <- min(20, floor(nrow(consens_mx_norm) / 2))
  k_values <- 2:max_k
  
  avg_sil_scores <- numeric(length(k_values))
  
  # 3. Iterate through K to find the best partition
  for (j in seq_along(k_values)) {
    k <- k_values[j]
    
    # Cut the tree by K (bypasses the 'unsorted height' error)
    curr_clusters <- cutree(hc, k = k)
    
    # Calculate Silhouette information
    # Note: silhouette() needs the distances and the cluster assignments
    sil <- silhouette(curr_clusters, dist_obj)
    
    # Store the average silhouette width for this K
    avg_sil_scores[j] <- mean(sil[, "sil_width"])
  }
  
  # 4. Find the Best K and its corresponding Height
  best_k_idx <- which.max(avg_sil_scores)
  best_k <- k_values[best_k_idx]
  
  # To get the actual height for that K:
  best_height <- hc$height[length(hc$height) - best_k + 1]
  
  # Final Partition
  clusters <- cutree(hc, k = best_k)
  
  # --- Visualization ---
  pdf(file = paste0(plotfolder, pair.str, '.pdf'), width = 8.5, height = 7)
  plot(k_values, avg_sil_scores, type = "b", pch = 19, 
       xlab = "Number of Clusters (K)", ylab = "Average Silhouette Width",
       main = paste0("Silhouette Analysis for Consens Clust\n", pair.str, ", K=", best_k))
  abline(v = best_k, col = "red", lty = 2)
  Sys.sleep(2)
  dev.off()
  
  # 1. Identify IDs of large clusters
  counts <- table(clusters)
  large_clusts_ids <- names(counts[counts >= min_size])

  Sys.sleep(2)
  
  large_clusts <- strtoi(large_clusts_ids)
  
  pairs.df <- data.frame()
  if (length(large_clusts) > 0) {
    for (subnetwork_j in 1:length(large_clusts)) {
      orig_idx <- large_clusts[subnetwork_j]
      subnetwork <- names(clusters[clusters == orig_idx])
      subnetwork.df <- feats.df[feats.df$feature %in% subnetwork,]
      subnetwork.df$subnetwork <- rep(subnetwork_j, length(subnetwork))
      subnetwork.df <- subnetwork.df[, c('omic', 'feature', 'genes', 'subnetwork')]
      print(table(subnetwork.df$omic))
      pairs.df <- rbind(pairs.df, subnetwork.df)
    }
    pairs.df <- pairs.df[order(pairs.df$subnetwork, pairs.df$omic, pairs.df$feature),]
    rownames(pairs.df) <- NULL
  }
  write.csv(pairs.df, paste0(savefolder, pair.str, ext, '.csv'))
}

### Downstream/Post-Hoc Analyses ----

n_perm <- 10000
round_num <- 4

samples_0 <- meta.samples[meta.samples$DX == 0,]$HU.ID
samples_1 <- meta.samples[meta.samples$DX == 1,]$HU.ID

all_samples <- c(samples_0, samples_1)
group_labels <- c(rep(0, length(samples_0)), rep(1, length(samples_1)))

sumabs.seq <- sqrt(0.2)

downstream_df <- data.frame()

t0_outer <- Sys.time()
for (i in 1:ncol(omics.pairs)) {
  t0 <- Sys.time()
  omic1 <- sort(omics.pairs[, i])[1]
  omic2 <- sort(omics.pairs[, i])[2]
  
  pair.str <- paste0(c(omic1, omic2), collapse='-')
  print(pair.str)
  
  filepath <- paste0(savefolder, pair.str, ext, '.csv')
  
  # Check if file exists AND has content (more than 10 bytes to account for headers)
  if (file.exists(filepath) && file.info(filepath)$size > 10) {
    pairs.df <- read.csv(filepath, row.names = 1)
    
    omic1.feats <- feats.list[[omic1]]
    omic2.feats <- feats.list[[omic2]]
    pair.feats <- c(omic1.feats, omic2.feats)
    
    omic1.adjpvals <- DATA[[omic1]]$DA[omic1.feats,]$p.fdr
    omic2.adjpvals <- DATA[[omic2]]$DA[omic2.feats,]$p.fdr
    pair.adjpvals <- c(omic1.adjpvals, omic2.adjpvals)
    
    X1 <- DATA_DX_feat_list[[omic1]][feats.list[[omic1]], all_samples]
    X2 <- DATA_DX_feat_list[[omic2]][feats.list[[omic2]], all_samples]
    pair_data <- t(rbind(X1, X2))
    
    for (subnetwork_j in sort(unique(pairs.df$subnetwork))) {
      subnetwork_j_feats <- pairs.df[pairs.df$subnetwork == subnetwork_j, ]$feature
      
      #### Cluster Information ----
      # Within-Cluster Mean Correlation 
      subnetwork_j_cor <- cor(pair_data[, subnetwork_j_feats])
      mean_abscor <- mean(abs(subnetwork_j_cor[upper.tri(subnetwork_j_cor)]))
      # Multi-omic?
      multiomic_bool <- any(subnetwork_j_feats %in% omic1.feats) & any(subnetwork_j_feats %in% omic2.feats)
      
      ### Enrichment Analysis ----
      add_args <- list()
      add_args[['univfeats']]   <- pair.feats
      add_args[['pvals']]       <- pair.adjpvals
      add_args[['pval_cutoff']] <- 0.1
      
      res_enrich <- run_downstream_test('enrichment', subnetwork_j_feats, 
                                        add_args=add_args, 
                                        verbose=FALSE)
      
      ### Permutation Tests ----
      set.seed(1 * 1e6 + i * 1e3 + subnetwork_j)
      perm_indices <- generate_paired_id_matrix(
        meta.samples$PAIR, 
        meta.samples$DX, 
        meta.samples$HU.ID, 
        n_perm
      )
      
      add_args <- list()
      add_args[['perm_indices']] <- perm_indices
      add_args[['data']]         <- pair_data
      add_args[['samples_0']]    <- samples_0
      add_args[['samples_1']]    <- samples_1
      add_args[['sLED_sumabs.seq']]    <- sumabs.seq
      res_permute <- run_downstream_test('permutation', subnetwork_j_feats, 
                                         add_args=add_args, 
                                         verbose=TRUE)
      
      ### Build Dataframe ----
      temp_df <- data.frame(
        'pair'          = pair.str,
        'subnet'        = subnetwork_j,
        'size'          = length(subnetwork_j_feats),
        
        # Multi-omic?
        'multiomic'     = multiomic_bool,
        # Mean Correlation
        'mean_abscor'   = round(mean_abscor, round_num),
        
        # Enrichment Results (Assuming these are single values)
        'obs_enrich'    = round(as.numeric(res_enrich$obs), round_num),
        'pval_enrich'   = round(as.numeric(res_enrich$pval), round_num),
        
        # kME Correlation
        'obs_kme_cor'   = round(as.numeric(res_permute$obs['kme_cor']), round_num),
        'pval_kme_cor'  = round(as.numeric(res_permute$pval['kme_cor']), round_num),
        
        # Matrix Correlation
        'obs_mat_cor'   = round(as.numeric(res_permute$obs['mat_cor']), round_num),
        'pval_mat_cor'  = round(as.numeric(res_permute$pval['mat_cor']), round_num),
        
        # Matrix Euclidean Distance
        'obs_mat_euc'   = round(as.numeric(res_permute$obs['mat_euc']), round_num),
        'pval_mat_euc'  = round(as.numeric(res_permute$pval['mat_euc']), round_num),
        
        # sLED Correlation
        'obs_sLED_cor'  = round(as.numeric(res_permute$obs['sLED_cor']), round_num),
        'pval_sLED_cor' = round(as.numeric(res_permute$pval['sLED_cor']), round_num),
        
        # sLED Covariance
        'obs_sLED_cov'  = round(as.numeric(res_permute$obs['sLED_cov']), round_num),
        'pval_sLED_cov' = round(as.numeric(res_permute$pval['sLED_cov']), round_num),
        
        # Matrix Switch Score
        'obs_mat_swi'  = round(as.numeric(res_permute$obs['mat_swi']), round_num),
        'pval_mat_swi' = round(as.numeric(res_permute$pval['mat_swi']), round_num)
      )
      
      downstream_df <- rbind(downstream_df, temp_df)
    }
    t1 <- Sys.time()
    print(t1-t0)
  } else {
    message(paste("File is empty or missing:", pair.str))
    next
  }
}
write.csv(downstream_df, paste0(savefolder, 'downstream/comb_df.csv'))
print(Sys.time() - t0_outer)


## All Omics ----

numSubSmp <- 1000
# Updated folder path for All Omics
numsubsmp_folder <- paste0(folder, 'AllOmics/numSubSmps', numSubSmp, '/')
min_size <- 20
numRuns <- 10 
seed <- 42
linkage_method <- 'average'
ext <- paste0('_', linkage_method, '_seed', seed)

set.seed(seed)
savefolder <- paste0(numsubsmp_folder, 'consens_clusts/', linkage_method, '/')
if(!dir.exists(savefolder)) dir.create(savefolder, recursive = TRUE)
plotfolder <- paste0(savefolder, 'silh_plots/')
if(!dir.exists(plotfolder)) dir.create(plotfolder, recursive = TRUE)
   
# --- 1. Identify all features across all omics ---
# Since you're no longer looping through pairs, we combine all features into one list
all.pair.feats <- unname(unlist(feats.list)) 

# --- 2. Build the Consensus Matrix ---
consens_mx <- matrix(0, nrow=length(all.pair.feats), ncol=length(all.pair.feats))
rownames(consens_mx) <- colnames(consens_mx) <- all.pair.feats

cat("Building Consensus Matrix for All Omics...\n")

for (run in 1:numRuns) {
  mainfolder <- paste0(numsubsmp_folder, 'run', run, '/')
  folderpath <- paste0(mainfolder, '/tables/')
  
  # Loading 'all.csv' as requested
  if(file.exists(paste0(folderpath, 'all.csv'))){
    subnetworks <- read.csv(paste0(folderpath, 'all.csv'), row.names=1)
    
    for (subnet_i in unique(subnetworks$subnetwork)) {
      subnet <- subnetworks[subnetworks$subnetwork %in% subnet_i, ]$feature
      # Only intersect with features present in our matrix to avoid indexing errors
      subnet <- intersect(subnet, all.pair.feats)
      consens_mx[subnet, subnet] <- consens_mx[subnet, subnet] + 1
    }
  } else {
    warning(paste("all.csv missing in run", run))
  }
}

# Remove features that never appeared in any subnetwork
nonZeroFeats <- all.pair.feats[rowSums(consens_mx) != 0]
consens_mx <- consens_mx[nonZeroFeats, nonZeroFeats]
consens_mx_norm <- consens_mx / numRuns

# --- 3. Hierarchical Clustering ---
dist_obj <- as.dist(1 - consens_mx_norm)
hc <- hclust(dist_obj, method = linkage_method)

# Monotonicity fix
for (m in 2:length(hc$height)) {
  if (hc$height[m] < hc$height[m-1]) {
    hc$height[m] <- hc$height[m-1]
  }
}

# --- 4. Silhouette Analysis to find Best K ---
# Adjust max_k based on dataset size
max_k <- min(30, floor(nrow(consens_mx_norm) / 2)) 
k_values <- 2:max_k
avg_sil_scores <- numeric(length(k_values))

cat("Calculating Silhouette scores...\n")
for (j in seq_along(k_values)) {
  k_val <- k_values[j]
  curr_clusters <- cutree(hc, k = k_val)
  sil <- silhouette(curr_clusters, dist_obj)
  avg_sil_scores[j] <- mean(sil[, "sil_width"])
}

best_k <- k_values[which.max(avg_sil_scores)]
clusters <- cutree(hc, k = best_k)

# --- 5. Visualization ---
# Plot Silhouette
pdf(file = paste0(plotfolder, 'all.pdf'), width = 8.5, height = 7)
plot(k_values, avg_sil_scores, type = "b", pch = 19, 
     xlab = "Number of Clusters (K)", ylab = "Average Silhouette Width",
     main = paste0("Silhouette Analysis: All Omics\nK = ", best_k))
abline(v = best_k, col = "red", lty = 2)
dev.off()

# --- 6. Extract and Filter Results ---
counts <- table(clusters)
large_clusts_ids <- names(counts[counts >= min_size])
large_clusts <- as.numeric(large_clusts_ids)

all_omics_res.df <- data.frame()
for (subnetwork_j in seq_along(large_clusts)) {
  orig_idx <- large_clusts[subnetwork_j]
  sub_features <- names(clusters[clusters == orig_idx])
  
  subnetwork.df <- feats.df[feats.df$feature %in% sub_features, ]
  subnetwork.df$subnetwork <- subnetwork_j # Re-index sequentially
  
  # Keep relevant columns
  subnetwork.df <- subnetwork.df[, c('omic', 'feature', 'genes', 'subnetwork')]
  all_omics_res.df <- rbind(all_omics_res.df, subnetwork.df)
}

# Sort and Save
all_omics_res.df <- all_omics_res.df[order(all_omics_res.df$subnetwork, 
                                           all_omics_res.df$omic, 
                                           all_omics_res.df$feature), ]
table(all_omics_res.df$omic)
write.csv(all_omics_res.df, paste0(savefolder, 'all', ext, '.csv'), row.names = TRUE)

### Downstream/Post-Hoc Analyses ----

all_omics_res.df <- read.csv(paste0(savefolder, 'all', ext, '.csv'), row.names=1)

n_perm <- 10000
round_num <- 4

samples_0 <- meta.samples[meta.samples$DX == 0,]$HU.ID
samples_1 <- meta.samples[meta.samples$DX == 1,]$HU.ID

all_samples <- c(samples_0, samples_1)
group_labels <- c(rep(0, length(samples_0)), rep(1, length(samples_1)))

sumabs.seq <- sqrt(0.2)

# Build global feature universe aligned to all_samples
X_all               <- c()
all_feats_universe  <- c()
all_adjpvals_vector <- c()

for (omic in omics.sets) {
  omic_feats <- feats.list[[omic]]
  X_all               <- rbind(X_all, DATA[[omic]]$RES[omic_feats, all_samples])
  all_feats_universe  <- c(all_feats_universe, omic_feats)
  all_adjpvals_vector <- c(all_adjpvals_vector, DATA[[omic]]$DA[omic_feats,]$p.fdr)
}

all_adjpvals_signif <- factor(all_adjpvals_vector < 0.1, levels = c(TRUE, FALSE))
X_all_t <- t(X_all) # samples x features

run_i <- 1
downstream_df <- data.frame()
t0_outer <- Sys.time()
for (subnetwork_j in sort(unique(all_omics_res.df$subnetwork))) {
  t0 <- Sys.time()
  subnetwork_j_feats <- all_omics_res.df[all_omics_res.df$subnetwork == subnetwork_j,]$feature
  
  ## Cluster Information ----
  # Within-Cluster Mean Correlation 
  subnetwork_j_cor <- cor(X_all_t[, subnetwork_j_feats])
  mean_abscor <- mean(abs(subnetwork_j_cor[upper.tri(subnetwork_j_cor)]))
  # Multi-omic?
  multiomic_bool <- sum(sapply(feats.list, function(x) sum(subnetwork_j_feats %in% x)) > 0)
  
  ## Enrichment Analysis ----
  add_args <- list()
  add_args[['univfeats']]   <- all_feats_universe
  add_args[['pvals']]       <- all_adjpvals_vector
  add_args[['pval_cutoff']] <- 0.1
  
  res_enrich <- run_downstream_test('enrichment', subnetwork_j_feats, 
                                    analysis='all', subnetwork_j=subnetwork_j,
                                    add_args=add_args, 
                                    verbose=FALSE)
  
  ## Permutation Tests ----
  set.seed(run_i * 1e6 + subnetwork_j)
  perm_indices <- generate_paired_id_matrix(
    meta.samples$PAIR, 
    meta.samples$DX, 
    meta.samples$HU.ID, 
    n_perm
  )
  
  add_args <- list()
  add_args[['perm_indices']] <- perm_indices
  add_args[['data']]         <- X_all_t
  add_args[['samples_0']]    <- samples_0
  add_args[['samples_1']]    <- samples_1
  add_args[['sLED_sumabs.seq']]    <- sumabs.seq
  res_permute <- run_downstream_test('permutation', subnetwork_j_feats, 
                                     analysis='all', subnetwork_j=subnetwork_j,
                                     add_args=add_args, 
                                     verbose=TRUE)
  
  ## Build Dataframe ----
  temp_df <- data.frame(
    'pair'          = 'all',
    'subnet'        = subnetwork_j,
    'size'          = length(subnetwork_j_feats),
    
    # Multi-omic?
    'multiomic'     = multiomic_bool,
    # Mean Correlation
    'mean_abscor'   = round(mean_abscor, round_num),
    
    # Enrichment Results (Assuming these are single values)
    'obs_enrich'    = round(as.numeric(res_enrich$obs), round_num),
    'pval_enrich'   = round(as.numeric(res_enrich$pval), round_num),
    
    # kME Correlation
    'obs_kme_cor'   = round(as.numeric(res_permute$obs['kme_cor']), round_num),
    'pval_kme_cor'  = round(as.numeric(res_permute$pval['kme_cor']), round_num),
    
    # Matrix Correlation
    'obs_mat_cor'   = round(as.numeric(res_permute$obs['mat_cor']), round_num),
    'pval_mat_cor'  = round(as.numeric(res_permute$pval['mat_cor']), round_num),
    
    # Matrix Euclidean Distance
    'obs_mat_euc'   = round(as.numeric(res_permute$obs['mat_euc']), round_num),
    'pval_mat_euc'  = round(as.numeric(res_permute$pval['mat_euc']), round_num),
    
    # sLED Correlation
    'obs_sLED_cor'  = round(as.numeric(res_permute$obs['sLED_cor']), round_num),
    'pval_sLED_cor' = round(as.numeric(res_permute$pval['sLED_cor']), round_num),
    
    # sLED Covariance
    'obs_sLED_cov'  = round(as.numeric(res_permute$obs['sLED_cov']), round_num),
    'pval_sLED_cov' = round(as.numeric(res_permute$pval['sLED_cov']), round_num),
    
    # Matrix Switch Score
    'obs_mat_swi'  = round(as.numeric(res_permute$obs['mat_swi']), round_num),
    'pval_mat_swi' = round(as.numeric(res_permute$pval['mat_swi']), round_num)
  )
  
  downstream_df <- rbind(downstream_df, temp_df)
  t1 <- Sys.time()
  print(t1-t0)
}
write.csv(downstream_df, paste0(savefolder, 'downstream/comb_df.csv'))

t1_outer <- Sys.time()
print(t1_outer - t0_outer)

