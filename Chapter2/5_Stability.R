library(igraph)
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
  # folder <- paste0('final/fastAuto_featVar', numFeats, ext, '/')
  DATA_DX_feat_list <- readRDS(paste0('final/data/DATA_DXremoved_featVar', numFeats, '_list.rds'))
  feats.list <- readRDS(paste0('final/data/featVar', numFeats, '_list.rds'))
} else if (dataType == 'featImb') {
  propDropVar <- 0.1
  imbRatio <- 2
  # folder <- paste0('final/fastAuto_featImb', imbRatio, '_propDrop', propDropVar, ext, '/')
  DATA_DX_feat_list <- readRDS(paste0('final/data/DATA_DXremoved_featImb', imbRatio, '_propDrop', propDropVar, '_list.rds'))
  feats.list <- readRDS(paste0('final/data/featImb', imbRatio, '_propDrop', propDropVar, '_list.rds'))
} else {
  stop('Invalid `dataType`.')
}
# dir.create(folder)

feats.df <- stack(feats.list)
colnames(feats.df) <- c('feature', 'omic')
genes.df <- rbind(DATA[['protein']]$DA[, c('FEATURE', 'MASTER.GENE')], DATA[['phospho']]$DA[, c('FEATURE', 'MASTER.GENE')])
colnames(genes.df) <- c('feature', 'genes')
feats.df <- merge(feats.df, genes.df, by='feature', all.x = TRUE)
nrow(feats.df)

# Assess Stability ----
# Metrics: Jaccard, AMI, Pielou's
# Compare 3 runs for fairness

## Omics Pairs ----
# fastAuto
folder <- paste0('final/fastAuto_featVar500_default_maxsize1000/')
numsubsmp_folder <- paste0(folder, 'OmicsPairs/numSubSmps1000/')

paths <- paste0(numsubsmp_folder, 'run', 1:3, '/SmCCNetPrunedModulesFeats.rds')

amis <- c()
aris <- c()
jaccs <- c()
for (i in 1:ncol(omics.pairs)) {
  
  omic1 <- sort(omics.pairs[, i])[1]
  omic2 <- sort(omics.pairs[, i])[2]
  
  omics <- c(omic1, omic2)
  
  pair.str <- paste0(paste0(c(omic1, omic2), collapse='-'))
  cat(pair.str, '\n')
  
  ami <- mean(assessStability(paths, pair.str, metric='AMI'))
  amis <- c(amis, ami)
  ari <- mean(assessStability(paths, pair.str, metric='ARI'))
  aris <- c(aris, ari)
  jacc <- mean(assessStability(paths, pair.str, metric='Jaccard'))
  jaccs <- c(jaccs, jacc)
}
round(amis, 3)
mean(amis)
round(aris, 3)
mean(aris)
round(jaccs, 3)
mean(jaccs)

# Our method
paths <- paste0('final/featVar500_01_05_01_OmicsPairs_CV/cores25_run', 1:3, 
                '/modulesFeats_Abarbar_oneminus_average.rds')

amis <- c()
aris <- c()
jaccs <- c()
for (i in 1:ncol(omics.pairs)) {
  
  omic1 <- sort(omics.pairs[, i])[1]
  omic2 <- sort(omics.pairs[, i])[2]
  
  omics <- c(omic1, omic2)
  
  pair.str <- paste0(paste0(c(omic1, omic2), collapse='-'))
  cat(pair.str, '\n')
  ami <- mean(assessStability(paths, pair.str, metric='AMI'))
  amis <- c(amis, ami)
  ari <- mean(assessStability(paths, pair.str, metric='ARI'))
  aris <- c(aris, ari)
  jacc <- mean(assessStability(paths, pair.str, metric='Jaccard'))
  jaccs <- c(jaccs, jacc)
}
round(amis, 3)
mean(amis)
round(aris, 3)
mean(aris)
round(jaccs, 3)
mean(jaccs)

## All Omics ----
# fastAuto
folder <- paste0('final/fastAuto_featVar500_default_maxsize1000/')
numsubsmp_folder <- paste0(folder, 'AllOmics/numSubSmps1000/')

paths <- paste0(numsubsmp_folder, 'run', 1:3, '/SmCCNetPrunedModulesFeats.rds')

mean(assessStability(paths, 'all', metric='AMI'))
mean(assessStability(paths, 'all', metric='ARI'))
mean(assessStability(paths, 'all', metric='Jaccard'))

for (i in 1:length(paths)) {
  res <- readRDS(paths[i])
  print(unlist(lapply(res$all, length)))
}

# Our method
paths <- paste0('final/featVar500_01_05_01_AllOmics_CV_rand500_discrete/cores25_run', 1:3, 
                '/modulesFeats_Abarbar_oneminus_average.rds')

mean(assessStability(paths, 'all', metric='AMI'))
mean(assessStability(paths, 'all', metric='ARI'))
mean(assessStability(paths, 'all', metric='Jaccard'))

for (i in 1:length(paths)) {
  res <- readRDS(paths[i])
  print(unlist(lapply(res$all, length)))
  if (i == 1) {
    feat_intersect <- res$all[[1]]
  } else {
    feat_intersect <- intersect(feat_intersect, res$all[[1]])
  }
}
length(feat_intersect)

# Multi-Omicness ----

## Omics Pairs ----
# fastAuto
folder <- paste0('final/fastAuto_featVar500_default_maxsize1000/')
numsubsmp_folder <- paste0(folder, 'OmicsPairs/numSubSmps1000/')

paths <- paste0(numsubsmp_folder, 'run', 1:3, '/tables/')

piels <- c()
mean_piels <- c()
bins <- c()
mean_bins <- c()
for (i in 1:ncol(omics.pairs)) {
  
  omic1 <- sort(omics.pairs[, i])[1]
  omic2 <- sort(omics.pairs[, i])[2]
  
  omics <- c(omic1, omic2)
  
  pair.str <- paste0(paste0(c(omic1, omic2), collapse='-'))
  cat(pair.str, '\n')
  piel <- assessComp(paths, pair.str, metric='Pielou', verbose=F, ext='')
  piels <- c(piels, piel)
  mean_piels <- c(mean_piels, mean(piel))
  bin <- assessComp(paths, pair.str, metric='binary', verbose=FALSE, ext='')
  bins <- c(bins, bin)
  mean_bins <- c(mean_bins, mean(bin))
}
piels
round(mean_piels, 3)
mean(mean_piels)
bins
round(mean_bins)
mean(mean_bins)


# Our method
paths <- paste0('final/featVar500_01_05_01_OmicsPairs_CV/cores25_run', 1:3, 
                '/tables/')
piels <- c()
mean_piels <- c()
bins <- c()
mean_bins <- c()
for (i in 1:ncol(omics.pairs)) {
  
  omic1 <- sort(omics.pairs[, i])[1]
  omic2 <- sort(omics.pairs[, i])[2]
  
  omics <- c(omic1, omic2)
  
  pair.str <- paste0(paste0(c(omic1, omic2), collapse='-'))
  cat(pair.str, '\n')
  piel <- assessComp(paths, pair.str, metric='Pielou', verbose=T, ext='_oneminus_average')
  piels <- c(piels, piel)
  mean_piels <- c(mean_piels, mean(piel))
  bin <- assessComp(paths, pair.str, metric='binary', verbose=FALSE, ext='_oneminus_average')
  bins <- c(bins, bin)
  mean_bins <- c(mean_bins, mean(bin))
}
piels
round(mean_piels, 3)
mean(mean_piels)
bins
round(mean_bins, 3)
mean(mean_bins)


## All Omics ----
# fastAuto
folder <- paste0('final/fastAuto_featVar500_default_maxsize1000/')
numsubsmp_folder <- paste0(folder, 'AllOmics/numSubSmps1000/')

paths <- paste0(numsubsmp_folder, 'run', 1:3, '/tables/')

mean(assessComp(paths, 'all', metric='Pielou', verbose=T, num_omes=5))
mean(assessComp(paths, 'all', metric='binary', verbose=FALSE, num_omes=5))

# Our method
paths <- paste0('final/featVar500_01_05_01_AllOmics_CV_rand500_discrete/cores25_run', 1:3, 
                '/tables/')

mean(assessComp(paths, 'all', metric='Pielou', verbose=T, num_omes=5, ext='_oneminus_average'))
mean(assessComp(paths, 'all', metric='binary', verbose=FALSE, num_omes=5, ext='_oneminus_average'))
