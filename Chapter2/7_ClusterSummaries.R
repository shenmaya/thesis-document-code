library(SmCCNet)
library(Matrix)
library(foreach)
library(doParallel)
library(doRNG)
library(dynamicTreeCut)
library(WGCNA)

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

# Run Sparsity Parameter Selection on Bootstraps ----
path <- 'final/'
dataType <- 'featVar'
if (dataType == 'featVar') {
  numFeats <- 500
  DATA_DX_feat_list <- readRDS(paste0(path, 'data/DATA_DXremoved_featVar', numFeats, '_list.rds'))
  feats.list <- readRDS(paste0(path, 'data/featVar', numFeats, '_list.rds'))
} else if (dataType == 'featImb') {
  propDropVar <- 0.1
  imbRatio <- 2
  DATA_DX_feat_list <- readRDS(paste0(path, 'data/DATA_DXremoved_featImb', imbRatio, '_propDrop', propDropVar, '_list.rds'))
  feats.list <- readRDS(paste0(path, 'data/featImb', imbRatio, '_propDrop', propDropVar, '_list.rds'))
} else {
  stop('Invalid `dataType`.')
}

feats.df <- stack(feats.list)
colnames(feats.df) <- c('feature', 'omic')
genes.df <- rbind(DATA[['protein']]$DA[, c('FEATURE', 'MASTER.GENE')], DATA[['phospho']]$DA[, c('FEATURE', 'MASTER.GENE')])
colnames(genes.df) <- c('feature', 'genes')
feats.df <- merge(feats.df, genes.df, by='feature', all.x = TRUE)
rownames(feats.df) <- feats.df$feature
nrow(feats.df)

# Omic Pairs ---
path <- 'final/featVar500_01_05_01_OmicsPairs_CV/cores25_run1/tables/'
ext <- '_oneminus_average'

for (i in 1:ncol(omics.pairs)) {
  
  omic1 <- sort(omics.pairs[, i])[1]
  omic2 <- sort(omics.pairs[, i])[2]
  
  if (any(c(omic1, omic2) %in% c('protein', 'phospho'))) {
    omics <- c(omic1, omic2)
    
    pair.str <- paste0(paste0(c(omic1, omic2), collapse='-'))
    cat( pair.str, '\n')
    
    df <- read.csv(paste0(path, pair.str, ext, '.csv'), row.names = 1)
    # print(table(df$subnetwork))
    
    for (subnetwork_j in sort(unique(df$subnetwork))) {
      cat('subnetwork ', subnetwork_j, '\n')
      subnetwork_j_feats <- df[df$subnetwork == subnetwork_j,]$feature
      print(sort(table(feats.df[subnetwork_j_feats,]$genes), decreasing=T))
    }
  }
  
}

## All Omics ----

df <- read.csv(paste0('final/featVar500_01_05_01_AllOmics_CV_rand500_discrete/cores25_run1/tables/', 'all', ext, '.csv'), row.names = 1)
subnetwork_j_feats <- df$feature
print(sort(table(feats.df[subnetwork_j_feats,]$genes), decreasing=T))
