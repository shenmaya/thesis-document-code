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
ext <- '_01_05_01_OmicsPairs_CV'
if (dataType == 'featVar') {
  numFeats <- 500
  DATA_DX_feat_list <- readRDS(paste0(path, 'data/DATA_DXremoved_featVar', numFeats, '_list.rds'))
  folder <- paste0(path, 'featVar', numFeats, ext, '/')
  feats.list <- readRDS(paste0(path, 'data/featVar', numFeats, '_list.rds'))
} else if (dataType == 'featImb') {
  propDropVar <- 0.1
  imbRatio <- 2
  DATA_DX_feat_list <- readRDS(paste0(path, 'data/DATA_DXremoved_featImb', imbRatio, '_propDrop', propDropVar, '_list.rds'))
  folder <- paste0(path, 'featVar', numFeats, ext, '/')
  feats.list <- readRDS(paste0(path, 'data/featImb', imbRatio, '_propDrop', propDropVar, '_list.rds'))
} else {
  stop('Invalid `dataType`.')
}
dir.create(folder)
folderpath <- 'sparsparam/'
dir.create(folderpath)

# number of folds for K-Fold CV
K <- 5
# tuning parameter candidate range for each omics data
minTune <- 0.1
maxTune <- 0.5
# tuning parameter candidate length for each omics data
tuneLength <- length(seq(minTune, maxTune, 0.1))

numRuns <- 1000
BootstrapNum <- 1000

for (run_i in 1:3) {
  
  runfolder <- paste0(folderpath, 'omicspairs_run', run_i, '/')
  dir.create(runfolder)
  
  bootstrap_seed <- 42+(run_i-1)
  logfile <- paste0(runfolder, "sparsparam-stability-", numRuns, "runs-screen-output-", Sys.Date(),".txt")
  sink(logfile)
  
  cat(paste0('K = ', K), '\n')
  cat(paste0('minTune = ', minTune), '\n')
  cat(paste0('maxTune = ', maxTune), '\n')
  cat(paste0('tuneLength = ', tuneLength), '\n')
  
  bootstraps_mx <- readRDS(paste0(path, 'bootstrap_samples/paired_bootstraps', BootstrapNum, '_seed', bootstrap_seed, '.rds'))
  cat(paste0('numRuns = ', numRuns), '\n')
  cat(paste0('BootstrapNum = ', BootstrapNum), '\n')
  cat(paste0('bootstrap_seed = ', bootstrap_seed), '\n')
  
  # --- Setup Parallel Backend ---
  num_cores <- 25 # parallel::detectCores() - 1
  cl <- makeCluster(num_cores)
  registerDoParallel(cl)
  
  t0 <- Sys.time()
  
  # Main Outer Loop (Omics Pairs)
  for (i in 1:ncol(omics.pairs)) {
    
    omic1 <- sort(omics.pairs[, i])[1]
    omic2 <- sort(omics.pairs[, i])[2]
    pair.str <- paste0(c(omic1, omic2), collapse='-')
    pairfolder <- paste0(runfolder, pair.str, '/')
    
    cat("Starting Sparsity Selection for", pair.str, "\n", file = logfile, append = TRUE)
    cat("K =", K, "| tuneLength =", tuneLength, "\n", file = logfile, append = TRUE)
    
    X1 <- DATA_DX_feat_list[[omic1]]
    X2 <- DATA_DX_feat_list[[omic2]]
    
    # --- Parallel Inner Loop (Bootstraps) ---
    # We use .dopar to run the numRuns in parallel
    
    t0_pair <- Sys.time() 
    optParam_list <- foreach(bootstrap_j = 1:numRuns, 
                             .packages = c(),
                             .export = c("bootstraps_mx", "X1", "X2", "meta.samples",  # "selectSparsSmCCNet_CV", "getCanCorMultiNoPheno"
                                         "folderpath", "pairfolder", "logfile")) %dopar% {
                                           
                                           source('functions/sparsityTuning.R')
                                           
                                           samples <- bootstraps_mx[, bootstrap_j]
                                           
                                           X_DX <- list()
                                           X_DX[[paste0('X', omic1)]] <- scale(t(X1)[samples,])
                                           X_DX[[paste0('X', omic2)]] <- scale(t(X2)[samples,])
                                           Y_DX <- meta.samples[samples, "DX", drop=F] * 0
                                           

                                           unique_seed <- (bootstrap_seed * 10000) + bootstrap_j
                                           
                                           # Run sparsity selection
                                           overallCVInfo <- selectSparsSmCCNet_CV(X_DX, Y_DX, tuneLength, minTune, maxTune,
                                                                                  paste0(pairfolder), K=K, 
                                                                                  ext=paste0('_bootstrap', bootstrap_j),
                                                                                  savefolddata=F, saveCVinfo=T,
                                                                                  seed=unique_seed,
                                                                                  searchMethod='grid')
  
                                           optIdx <- which.min(overallCVInfo$scaledPredError)
                                           return(overallCVInfo[optIdx,])
                                         }
    
    # Combine results from parallel workers
    optParam_df <- do.call(rbind, optParam_list)
    
    t1_pair <- Sys.time() 
    tdiff_pair <- round(as.numeric(difftime(t1_pair, t0_pair, units = "mins")), 2)
    cat(paste0("Completed ", pair.str, ": ", tdiff_pair, " mins\n"), file = logfile, append = TRUE)
    
    rownames(optParam_df) <- NULL
    write.csv(optParam_df, paste0(pairfolder, 'optParams.csv'), row.names=F)
  }
  
  stopCluster(cl)
  t1 <- Sys.time()
  print(t1 - t0)
  
  sink()
}

# Run Bootstrapped SmCCNet with selected sparsity parameters ----
SubsamplingNum <- 100
BootstrapNum <- 1000
detectCores()
num_cores <- 25

seed <- 1
seed_check <- c()

t0_outer <- Sys.time()
for (run_i in 1:3) {
  cat('run', run_i, '\n')
  t0_run <- Sys.time()
  res.folder <- paste0(folder, 'cores', num_cores, '_run', run_i, '/')
  dir.create(res.folder)
  
  log.folderpath <- paste0(res.folder, 'logs/')
  dir.create(log.folderpath)
  dir.create(paste0(res.folder, 'Abars/'))
  dir.create(paste0(res.folder, 'Abarbar/'))
  
  runfolder <- paste0('sparsparam/omicspairs_run', run_i, '/')
  bootstrap_seed <- 42+(run_i-1)
  bootstraps_mx <- readRDS(paste0(path, 'bootstrap_samples/paired_bootstraps', BootstrapNum, '_seed', bootstrap_seed, '.rds'))
  
  cl <- makeCluster(num_cores)
  registerDoParallel(cl)
  
  for (i in 1:ncol(omics.pairs)) {
    t0 <- Sys.time()
    omic1 <- sort(omics.pairs[, i])[1]
    omic2 <- sort(omics.pairs[, i])[2]
    
    pair.str <- paste0(c(omic1, omic2), collapse='-')
    cat(paste0(pair.str, ': '))
    pairfolder <- paste0(runfolder, pair.str, '/')
    pair_logfile <- paste0(log.folderpath, 'log_', pair.str, '.txt')
    
    # Load sparsity parameters for pair
    
    optParam_df <- read.csv(paste0(pairfolder, 'optParams.csv'))
    
    
    cat("Paired bootstrap seed=", bootstrap_seed, "\n", file = pair_logfile, append = TRUE)
    
    # Has the omic pair been successfully run? 
    ran_pair <- NA
    # Storing seeds that have been tried
    seeds_tried <- c()
    while (is.na(ran_pair)) {
      seeds_tried <- c(seeds_tried, seed)
      ran_pair <- tryCatch({ 
        bootstrap_sCCA_bootSpars(X_list=DATA_DX_feat_list, omics=c(omic1, omic2), 
                                 sparsParams=optParam_df,
                                 bootstrapSamples=bootstraps_mx,
                                 numBootstraps=BootstrapNum, numSubSmps=SubsamplingNum, seed=seed,
                                 savepath=res.folder, savefile=paste0(pair.str, '_'), 
                                 logfile=pair_logfile, omics.set=pair.str)
      },
      error = function(msg) {
        message(paste0(msg))
        return(NA)
      }
      )
      if (is.na(ran_pair)) {
        cat('seed', seed, 'errored // ')
        # Try next seed
        seed <- seed + 1
        file.create(pair_logfile)
        cat("Paired bootstrap seed=", bootstrap_seed, "\n", file = pair_logfile, append = TRUE)
        cat("Seeds tried:", seeds_tried, "\n", file = pair_logfile, append = TRUE)
      }
    }
    t1 <- Sys.time()
    print(t1-t0) 
    seed_check <- c(seed_check, seed)
    # Update seed for next pair
    seed <- seed + 1
  }
  # Stop cluster
  stopCluster(cl)
  t1_run <- Sys.time()
  print(t1_run - t0_run)
}
t1_outer <- Sys.time()
print(t1_outer-t0_outer) 


## Get clusters ----
distMethod <- 'oneminus'
hclustMethod <- 'average'
min_size <- 20

seed <- 1
for (run_i in 1:3) {
  cat('run', run_i, '\n')
  t0_run <- Sys.time()
  res.folder <- paste0(folder, 'cores', num_cores, '_run', run_i, '/')
  dir.create(paste0(res.folder, 'tables/'))
  
  hclustplot.folder <- paste0(res.folder, 'hclustplots/')
  dir.create(hclustplot.folder)
  
  omicsModulesFeats <- list()
  for (i in 1:ncol(omics.pairs)) {
    set.seed(seed)
    
    omic1 <- sort(omics.pairs[, i])[1]
    omic2 <- sort(omics.pairs[, i])[2]
    
    pair.str <- paste0(c(omic1, omic2), collapse='-')
    # print(pair.str)
    
    bootstrap_Abarbar <- readRDS(paste0(res.folder, 'Abarbar/', pair.str, '_bootstrapAbarbar.rds'))
    bootstrap_Abarbar <- bootstrap_Abarbar/max(bootstrap_Abarbar)
    
    pair_subnets <- clustSimMx(bootstrap_Abarbar, distmethod=distMethod, hclustmethod=hclustMethod, minClustSize=min_size, 
                               omics.set=pair.str, savefigpath=hclustplot.folder)
    omicsModulesFeats[[pair.str]] <- pair_subnets
    
    omictypes <- c()
    feats <- c()
    genes <- c()
    subnetwork_idxs <- c()
    for (subnetwork_j in 1:length(pair_subnets)) {
      subnetwork <- omicsModulesFeats[[pair.str]][[subnetwork_j]]
      subnetwork_idxs <- c(subnetwork_idxs, rep(subnetwork_j, length(subnetwork)))
      
      omic1_feats <- intersect(rownames(DATA[[omic1]]$DA), subnetwork)
      omic2_feats <- intersect(rownames(DATA[[omic2]]$DA), subnetwork)
      subnetwork <- c(omic1_feats, omic2_feats)
      feats <- c(feats, subnetwork)
      
      subnetwork_omictypes <- c(rep(omic1, length(omic1_feats)), rep(omic2, length(omic2_feats)))
      # print(table(subnetwork_omictypes))
      omictypes <- c(omictypes, subnetwork_omictypes)
      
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
                              'gene'=genes,
                              'subnetwork'=subnetwork_idxs)
    pair.str.df <- pair.str.df[order(pair.str.df$subnetwork, pair.str.df$omic, pair.str.df$feature),]
    row.names(pair.str.df) <- NULL
    
    write.csv(pair.str.df, paste0(res.folder, 'tables/', pair.str, '_', distMethod, '_', hclustMethod, '.csv'))
    
    seed <- seed+1
  }
  saveRDS(omicsModulesFeats, paste0(res.folder, 'modulesFeats_Abarbar_', distMethod, '_', hclustMethod, '.rds'))
  print(lapply(omicsModulesFeats, function(x) {unlist(lapply(x, length))}))
  print(unlist(lapply(omicsModulesFeats, length)))
}

run_i <- 1
res.folder <- paste0(folder, 'cores', num_cores, '_run', run_i, '/')

for (i in 1:ncol(omics.pairs)) {
  omic1 <- sort(omics.pairs[, i])[1]
  omic2 <- sort(omics.pairs[, i])[2]
  pair.str <- paste0(c(omic1, omic2), collapse='-')
  cat(pair.str, '\n')
  
  pair.str.df <- read.csv(paste0(res.folder, 'tables/', pair.str, '_', distMethod, '_', hclustMethod, '.csv'), row.names=1)
  print(table(pair.str.df$subnetwork))
  for (j in sort(unique(pair.str.df$subnetwork))) {
    print(table(pair.str.df[pair.str.df$subnetwork == j,]$omic))
  }
  cat('======================================\n')
}

# Downstream/Post-Hoc Analyses ----

n_perm <- 10000
round_num <- 4

samples_0 <- meta.samples[meta.samples$DX == 0,]$HU.ID
samples_1 <- meta.samples[meta.samples$DX == 1,]$HU.ID

all_samples <- c(samples_0, samples_1)
group_labels <- c(rep(0, length(samples_0)), rep(1, length(samples_1)))

sumabs.seq <- sqrt(0.2)

downstream_df <- data.frame()

t0_outer <- Sys.time()
for (run_i in 1:1) {
  # t0_run <- Sys.time()
  
  res.folder <- paste0(folder, 'cores', num_cores, '_run', run_i, '/')
  dir.create(paste0(res.folder, 'downstream/'))
  cat('run', run_i, '\n')
  omicsModulesFeats <- readRDS(paste0(res.folder, 'modulesFeats_Abarbar_', distMethod, '_', hclustMethod, '.rds'))
  
  for (i in 1:ncol(omics.pairs)) {
    t0 <- Sys.time()
    omic1 <- sort(omics.pairs[, i])[1]
    omic2 <- sort(omics.pairs[, i])[2]
    
    pair.str <- paste0(c(omic1, omic2), collapse='-')
    print(pair.str)
    
    omic1.feats <- feats.list[[omic1]]
    omic2.feats <- feats.list[[omic2]]
    pair.feats <- c(omic1.feats, omic2.feats)
    
    omic1.adjpvals <- DATA[[omic1]]$DA[omic1.feats,]$p.fdr
    omic2.adjpvals <- DATA[[omic2]]$DA[omic2.feats,]$p.fdr
    pair.adjpvals <- c(omic1.adjpvals, omic2.adjpvals)
    
    X1 <- DATA_DX_feat_list[[omic1]][feats.list[[omic1]], all_samples]
    X2 <- DATA_DX_feat_list[[omic2]][feats.list[[omic2]], all_samples]
    pair_data <- t(rbind(X1, X2))
    
    for (subnetwork_j in 1:length(omicsModulesFeats[[pair.str]])) {
      subnetwork_j_feats <- omicsModulesFeats[[pair.str]][[subnetwork_j]]
      
      ## Cluster Information ----
      # Within-Cluster Mean Correlation 
      subnetwork_j_cor <- cor(pair_data[, subnetwork_j_feats])
      mean_abscor <- mean(abs(subnetwork_j_cor[upper.tri(subnetwork_j_cor)]))
      # Multi-omic?
      multiomic_bool <- any(subnetwork_j_feats %in% omic1.feats) & any(subnetwork_j_feats %in% omic2.feats)
      
      ## Enrichment Analysis ----
      add_args <- list()
      add_args[['univfeats']]   <- pair.feats
      add_args[['pvals']]       <- pair.adjpvals
      add_args[['pval_cutoff']] <- 0.1
      
      res_enrich <- run_downstream_test('enrichment', subnetwork_j_feats, 
                                 add_args=add_args, 
                                 verbose=FALSE)
      
      ## Permutation Tests ----
      set.seed(run_i * 1e6 + i * 1e3 + subnetwork_j)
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
      
      ## Build Dataframe ----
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
  }
  # t1_run <- Sys.time()
  # print(t1_run-t0_run)
  
  write.csv(downstream_df, paste0(res.folder, 'downstream/comb_df_', distMethod, '_', hclustMethod, '.csv'))
}
print(Sys.time() - t0_outer)


# Visualizations ----
folder <- paste0('final/featVar500_01_05_01_OmicsPairs_CV/')
num_cores <- 25
distMethod <- 'oneminus'
hclustMethod <- 'average'
min_size <- 20

samples_0 <- meta.samples[meta.samples$DX == 0,]$HU.ID
samples_1 <- meta.samples[meta.samples$DX == 1,]$HU.ID

all_samples <- c(samples_0, samples_1)
group_labels <- c(rep(0, length(samples_0)), rep(1, length(samples_1)))

for (run_i in 1:1) {
  t0_run <- Sys.time()
  
  res.folder <- paste0(folder, 'cores', num_cores, '_run', run_i, '/')
  dir.create(paste0(res.folder, 'downstream/corr_networks/'))
  dir.create(paste0(res.folder, 'downstream/casecontrol_corr_networks/'))
  dir.create(paste0(res.folder, 'downstream/casecontrol_diff_corr_networks/'))
  cat('run', run_i, '\n')
  omicsModulesFeats <- readRDS(paste0(res.folder, 'modulesFeats_Abarbar_', distMethod, '_', hclustMethod, '.rds'))
  
  for (i in 1:ncol(omics.pairs)) {
    omic1 <- sort(omics.pairs[, i])[1]
    omic2 <- sort(omics.pairs[, i])[2]
    pair.str <- paste0(c(omic1, omic2), collapse='-')
    cat(pair.str, ': ')
    
    X1 <- DATA[[omic1]]$RES[feats.list[[omic1]], all_samples]
    X2 <- DATA[[omic2]]$RES[feats.list[[omic2]], all_samples]
    pair_data_sub <- t(rbind(X1, X2))
    
    if (pair.str %in% names(omicsModulesFeats) && length(omicsModulesFeats[[pair.str]]) > 0) {
      
      for (subnetwork_j in 1:length(omicsModulesFeats[[pair.str]])) {
        cat(subnetwork_j, ' ')
        sub_feats <- omicsModulesFeats[[pair.str]][[subnetwork_j]]
        
        if (pair.str == 'phospho-protein') {
          pair.str.df <- read.csv(paste0(res.folder, 'tables/', pair.str, '_', distMethod, '_', hclustMethod, '.csv'), row.names=1)
          label_names <- setNames(pair.str.df$gene, pair.str.df$feature)
        } else {
          label_names <- NULL
        }
        if (length(sub_feats) > 5) {
          plot_correlation_network(pair_data_sub, sub_feats, pair.str, subnetwork_j,
                                   cor_threshold_within = 0.8,
                                   cor_threshold_across = 0.4,
                                   drop_isolated = TRUE,
                                   label_names = label_names,
                                   res.folder = paste0(res.folder, 'downstream/corr_networks/'))
          plot_correlation_network_casecontrol(pair_data_sub, sub_feats, group_labels,
                                               pair.str, subnetwork_j,
                                               cor_threshold_within = NA,
                                               cor_threshold_across = NA,
                                               cor_quant_within = 0.95,
                                               cor_quant_across = 0.95,
                                               drop_isolated = TRUE,
                                               label_names = label_names, 
                                               paste0(res.folder, 'downstream/casecontrol_corr_networks/'))
          
          plot_correlation_network_casecontrol_diff(pair_data_sub, sub_feats, group_labels,
                                               pair.str, subnetwork_j,
                                               paste0(res.folder, 'downstream/casecontrol_diff_corr_networks/'),
                                               cor_threshold_within = NA,
                                               cor_threshold_across = NA,
                                               cor_quant_within = 0.99,
                                               cor_quant_across = 0.99,
                                               drop_isolated = TRUE,
                                               label_names = label_names)
        }
      }
    }
    cat('\n')
  }
}

## Viz 1: phospho-protein subnetwork 1 ----
i <- 1
subnetwork_j <- 1
omic1 <- sort(omics.pairs[, i])[1]
omic2 <- sort(omics.pairs[, i])[2]
pair.str <- paste0(c(omic1, omic2), collapse='-')

X1 <- DATA[[omic1]]$RES[feats.list[[omic1]], all_samples]
X2 <- DATA[[omic2]]$RES[feats.list[[omic2]], all_samples]
pair_data_sub <- t(rbind(X1, X2))
sub_feats <- omicsModulesFeats[[pair.str]][[subnetwork_j]]
if (pair.str == 'phospho-protein') {
  pair.str.df <- read.csv(paste0(res.folder, 'tables/', pair.str, '_', distMethod, '_', hclustMethod, '.csv'), row.names=1)
  label_names <- setNames(pair.str.df$gene, pair.str.df$feature)
} else {
  label_names <- NULL
}
set.seed(42)
g <- plot_correlation_network_casecontrol_diff(pair_data_sub, sub_feats, group_labels,
                                               pair.str, subnetwork_j,
                                               paste0(res.folder, 'downstream/manuscript/'),
                                               cor_threshold_within = NA,
                                               cor_threshold_across = NA,
                                               cor_quant_within = 0.99,
                                               cor_quant_across = 0.99,
                                               drop_isolated = TRUE,
                                               label_names = label_names,
                                               long_title = F,
                                               return_graph = T)
# Label top 10 genes
g_abs <- g
E(g_abs)$weight <- abs(E(g_abs)$weight)

g_degrees <- strength(g_abs)
names(g_degrees) <- unname(label_names[names(g_degrees)])
sort(g_degrees, decreasing=T)

top_genes <- names(sort(g_degrees, decreasing=T)[1:10])
top_label_names <- label_names
top_label_names[!(top_label_names %in% top_genes)] <- ''

set.seed(42)
g <- plot_correlation_network_casecontrol_diff(pair_data_sub, sub_feats, group_labels,
                                               pair.str, subnetwork_j,
                                               paste0(res.folder, 'downstream/manuscript/'),
                                               cor_threshold_within = NA,
                                               cor_threshold_across = NA,
                                               cor_quant_within = 0.99,
                                               cor_quant_across = 0.99,
                                               drop_isolated = TRUE,
                                               label_names = top_label_names,
                                               long_title = F,
                                               return_graph = T,
                                               ext='_top10genes')

## Viz 2: metabolic.pos-phospho subnetwork 1 ----
i <- 7
subnetwork_j <- 1
omic1 <- sort(omics.pairs[, i])[1]
omic2 <- sort(omics.pairs[, i])[2]
pair.str <- paste0(c(omic1, omic2), collapse='-')

X1 <- DATA[[omic1]]$RES[feats.list[[omic1]], all_samples]
X2 <- DATA[[omic2]]$RES[feats.list[[omic2]], all_samples]
pair_data_sub <- t(rbind(X1, X2))
sub_feats <- omicsModulesFeats[[pair.str]][[subnetwork_j]]
if (any(c(omic1, omic2) %in% c('protein', 'phospho'))) {
  pair.str.df <- read.csv(paste0(res.folder, 'tables/', pair.str, '_', distMethod, '_', hclustMethod, '.csv'), row.names=1)
  label_names <- setNames(pair.str.df$gene, pair.str.df$feature)
  label_names[is.na(label_names)] <- ''
} else {
  label_names <- NULL
}
set.seed(42)
g <- plot_correlation_network_casecontrol_diff(pair_data_sub, sub_feats, group_labels,
                                               pair.str, subnetwork_j,
                                               paste0(res.folder, 'downstream/manuscript/'),
                                               cor_threshold_within = NA,
                                               cor_threshold_across = NA,
                                               cor_quant_within = 0.99,
                                               cor_quant_across = 0.99,
                                               drop_isolated = TRUE,
                                               label_names = label_names,
                                               long_title = F,
                                               return_graph = T)

# Label top 10 genes
g_abs <- g
E(g_abs)$weight <- abs(E(g_abs)$weight)

g_degrees <- strength(g_abs)
names(g_degrees) <- unname(label_names[names(g_degrees)])
sort(g_degrees, decreasing=T)

top_genes <- names(sort(g_degrees, decreasing=T)[1:37])
top_label_names <- label_names
top_label_names[!(top_label_names %in% top_genes)] <- ''

set.seed(42)
g <- plot_correlation_network_casecontrol_diff(pair_data_sub, sub_feats, group_labels,
                                               pair.str, subnetwork_j,
                                               paste0(res.folder, 'downstream/manuscript/'),
                                               cor_threshold_within = NA,
                                               cor_threshold_across = NA,
                                               cor_quant_within = 0.99,
                                               cor_quant_across = 0.99,
                                               drop_isolated = TRUE,
                                               label_names = top_label_names,
                                               long_title = F,
                                               return_graph = T,
                                               ext='_top10genes')