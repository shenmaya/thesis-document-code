library(SmCCNet)
library(Matrix)
library(foreach)
library(doParallel)
library(doRNG)
library(dynamicTreeCut)
library(WGCNA)

# ALL OMICS 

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

path <- 'final/'
dataType <- 'featVar'
ext <- '_01_05_01_AllOmics_CV_rand500_discrete'
if (dataType == 'featVar') {
  numFeats <- 500
  folder <- paste0(path, 'featVar', numFeats, ext, '/')
  DATA_DX_feat_list <- readRDS(paste0(path, 'data/DATA_DXremoved_featVar', numFeats, '_list.rds'))
  feats.list <- readRDS(paste0(path, 'data/featVar', numFeats, '_list.rds'))
  sparsity.folderpath <- paste0(path, 'sparsityTuning/featVar', numFeats, ext, '/')
} else if (dataType == 'featImb') {
  propDropVar <- 0.1
  imbRatio <- 2
  folder <- paste0(path, 'featImb', imbRatio, '_propDrop', propDropVar, ext, '/')
  DATA_DX_feat_list <- readRDS(paste0(path, 'data/DATA_DXremoved_featImb', imbRatio, '_propDrop', propDropVar, '_list.rds'))
  feats.list <- readRDS(paste0(path, 'data/featImb', imbRatio, '_propDrop', propDropVar, '_list.rds'))
  sparsity.folderpath <- paste0(path, 'sparsityTuning/featImb', imbRatio, '_propDrop', propDropVar, ext, '/')
} else {
  stop('Invalid `dataType`.')
}
dir.create(paste0(folder))

# Get sparsity parameters ----
folderpath <- 'sparsparam/'
dir.create(folderpath)

# --- Setup Parallel Backend ---
Sys.setenv(OMP_NUM_THREADS = "1")
Sys.setenv(MKL_NUM_THREADS = "1")

num_cores <- 25 # parallel::detectCores() - 1
cl <- makeCluster(num_cores)
registerDoParallel(cl)


# number of folds for K-Fold CV
K <- 5
# tuning parameter candidate range for each omics data
minTune <- 0.1
maxTune <- 0.5
# tuning parameter candidate length for each omics data
tuneLength <- length(seq(minTune, maxTune, 0.1))

numRuns <- 1000
BootstrapNum <- 1000
bootstrap_seed <- 42
nRandom <- 100

logfile <- paste0(folderpath, "sparsparam-stability-allomics-run1-rand", nRandom, "-discrete-", numRuns, "runs-screen-output-", Sys.Date(),".txt")
sink(logfile)

cat(paste0('K = ', K), '\n')
cat(paste0('minTune = ', minTune), '\n')
cat(paste0('maxTune = ', maxTune), '\n')
cat(paste0('tuneLength = ', tuneLength), '\n')

bootstraps_mx <- readRDS(paste0('bootstrap_samples/paired_bootstraps', BootstrapNum, '_seed', bootstrap_seed, '.rds'))
cat(paste0('numRuns = ', numRuns), '\n')
cat(paste0('BootstrapNum = ', BootstrapNum), '\n')
cat(paste0('bootstrap_seed = ', bootstrap_seed), '\n')
cat(paste0('num_cores = ', num_cores), '\n')

t0 <- Sys.time()

allfolder <- paste0('all_run1_rand', nRandom, '_discrete/')

cat("Starting Sparsity Selection for All Omics \n", file = logfile, append = TRUE)
cat("K =", K, "| tuneLength =", tuneLength, "\n", file = logfile, append = TRUE)

# --- Parallel Inner Loop (Bootstraps) ---
# We use .dopar to run the numRuns in parallel

optParam_list <- foreach(bootstrap_j = 1:numRuns, 
                         .packages = c(),
                         .export = c("bootstraps_mx", "X1", "X2", "meta.samples",  # "selectSparsSmCCNet_CV", "getCanCorMultiNoPheno"
                                     "folderpath", "allfolder", "logfile")) %dopar% {
                                       # Sys.sleep(runif(1, 0, 5))
                                       source('functions/sparsityTuning.R')
                                       
                                       samples <- bootstraps_mx[, bootstrap_j]
                                       
                                       X_DX <- list()
                                       for (omic in omics.sets) {
                                         X_DX[[paste0('X', omic)]] <- scale(t(DATA_DX_feat_list[[omic]])[samples,])
                                       }
                                       Y_DX <- meta.samples[samples, "DX", drop=F] * 0
                                       
                                       cat("Starting bootstrap", bootstrap_j, "\n", file = logfile, append = TRUE)
                                       
                                       # t0_spars <- Sys.time()
                                       # Newly added: set seed
                                       unique_seed <- (bootstrap_seed * 10000) + bootstrap_j
                                       
                                       # Run sparsity selection
                                       # Note: If selectSparsSmCCNet_CV doesn't have a 'logfile' argument, 
                                       # we can use sink(pair_logfile, append=TRUE) inside the worker.
                                       overallCVInfo <- selectSparsSmCCNet_CV(X_DX, Y_DX, tuneLength, minTune, maxTune,
                                                                              paste0(folderpath, allfolder), K=K, 
                                                                              ext=paste0('_bootstrap', bootstrap_j),
                                                                              savefolddata=F, saveCVinfo=T,
                                                                              seed=unique_seed,
                                                                              searchMethod='random', nRandom=nRandom)
                                       
                                       # t1_spars <- Sys.time()
                                       # tdiff_spars <- as.numeric(difftime(t1_spars, t0_spars, units = "secs"))
                                       
                                       optIdx <- which.min(overallCVInfo$scaledPredError)
                                       return(overallCVInfo[optIdx,])
                                     }

# Combine results from parallel workers
optParam_df <- do.call(rbind, optParam_list)

rownames(optParam_df) <- NULL
write.csv(optParam_df, paste0(folderpath, allfolder, 'optParams_rand', nRandom, '_discrete.csv'), row.names=F)

stopCluster(cl)
t1 <- Sys.time()
print(t1 - t0)
sink()


# Run BFsCCA ----

SubsamplingNum <- 100
BootstrapNum <- 1000
detectCores()

Sys.setenv(OMP_NUM_THREADS = "1")
Sys.setenv(MKL_NUM_THREADS = "1")
Sys.setenv(OPENBLAS_NUM_THREADS = "1")
num_cores <- 25

seed <- 1
seed_check <- c()

cl <- makeCluster(num_cores)
registerDoParallel(cl)

t0_outer <- Sys.time()
for (run_i in 1:3) {
  cat('run', run_i, '\n')
  t0_run <- Sys.time()
  res.folder <- paste0(path, folder, 'bootstrap/cores', num_cores, '_run', run_i, '/')
  dir.create(res.folder)
  
  log.folderpath <- paste0(res.folder, 'logs/')
  dir.create(log.folderpath)
  dir.create(paste0(res.folder, 'Abars/'))
  dir.create(paste0(res.folder, 'Abarbar/'))
  
  bootstrap_seed <- 42+(run_i-1)
  bootstraps_mx <- readRDS(paste0(path, 'bootstrap_samples/paired_bootstraps', BootstrapNum, '_seed', bootstrap_seed, '.rds'))
  
  optParam_df <- read.csv(paste0(folderpath, 'all_run', run_i, '_rand500_discrete/', 'optParams.csv'))
  
  logfile <- paste0(log.folderpath, 'log_', 'all', '.txt')
  # This wipes the log once at the very start of the run
  if (file.exists(logfile)) file.create(logfile)
  
  cat("Paired bootstrap seed =", bootstrap_seed, "\n", file = logfile, append = TRUE)
  bootstrap_sCCA_bootSpars(X_list=DATA_DX_feat_list, omics=omics.sets, 
                           sparsParams=optParam_df,
                           bootstrapSamples=bootstraps_mx,
                           numBootstraps=BootstrapNum, numSubSmps=SubsamplingNum, seed=seed,
                           savepath=res.folder, savefile=paste0('all', '_'), 
                           logfile=logfile, omics.set='all')
  
  cat(paste0("completed successfully using seed ", seed, "\n"))
  seed_check <- c(seed_check, seed)
  # Update seed for next run
  seed <- seed + 1
  
  t1_run <- Sys.time()
  print(t1_run - t0_run)
}
t1_outer <- Sys.time()
print(t1_outer-t0_outer) 

# Stop cluster
stopCluster(cl)

## Get clusters ----
distMethod <- 'oneminus'
hclustMethod <- 'average'

for (run_i in 1:3) {
  cat('run', run_i, '\n')
  t0_run <- Sys.time()
  res.folder <- paste0(folder, 'cores', num_cores, '_run', run_i, '/')
  dir.create(paste0(res.folder, 'tables/'))
  
  hclustplot.folder <- paste0(res.folder, 'hclustplots/')
  dir.create(hclustplot.folder)
  
  omicsModulesFeats <- list()
  set.seed(run_i)
  
  omic <- 'all'
  bootstrap_Abarbar <- readRDS(paste0(res.folder, 'Abarbar/', omic, '_bootstrapAbarbar.rds'))
  bootstrap_Abarbar <- bootstrap_Abarbar/max(bootstrap_Abarbar)
  
  subnets <- clustSimMx(bootstrap_Abarbar, distmethod=distMethod, hclustmethod=hclustMethod, minClustSize=20, 
                        omics.set=omic, savefigpath=hclustplot.folder)
  
  omicsModulesFeats[[omic]] <- subnets
  
  omictypes <- c()
  feats <- c()
  genes <- c()
  subnetwork_idxs <- c()
  if (length(omicsModulesFeats[['all']]) > 0) {
    for (subnetwork_j in 1:length(omicsModulesFeats[['all']])) {
      subnetwork <- omicsModulesFeats[['all']][[subnetwork_j]]
      subnetwork_idxs <- c(subnetwork_idxs, rep(subnetwork_j, length(subnetwork)))
      
      subnetwork_feats_list <- list()
      subnetwork_omics <- c()
      for (omic in omics.sets) {
        subnetwork_feats_list[[omic]] <- intersect(rownames(DATA[[omic]]$DA), subnetwork)
        subnetwork_omics <- c(subnetwork_omics, rep(omic, length(subnetwork_feats_list[[omic]])))
      }
      subnetwork <- unlist(subnetwork_feats_list)
      feats <- c(feats, subnetwork)
      omictypes <- c(omictypes, subnetwork_omics)
      
      subnetwork_genes <- c()
      if ('protein' %in% subnetwork_omics) {
        subnetwork_genes <- c(subnetwork_genes, DATA[['protein']]$DA[subnetwork[which(subnetwork_omics == 'protein')],]$MASTER.GENE)
      }
      if ('phospho' %in% subnetwork_omics) {
        subnetwork_genes <- c(subnetwork_genes, DATA[['phospho']]$DA[subnetwork[which(subnetwork_omics == 'phospho')],]$MASTER.GENE)
      }
      if (length(subnetwork_genes) < length(subnetwork)) {
        subnetwork_genes <- c(subnetwork_genes, rep(NA, length(subnetwork) - length(subnetwork_genes)))
      }
      genes <- c(genes, subnetwork_genes)
    }
    all.df <- data.frame('omic'=omictypes,
                         'feature'=feats,
                         'gene'=genes,
                         'subnetwork'=subnetwork_idxs)
    row.names(all.df) <- NULL
    all.df$omic <- factor(all.df$omic, levels=omics.sets)
    all.df <- all.df[order(all.df$omic, all.df$feature),]
    write.csv(all.df, paste0(res.folder, 'tables/', 'all_', distMethod, '_', hclustMethod, '.csv'))
  }
  saveRDS(omicsModulesFeats, paste0(res.folder, 'modulesFeats_Abarbar_', distMethod, '_', hclustMethod, '.rds'))
  print(lapply(omicsModulesFeats, function(x) {unlist(lapply(x, length))}))
  print(unlist(lapply(omicsModulesFeats, length)))
}

# Downstream/Post-Hoc Analyses ----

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

downstream_df <- data.frame()

t0_outer <- Sys.time()
for (run_i in 1:1) {
  t0 <- Sys.time()
  
  res.folder <- paste0(folder, 'cores', num_cores, '_run', run_i, '/')
  dir.create(paste0(res.folder, 'downstream/'), showWarnings = FALSE)
  cat('run', run_i, '\n')
  
  omicsModulesFeats <- readRDS(paste0(res.folder, 'modulesFeats_Abarbar_', distMethod, '_', hclustMethod, '.rds'))
  
  target_key <- "all"
  
  if (target_key %in% names(omicsModulesFeats)) {
    for (subnetwork_j in 1:length(omicsModulesFeats[[target_key]])) {
      subnetwork_j_feats <- omicsModulesFeats[[target_key]][[subnetwork_j]]
      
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
  }
  write.csv(downstream_df, paste0(res.folder, 'downstream/comb_df_', distMethod, '_', hclustMethod, '.csv'))
}
print(Sys.time() - t0_outer)

# Plotting Correlation Networks ----

all.df <- read.csv(paste0(res.folder, 'tables/', 'all_', distMethod, '_', hclustMethod, '.csv'), row.names=1)
X <- do.call(rbind, DATA_DX_feat_list)
X_clust <- X[all.df$feature,]
cor_clust <- cor(t(X_clust))

library(igraph)
library(RColorBrewer)

# --- 1. PREPARE DATA & COLORS ---

# Define the 5 omics types and colors
omic_types <- c("lipid.neg", "metabolic.neg", "metabolic.pos", "phospho", "protein")
omic_colors <- brewer.pal(5, "Set1")
names(omic_colors) <- omic_types

# Ensure nodes in the correlation matrix match the dataframe rows
# We filter all.df to only include features present in cor_clust
all.df_filtered <- all.df[all.df$feature %in% rownames(cor_clust), ]
# Reorder all.df to match the correlation matrix order exactly
all.df_sorted <- all.df_filtered[match(rownames(cor_clust), all.df_filtered$feature), ]

# --- 2. FULL CORRELATION NETWORK ---

g_full <- graph_from_adjacency_matrix(cor_clust, mode = "undirected", 
                                      weighted = TRUE, diag = FALSE)

# Assign Node Attributes
V(g_full)$color <- omic_colors[all.df_sorted$omic]
V(g_full)$label <- NA 
V(g_full)$size <- 4

# Assign Edge Attributes
E(g_full)$color <- ifelse(E(g_full)$weight > 0, "#377EB8", "#E41A1C") # Blue (+), Red (-)
E(g_full)$width <- abs(E(g_full)$weight) * 1.5

# FIX: Calculate layout using ABSOLUTE weights to avoid C-level error
# We use a smaller area/repulsion for full graphs to prevent explosion
coords_full <- layout_with_fr(g_full, weights = abs(E(g_full)$weight))

# --- 3. THRESHOLDED NETWORK (FIXED) ---

threshold <- 0.3
cor_thresh <- cor_clust
cor_thresh[abs(cor_thresh) < threshold] <- 0

g_thresh <- graph_from_adjacency_matrix(cor_thresh, mode = "undirected", 
                                        weighted = TRUE, diag = FALSE)

# Clean up: Remove nodes that have no connections
g_thresh <- delete_vertices(g_thresh, V(g_thresh)[degree(g_thresh) == 0])

# Match attributes
node_names_t <- V(g_thresh)$name
all.df_t <- all.df[match(node_names_t, all.df$feature), ]

V(g_thresh)$color <- omic_colors[all.df_t$omic]
V(g_thresh)$label <- NA
V(g_thresh)$size <- 5

# Styling edges
E(g_thresh)$color <- ifelse(E(g_thresh)$weight > 0, 
                            adjustcolor("#377EB8", alpha.f = 0.5), 
                            adjustcolor("#E41A1C", alpha.f = 0.5))
E(g_thresh)$width <- abs(E(g_thresh)$weight) * 4

# --- THE FIX FOR THE ERROR ---
# 1. Create a positive attribute on the edges
E(g_thresh)$abs_weight <- abs(E(g_thresh)$weight)

# 2. Call the layout using the specific parameter 'charge' or 'spring.length' 
# or simply let it use the existing graph structure. 
# For graphopt, we usually control the 'charge' or 'spring.constant'.
# However, to avoid the 'unused argument' error, we call it like this:
coords_t <- layout_with_graphopt(g_thresh) 
# Note: layout_with_graphopt will automatically use the edge structure. 
# If you want the weights to strictly drive the distance, FR is usually better.

# --- 4. PLOTTING ---

# Setup plot area
par(mfrow = c(1, 2), mar = c(1, 1, 3, 1))

# Plot 1: Full
plot(g_full, layout = coords_full, main = "Full Correlation Network")

# Plot 2: Thresholded
plot(g_thresh, layout = coords_t, main = paste0("Thresholded (|r| > ", threshold, ")"))

# Add shared legend
legend("bottom", inset = c(0, -0.05), legend = names(omic_colors), 
       fill = omic_colors, title = "Omic Type", horiz = TRUE, bty = "n", cex = 0.8)



# Define your two thresholds
thresh_within <- 0.85 # Usually stricter for same-omic
thresh_across <- 0.75  # Usually more lenient to find cross-talk

# Create a filtered correlation matrix
cor_dual <- cor_clust
node_names <- rownames(cor_dual)

for(i in 1:nrow(cor_dual)){
  for(j in 1:ncol(cor_dual)){
    if(i == j) next
    
    # Get omic types for the two nodes
    type_i <- all.df_sorted$omic[all.df_sorted$feature == node_names[i]]
    type_j <- all.df_sorted$omic[all.df_sorted$feature == node_names[j]]
    
    val <- abs(cor_dual[i,j])
    
    if(type_i == type_j){
      # Within-omic check
      if(val < thresh_within) cor_dual[i,j] <- 0
    } else {
      # Across-omic check
      if(val < thresh_across) cor_dual[i,j] <- 0
    }
  }
}

# Create the graph from the dual-thresholded matrix
g_dual <- graph_from_adjacency_matrix(cor_dual, mode = "undirected", 
                                      weighted = TRUE, diag = FALSE)

# Remove orphans (nodes with no connections after filtering)
g_dual <- delete_vertices(g_dual, V(g_dual)[degree(g_dual) == 0])


# Re-match metadata for the surviving nodes
node_order_dual <- V(g_dual)$name
all.df_dual <- all.df[match(node_order_dual, all.df$feature), ]

# Node Styling
V(g_dual)$color <- omic_colors[all.df_dual$omic]
V(g_dual)$label <- all.df_dual$gene  # Use Gene names for labels
V(g_dual)$label.cex <- 0.5            # Small text for circle layout
V(g_dual)$label.color <- "black"
V(g_dual)$label.dist <- 1             # Push labels outside the circle nodes
V(g_dual)$size <- 3

# Edge Styling
E(g_dual)$color <- ifelse(E(g_dual)$weight > 0, 
                          adjustcolor("#377EB8", alpha.f = 0.4), 
                          adjustcolor("#E41A1C", alpha.f = 0.4))
E(g_dual)$width <- abs(E(g_dual)$weight) * 3

pdf(paste0("Circular_Dual_Threshold_Network.pdf"), width = 16, height = 16)

# Increase margins to make room for labels outside the circle
par(mar = c(5, 5, 5, 5))

plot(g_dual, 
     layout = layout_in_circle(g_dual), 
     main = paste0("Circular Network\nWithin-Thresh: ", thresh_within, 
                   " | Across-Thresh: ", thresh_across),
     vertex.frame.color = NA)

legend("bottom", legend = names(omic_colors), fill = omic_colors, 
       title = "Omic Type", horiz = TRUE, bty = "n", cex = 1.2)

dev.off()

# --- 1. Thresholding Matrix ---
cor_bridge <- cor_clust
signaling <- c("protein", "phospho")
metabolic <- c("lipid.neg", "metabolic.neg", "metabolic.pos")

# Initialize vectors to hold absolute correlation values for each group
vals_within <- c()
vals_island <- c()
vals_bridge <- c()

# Extract values (only need upper triangle to avoid duplicates and diagonal)
for(i in 1:(nrow(cor_clust)-1)){
  for(j in (i+1):ncol(cor_clust)){
    type_i <- all.df_sorted$omic[i]
    type_j <- all.df_sorted$omic[j]
    val <- abs(cor_clust[i,j])
    
    if(type_i == type_j){
      vals_within <- c(vals_within, val)
    } else if ((type_i %in% signaling & type_j %in% signaling) | 
               (type_i %in% metabolic & type_j %in% metabolic)) {
      vals_island <- c(vals_island, val)
    } else {
      vals_bridge <- c(vals_bridge, val)
    }
  }
}

# Calculate the 90th percentile (keeping top 10%) for each
within_omics_thresh <- quantile(vals_within, 0.975, na.rm = TRUE)
across_omics_sametype_thresh <- quantile(vals_island, 0.975, na.rm = TRUE)
across_omics_difftype_thresh <- quantile(vals_bridge, 0.975, na.rm = TRUE)
within_omics_thresh
across_omics_sametype_thresh
across_omics_difftype_thresh

# within_omics_thresh <- 0.85
# across_omics_sametype_thresh <- 0.75
# across_omics_difftype_thresh <- 0.35

for(i in 1:nrow(cor_bridge)){
  for(j in 1:ncol(cor_bridge)){
    if(i == j) next
    type_i <- all.df_sorted$omic[i]
    type_j <- all.df_sorted$omic[j]
    val <- abs(cor_bridge[i,j])
    
    if(type_i == type_j){
      if(val < within_omics_thresh) cor_bridge[i,j] <- 0
    } else if ((type_i %in% signaling & type_j %in% signaling) | 
               (type_i %in% metabolic & type_j %in% metabolic)) {
      if(val < across_omics_sametype_thresh) cor_bridge[i,j] <- 0
    } else {
      if(val < across_omics_difftype_thresh) cor_bridge[i,j] <- 0
    }
  }
}

# --- 2. Create Graph and Clean Orphans ---
g_dual <- graph_from_adjacency_matrix(cor_bridge, mode = "undirected", weighted = TRUE, diag = FALSE)
g_dual <- delete_vertices(g_dual, V(g_dual)[degree(g_dual) == 0])

# --- 3. FIX LABELS AND METADATA ---
# This step is critical: Re-align metadata to ONLY the surviving nodes
all.df_dual <- all.df_sorted[match(V(g_dual)$name, all.df_sorted$feature), ]

# Use Gene name if available; otherwise, use Feature ID
# V(g_dual)$label <- ifelse(is.na(all.df_dual$gene) | all.df_dual$gene == "", 
#                           V(g_dual)$name, 
#                           all.df_dual$gene)
V(g_dual)$label <- all.df_dual$gene

# --- 4. Styling and Edges ---
E(g_dual)$color <- ifelse(E(g_dual)$weight > 0, 
                          adjustcolor("#377EB8", alpha.f = 0.6), # Blue
                          adjustcolor("#E41A1C", alpha.f = 0.6)) # Red

# Calculate layout
set.seed(42)
coords_fr <- layout_with_fr(g_dual, weights = abs(E(g_dual)$weight))

plot_subtitle <- paste0(
  # "Top 10% Thresholds: ",
  "Thresholds: ",
  "Within: ", round(within_omics_thresh, 2), 
  " | Island: ", round(across_omics_sametype_thresh, 2), 
  " | Bridge: ", round(across_omics_difftype_thresh, 2)
)

# --- 5. Plot to PDF ---
pdf("FR_HighThresh_Network_Colored_GeneONLY.pdf", width = 16, height = 16)
par(mar = c(5, 5, 5, 5))

plot(g_dual, 
     layout = coords_fr, 
     vertex.size = 4,           
     vertex.color = omic_colors[all.df_dual$omic],
     vertex.label = V(g_dual)$label, # Explicitly pass the new labels
     vertex.label.cex = 0.6, 
     vertex.label.dist = 1.2,
     vertex.label.color = "black",
     vertex.frame.color = "white",
     edge.color = E(g_dual)$color, 
     edge.width = abs(E(g_dual)$weight) * 5, 
     main = "FR Layout: High Threshold Multi-Omic Network") 

mtext(plot_subtitle, 
      side = 3, line = 0.5, cex = 1.2)

legend("bottom", legend = names(omic_colors), fill = omic_colors, 
       title = "Omic Type", horiz = TRUE, bty = "n", cex = 1.2)

dev.off()


# 1. Ensure the correlation matrix and all.df are perfectly aligned
all.df_sorted <- all.df[match(rownames(cor_clust), all.df$feature), ]
omics_levels <- unique(all.df_sorted$omic)

# 2. Create an empty matrix to store averages
avg_cor_mat <- matrix(NA, nrow = length(omics_levels), ncol = length(omics_levels),
                      dimnames = list(omics_levels, omics_levels))

# 3. Calculate Mean Absolute Correlation for each pair of omics
for(type1 in omics_levels) {
  for(type2 in omics_levels) {
    # Get indices for each omic type
    idx1 <- which(all.df_sorted$omic == type1)
    idx2 <- which(all.df_sorted$omic == type2)
    
    # Extract the sub-matrix of correlations
    sub_mat <- cor_clust[idx1, idx2]
    
    # Use absolute values to measure 'strength' regardless of sign
    # We exclude diagonal (self-correlation) if type1 == type2
    if(type1 == type2){
      avg_cor_mat[type1, type2] <- mean(abs(sub_mat[lower.tri(sub_mat)]))
    } else {
      avg_cor_mat[type1, type2] <- mean(abs(sub_mat))
    }
  }
}

print(round(avg_cor_mat, 3))
