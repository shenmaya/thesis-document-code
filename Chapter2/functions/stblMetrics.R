# Functions to assess stability and omic breakdown

library(aricode)

jaccard <- function(a, b) {
  intersection = length(intersect(a, b))
  union = length(a) + length(b) - intersection
  return (intersection/union)
}

# Print out network sizes
# paths: Vector of folders containing .csv file
printSizes <- function(paths, omics_pair, verbose=TRUE, ext='') {
  
  metrics <- c()
  for (i in 1:length(paths)) {
    cat('run', i, '\n')
    path <- paths[i]
    file <- paste0(path, omics_pair, ext, '.csv')
    run.df <- read.csv(file, row.names=1)
    clusts <- unique(run.df$subnetwork)
    for (clust in clusts) {
      cat(nrow(run.df[run.df$subnetwork == clust,]), ' ')
    }
    cat('\n')
  }
  return(metrics)
}

# Assess omic breakdown of resulting clusters/subnetworks
# paths: Vector of folders containing .csv file
assessComp <- function(paths, omics_pair, metric='binary', verbose=TRUE, num_omes = 2, ext='') {
  
  metrics <- c()
  for (i in 1:length(paths)) {
    if (verbose) {
      cat('run', i, '\n')
    }
    path <- paths[i]
    file <- paste0(path, omics_pair, ext, '.csv')
    run.df <- read.csv(file, row.names=1)
    clusts <- unique(run.df$subnetwork)
    for (clust in clusts) {
      omics <- run.df[run.df$subnetwork == clust,]$omic
      if (verbose) {
        print(table(omics))
      }
      if (metric == 'binary') {
        # Is the cluster/subnetwork MULTI-omic?
        metrics <- c(metrics, length(table(omics)) > 1)
      } else if (metric == 'Pielou') {
        # Pielou's Evenness or Normalized Shannon Entropy
        fracs <- table(omics)/length(omics)
        metrics <- c(metrics, -sum(fracs * log(fracs))/log(num_omes))
      }
    }
  }
  return(metrics)
}

# Assess stability of resulting clusters/subnetworks via AMI or Jaccard
# paths: Vector of file paths to .rds objects containing clusters
# Assess stability of resulting clusters/subnetworks via AMI, ARI, or Jaccard
assessStability <- function(paths, omics_pair, metric='AMI') {
  
  # ARI and AMI require the same feature alignment logic
  if (metric %in% c('AMI', 'ARI')) {
    run_clusts <- list()
    run_feats <- list()
    
    for (i in 1:length(paths)) {
      path <- paths[i]
      res <- readRDS(path)[[omics_pair]]
      
      # Warning for single cluster
      if (length(res) == 1) {
        cat(paste0("Warning: one cluster found in file path index ", i, "\n"))
      } else if (length(res) == 0) {
        cat(paste0("Warning: zero clusters found in file path index ", i, "\n"))
      }
      
      clusts <- c()
      feats <- c()
      # Handle cases where res might be empty
      if(length(res) > 0) {
        for (j in 1:length(res)) {
          clusts <- c(clusts, rep(j, length(res[[j]])))
          feats <- c(feats, res[[j]])
        }
      }
      
      names(clusts) <- feats
      run_clusts[[i]] <- clusts
      run_feats[[i]] <- feats
    }
    
    # Get the union of all features that appear across the runs
    all_feats <- Reduce(union, run_feats)
    
    # Append the missing features as null cluster -1 for each run 
    for (i in 1:length(paths)) {
      null_feats <- setdiff(all_feats, run_feats[[i]])
      null_clusts <- rep(-1, length(null_feats))
      names(null_clusts) <- null_feats
      # Align orders
      run_clusts[[i]] <- c(run_clusts[[i]], null_clusts)[all_feats]
    }
    
  } else if (metric == 'Jaccard') {
    run_clusts <- list()
    for (i in 1:length(paths)) {
      path <- paths[i]
      res <- readRDS(path)[[omics_pair]]
      clusts <- unlist(res)
      run_clusts[[i]] <- clusts
    }
  }
  
  # Calculate metric across pairs of runs
  ij_pairs <- combn(1:length(paths), 2)
  metrics <- c()
  
  for (k in 1:ncol(ij_pairs)) {
    i_idx <- ij_pairs[1, k]
    j_idx <- ij_pairs[2, k]
    
    i_clusts <- run_clusts[[i_idx]]
    j_clusts <- run_clusts[[j_idx]]
    
    if (metric == 'AMI') {
      # Use aricode::AMI or equivalent
      metrics <- c(metrics, AMI(i_clusts, j_clusts))
    } else if (metric == 'ARI') {
      # Use aricode::ARI or mclust::adjustedRandIndex
      metrics <- c(metrics, ARI(i_clusts, j_clusts))
    } else if (metric == 'Jaccard') {
      # Standard set-based Jaccard logic
      inter <- length(intersect(i_clusts, j_clusts))
      uni <- length(union(i_clusts, j_clusts))
      metrics <- c(metrics, ifelse(uni == 0, 0, inter/uni))
    }
  }
  
  return(metrics)
}