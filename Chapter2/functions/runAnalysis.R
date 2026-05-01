# Functions for running sCCA + Feature Subsampling + Bootstrapping Analyses
# - 
# - 

# Function to run bagged sCCA with repeated feature subsampling
bootstrap_sCCA <- function(X_list, omics, bootstrapSamples, lambdas, seed, numBootstraps, numSubSmps, 
                           savepath, savefile, logfile=NA, sclFactors=NULL, omics.set='') {
  if (length(omics) != length(lambdas)) {
    stop('`omics` and `lambdas` must have the same length.')
  }
  if (length(intersect(names(X_list), omics)) != length(omics)) {
    stop('`omics` are not in all `X_list`.')
  }
  if (numBootstraps > ncol(bootstrapSamples)) {
    stop('Not enough bootstrap samples in `bootstrapSamples` matrix, each column is a sample.')
  }
  
  t0 <- Sys.time()
  dir.create(paste0(savepath, 'Abarbar/'))
  dir.create(paste0(savepath, 'Abars/'))
  if (!is.na(logfile)) {
    cat("Beginning", omics.set, ':', lambdas, "...\n", file = logfile, append = TRUE)
    cat(paste0('seed=', seed, "\n"), file = logfile, append = TRUE)
  }
  
  bootstrap_Abars <- foreach(b = 1:numBootstraps, .combine = append, .packages = c("SmCCNet", "Matrix", "doRNG"), .options.RNG=seed) %dorng% {
    
    bootstrap_sample <- bootstrapSamples[, b]
    
    featurelabel <- c()
    X_DX <- list()
    for (omic in omics) {
      X_DX[[paste0('X', omic)]] <- scale(t(X_list[[omic]])[bootstrap_sample,])
      featurelabel <- c(featurelabel, colnames(X_DX[[paste0('X', omic)]]))
    }
    
    # setting subsampling proportion to 0.7 bc num features > 300 for each omic
    Ws <- getRobustWeightsMulti(X=X_DX, Trait=NULL, Lambda=lambdas, s=rep(0.7, length(omics)),
                               NoTrait=FALSE, SubsamplingNum = numSubSmps, CCcoef = sclFactors)
    Abar <- getAbar(Ws, FeatureLabel = featurelabel) 
    
    if (!is.na(logfile)) {
      cat(paste("Bootstrap", b, "processing completed.\n"), file = logfile, append = TRUE)
    }
    list(Matrix(Abar, sparse=T))
  }
  t1 <- Sys.time()
  if (!is.na(logfile)) {
    cat(paste("Done with loop:", t1-t0, attr(t1-t0, "units"), "\n"), file = logfile, append = TRUE)
  }
  
  t0_saving <- Sys.time()
  saveRDS(bootstrap_Abars, paste0(savepath, 'Abars/', savefile, 'bootstrapAbars.rds'))
  t1_saving <- Sys.time()
  
  if (!is.na(logfile)) {
    cat(paste("Done with saving list:", t1_saving-t0_saving, attr(t1_saving-t0_saving, "units"), "\n"), file = logfile, append = TRUE)
  }

  bootstrap_Abarbar <- Reduce('+', bootstrap_Abars)
  bootstrap_Abarbar <- bootstrap_Abarbar/max(bootstrap_Abarbar)
  saveRDS(bootstrap_Abarbar, paste0(savepath, 'Abarbar/', savefile, 'bootstrapAbarbar.rds'))
  
  if (!is.na(logfile)) {
    cat(paste("Finished with", omics.set, "...\n"), file = logfile, append = TRUE)
    t1 <- Sys.time()
    cat(paste("Total time:", t1-t0, attr(t1-t0, "units"), "\n"), file = logfile, append = TRUE)
  }
  return(0)
}

# Function to run bagged sCCA with repeated feature subsampling taking in sparsity parameters per bootstrap
bootstrap_sCCA_bootSpars <- function(X_list, omics,
                                     sparsParams,
                                     bootstrapSamples, seed, numBootstraps, numSubSmps, savepath, savefile, 
                                     logfile=NA, sclFactors=NULL, omics.set='',
                                     saveAbar=F) {
  if (length(intersect(names(X_list), omics)) != length(omics)) {
    stop('`omics` are not in all `X_list`.')
  }
  if (numBootstraps > ncol(bootstrapSamples)) {
    stop('Not enough bootstrap samples in `bootstrapSamples` matrix, each column is a sample.')
  }
  if (is.data.frame(sparsParams)) {
    if (nrow(sparsParams) != numBootstraps) {
      stop('`sparsParams` must have number of rows = `numBootstraps`.')
    }
    sparsParamsDF <- T
  } else if (is.list(sparsParams)) {
    if (length(sparsParams) != numBootstraps) {
      stop('`sparsParams` must have length = `numBootstraps`.')
    }
    sparsParamsDF <- F
  } else {
    stop('Invalid type for `sparsParams`, must be dataframe or list.')
  }
  
  t0 <- Sys.time()
  dir.create(paste0(savepath, 'Abarbar/'))
  dir.create(paste0(savepath, 'Abars/'))

  if (!is.na(logfile)) {
    cat("Beginning", omics.set, ":\n", file = logfile, append = TRUE)
    cat(paste0('seed=', seed, "\n"), file = logfile, append = TRUE)
  }
  
  bootstrap_Abars <- foreach(b = 1:numBootstraps, .combine = append, 
                             .packages = c("SmCCNet", "Matrix", "doRNG"), 
                             .export = c("savepath", "savefile", "logfile", "sparsParams", 
                                         "X_list", "omics", "bootstrapSamples", "meta.samples", "numSubSmps"),
                             .options.RNG=seed) %dorng% {
                               
                               if (!is.na(logfile)) {
                                 cat(paste0("Starting bootstrap ", b, ".\n"), file = logfile, append = TRUE)
                               }
                               bootstrap_sample <- bootstrapSamples[, b]
                               
                               featurelabel <- c()
                               X_DX <- list()
                               for (omic in omics) {
                                 X_DX[[paste0('X', omic)]] <- scale(t(X_list[[omic]])[bootstrap_sample,])
                                 featurelabel <- c(featurelabel, colnames(X_DX[[paste0('X', omic)]]))
                               }
                               
                               # Load bootstrap-specific sparsity parameters
                               if (sparsParamsDF) {
                                 lambdas <- as.vector(unlist(sparsParams[b, 1:length(omics)]))
                               } else {
                                 lambdas <- sparsParams[[b]]
                               }
                               
                               # setting subsampling proportion to 0.7 bc num features > 300 for each omic
                               Ws <- getRobustWeightsMulti(X=X_DX, Trait=NULL, Lambda=lambdas, s=rep(0.7, length(omics)),
                                                           NoTrait=FALSE, SubsamplingNum = numSubSmps, CCcoef = sclFactors)
                               Abar <- getAbar(Ws, FeatureLabel = featurelabel) 
                              
                               if (saveAbar) {
                                 saveRDS(Abar, paste0(savepath, 'Abars/', savefile, 'bootstrapAbar_bootstrap', b, '.rds'))
                               }
                               
                               if (!is.na(logfile)) {
                                 cat(paste0("Bootstrap ", b, " processing completed.\n"), file = logfile, append = TRUE)
                               }
                               list(Matrix(Abar, sparse=T))
                             }
  t1 <- Sys.time()
  if (!is.na(logfile)) {
    cat(paste("Done with loop:", t1-t0, attr(t1-t0, "units"), "\n"), file = logfile, append = TRUE)
  }
  
  t0_saving <- Sys.time()
  saveRDS(bootstrap_Abars, paste0(savepath, 'Abars/', savefile, 'bootstrapAbars.rds'))
  t1_saving <- Sys.time()
  
  if (!is.na(logfile)) {
    cat(paste("Done with saving list:", t1_saving-t0_saving, attr(t1_saving-t0_saving, "units"), "\n"), file = logfile, append = TRUE)
  }
  
  bootstrap_Abarbar <- Reduce('+', bootstrap_Abars)
  bootstrap_Abarbar <- bootstrap_Abarbar/max(bootstrap_Abarbar)
  saveRDS(bootstrap_Abarbar, paste0(savepath, 'Abarbar/', savefile, 'bootstrapAbarbar.rds'))
  
  if (!is.na(logfile)) {
    cat(paste("Finished with", omics.set, "...\n"), file = logfile, append = TRUE)
    t1 <- Sys.time()
    cat(paste("Total time:", t1-t0, attr(t1-t0, "units"), "\n"), file = logfile, append = TRUE)
  }
  return(0)
}


# Function to get clusters from \tilde{A} (output of bagged sCCA with repeated feature subsampling)
clustSimMx <- function(Abar, distmethod='oneminus', hclustmethod='complete', minClustSize=20, C=10, CutHeight = 1-.1^10, omics.set='', savefigpath=NA) {
  
  if (distmethod == 'oneminus') {
    dist_ext <- paste0('_oneminus', '_', hclustmethod, '_WGCNA_minclust', minClustSize)
    
    hclust_bAbb <- hclust(as.dist(1-Abar), method=hclustmethod)
    # print(hclust_bAbb)
    clusts  <- cutreeDynamic(dendro = hclust_bAbb,  method="tree", minClusterSize = minClustSize)
    names(clusts) <- rownames(Abar)
    if (!is.na(savefigpath)) {
      extra_text <- paste0(", 1-X, minClustSize=", minClustSize)
      png(paste0(savefigpath, 'hclust', dist_ext, '_', omics.set, '.png'), width=12, height=8, units='in', res=300)
      plotDendroAndColors(hclust_bAbb, labels2colors(clusts), main=bquote(.(omics.set) ~ tilde(A) * .(extra_text)), dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05)
      dev.off()
    }
    if (all(clusts == 0)) {
      subnets <- c()
    } else {
      subnets <- list()
      for (j in 1:max(clusts)) {
        if (is.null(names(clusts))) {
          subnets[[j]] <- which(clusts == j)
        } else {
          subnets[[j]] <- names(which(clusts == j))
        }
      }
    }
  } else if (distmethod == 'expminus') {
    dist_ext <- paste0('_expminusC', C, '_', hclustmethod, '_WGCNA_minclust', minClustSize)
    
    hclust_bAbb <- hclust(as.dist(exp(-Abar*C)), method=hclustmethod)
    
    clusts  <- cutreeDynamic(dendro = hclust_bAbb,  method="tree", minClusterSize = minClustSize)
    names(clusts) <- rownames(Abar)
    # table(clusts)
    if (!is.na(savefigpath)) {
      extra_text <- paste0(", exp(-", C, "*X), minClustSize=",  minClustSize)
      png(paste0(savefigpath, 'hclust', dist_ext, '_', omics.set, '.png'), width=12, height=8, units='in', res=300)
      plotDendroAndColors(hclust_bAbb, labels2colors(clusts), main=bquote(.(omics.set) ~ tilde(A) * .(extra_text)), dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05)
      dev.off()
    }
    # print(table(clusts))
    if (all(clusts == 0)) {
      subnets <- c()
    } else {
      subnets <- list()
      for (j in 1:max(clusts)) {
        if (is.null(names(clusts))) {
          subnets[[j]] <- which(clusts == j)
        } else {
          subnets[[j]] <- names(which(clusts == j))
        }
      }
    }
  } else if (distmethod == 'SmCCNet') {
    dist_ext <- paste0('_SmCCNet', '_', hclustmethod)
    
    hc <- stats::hclust(stats::as.dist(1 - Abar), method=hclustmethod)
    cut.merge <- hc$merge[hc$height < CutHeight, ]
    lower.leaves <- sort(-cut.merge[cut.merge<0])
    
    grpID <- stats::cutree(hc, h = CutHeight)
    id <- grpID[lower.leaves]
    M <- lapply(seq_len(length(unique(id))), function(x){
      M.x <- lower.leaves[which(id == unique(id)[x])]
      return(M.x)
    })
    M_filtered <- M[sapply(M, length) >= minClustSize]
    
    subnets <- lapply(M_filtered, function(idx) rownames(Abar)[idx])
    # print(lapply(M, function(idx) rownames(Abar)[idx]))
    
    grpID_mod <- c()
    keptID <- sort(as.integer(names(table(id))))
    for (grp_i in 1:length(grpID)) {
      grp <- grpID[grp_i]
      if (names(grp) %in% unlist(subnets)) {
        grpID_mod <- c(grpID_mod, (1:length(keptID))[which(keptID == grp)])
      } else {
        grpID_mod <- c(grpID_mod, 0)
      }
    }
    # for (grp in grpID) {
    #   if (grp %in% keptID) {
    #     grpID_mod <- c(grpID_mod, (1:length(keptID))[which(keptID == grp)])
    #   } else {
    #     grpID_mod <- c(grpID_mod, 0)
    #   }
    # }
    if (!is.na(savefigpath)) {
      extra_text <- paste0(", SmCCNet Method, CutHeight=", CutHeight)
      png(paste0(savefigpath, 'hclust', dist_ext, '_', omics.set, '.png'), width=12, height=8, units='in', res=300)
      plotDendroAndColors(hc, labels2colors(grpID_mod), main=bquote( ~ .(omics.set) ~ tilde(A) * .(extra_text)), dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05)
      dev.off()
      }
  } else {
    stop('Invalid `distmethod` value. Must be c("oneminus", "expminus", "SmCCNet").')
  }
  
  return(subnets)
}

# Function to combine clusters across runs 
combClustRuns <- function(clustruns_list, method='hclust', linkmethod='complete', cutheight=0.4, minclustsize=10) {
  if (!(method %in% c('intersect', 'hclust'))) {
    stop('invalid `method`')
  }
  
  if (method == 'intersect') {
    lens <- unlist(lapply(clustruns_list, length))
    index_lists <- lapply(lens, seq_len)
    index_matrix <- as.matrix(do.call(expand.grid, index_lists))
    
    combFeats <- list()
    for (i in 1:nrow(index_matrix)) {
      run_idxs <- index_matrix[i,]
      intFeats <- unlist(clustruns_list[[1]][run_idxs[1]])
      for (j in 2:length(run_idxs)) {
        intFeats <- intersect(intFeats, unlist(clustruns_list[[j]][run_idxs[j]]))
      }
      if (length(intFeats) >= minclustsize) {
        combFeats[[length(combFeats)+1]] <- intFeats
      }
    }
  }
  
  if (method == 'hclust') {
    unionFeats <- unique(unlist(clustruns_list))

    adj_mat <- matrix(0, nrow = length(unionFeats), ncol = length(unionFeats),
                      dimnames = list(unionFeats, unionFeats))
    for (pairModulesFeats in clustruns_list) {
      for (module in pairModulesFeats) {
        adj_mat[module, module] <- adj_mat[module, module] + 1
      }
    }
    diag(adj_mat) <- 0 
    adj_mat <- adj_mat/length(clustruns_list)
    
    dist_mat <- as.dist(1 - adj_mat)
    hc <- hclust(dist_mat, method = linkmethod)
    clusters <- cutree(hc, h = cutheight)
    keepclusters <- as.integer(names(table(clusters)[table(clusters) >= minclustsize]))
    clusters <- clusters[clusters %in% keepclusters]
    combFeats <- split(names(clusters), clusters)
  }
  combFeats <- combFeats[order(sapply(combFeats, length), decreasing=T)]
  return(combFeats)
}





