
#' Prunes modules based on arguments
#' 
#' @param modules A list of vectors containing modules, each feature is an integer (e.g. output of getOmicsModules). 
#' @param features A vector containing all features (in order)
#' @param multiOmicsOnly A boolean indicating whether single-omics modules should be dropped, default=FALSE
#' @param omics.feature.list A list containing features of each omic, default=NA
#' @param minSize An integer, modules of size smaller than this are dropped, default=NA
#' @param maxSize An integer, modules of size greater than this are dropped, default=NA
#' @param renameModules A boolean indicating whether modules should be renamed 1:numModules after pruning, default=FALSE
#' @returns A list of vectors containing pruned modules. 
#' @examples
#'
#' 
pruneModules <- function(modules, features, multiOmicsOnly=FALSE, omics.feature.list=NA, 
                         minSize=NA, maxSize=NA, renameModules=FALSE, verbose=FALSE) {
  
  if (!multiOmicsOnly & is.na(minSize) & is.na(maxSize)) {
    warning('No pruning to be done with inputted arguments.')
    return()
  }
  if (multiOmicsOnly & any(is.na(omics.feature.list))) {
    stop('`multiOmicsOnly` is TRUE so a `omics.feature.list` must be inputted.')
  } 
  if (max(unlist(modules)) > length(features)) {
    stop('Are you sure you are inputting the right features? `features` does not contain enough features.')
  }
  
  pruneBool <- F
  newModules <- list()
  ctr <- 1
  for (i in 1:length(modules)) {
    module <- modules[[i]]
    # Check if module is too small 
    if (!is.na(minSize)) {
      if (length(module) < minSize) {
        pruneBool <- T
        next
      }
    }
    # Check if module is too big
    if (!is.na(maxSize)) {
      if (length(module) > maxSize) {
        pruneBool <- T
        next
      }
    }
    # Check if module is single-omics
    if (multiOmicsOnly) {
      module.features <- features[module]
      
      module.omics <- sapply(module.features, function(feat) {
        match(TRUE, sapply(omics.feature.list, function(sublist) feat %in% sublist))
      })
      if (length(table(module.omics)) == 1) {
        pruneBool <- T
        next
      }
      if (verbose) {
        print(table(module.omics))
      }
      
    }
    
    if (renameModules) {
      newModules[[ctr]] <- module
      ctr <- ctr + 1
    } else {
      newModules[[i]] <- module
    }
  }
  if (!pruneBool) {
    warning('No pruning done')
  }
  return(newModules)
}

getFeatOmicTypes <- function(features, omics.feature.list) {
  module.omics <- sapply(features, function(feat) {
    match(TRUE, sapply(omics.feature.list, function(sublist) feat %in% sublist))
  })
  
  return(names(omics.feature.list)[module.omics])
}

getFeatModuleNums <- function(features, modules.feature.list) {
  module.omics <- sapply(features, function(feat) {
    match(TRUE, sapply(modules.feature.list, function(sublist) feat %in% sublist))
  })
  
  return(names(modules.feature.list)[module.omics])
}

#' Scale your networks
#' 
#' @param networks A list of networks as weight matrices. 
#' @param scaleType 
#' @returns A list of the same networks scaled.
#' @examples
#'
#' 
scaleNetworks <- function(networks, scaleType='byNetwork') {
  if (length(networks) == 0) {
    stop('No networks passed in, `networks` is empty.')
  }
  if (!(scaleType %in% c('byNetwork', 'acrossNetworks'))) {
    stop('Invalid `scaleType` value, must be `byNetwork` or `acrossNetworks`.')
  }
  if (length(unique(lapply(networks, dim))) > 1) {
    warning(paste0('Networks in `networks` have different dimensions: ', 
                   paste0(sapply(lapply(networks, dim), function(x) paste0("c(", paste(x, collapse = ", "), ")")), collapse = " ")))
  }
  if (is.null(names(networks))) {
    stop('`networks` must have string names.')
  }
  
  scaled_networks <- list()
  if (scaleType == 'byNetwork') {
    for (network_id in names(networks)) {
      network <- networks[[network_id]]
      min_val <- min(network)
      max_val <- max(network)
      if (min_val == max_val) {
        warning(paste0('Network ', network_id, ' is unscaled due to the weights all being the same.'))
        scaled_networks[[network_id]] <- network
      } else {
        scaled_networks[[network_id]] <- (network - min_val)/(max_val-min_val)
      }
    }
  } else {
    min_val <- min(unlist(networks))
    max_val <- max(unlist(networks))
    if (min_val == max_val) {
      warning(paste0('All networks are unscaled due to the weights all being the same.'))
      scaled_networks <- networks
    } else {
      for (network_id in names(networks)) {
        network <- networks[[network_id]]
        scaled_networks[[network_id]] <- (network - min_val)/(max_val-min_val)
      }
    }
  }
  return(scaled_networks)
}


#' Scale your networks
#' 
#' @param networks A list of networks as weight matrices. 
#' @param scaleType 
#' @returns A list of the same networks scaled.
#' @examples
#'
#' 
getUnSclABar <- function(Ws, FeatureLabel = NULL){
  # require(Matrix)
  if(is.null(dim(Ws))){
    Abar <- Matrix::Matrix(abs(Ws) %o% abs(Ws), sparse = TRUE)
  }else{
    b <- nrow(Ws)
    Abar <- matrix(0, nrow = b, ncol = b)
    for(ind in seq_len(ncol(Ws))){
      # w <- methods::as(abs(Ws[ , ind]), "sparseVector")
      w <- abs(Ws[ , ind])
      A <- Matrix::tcrossprod(w, w)
      Abar <- Abar + A
    }
  }
  # set the diagonal of the adjacency matrix to 0
  diag(Abar) <- 0
  if(is.null(FeatureLabel)){
    stop("Need to provide FeatureLabel.")
  }
  # set feature names in adjacency matrix
  colnames(Abar) <- rownames(Abar) <- FeatureLabel
  # return the adjacency matrix
  return(Abar)
}


