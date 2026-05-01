# Functions to write 
# - Function to tune sparsity parameters lambda1, lambda2 for pairwise SmCCNet
# - Function to tune sparsity parameter c for sLED

library(SmCCNet)
library(plotly)
library(reshape2)
library(lhs)

# Modified SmCCNet getCanCorMulti function, calculates correlation without phenotype
getCanCorMultiNoPheno <- function(X, CCWeight)
{
  omics_projection <- purrr::map(1:length(X), function(xx){
    X[[xx]] %*% CCWeight[[xx]]
  })
  omics_projection <- do.call(cbind, omics_projection)
  omics_cor <- stats::cor(omics_projection)
  omics_cor <- mean(omics_cor[upper.tri(omics_cor)])
  
  return(omics_cor)
}

getCanCorMultiNoPheno_scalingFactor <- function(X, CCWeight, CCcoef)
{
  # projection
  omics_projection <- purrr::map(1:length(X), function(xx){
    X[[xx]] %*% CCWeight[[xx]]
  })
  omics_projection <- do.call(cbind, omics_projection)
  # calculate correlation between omics projection
  omics_cor <- stats::cor(omics_projection)
  # only extract the upper triangle of correlation matrix
  omics_cor <- omics_cor[upper.tri(omics_cor)]
  # calculate canonical correlation (pairwise between-omics)
  CCBetween <- sum(CCcoef[1:length(X)] * omics_cor)
  
  return(CCBetween)
  
}


# Function to run K-Fold CV for SmCCNet
selectSparsSmCCNet_CV <- function(X, Y, tuneLength, minTune, maxTune, CVDir, ext='', 
                                  K=5, seed=42, savefolddata=T, saveCVinfo=T, 
                                  searchMethod=c('grid', 'random', 'LHS'), nRandom=NULL) {
  num_omics <- length(X)
  N <- nrow(X[[1]])
  
  searchMethod <- match.arg(searchMethod)
  
  # validate nRandom
  if (searchMethod %in% c('random', 'LHS') & is.null(nRandom)) {
    stop("nRandom must be specified when searchMethod is 'random' or 'LHS'")
  }
  
  # create PenExpand based on search method
  set.seed(seed)
  if (searchMethod == 'grid') {
    penSelect <- matrix(0, nrow = tuneLength, ncol = num_omics)
    for (Idx in 1:ncol(penSelect)) {
      penSelect[,Idx] <- seq(from = minTune, to = maxTune, length.out = tuneLength)
    }
    list_cols <- as.list(as.data.frame(penSelect))
    PenExpand <- do.call(expand.grid, list_cols)
  } else if (searchMethod == 'random') {
    discrete_vals <- seq(from = minTune, to = maxTune, length.out = tuneLength)
    PenExpand <- as.data.frame(matrix(
      sample(discrete_vals, nRandom * num_omics, replace = TRUE),
      nrow = nRandom, ncol = num_omics
    ))
  } else if (searchMethod == 'LHS') {
    lhs_sample <- lhs::randomLHS(nRandom, num_omics)
    # map continuous LHS samples to nearest discrete value
    discrete_vals <- seq(from = minTune, to = maxTune, length.out = tuneLength)
    PenExpand <- as.data.frame(matrix(
      discrete_vals[round(lhs_sample * (length(discrete_vals) - 1) + 1)],
      nrow = nRandom, ncol = num_omics
    ))
  }
  # # Continous sampling
  # else if (searchMethod == 'random') {
  #   PenExpand <- as.data.frame(matrix(
  #     runif(nRandom * num_omics, min = minTune, max = maxTune),
  #     nrow = nRandom, ncol = num_omics
  #   ))
  # } else if (searchMethod == 'LHS') {
  #   lhs_sample <- lhs::randomLHS(nRandom, num_omics)
  #   PenExpand <- as.data.frame(lhs_sample * (maxTune - minTune) + minTune)
  # }
  colnames(PenExpand) <- paste0('V', 1:num_omics)
  
  # set a CV directory.
  if (!dir.exists(CVDir) & (savefolddata | saveCVinfo)) {
    dir.create(CVDir)
  }
  
  # split data into folds
  foldIdx <- suppressWarnings(split(1:nrow(X[[1]]), sample(1:nrow(X[[1]]), K)))
  
  folddata <- purrr::map(1:length(foldIdx), function(x){
    X_train <- list()
    X_test <- list()
    for (i in 1:length(X))
    {
      X_train[[i]] <- scale(X[[i]][-foldIdx[[x]],])
      X_test[[i]] <- scale(X[[i]][foldIdx[[x]],])
    }
    return(list(X_train = X_train, X_test = X_test))
  })
  names(folddata) <- paste0('Fold_', 1:K)
  
  if (savefolddata) {
    save(folddata, PenExpand,
         file = paste0(CVDir, "CVData", ext, ".RData"))
  }
  
  # set scaling factor
  CCcoef <- rep(1,ncol(combn(num_omics,2)))
  
  # create an empty list for storing CV result for each fold
  CVResult <- list()
  for (CVidx in 1:K)
  {
    RhoTrain <- RhoTest <- DeltaCor <- rep(0, nrow(PenExpand))
    for(idx in 1:nrow(PenExpand))
    {
      l <- PenExpand[idx, ]
      Ws <- SmCCNet::getCanWeightsMulti(folddata[[CVidx]][["X_train"]],
                                        Trait = NULL, 
                                        Lambda = as.numeric(l), 
                                        NoTrait = TRUE,
                                        CCcoef = CCcoef)
      rho.train <- getCanCorMultiNoPheno(folddata[[CVidx]][["X_train"]], Ws)
      rho.test <- getCanCorMultiNoPheno(folddata[[CVidx]][["X_test"]], Ws)
      
      RhoTrain[idx] <- round(rho.train, digits = 5)
      RhoTest[idx] <- round(rho.test, digits = 5)
      DeltaCor[idx] <- abs(rho.train - rho.test)
    }
    CVResult[[CVidx]] <- cbind(RhoTrain, RhoTest, DeltaCor)
  }
  
  AggregatedCVResult <- Reduce("+", CVResult) / length(CVResult)
  EvalMetric <- apply(AggregatedCVResult, 1, function(x) {x[3]/abs(x[2])})
  optIdx <- which.min(EvalMetric)
  
  overallCVInfo <- cbind(PenExpand, AggregatedCVResult, scaledPredError = EvalMetric)
  colnames(overallCVInfo)[1:num_omics] <- paste0('l',1:num_omics)
  
  if (saveCVinfo) {
    write.csv(overallCVInfo, file = paste0(CVDir, 'overall', K, 'FoldCVInfo', ext, '.csv'),
              row.names = FALSE)
  }
  
  return(overallCVInfo)
}

# selectSparsSmCCNet_CV <- function(X, Y, tuneLength, minTune, maxTune, CVDir, ext='', K=5, seed=42, savefolddata=T, saveCVinfo=T) {
#   num_omics <- length(X)
#   N <- nrow(X[[1]])
#   
#   # create empty matrix to store all possible penalty parameters
#   penSelect <- matrix(0, nrow = tuneLength, ncol = num_omics)
#   # create sparsity penalty options.
#   for (Idx in 1:ncol(penSelect))
#   {
#     penSelect[,Idx] <- seq(from = minTune,
#                            to = maxTune,
#                            length.out = tuneLength)
#   }
#   # expand grid
#   # convert matrix to list of columns
#   list_cols <- as.list(as.data.frame(penSelect))
#   # generate all possible combinations
#   PenExpand <- do.call(expand.grid, list_cols)
#   # set a CV directory.
#   if (!dir.exists(CVDir) & (savefolddata | saveCVinfo)) {
#     dir.create(CVDir)
#   }
#   
#   # set random seed.
#   set.seed(seed) 
# 
#     # split data into folds
#   foldIdx <- suppressWarnings(split(1:nrow(X[[1]]), sample(1:nrow(X[[1]]), K)))
# 
#   # # Shuffle the data
#   # shuffled_indices <- sample(1:nrow(X[[1]]))
#   # 
#   # # Split into K folds
#   # foldIdx <- split(shuffled_indices, rep(1:K, length.out = nrow(X[[1]])))
#   
#   folddata <- purrr::map(1:length(foldIdx), function(x){
#     X_train <- list()
#     X_test <- list()
#     for (i in 1:length(X))
#     {
#       X_train[[i]] <- scale(X[[i]][-foldIdx[[x]],])
#       X_test[[i]] <- scale(X[[i]][foldIdx[[x]],])
#     }
#     return(list(X_train = X_train, X_test = X_test))
#   })
#   # name each fold of data
#   names(folddata) <- paste0('Fold_', 1:K)
#   
#   if (savefolddata) {
#     # saving all preliminary data into local directory for reproducibility purpose
#     save(folddata, PenExpand,
#          file = paste0(CVDir, "CVData", ext, ".RData"))
#   }
#   
#   # set scaling factor
#   CCcoef <- rep(1,ncol(combn(num_omics,2))) # if including phenotype: rep(1,ncol(combn(num_omics+1,2)))
#   
#   # create an empty list for storing CV result for each fold
#   CVResult <- list()
#   for (CVidx in 1:K)
#   {
#     # create empty vector for storing cross-validation result
#     RhoTrain <- RhoTest <- DeltaCor <- rep(0, nrow(PenExpand))
#     for(idx in 1:nrow(PenExpand))
#     {
#       # consider one pair of sparsity penalties at a time.
#       l <- PenExpand[idx, ]
#       # run SmCCA on the subsamples (Figure 1, Step II)
#       Ws <- SmCCNet::getCanWeightsMulti(folddata[[CVidx]][["X_train"]],
#                                Trait = NULL, 
#                                Lambda = as.numeric(l), 
#                                NoTrait = TRUE,
#                                CCcoef = CCcoef)
# 
#       # evaluate the canonical correlation for training and testing data
#       rho.train <- getCanCorMultiNoPheno(folddata[[CVidx]][["X_train"]], Ws)
#       rho.test <- getCanCorMultiNoPheno(folddata[[CVidx]][["X_test"]], Ws)
#       
#       # store cv result
#       RhoTrain[idx] <- round(rho.train, digits = 5)
#       RhoTest[idx] <- round(rho.test, digits = 5)
#       DeltaCor[idx] <- abs(rho.train - rho.test)
#     }
#     # record prediction errors for given CV fold and all sparsity penalty
#     # options.
#     CVResult[[CVidx]] <- cbind(RhoTrain, RhoTest, DeltaCor)
#   }
#   # print(CVResult)
#   # aggregate CV result and select the best penalty term
#   # print(Reduce("+", CVResult))
#   AggregatedCVResult <- Reduce("+", CVResult) / length(CVResult)
#   # print(AggregatedCVResult)
#   # calculate the evaluation metric of interest
#   EvalMetric <- apply(AggregatedCVResult, 1, function(x) {x[3]/abs(x[2])})
#   # determine the best CV result
#   optIdx <- which.min(EvalMetric)
#   
#   # combine CV evaluation result with penalty candidates
#   overallCVInfo <- cbind(PenExpand, AggregatedCVResult, scaledPredError = EvalMetric)
#   # set column names for penalty terms
#   colnames(overallCVInfo)[1:num_omics] <- paste0('l',1:num_omics)
#   # save overall CV result
#   if (saveCVinfo) {
#     write.csv(overallCVInfo, file = paste0(CVDir, 'overall', K, 'FoldCVInfo', ext, '.csv'),
#               row.names = FALSE)
#   }
#   
#   return(overallCVInfo)
# }

# Function to run K-Fold CV for SmCCNet - scalingFactor
selectSparsSmCCNet_CV_scalingFactor <- function(X, Y, tuneLength, minTune, maxTune, CVDir, ext='', K=5, seed=42, savefolddata=T) {
  num_omics <- length(X)
  N <- nrow(X[[1]])
  
  AllComb <- utils::combn(length(X), 2)
  DataType <- names(X)
  # Set scaling factor
  ScalingFactor <- rep(0, ncol(AllComb))
  names(ScalingFactor) <- apply(AllComb,2, function(x){
    paste0(DataType[x[1]],'-',DataType[x[2]])
  })
  for (i in 1:ncol(AllComb))
  {
    # define the pair of matrices
    X_pair <- X[AllComb[,i]]
    # extract canonical weight
    CC_weight <- getCanWeightsMulti(X_pair, Trait = NULL, Lambda = c(0.1,0.1), NoTrait = TRUE) # Lambda = scalingPen = c(0.1,0.1) Default in fastAuto
    # define scaling factor
    ScalingFactor[i] <- abs(stats::cor(X_pair[[1]]%*% CC_weight[[1]], X_pair[[2]]%*% CC_weight[[2]]))
    
  }
  # shrink between-omics scaling factor based on shrinkage parameter
  BetweenShrinkage <- 2 # Default in fastAuto
  ScalingFactor <- ScalingFactor/BetweenShrinkage
  
  # include scaling factors for multi-omics-phenotype relationship
  ScalingFactorCC <- ScalingFactor
  
  # create empty matrix to store all possible penalty parameters
  penSelect <- matrix(0, nrow = tuneLength, ncol = num_omics)
  # create sparsity penalty options.
  for (Idx in 1:ncol(penSelect))
  {
    penSelect[,Idx] <- seq(from = minTune,
                           to = maxTune,
                           length.out = tuneLength)
  }
  # expand grid
  # convert matrix to list of columns
  list_cols <- as.list(as.data.frame(penSelect))
  # generate all possible combinations
  PenExpand <- do.call(expand.grid, list_cols)
  # set a CV directory.
  if (!dir.exists(CVDir)) {
    dir.create(CVDir)
  }
  
  # set random seed.
  set.seed(seed) 
  
  # split data into folds
  foldIdx <- suppressWarnings(split(1:nrow(X[[1]]), sample(1:nrow(X[[1]]), K)))
  
  # # Shuffle the data
  # shuffled_indices <- sample(1:nrow(X[[1]]))
  # 
  # # Split into K folds
  # foldIdx <- split(shuffled_indices, rep(1:K, length.out = nrow(X[[1]])))
  
  folddata <- purrr::map(1:length(foldIdx), function(x){
    X_train <- list()
    X_test <- list()
    for (i in 1:length(X))
    {
      X_train[[i]] <- scale(X[[i]][-foldIdx[[x]],])
      X_test[[i]] <- scale(X[[i]][foldIdx[[x]],])
    }
    return(list(X_train = X_train, X_test = X_test))
  })
  # name each fold of data
  names(folddata) <- paste0('Fold_', 1:K)
  
  if (savefolddata) {
    # saving all preliminary data into local directory for reproducibility purpose
    save(folddata, PenExpand,
         file = paste0(CVDir, "CVData", ext, ".RData"))
  }
  
  # create an empty list for storing CV result for each fold
  CVResult <- list()
  for (CVidx in 1:K)
  {
    # create empty vector for storing cross-validation result
    RhoTrain <- RhoTest <- DeltaCor <- rep(0, nrow(PenExpand))
    for(idx in 1:nrow(PenExpand))
    {
      # consider one pair of sparsity penalties at a time.
      l <- PenExpand[idx, ]
      # run SmCCA on the subsamples (Figure 1, Step II)
      Ws <- SmCCNet::getCanWeightsMulti(folddata[[CVidx]][["X_train"]],
                                        Trait = NULL, 
                                        Lambda = as.numeric(l), 
                                        NoTrait = TRUE,
                                        CCcoef = ScalingFactor)
      
      # evaluate the canonical correlation for training and testing data
      rho.train <- getCanCorMultiNoPheno_scalingFactor(folddata[[CVidx]][["X_train"]], Ws, ScalingFactorCC)
      rho.test <-  getCanCorMultiNoPheno_scalingFactor(folddata[[CVidx]][["X_test"]], Ws, ScalingFactorCC)
      
      # store cv result
      RhoTrain[idx] <- round(rho.train, digits = 5)
      RhoTest[idx] <- round(rho.test, digits = 5)
      DeltaCor[idx] <- abs(rho.train - rho.test)
    }
    # record prediction errors for given CV fold and all sparsity penalty
    # options.
    CVResult[[CVidx]] <- cbind(RhoTrain, RhoTest, DeltaCor)
  }
  # print(CVResult)
  # aggregate CV result and select the best penalty term
  # print(Reduce("+", CVResult))
  AggregatedCVResult <- Reduce("+", CVResult) / length(CVResult)
  # print(AggregatedCVResult)
  # calculate the evaluation metric of interest
  EvalMetric <- apply(AggregatedCVResult, 1, function(x) {x[3]/abs(x[2])})
  # determine the best CV result
  optIdx <- which.min(EvalMetric)
  
  # combine CV evaluation result with penalty candidates
  overallCVInfo <- cbind(PenExpand, AggregatedCVResult, scaledPredError = EvalMetric)
  # set column names for penalty terms
  colnames(overallCVInfo)[1:num_omics] <- paste0('l',1:num_omics)
  # save overall CV result
  write.csv(overallCVInfo, file = paste0(CVDir, 'overall', K, 'FoldCVInfo', ext, '.csv'),
            row.names = FALSE)
  
  return(overallCVInfo)
}


# Function to calculate sparsity parameter metrics via a train-test for SmCCNet
selectSparsSmCCNet_traintest <- function(X, Y, tuneLength, minTune, maxTune, TuneDir, ext='', seed=42, savefolddata=T) {
  num_omics <- length(X)
  N <- nrow(X[[1]])
  
  # create empty matrix to store all possible penalty parameters
  penSelect <- matrix(0, nrow = tuneLength, ncol = num_omics)
  # create sparsity penalty options.
  for (Idx in 1:ncol(penSelect))
  {
    penSelect[,Idx] <- seq(from = minTune,
                           to = maxTune,
                           length.out = tuneLength)
  }
  # expand grid
  # convert matrix to list of columns
  list_cols <- as.list(as.data.frame(penSelect))
  # generate all possible combinations
  PenExpand <- do.call(expand.grid, list_cols)
  # set a tuning directory.
  # set a CV directory.
  if (!dir.exists(TuneDir)) {
    dir.create(TuneDir)
  }
  
  # set random seed.
  set.seed(seed) 
  smp <- sample(1:N, round(0.7*N), replace=FALSE)
  X_train <- lapply(X, function(x) {x[smp,]})
  X_test <- lapply(X, function(x) { x[-smp,] })
  
  # saving all preliminary data into local directory for reproducibility purpose
  if (savefolddata) {
    save(X_train, X_test, PenExpand,
         file = paste0(TuneDir, "TrainTestData", ext, ".RData"))
  }
  
  # set scaling factor
  CCcoef <- rep(1,ncol(combn(num_omics,2))) # if including phenotype: rep(1,ncol(combn(num_omics+1,2)))
  
  RhoTrain <- RhoTest <- DeltaCor <- RhoNoSplit <- rep(0, nrow(PenExpand))
  for(idx in 1:nrow(PenExpand))
  {
    # consider one pair of sparsity penalties at a time.
    l <- PenExpand[idx, ]
    # run SmCCA on the subsamples (Figure 1, Step II)
    Ws <- SmCCNet::getCanWeightsMulti(X_train,
                               Trait = NULL, 
                               Lambda = as.numeric(l), 
                               NoTrait = TRUE,
                               CCcoef = CCcoef)
    # evaluate the canonical correlation for training and testing data
    rho.train <- getCanCorMultiNoPheno(X_train, Ws)
    rho.test <- getCanCorMultiNoPheno(X_test, Ws)
    
    RhoTrain[idx] <- round(rho.train, digits = 5)
    RhoTest[idx] <- round(rho.test, digits = 5)
    DeltaCor[idx] <- abs(rho.train - rho.test)
    
    # run SmCCA on all samples (Figure 1, Step II)
    Ws <- getCanWeightsMulti(X,
                             Trait = NULL, 
                             Lambda = as.numeric(l), 
                             NoTrait = TRUE,
                             CCcoef = CCcoef)
    # evaluate the canonical correlation 
    rho <- getCanCorMultiNoPheno(X, Ws)
    RhoNoSplit[idx] <- round(rho, digits = 5)
  }
  overallInfo <- cbind(RhoTrain, RhoTest, DeltaCor)
  EvalMetric <- apply(overallInfo, 1, function(x) {x[3]/abs(x[2])})
  
  overallInfo <- cbind(PenExpand, overallInfo, scaledPredError = EvalMetric, RhoNoSplit = RhoNoSplit)
  
  colnames(overallInfo)[1:num_omics] <- paste0('l',1:num_omics)
  # save overall result
  write.csv(overallInfo, file = paste0(TuneDir, 'overallTrainTestInfo', ext, '.csv'),
            row.names = FALSE)
  
  return(overallInfo)
}

# Function to create contour plot for two omics
plotContour <- function(overallInfo, metric, title, saveviz) {
  
  if (!all(colnames(overallInfo)[1:2] == paste0('l',1:2))) {
    stop('First two columns of `overallInfo` should be l1 and l2.')
  }
  if (!(metric %in% colnames(overallInfo))) {
    stop('`metric` must be column in `overallInfo`.')
  }
  
  f1 <- list(
    family = "Arial, sans-serif",
    size = 20,
    color = "black"
  )
  f2 <- list(
    family = "Old Standard TT, serif",
    size = 20,
    color = "black"
  )
  a <- list(
    title = "l1",
    titlefont = f1,
    showticklabels = TRUE,
    tickfont = f2
  )
  b <- list(
    title = "l2",
    titlefont = f1,
    showticklabels = TRUE,
    tickfont = f2
  )
  # create melt data
  PenExpandMelt <- cbind(overallInfo[,c(1,2)], overallInfo[metric])
  colnames(PenExpandMelt) <- c('l1', 'l2', 'metric')
  ggplot((PenExpandMelt), aes(l1, l2, z = metric))+ 
    geom_contour_filled() +
    labs(title=title, fill=metric)
  ggsave(paste0(saveviz))
  
  # hmelt <- melt(PenExpandMelt, id.vars = c("l1", "l2"))
  # contourPlot <- plot_ly(hmelt, x = ~l1, y = ~l2, z = ~value,
  #                        type = "contour") %>%
  #   layout(xaxis = a, yaxis = b, showlegend = TRUE, legend = f1)
  # save_image(contourPlot, paste0(saveviz, ".png"))
}

plotSparsSmCCNetParams <- function(metric, method, ext, dirpath, vizpath) {
  
  l_mx_metric = matrix(NA, nrow=length(names(DATA)), ncol=length(names(DATA)))
  rownames(l_mx_metric) = colnames(l_mx_metric) = names(DATA)
  for (omic1_mx in names(DATA)) {
    for (omic2_mx in names(DATA)) {
      if (omic1_mx != omic2_mx) {
        omic1 <- sort(c(omic1_mx, omic2_mx))[1]
        omic2 <- sort(c(omic1_mx, omic2_mx))[2]
        
        folder <- paste0(paste0(c(omic1, omic2), collapse='-'), '/')
        folderpath <- paste0(dirpath, folder)
        
        if (method == 'CV') {
          overallTuneInfo <- read.csv(paste0(folderpath, 'overall', K, 'FoldCVInfo', ext, '.csv'))
        } else if (method == 'TT') {
          overallTuneInfo <- read.csv(paste0(folderpath, 'overallTrainTestInfo', ext, '.csv'))
        } else if (method == 'NoSplit') {
          overallTuneInfo <- read.csv(paste0(folderpath, 'overallTrainTestInfo', ext, '.csv'))
        } else {
          stop('invalid method argument')
        }
        
        if (method != 'NoSplit' & metric == 'scaledPredError') {
          optIdx <- which.min(overallTuneInfo$scaledPredError)
        } else if (method != 'NoSplit' & metric == 'RhoTest') {
          optIdx <- which.max(overallTuneInfo$RhoTest)
        } else if (method == 'NoSplit' & metric == 'RhoNoSplit') {
          optIdx <- which.max(overallTuneInfo$RhoNoSplit)
        } else {
          stop('invalid metric argument or method + metric pair arguments')
        }
        l_mx_metric[omic1_mx, omic2_mx] = overallTuneInfo[optIdx,1] 
        l_mx_metric[omic2_mx, omic1_mx] = overallTuneInfo[optIdx,2]
      }
    }
  }
  
  ## Compare sparsity parameters selected via different methods/metrics 
  breaksList = seq(0, 0.5, by = 0.1)
  jpeg(paste0(vizpath, method, metric, ext, '.jpg'), width = 1200, height = 1000, res = 300, quality = 100)
  pheatmap::pheatmap(l_mx_metric, cluster_rows=F, cluster_cols=F, display_numbers=T,
                     color = colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(length(breaksList)), # Defines the vector of colors for the legend (it has to be of the same lenght of breaksList)
                     breaks = breaksList)
  dev.off()
  
  return(l_mx_metric)
}

# # Rewrite bootstrap_sCCA to include sparsity parameter tuning ----
# bootstrap_sCCA_CV <- function(X_list, omics, meta.samples,
#                               tuneLength, minTune, maxTune, K,
#                               bootstrapSamples, seed, numBootstraps, numSubSmps, savepath, savefile, 
#                               logfile=NA, savefolddata=F, saveCVinfo=F,
#                               sclFactors=NULL, omics.set='',
#                               searchMethod=c('grid', 'random', 'LHS'), nRandom=NULL) {
#   if (length(intersect(names(X_list), omics)) != length(omics)) {
#     stop('`omics` are not in all `X_list`.')
#   }
#   if (numBootstraps > ncol(bootstrapSamples)) {
#     stop('Not enough bootstrap samples in `bootstrapSamples` matrix, each column is a sample.')
#   }
#   
#   t0 <- Sys.time()
#   dir.create(paste0(savepath, 'Abarbar/'))
#   dir.create(paste0(savepath, 'Abars/'))
#   if (savefolddata | saveCVinfo) {
#     dir.create(paste0(savepath, 'KfoldCVInfo/'))
#   }
#   if (!is.na(logfile)) {
#     cat("Beginning", omics.set, ":\n", file = logfile, append = TRUE)
#     cat(paste0('K=', K, ', minTune=', minTune, ', maxTune=', maxTune, ', tuneLength=', tuneLength, "\n"), file = logfile, append = TRUE)
#     cat(paste0('seed=', seed, "\n"), file = logfile, append = TRUE)
#   }
#   
#   bootstrap_Abars <- foreach(b = 1:numBootstraps, .combine = append, 
#                              .packages = c("SmCCNet", "Matrix", "doRNG"), 
#                              .export = c("selectSparsSmCCNet_CV", "getCanCorMultiNoPheno",
#                                          "savepath", "savefile", "logfile"),
#                              .options.RNG=seed) %dorng% {
#                                
#                                if (!is.na(logfile)) {
#                                  cat(paste("Starting bootstrap", b, ".\n"), file = logfile, append = TRUE)
#                                }
#                                bootstrap_sample <- bootstrapSamples[, b]
#                                
#                                featurelabel <- c()
#                                X_DX <- list()
#                                for (omic in omics) {
#                                  X_DX[[paste0('X', omic)]] <- scale(t(X_list[[omic]])[bootstrap_sample,])
#                                  featurelabel <- c(featurelabel, colnames(X_DX[[paste0('X', omic)]]))
#                                }
#                                
#                                # ADDED: obtain sparsity parameters for bootstrap sample
#                                Y_DX <- meta.samples[bootstrap_sample,"DX",drop=F]*0
#                                
#                                overallCVInfo <- selectSparsSmCCNet_CV(X_DX, Y_DX, tuneLength, minTune, maxTune,
#                                                                       paste0(savepath, 'KfoldCVInfo/'), K=K, 
#                                                                       savefolddata=savefolddata, saveCVinfo=saveCVinfo,
#                                                                       searchMethod=searchMethod, nRandom=nRandom)
#                                optIdx <- which.min(overallCVInfo$scaledPredError)
#                                lambdas <- as.vector(unlist(overallCVInfo[optIdx, length(omics)]))
#                                
#                                # setting subsampling proportion to 0.7 bc num features > 300 for each omic
#                                Ws <- getRobustWeightsMulti(X=X_DX, Trait=NULL, Lambda=lambdas, s=rep(0.7, length(omics)),
#                                                            NoTrait=FALSE, SubsamplingNum = numSubSmps, CCcoef = sclFactors)
#                                Abar <- getAbar(Ws, FeatureLabel = featurelabel) 
#                                
#                                saveRDS(Abar, paste0(savepath, 'Abars/', savefile, 'bootstrapAbar_bootstrap', b, '.rds'))
#                                
#                                if (!is.na(logfile)) {
#                                  cat(paste("Bootstrap", b, "processing completed.\n"), file = logfile, append = TRUE)
#                                }
#                                list(Matrix(Abar, sparse=T))
#                              }
#   t1 <- Sys.time()
#   if (!is.na(logfile)) {
#     cat(paste("Done with loop:", t1-t0, attr(t1-t0, "units"), "\n"), file = logfile, append = TRUE)
#   }
#   
#   t0_saving <- Sys.time()
#   saveRDS(bootstrap_Abars, paste0(savepath, 'Abars/', savefile, 'bootstrapAbars.rds'))
#   t1_saving <- Sys.time()
#   
#   if (!is.na(logfile)) {
#     cat(paste("Done with saving list:", t1_saving-t0_saving, attr(t1_saving-t0_saving, "units"), "\n"), file = logfile, append = TRUE)
#   }
#   
#   bootstrap_Abarbar <- Reduce('+', bootstrap_Abars)
#   bootstrap_Abarbar <- bootstrap_Abarbar/max(bootstrap_Abarbar)
#   saveRDS(bootstrap_Abarbar, paste0(savepath, 'Abarbar/', savefile, 'bootstrapAbarbar.rds'))
#   
#   if (!is.na(logfile)) {
#     cat(paste("Finished with", omics.set, "...\n"), file = logfile, append = TRUE)
#     t1 <- Sys.time()
#     cat(paste("Total time:", t1-t0, attr(t1-t0, "units"), "\n"), file = logfile, append = TRUE)
#   }
#   return(0)
# }

# # Random sample of sparsity parameters ----
# selectSparseSmCCNet_CV_random <- function(X, Y, nRandom, minTune, maxTune, CVDir, ext='', 
#                                           K=5, seed=42, savefolddata=TRUE, saveCVinfo=TRUE) {
#   num_omics <- length(X)
#   N <- nrow(X[[1]])
#   
#   # Randomly sample penalty parameter combinations instead of exhaustive grid
#   set.seed(seed)
#   PenExpand <- as.data.frame(matrix(
#     runif(nRandom * num_omics, min = minTune, max = maxTune),
#     nrow = nRandom, ncol = num_omics
#   ))
#   colnames(PenExpand) <- paste0('l', 1:num_omics)
#   
#   # Set up CV directory
#   if (!dir.exists(CVDir) & (savefolddata | saveCVinfo)) {
#     dir.create(CVDir)
#   }
#   
#   # Split data into folds
#   foldIdx <- suppressWarnings(split(1:N, sample(1:N, K)))
#   
#   folddata <- purrr::map(1:K, function(x) {
#     X_train <- lapply(X, function(xi) scale(xi[-foldIdx[[x]], ]))
#     X_test  <- lapply(X, function(xi) scale(xi[ foldIdx[[x]], ]))
#     list(X_train = X_train, X_test = X_test)
#   })
#   names(folddata) <- paste0('Fold_', 1:K)
#   
#   if (savefolddata) {
#     save(folddata, PenExpand,
#          file = paste0(CVDir, "CVData", ext, ".RData"))
#   }
#   
#   # Scaling factor for omics pairs (no phenotype)
#   CCcoef <- rep(1, ncol(combn(num_omics, 2)))
#   
#   # Run CV
#   CVResult <- list()
#   for (CVidx in 1:K) {
#     RhoTrain <- RhoTest <- DeltaCor <- rep(0, nRandom)
#     for (idx in 1:nRandom) {
#       l <- PenExpand[idx, ]
#       Ws <- SmCCNet::getCanWeightsMulti(
#         folddata[[CVidx]][["X_train"]],
#         Trait   = NULL,
#         Lambda  = as.numeric(l),
#         NoTrait = TRUE,
#         CCcoef  = CCcoef
#       )
#       rho.train <- getCanCorMultiNoPheno(folddata[[CVidx]][["X_train"]], Ws)
#       rho.test  <- getCanCorMultiNoPheno(folddata[[CVidx]][["X_test"]],  Ws)
#       
#       RhoTrain[idx]  <- round(rho.train, digits = 5)
#       RhoTest[idx]   <- round(rho.test,  digits = 5)
#       DeltaCor[idx]  <- abs(rho.train - rho.test)
#     }
#     CVResult[[CVidx]] <- cbind(RhoTrain, RhoTest, DeltaCor)
#   }
#   
#   # Aggregate and select best penalty
#   AggregatedCVResult <- Reduce("+", CVResult) / K
#   EvalMetric <- apply(AggregatedCVResult, 1, function(x) x[3] / abs(x[2]))
#   optIdx <- which.min(EvalMetric)
#   
#   overallCVInfo <- cbind(PenExpand, AggregatedCVResult, scaledPredError = EvalMetric)
#   
#   if (saveCVinfo) {
#     write.csv(overallCVInfo,
#               file = paste0(CVDir, 'overall', K, 'FoldCVInfo', ext, '.csv'),
#               row.names = FALSE)
#   }
#   
#   return(overallCVInfo)
# }
# 
# # Random sample of sparsity parameters using LHS ----
# selectSparseSmCCNet_CV_LHS <- function(X, Y, nRandom, minTune, maxTune, CVDir, ext='', 
#                                           K=5, seed=42, savefolddata=TRUE, saveCVinfo=TRUE) {
#   num_omics <- length(X)
#   N <- nrow(X[[1]])
#   
#   # Randomly sample penalty parameter combinations using LHS instead of exhaustive grid
#   set.seed(seed)
#   lhs_sample <- lhs::randomLHS(nRandom, num_omics)
#   # scale from [0,1] to [minTune, maxTune]
#   PenExpand <- as.data.frame(lhs_sample * (maxTune - minTune) + minTune)
#   colnames(PenExpand) <- paste0('l', 1:num_omics)
#   
#   # Set up CV directory
#   if (!dir.exists(CVDir) & (savefolddata | saveCVinfo)) {
#     dir.create(CVDir)
#   }
#   
#   # Split data into folds
#   foldIdx <- suppressWarnings(split(1:N, sample(1:N, K)))
#   
#   folddata <- purrr::map(1:K, function(x) {
#     X_train <- lapply(X, function(xi) scale(xi[-foldIdx[[x]], ]))
#     X_test  <- lapply(X, function(xi) scale(xi[ foldIdx[[x]], ]))
#     list(X_train = X_train, X_test = X_test)
#   })
#   names(folddata) <- paste0('Fold_', 1:K)
#   
#   if (savefolddata) {
#     save(folddata, PenExpand,
#          file = paste0(CVDir, "CVData", ext, ".RData"))
#   }
#   
#   # Scaling factor for omics pairs (no phenotype)
#   CCcoef <- rep(1, ncol(combn(num_omics, 2)))
#   
#   # Run CV
#   CVResult <- list()
#   for (CVidx in 1:K) {
#     RhoTrain <- RhoTest <- DeltaCor <- rep(0, nRandom)
#     for (idx in 1:nRandom) {
#       l <- PenExpand[idx, ]
#       Ws <- SmCCNet::getCanWeightsMulti(
#         folddata[[CVidx]][["X_train"]],
#         Trait   = NULL,
#         Lambda  = as.numeric(l),
#         NoTrait = TRUE,
#         CCcoef  = CCcoef
#       )
#       rho.train <- getCanCorMultiNoPheno(folddata[[CVidx]][["X_train"]], Ws)
#       rho.test  <- getCanCorMultiNoPheno(folddata[[CVidx]][["X_test"]],  Ws)
#       
#       RhoTrain[idx]  <- round(rho.train, digits = 5)
#       RhoTest[idx]   <- round(rho.test,  digits = 5)
#       DeltaCor[idx]  <- abs(rho.train - rho.test)
#     }
#     CVResult[[CVidx]] <- cbind(RhoTrain, RhoTest, DeltaCor)
#   }
#   
#   # Aggregate and select best penalty
#   AggregatedCVResult <- Reduce("+", CVResult) / K
#   EvalMetric <- apply(AggregatedCVResult, 1, function(x) x[3] / abs(x[2]))
#   optIdx <- which.min(EvalMetric)
#   
#   overallCVInfo <- cbind(PenExpand, AggregatedCVResult, scaledPredError = EvalMetric)
#   
#   if (saveCVinfo) {
#     write.csv(overallCVInfo,
#               file = paste0(CVDir, 'overall', K, 'FoldCVInfo', ext, '.csv'),
#               row.names = FALSE)
#   }
#   
#   return(overallCVInfo)
# }