
evalFeatsOmicsPair <- function(network.feats, omic1, omic2, seed=42) {
  
  X1.feats <- intersect(feats.list[[omic1]], network.feats)
  X2.feats <- intersect(feats.list[[omic2]], network.feats)
  
  X1 <- DATA[[omic1]]$RES[intersect(feats.list[[omic1]], network.feats), , drop=FALSE]
  X2 <- DATA[[omic2]]$RES[intersect(feats.list[[omic2]], network.feats), , drop=FALSE]
  
  samples <- intersect(colnames(X1), colnames(X2))
  X1 <- X1[, samples, drop=FALSE]
  X2 <- X2[, samples, drop=FALSE]
  Y <- meta.samples[samples,"DX"]
  
  X <- t(rbind(X1, X2))
  data <- data.frame(X)
  data$label <- as.factor(Y)
  levels(data$label) <- c("control", "case")
  
  set.seed(seed)
  
  # Cross-validation setup
  custom_summary <- function(data, lev = NULL, model = NULL) {
    default <- defaultSummary(data, lev = lev, model = model)  # Accuracy, Kappa, etc.
    roc <- twoClassSummary(data, lev = lev, model = model)      # ROC/AUC
    
    c(default, roc)  # Combine both sets of metrics
  }
  train_control <- trainControl(method = "cv", number = 5, 
                                classProbs = TRUE,
                                summaryFunction = custom_summary)
  
  results <- list()
  # LDA
  model_lda <- train(label ~ ., data = data, method = "lda", trControl = train_control)
  results[['lda']] <- model_lda
  # Logistic regression
  model_log <- train(label ~ ., data = data, method = "glm", trControl = train_control, family='binomial')
  results[['log']] <- model_log
  # Random forest
  model_rf <- train(label ~ ., data = data, method = "rf", trControl = train_control)
  results[['rf']] <- model_rf
  
  return(results)
}

permuteEvalFeatsOmicsPair <- function(numfeats, omic1, omic2, npermute=500, verbose=FALSE, seed=42) {
  
  set.seed(seed)
  
  t0 <- Sys.time()
  results <- list()
  for (i in 1:npermute) {
    if (verbose) {
      cat(i)
    }
    network.feats <- sample(c(feats.list[[omic1]], feats.list[[omic2]]), numfeats)

    X1 <- DATA[[omic1]]$RES[intersect(feats.list[[omic1]], network.feats), , drop=FALSE]
    X2 <- DATA[[omic2]]$RES[intersect(feats.list[[omic2]], network.feats), , drop=FALSE]
    
    samples <- intersect(colnames(X1), colnames(X2))
    X1 <- X1[, samples, drop=FALSE]
    X2 <- X2[, samples, drop=FALSE]
    Y <- meta.samples[samples,"DX"]
    
    X <- t(rbind(X1, X2))
    data <- data.frame(X)
    data$label <- as.factor(Y)
    levels(data$label) <- c("control", "case")
    
    # Cross-validation setup
    custom_summary <- function(data, lev = NULL, model = NULL) {
      default <- defaultSummary(data, lev = lev, model = model)  # Accuracy, Kappa, etc.
      roc <- twoClassSummary(data, lev = lev, model = model)      # ROC/AUC
      
      c(default, roc)  # Combine both sets of metrics
    }
    train_control <- trainControl(method = "cv", number = 5, 
                                  classProbs = TRUE,
                                  summaryFunction = custom_summary)
    # Train LDA, logistic regression, random forest models
    model_lda <- train(label ~ ., data = data, method = "lda", trControl = train_control)
    model_log <- train(label ~ ., data = data, method = "glm", trControl = train_control, family='binomial')
    model_rf <- train(label ~ ., data = data, method = "rf", trControl = train_control)
    
    # Save results
    if (i == 1) {
      results$lda.accs <- c(model_lda$results$Accuracy)
      results$log.accs <- c(model_log$results$Accuracy)
      results$lda.kappas <- c(model_lda$results$Kappa)
      results$log.kappas <- c(model_log$results$Kappa)
      results$lda.AUCs <- c(model_lda$results$ROC)
      results$log.AUCs <- c(model_log$results$ROC)
      for (mtry_idx in 1:length(model_rf$results$mtry)) {
        results[paste0('rf.accs.mtry', model_rf$results$mtry[mtry_idx])] <- c(model_rf$results$Accuracy[mtry_idx])
        results[paste0('rf.kappas.mtry', model_rf$results$mtry[mtry_idx])] <- c(model_rf$results$Kappa[mtry_idx])
        results[paste0('rf.AUCs.mtry', model_rf$results$mtry[mtry_idx])] <- c(model_rf$results$ROC[mtry_idx])
      }
    } else {
      results$lda.accs <- c(results$lda.accs, model_lda$results$Accuracy)
      results$log.accs <- c(results$log.accs, model_log$results$Accuracy)
      results$lda.kappas <- c(results$lda.kappas, model_lda$results$Kappa)
      results$log.kappas <- c(results$log.kappas, model_log$results$Kappa)
      results$lda.AUCs <- c(results$lda.AUCs, model_lda$results$ROC)
      results$log.AUCs <- c(results$log.AUCs, model_log$results$ROC)
      for (mtry_idx in 1:length(model_rf$results$mtry)) {
        mtry <- model_rf$results$mtry[mtry_idx]
        results[[paste0('rf.accs.mtry', mtry)]] <- c(results[[paste0('rf.accs.mtry', mtry)]],
                                                     model_rf$results$Accuracy[mtry_idx])
        results[[paste0('rf.kappas.mtry', mtry)]] <- c(results[[paste0('rf.kappas.mtry', mtry)]],
                                                       model_rf$results$Kappa[mtry_idx])
        results[[paste0('rf.AUCs.mtry', mtry)]] <- c(results[[paste0('rf.AUCs.mtry', mtry)]],
                                                     model_rf$results$ROC[mtry_idx])
      }
    }
  }
  t1 <- Sys.time()
  if (verbose) {
    cat('\n')
    print(t1-t0)
  }
  
  return(results)
}

getResultsDF <- function(results, columnlabels=c('metric', 'result')) {
  results_df <- data.frame('metric'=c('lda.AUCs', 'lda.accs', 'lda.kappas', 
                                      'log.AUCs', 'log.accs', 'log.kappas'),
                           'result'=c(results$lda$results$ROC, results$lda$results$Accuracy, results$lda$results$Kappa,
                                     results$log$results$ROC, results$log$results$Accuracy, results$log$results$Kappa))
  for (mtry_idx in 1:length(results$rf$results$mtry)) {
    mtry <- results$rf$results$mtry[mtry_idx]

    mtry_df <- data.frame('metric'=c(paste0(c('rf.AUCs.mtry', 'rf.accs.mtry', 'rf.kappas.mtry'), mtry)),
                          'result'=unname(unlist(results$rf$results[results$rf$results$mtry==mtry,][c('ROC', 'Accuracy', 'Kappa')])))
    results_df <- rbind(results_df, mtry_df)
  }
  colnames(results_df) <- columnlabels
  
  return(results_df)
}