

highDimTest <- function(X1, X2, mx='cov', stat='max', npermute=1000, seed=NA, verbose=T, frob_weight_pwr=1) {
  
  if (mx == 'cov') {
    S1 <- cov(X1) 
    S2 <- cov(X2) 
  } else if (mx == 'corr') {
    S1 <- cor(X1) 
    diag(S1) <- 0
    S2 <- cor(X2) 
    diag(S2) <- 0
  }
  D <- S1 - S2
  
  if (stat == 'max') {
    teststat <- max(abs(D))
  } else if (stat == 'frob') {
    teststat <- sqrt(sum(D**2))
  } else if (stat == 'eigenval') {
    e <- eigen(D)
    teststat <- max(abs(e$values))
  } else if (stat == 'frob_weight') {
    if (mx == 'cov') {
      D_w <- pmax(abs(cov(X1)), abs(cov(X2)))
    } else if (mx == 'corr') {
      D_w <- pmax(abs(cor(X1)), abs(cor(X2)))
    }
    teststat <- sqrt(sum((D*(D_w**frob_weight_pwr))**2))
  }
  
  X <- rbind(X1, X2)
  stats.permute <- c()
  if (!is.na(seed)) {
    set.seed(seed)
  }
  for (i in 1:npermute) {
    if (verbose & (i %% 10 == 0)) {
      cat(i, '')
    }
    i.permute <- permuteIndex_paired(nrow(X1), nrow(X2))
    X1.permute <- X[i.permute$i1,]
    X2.permute <- X[i.permute$i2,]
    
    if (mx == 'cov') {
      S1.permute <- cov(X1.permute)
      S2.permute <- cov(X2.permute)
    } else if (mx == 'corr') {
      S1.permute <- cor(X1.permute)
      diag(S1.permute) <- 0
      S2.permute <- cor(X2.permute)
      diag(S2.permute) <- 0
    }
    D.permute <- S1.permute - S2.permute
      
    if (stat == 'max') {
      stat.permute <- max(abs(D.permute))
    } else if (stat == 'frob') {
      stat.permute <- sqrt(sum(D.permute**2))
    } else if (stat == 'eigenval') {
      e.permute <- eigen(D.permute)
      stat.permute <- max(abs(e.permute$values))
    } else if (stat == 'frob_weight') {
      D_w.permute <- pmax(abs(S1.permute), abs(S2.permute))
      stat.permute <- sqrt(sum((D.permute*(D_w.permute**frob_weight_pwr))**2))
    }
    
    stats.permute <- c(stats.permute, stat.permute)
  }
  
  return(list('pval'=mean(stats.permute > teststat),
              'stat'=teststat,
              'perm.stats'=stats.permute))
}

permuteIndex_paired <- function(n1, n2){
  if (n1 != n2) {
    stop('`n1` and `n2` must be the same')
  }
  
  # Generate logical vector: TRUE = swap, FALSE = don't swap
  swapbool <- as.logical(rbinom(n1, 1, 0.5))
  
  # Original indices
  i <- 1:n1
  j <- i + n1
  
  # Initialize
  perm1 <- ifelse(swapbool, j, i)
  perm2 <- ifelse(swapbool, i, j)
  
  return(list(i1=perm1, i2=perm2))
}