# Functions for running paired sLED

# Not rewritten functions/using following original sLED functions: sLEDTestStat, getDiffMatrix

library(sLED)

# sLED functions ----
# https://github.com/lingxuez/sLED/blob/master/R/sLED.R
#' The sparse leading eigenvalue driven (sLED) test 
#' 
#' @description 
#' The sLED test for two-sample high-dimensional covariance and relationship matrices.
#' Suppose X, Y are p-dimensional random vectors independently coming from two populations.
#' Let \eqn{D} be the differential matrix given by
#' \deqn{D = A(Y) - A(X)} 
#' sLED tests the following hypothesis:
#' \deqn{H_0: D=0 versus H_1: D != 0}
#' where A() represents some p-by-p relationship matrix among features, including covariance matrices, 
#' correlation matrices, or the weighted adjacency matrices defined as
#' \deqn{A_{ij} = |corr(i, j)|^b}
#' for some constant b > 0, 1 <= i, j <= p. 
#' Let A represent the regular correlation matrix when b=0, and covariance matrix when b<0.
#' 
#' @param X n1-by-p matrix for samples from the first population. 
#'        Rows are samples/observations, while columns are the features.
#' @param Y n2-by-p matrix for samples from the second population. 
#'        Rows are samples/observations, while columns are the features.
#' @param adj.beta a positive number representing the power to transform correlation matrices 
#'        to weighted adjacency matrices by \eqn{A_{ij} = |r_ij|^adj.beta}, 
#'        where \eqn{r_ij} represents the Pearson correlation.
#'        When \code{adj.beta=0}, the correlation marix is used. 
#'        When \code{adj.beta<0}, the covariance matrix is used.
#'        The default value is \code{adj.beta=-1}.
#' @param rho a large positive constant such that \eqn{A(X)-A(Y)+diag(rep(rho, p))} is positive definite.
#' @param sumabs.seq a numeric vector specifing the sequence of sparsity parameters to use, 
#'        each between \eqn{1/sqrt(p)} and 1.
#' @param npermute number of permutations to use, default is 100
#' @param useMC logical, whether to use multi-core version
#' @param mc.cores a number indicating how many cores to use in parallelization
#' @param seeds a numeric vector with the length equals to \code{npermute}, 
#'        where \code{seeds[i]} specifies the seeding for the i-th permutation. 
#'        Set to \code{NULL} if do not want to specify.
#' @param verbose whether to print the progress during permutation tests
#' @param niter the number of iterations to use in the PMD algorithm (see \code{symmPMD()})
#' @param trace logical, whether to trace the progress of PMD algorithm (see \code{symmPMD()})
#'
#' @return A list containing the following components:
#'  \item{Tn}{the test statistic}
#'  \item{Tn.perm}{the test statistic for permuted samples}
#'  \item{Tn.perm.sign}{the sign for permuted samples: 
#'          "pos" if the permuted test statistic is given by sEig(D), 
#'          and "neg" if is given by sEig(-D),
#'          where \code{sEig} denotes the sparse leading eigenvalue.}
#'  \item{pVal}{the p-value of sLED test}  
#'  \item{sumabs.seq}{a numeric vector for a sequence of sparsity parameters. Default is 0.2.
#'              The numbers must be between \eqn{1/sqrt{p}} and 1.}
#'  \item{rho}{a positive constant to augment the diagonal of the differential matrix \eqn{D}
#'            such that \eqn{D + rho*I} becomes positive definite.}
#'  \item{stats}{a numeric vector of test statistics when using different sparsity parameters
#'            (corresponding to \code{sumabs.seq}).}
#'  \item{sign}{a vector of signs when using different sparsity parameters (corresponding to \code{sumabs.seq}).
#'          Sign is "pos" if the test statistic is given by sEig(D), and "neg" if is given by sEig(-D),
#'          where \code{sEig} denotes the sparse leading eigenvalue.}
#'  \item{v}{the sequence of sparse leading eigenvectors, each row corresponds to one sparsity 
#'          parameter given by \code{sumabs.seq}.}
#'  \item{leverage}{the leverage of genes (defined as \eqn{v^2} element-wise) using 
#'          different sparsity parameters. Each row corresponds to one sparsity 
#'          parameter given by \code{sumabs.seq}.}
#' 
#' @references Zhu, Lei, Devlin and Roeder (2016), "Testing High Dimensional Covariance Matrices, 
#' with Application to Detecting Schizophrenia Risk Genes", arXiv:1606.00252.
#' 
#' @details For large data sets, the multi-core version is recommended:
#' \code{useMC=TRUE} and \code{mc.cores=n}, where \code{n} is the number of cores to use.
#' 
#' @seealso \code{symmPMD()}.
#' 
#' @export
#' 
#' @examples 
#' # Run sLED on a synthetic dataset under the null hypothesis
#' # where cov(X) = cov(Y)
#' n <- 50
#' p <- 100
#' set.seed(99)
#' X <- matrix(rnorm(n*p, mean=0, sd=1), nrow=n, ncol=p)
#' set.seed(42)
#' Y <- matrix(rnorm(n*p, mean=0, sd=1), nrow=n, ncol=p)
#' 
#' # run sLED and check the p-value
#' result <- sLED(X=X, Y=Y, npermute=50)
#' result$pVal
#' 
#' 
#' # Run sLED on a synthetic dataset under the alternative hypothesis
#' # where cov(X) != cov(Y), and the difference occur at the first 10 coordinates
#' n <- 50
#' p <- 100
#' set.seed(99)
#' X <- matrix(rnorm(n*p, mean=0, sd=1), nrow=n, ncol=p)
#' s <- 10 ## signals
#' sigma.2 <- diag(p)
#' sigma.2[1:s, 1:s] <- sigma.2[1:s, 1:s] + 0.2
#' set.seed(42)
#' Y2 <- MASS::mvrnorm(n, mu=rep(0, p), Sigma=sigma.2)
#' 
#' # run sLED and check the p-value
#' result <- sLED(X=X, Y=Y2, sumabs.seq=0.25, npermute=100, seeds = c(1:100))
#' result$pVal
#' 
#' # the signalling coordinates detected by sLED
#' which(result$leverage != 0)
#' 
sLED_paired <- function(X, Y, adj.beta=-1, rho=1000, sumabs.seq=0.2, npermute=100, 
                 useMC=FALSE, mc.cores=1, seeds=NULL, verbose=TRUE, niter=20, trace=FALSE) {
  
  # test statistic
  D.hat <- sLED:::getDiffMatrix(X, Y, adj.beta)  
  pma.results <- sLED:::sLEDTestStat(Dmat=D.hat, rho=rho,
                              sumabs.seq=sumabs.seq, niter=niter, trace=trace)  
  Tn <- pma.results$stats
  
  ## permutation test
  n1 <- nrow(X)
  n2 <- nrow(Y)
  Z <- rbind(X, Y)
  permute.results <- sLEDpermute_paired(Z=Z, n1=n1, n2=n2, adj.beta=adj.beta, rho=rho,
                                 sumabs.seq=sumabs.seq, npermute=npermute, 
                                 useMC=useMC, mc.cores=mc.cores, seeds=seeds, 
                                 verbose=verbose, niter=niter, trace=trace)
  
  ## p-value
  pVal = rowSums(permute.results$Tn.permute > Tn) / npermute
  
  return(c(pma.results, permute.results, list(Tn = Tn, pVal = pVal)))
}


# sLED permutation ----
# https://github.com/lingxuez/sLED/blob/master/R/sLEDpermute.R

#' sLED permutation
#' 
#' @description Get the sLED test statistic on permuted samples.
#' 
#' @param Z (n1+n2)-by-p matrix, containing the samples from two populations with p features
#' @param n1 the first n1 rows in Z represent the first population
#' @param n2 the (n1+1):(n1+n2) rows in Z represent the second population
#' @param adj.beta a positive number representing the power to transform correlation matrices 
#'        to weighted adjacency matrices by \eqn{A_{ij} = |r_ij|^adj.beta}, 
#'        where \eqn{r_ij} represents the Pearson correlation.
#'        When \code{adj.beta=0}, the correlation marix is used. 
#'        When \code{adj.beta<0}, the covariance matrix is used.
#'        The default value is \code{adj.beta=-1}.
#' @param rho a large positive constant such that \eqn{A(X)-A(Y)+diag(rep(rho, p))} is positive definite.
#' @param sumabs.seq a numeric vector specifing the sequence of sparsity parameters to use, 
#'        each between \eqn{1/sqrt(p)} and 1.
#' @param npermute number of permutations to use, default is 100
#' @param useMC logical, whether to use multi-core version
#' @param mc.cores a number indicating how many cores to use in parallelization
#' @param seeds a numeric vector with the length equals to \code{npermute}, 
#'        where \code{seeds[i]} specifies the seeding for the i-th permutation. 
#'        Set to \code{NULL} if do not want to specify.
#' @param verbose whether to print the progress during permutation tests
#' @param niter the number of iterations to use in the PMD algorithm (see \code{symmPMD()})
#' @param trace whether to trace the progress of PMD algorithm (see \code{symmPMD()})
#' 
#' @return A list containing the following components:
#'  \item{Tn.perm}{a numeric vector with length \code{npermute}, the test statistic in permutations.}
#'  \item{Tn.perm.sign}{a vector of characters with length \code{npermute}, the sign in permutations: 
#'      "pos" if the permuted test statistic is given by sEig(D), and "neg" if is given by sEig(-D),
#'      where \code{sEig} denotes the sparse leading eigenvalue.}
#'          
#' @references Zhu, Lei, Devlin and Roeder (2016), "Testing High Dimensional Covariance Matrices, 
#' with Application to Detecting Schizophrenia Risk Genes", arXiv:1606.00252.
#' 
#' @seealso \code{sLED()}.
sLEDpermute_paired <- function(Z, n1, n2, adj.beta=-1, rho=1000,
                        sumabs.seq=0.2, npermute=100, 
                        useMC=FALSE, mc.cores=1, seeds=NULL, verbose=TRUE, niter=20, trace=FALSE) {
  ## permutation
  if (verbose) {
    cat(npermute, "permutation started:\n")
  }
  
  if (useMC) {
    ## try to use multi-core parallelization
    hasPackage <- requireNamespace("doParallel", quietly = TRUE) && requireNamespace("parallel", quietly = TRUE)
    if (!hasPackage) {
      stop("Please install packages 'doParallel' and 'parallel' for multi-core parallelization.
           Otherwise set useMC=FALSE for non-parallel computation.")
    }
    perm.results <- parallel::mclapply(1:npermute, sLEDOnePermute_paired, 
                                       Z=Z, n1=n1, n2=n2, seeds=seeds,  
                                       sumabs.seq=sumabs.seq, 
                                       adj.beta=adj.beta, rho=rho,
                                       verbose=FALSE, niter=niter, trace=trace,
                                       mc.cores=mc.cores, mc.preschedule=TRUE)
  } else {
    ## without parallelization
    perm.results <- lapply(1:npermute, sLEDOnePermute_paired, 
                           Z=Z, n1=n1, n2=n2, seeds=seeds,  
                           sumabs.seq=sumabs.seq, 
                           adj.beta=adj.beta, rho=rho,
                           verbose=verbose, niter=niter, trace=trace)
  }
  
  ## extract test statistics and signs
  ntest <- length(sumabs.seq)
  Tn.permute <- matrix(NA, nrow=ntest, ncol=npermute)
  Tn.permute.sign <- matrix(NA, nrow=ntest, ncol=npermute)
  for (i in 1:npermute) {
    Tn.permute[, i] <- perm.results[[i]]$Tn.permute
    Tn.permute.sign[, i] <- perm.results[[i]]$Tn.permute.sign
  } 
  
  if (verbose) {
    cat("permutations finished.", fill=TRUE)
  } 
  
  return(list(Tn.permute = Tn.permute, Tn.permute.sign = Tn.permute.sign))
}


#' Permute indices - modified to do paired permutation
#' 
#' @param n1 number of observations from first population
#' @param n2 number of observations from second population
#' 
#' @return A list with the following components:
#'  \item{i1}{a numeric vector with length \code{n1}, the indices for permuted first population}
#'  \item{i2}{a numeric vector with length \code{n2}, the indices for permuted second population}
#'  
#' @seealso \code{sLEDpermute()}.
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


#' One permutation of sLED - modified to do paired permutation
#' 
#' @param i the i-th permutation
#' @param Z (n1+n2)-by-p matrix, containing the pooled samples from two populations. Columns are features. 
#'          samples are assumed to be in paired order, e.g. s_{1,1}, s_{2,1}, ..., s_{n1,1}, s_{1,2}, s_{2,2}, ..., s_{n2,2} 
#'          where for s_{i,1} = population 1 sample i which is paired with s_{i,2} = population 2 sample i
#' @param n1 the first n1 rows in Z represent the first population
#' @param n2 the (n1+1):(n1+n2) rows in Z represent the second population 
#' @param adj.beta a positive number representing the power to transform correlation matrices 
#'        to weighted adjacency matrices by \eqn{A_{ij} = |r_ij|^adj.beta}, 
#'        where \eqn{r_ij} represents the Pearson correlation.
#'        When \code{adj.beta=0}, the correlation marix is used. 
#'        When \code{adj.beta<0}, the covariance matrix is used.
#'        The default value is \code{adj.beta=-1}.
#' @param rho a large positive constant such that \eqn{A(X)-A(Y)+diag(rep(rho, p))} is positive definite.
#' @param sumabs.seq a numeric vector specifing the sequence of sparsity parameters to use, 
#'        each between \eqn{1/sqrt(p)} and 1.
#' @param seeds a numeric vector, where \code{seeds[i]} specifies the seeding for 
#'        the i-th permutation. Set to \code{NULL} if do not want to specify.
#' @param verbose whether to print the progress during permutation tests
#' @param niter the number of iterations to use in the PMD algorithm (see \code{symmPMD()})
#' @param trace whether to trace the progress of PMD algorithm (see \code{symmPMD()})
#' 
#' @return A list containing the following components:
#'  \item{Tn.permute}{A number represents the test statistic in this permutation.}
#'  \item{Tn.permute.sign}{A string, "pos" if the test statistic is given by sEig(D), 
#'        and "neg" if is given by sEig(-D),
#'        where \code{sEig} denotes the sparse leading eigenvalue.}
#'        
#' @seealso \code{sLEDpermute()}.
sLEDOnePermute_paired <- function(i, Z, n1, n2, 
                           seeds=NULL, sumabs.seq=0.2, adj.beta=-1, rho=1000,
                           verbose=TRUE, niter=20, trace=FALSE) {
  if (!is.null(seeds)){
    set.seed(seeds[i])
  }
  
  i.permute <- permuteIndex_paired(n1, n2)
  D.permute <- sLED:::getDiffMatrix(X=Z[i.permute$i1, ], Y=Z[i.permute$i2, ], adj.beta)
  test.permute <- sLED:::sLEDTestStat(Dmat=D.permute, rho=rho, 
                               sumabs.seq=sumabs.seq, niter=niter, trace=trace)  
  
  if (verbose  && (i %% 10)==0){
    cat(i, ",")
  }
  return(list(Tn.permute=test.permute$stats, 
              Tn.permute.sign=test.permute$sign))
}















