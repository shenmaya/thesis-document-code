# Functions for running downstream tests

library(sLED)

#' Generate Paired Permutation ID Matrix
#'
#' Generates a matrix of permuted sample IDs for paired permutation testing.
#' For each permutation, case and control sample IDs within each pair are
#' randomly swapped (or kept), producing a null distribution that preserves
#' the paired structure of the data.
#'
#' @param pair_vec Integer or character vector of length n. Pair membership
#'   labels, where each value identifies which matched pair a sample belongs
#'   to. Each unique value in this vector is expected to appear exactly twice:
#'   once for a case and once for a control.
#'
#' @param dx_vec Integer vector of length n. Binary diagnosis/group labels
#'   coded as 1 (case) and 0 (control). Must be parallel to \code{pair_vec}
#'   and \code{sample_ids} (i.e., the i-th element of each vector corresponds
#'   to the same sample).
#'
#' @param sample_ids Character (or integer) vector of length n. Unique sample
#'   identifiers. Must be parallel to \code{pair_vec} and \code{dx_vec}.
#'
#' @param n_perm Positive integer. Number of permutations to generate.
#'
#' @return A character (or integer) matrix of dimensions n x \code{n_perm}.
#'   Each column represents one permutation. Within a column, the first half
#'   of rows (indices corresponding to group 0) contains the sample IDs
#'   assigned to the control group after the coin flip, and the second half
#'   (indices corresponding to group 1) contains the sample IDs assigned to
#'   the case group. Note that because IDs are concatenated as
#'   \code{c(idx0, idx1)}, the row order in the output does \strong{not}
#'   match the original input order.
#'
#' @details
#' For each permutation \code{j}, the function iterates over every unique
#' pair in \code{pair_vec}. A fair coin flip (\code{runif(1) > 0.5})
#' determines whether the case and control IDs within that pair are swapped.
#' This preserves the paired structure of the data (only within-pair label
#' switching is allowed), making the permutation scheme appropriate for
#' matched case-control designs.
generate_paired_id_matrix <- function(pair_vec, dx_vec, sample_ids, n_perm) {
  unique_p <- unique(pair_vec)
  n_total <- length(pair_vec)
  
  # Initialize matrix of STRINGS
  if (is.character(sample_ids)) {
    perm_matrix <- matrix(NA_character_, nrow = n_total, ncol = n_perm)
  } else if (is.integer(sample_ids)) {
    perm_matrix <- matrix(NA_integer_, nrow = n_total, ncol = n_perm)
  } else {
    perm_matrix <- matrix(NA_real_, nrow = n_total, ncol = n_perm)
  }
  
  for (j in 1:n_perm) {
    idx0 <- c()
    idx1 <- c()
    
    for (p in unique_p) {
      # Find the row positions for this specific pair
      pair_rows <- which(pair_vec == p)
      
      # Identify Case and Control Sample IDs
      case_id <- sample_ids[pair_rows[dx_vec[pair_rows] == 1]]
      ctrl_id <- sample_ids[pair_rows[dx_vec[pair_rows] == 0]]
      
      # Coin flip for the swap
      if (runif(1) > 0.5) {
        idx0 <- c(idx0, ctrl_id) # Group 0 gets Control ID
        idx1 <- c(idx1, case_id) # Group 1 gets Case ID
      } else {
        idx0 <- c(idx0, case_id) # Group 0 gets Case ID
        idx1 <- c(idx1, ctrl_id) # Group 1 gets Control ID
      }
    }
    perm_matrix[, j] <- c(idx0, idx1)
  }
  return(perm_matrix)
}

# test: test name, string, c('enrichment', 'permutation', 'sLED')
# subnet: features in subnetwork/cluster, vector of strings
# add_args: additional arguments needed to run test, list of objects, default=NULL
# verbose: if function should print out messages, boolean, default=FALSE
run_downstream_test <- function(test, subnet, 
                                analysis='', subnetwork_j='',
                                add_args=NULL, 
                                verbose=FALSE) {
  
  if (is.null(add_args)) {
    stop('`add_args` must be a list of objects, additional objects for usage in the test')
  }
  if (test == 'enrichment') {
    arg_names <- c('univfeats', 'pvals', 'pval_cutoff')
    
    if (!all(arg_names %in% names(add_args))) {
      stop(paste0('Missing values in `add_args`: ', paste0(setdiff(arg_names, names(add_args)), collapse=', ')))
    }
    
    univfeats   <- add_args[['univfeats']]
    pvals       <- add_args[['pvals']]
    pval_cutoff <- add_args[['pval_cutoff']]
      
    pvals.signif <- (pvals < pval_cutoff)
    pvals.signif <- factor(pvals.signif, levels = c(TRUE, FALSE))
    
    univfeats.subnet <- (univfeats %in% subnet)
    univfeats.subnet <- factor(univfeats.subnet, levels = c(TRUE, FALSE))
    
    subnet.contmx <- table(univfeats.subnet, pvals.signif)
    fish.test <- fisher.test(subnet.contmx, alternative='greater')
    if (verbose) {
      print(subnet.contmx)
      print(fish.test)
    }
    obs <- c(fish.test$estimate)
    pval <- c(fish.test$p.value)
    perm_res <- NULL
    leverage <- NULL
    
  } else if (test == 'permutation') {
    # if test == 'permutation', many tests are run together for computational reasons
    
    arg_names <- c('perm_indices', 'data', 'samples_0', 'samples_1')
    
    if (!all(arg_names %in% names(add_args))) {
      stop(paste0('Missing values in `add_args`: ', paste0(setdiff(arg_names, names(add_args)), collapse=', ')))
    }
    
    perm_indices <- add_args[['perm_indices']]
    data <- add_args[['data']]
    samples_0 <- add_args[['samples_0']]
    samples_1 <- add_args[['samples_1']]
    all_samples <- c(samples_0, samples_1)
    if ('sLED_sumabs.seq' %in% names(add_args)) {
      sumabs.seq <- add_args[['sLED_sumabs.seq']]
    } else {
      sumabs.seq <- 0.2
    }
    if ('sLED_rho' %in% names(add_args)) {
      rho <- add_args[['sLED_rho']]
    } else {
      rho <- 1000
    }

    # --- 1. OBSERVED CALCULATION ---
    # Split and scale cases and controls separately to remove mean shift/leakage
    dat_0_obs <- scale(data[samples_0, subnet, drop=FALSE])
    dat_1_obs <- scale(data[samples_1, subnet, drop=FALSE])
    
    # SVD for PCA weights & Eigengenes
    svd_0_obs <- svd(dat_0_obs, nu=1, nv=1)
    svd_1_obs <- svd(dat_1_obs, nu=1, nv=1)
    
    # Extract Weights (v) and Eigengenes (u * d)
    w_0_obs  <- svd_0_obs$v[,1]
    w_1_obs  <- svd_1_obs$v[,1]
    me_0_obs <- svd_0_obs$u[,1] * svd_0_obs$d[1]
    me_1_obs <- svd_1_obs$u[,1] * svd_1_obs$d[1]
    
    # Calculate kMEs (Correlation of genes to group-specific eigengene)
    kME_0_obs <- as.numeric(cor(dat_0_obs, me_0_obs, use="p"))
    kME_1_obs <- as.numeric(cor(dat_1_obs, me_1_obs, use="p"))
    
    # Calculate Correlation Matrices
    cor_0_obs <- cor(dat_0_obs, use="p")
    cor_1_obs <- cor(dat_1_obs, use="p")
    
    vec_0_obs <- cor_0_obs[upper.tri(cor_0_obs)]
    vec_1_obs <- cor_1_obs[upper.tri(cor_1_obs)]
    
    # sLED: Case - Control Difference 
    # Correlation
    cor_diff <- cor_1_obs - cor_0_obs  
    # Covariance
    cov_0_obs <- cov(data[samples_0, subnet, drop=FALSE])
    cov_1_obs <- cov(data[samples_1, subnet, drop=FALSE])
    cov_diff <- cov_1_obs - cov_0_obs
    
    # Calculate the raw switch scores for all edges
    swi_scores <- (vec_0_obs - vec_1_obs)^2 * (vec_0_obs^2 + vec_1_obs^2)
    thresh <- quantile(swi_scores, probs = 0.95, na.rm = TRUE)
    
    # Final Observed Statistics
    obs_pca_sim  <- as.numeric(abs(cor(w_0_obs, w_1_obs, use="p")))
    obs_kme_cor  <- as.numeric(abs(cor(kME_0_obs, kME_1_obs, use="p")))
    obs_mat_cor  <- as.numeric(abs(cor(vec_0_obs, vec_1_obs, use = "p")))
    obs_mat_euc  <- as.numeric(sqrt(mean((vec_0_obs - vec_1_obs)^2)))
    obs_sLED_cor <- as.numeric(sLED:::sLEDTestStat(cor_diff, rho = rho, sumabs.seq = sumabs.seq)$stats)
    obs_sLED_cov <- as.numeric(sLED:::sLEDTestStat(cov_diff, rho = rho, sumabs.seq = sumabs.seq)$stats)
    obs_mat_swi  <- as.numeric(mean(swi_scores[swi_scores >= thresh], na.rm = TRUE))
    obs <- c(obs_pca_sim, obs_kme_cor, 
             obs_mat_cor, obs_mat_euc,
             obs_sLED_cor, obs_sLED_cov,
             obs_mat_swi)
    names(obs) <- c('pca_sim', 'kme_cor', 
                    'mat_cor', 'mat_euc', 
                    'sLED_cor', 'sLED_cov',
                    'mat_swi')
    
    # --- 2. PERMUTATION NULL DISTRIBUTION ---
    
    perm_results <- apply(perm_indices, 2, function(ids) {
      
      # Split IDs directly from the current permutation column (ids)
      n0 <- length(samples_0)
      p_ids0 <- ids[1:n0]                 # These act as "Fake Controls"
      p_ids1 <- ids[(n0 + 1):length(ids)] # These act as "Fake Cases"
      
      # Extract and Scale Separately (Prevents Leakage)
      d0_raw <- data[p_ids0, subnet, drop=FALSE]
      d1_raw <- data[p_ids1, subnet, drop=FALSE]
      
      d0 <- scale(d0_raw); d1 <- scale(d1_raw)
      d0[is.na(d0)] <- 0; d1[is.na(d1)] <- 0
      
      # SVD for Weights and Eigengenes
      s0 <- svd(d0, nu=1, nv=1); s1 <- svd(d1, nu=1, nv=1)
      
      # Permuted Weights and Eigengenes
      wp0 <- s0$v[, 1]; wp1 <- s1$v[, 1]
      mep0 <- s0$u[, 1] * s0$d[1]; mep1 <- s1$u[, 1] * s1$d[1]
      
      # Calculate Permuted kME
      kp0 <- as.numeric(cor(d0, mep0, use="p"))
      kp1 <- as.numeric(cor(d1, mep1, use="p"))
      
      # Matrix Correlation
      cm0 <- cor(d0, use="p"); cm1 <- cor(d1, use="p")
      v0 <- cm0[upper.tri(cm0)]; v1 <- cm1[upper.tri(cm1)]
      
      # sLED Case - Control Difference 
      # Correlation
      cmdiff <- cm1 - cm0  
      # Covariance
      cv1 <- cov(data[p_ids1, subnet, drop=FALSE])
      cv0 <- cov(data[p_ids0, subnet, drop=FALSE])
      cvdiff <- cv1 - cv0
      
      # Calculate the raw switch scores for all edges
      swis <- (v0 - v1)^2 * (v0^2 + v1^2)
      thr <- quantile(swis, probs = 0.95, na.rm = TRUE)
      
      c(pca_sim  = as.numeric(abs(cor(wp0, wp1, use="p"))),
        kme_cor  = as.numeric(abs(cor(kp0, kp1, use="p"))),
        mat_cor  = as.numeric(abs(cor(v0, v1, use="p"))),
        mat_euc  = as.numeric(sqrt(mean((v0 - v1)^2))),
        sLED_cor = as.numeric(sLED:::sLEDTestStat(cmdiff, rho = rho, sumabs.seq = sumabs.seq)$stats),
        sLED_cov = as.numeric(sLED:::sLEDTestStat(cvdiff, rho = rho, sumabs.seq = sumabs.seq)$stats),
        mat_swi  = as.numeric(mean(swis[swis >= thr], na.rm = TRUE)))
    })

    # --- 3. P-VALUES ---
    # Lower correlation/similarity than chance = Significant Rewiring in Obs
    pval_pca      <- sum(perm_results["pca_sim",] <= obs_pca_sim, na.rm=TRUE) / n_perm
    pval_kme      <- sum(perm_results["kme_cor",] <= obs_kme_cor, na.rm=TRUE) / n_perm
    pval_mat      <- sum(perm_results["mat_cor",] <= obs_mat_cor, na.rm=TRUE) / n_perm
    # Higher metric than chance = Significant Difference in Obs
    pval_euc      <- sum(perm_results["mat_euc",] >= obs_mat_euc, na.rm=TRUE) / n_perm
    pval_sLED_cor <- sum(perm_results["sLED_cor",] >= obs_sLED_cor, na.rm=TRUE) / n_perm
    pval_sLED_cov <- sum(perm_results["sLED_cov",] >= obs_sLED_cov, na.rm=TRUE) / n_perm
    pval_swi      <- sum(perm_results["mat_swi",] >= obs_mat_swi, na.rm=TRUE) / n_perm
    
    # --- 4. LOG RESULTS ---
    if (verbose) {
      cat(sprintf("%s Subnet %d\nkME p: %.3f | PCA Weight p: %.3f | Matrix Cor p: %.3f\nMatrix Euc p: %.3f | sLED Cor p: %.3f | sLED Cov p: %.3f | Matrix Swi p: %.3f\n",
                  analysis, subnetwork_j, pval_kme, pval_pca, pval_mat, pval_euc, pval_sLED_cor, pval_sLED_cov, pval_swi))
    }
    pval <- c(pval_pca, pval_kme, pval_mat, pval_euc, pval_sLED_cor, pval_sLED_cov, pval_swi)
    names(pval) <- c('pca_sim', 'kme_cor', 
                     'mat_cor', 'mat_euc', 
                     'sLED_cor', 'sLED_cov',
                    'mat_swi')
    perm_res <- perm_results
    leverage <- NULL
    
  } else if (test == 'sLED') {
    
    # Cannot use on paired permutation...
    
    arg_names <- c('data', 'samples_0', 'samples_1', 'n_perm', 'seed')
    
    if (!all(arg_names %in% names(add_args))) {
      stop(paste0('Missing values in `add_args`: ', paste0(setdiff(arg_names, names(add_args)), collapse=', ')))
    }
    
    data      <- add_args[['data']]
    samples_0 <- add_args[['samples_0']]
    samples_1 <- add_args[['samples_1']]
    n_perm    <- add_args[['n_perm']]
    seed      <- add_args[['seed']]
    
    dat_0_obs <- data[samples_0, subnet, drop=FALSE]
    dat_1_obs <- data[samples_1, subnet, drop=FALSE]
    
    sLED_cov  <- sLED(dat_0_obs, dat_1_obs, adj.beta = -1, npermute = n_perm, seeds = seed+(1:n_perm), verbose = verbose)
    sLED_cor  <- sLED(dat_0_obs, dat_1_obs, adj.beta = 0, npermute = n_perm, seeds = seed+(1:n_perm), verbose = verbose)
    
    obs       <- c(sLED_cov$Tn, sLED_cor$Tn)
    pval      <- c(sLED_cov$pVal, sLED_cor$pVal)
    perm_res  <- list('sLED_cov' = sLED_cov$Tn.perm, 
                      'sLED_cor' = sLED_cor$Tn.perm)
    leverage  <- list('sLED_cov' = sLED_cov$leverage, 
                      'sLED_cor' = sLED_cor$leverage)
  }
  
  return(list('obs'      = obs,
              'pval'     = pval,
              'perm_res' = perm_res,
              'leverage' = leverage))
}

