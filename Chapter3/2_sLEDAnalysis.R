library(readxl)
library(tibble)
library(limma)
library(pbapply)
library(parallel)
library(sLED)
library(ggplot2)
library(patchwork) 
library(org.Hs.eg.db)
library(AnnotationDbi)
library(clusterProfiler)

# Load data ----
samples <- read_excel("data/BD2-Maya-sgACC-BLA-residuals-plus-DX-2026-03-12.xlsx", sheet = 1)
samples <- column_to_rownames(samples, var = names(samples)[1])
proteins <- read_excel("data/BD2-Maya-sgACC-BLA-residuals-plus-DX-2026-03-12.xlsx", sheet = 2)
proteins <- column_to_rownames(proteins, var = names(proteins)[1])

# Remove P89 pair due to strange behavior in CCA analysis
samples <- samples[samples$PAIR != 'P89',]

X_sgACC <- readRDS('data/X_sgACC_DXremoved.rds')
X_BLA <- readRDS('data/X_BLA_DXremoved.rds')

# Functions for sLED ----
# We have four sLED tests to run:
# 1. control sgACC vs control BLA
# 2. case sgACC vs case BLA
# 3. control sgACC vs case sgACC
# 4. control BLA vs case BLA
# Let's use 1. control sgACC vs control BLA to tune the sparsity parameter

# paired_sLED <- function(data, pair_vec, dx_vec, sample_ids, n_perm, 
#                         rho=1000, sumabs.seq=0.2, 
#                         numCores=NULL, seed=42) {
#   
#   if (length(sumabs.seq) == 1) {
#     sumabs.seq_cor <- sumabs.seq
#     sumabs.seq_cov <- sumabs.seq
#   } else {
#     sumabs.seq_cor <- sumabs.seq[1]
#     sumabs.seq_cov <- sumabs.seq[2]
#   }
#   samples_0 <- sample_ids[which(dx_vec == 0)]
#   samples_1 <- sample_ids[which(dx_vec == 1)]
#   
#   # --- 1. OBSERVED CALCULATION ---
#   # Split and scale cases and controls
#   dat_0_obs <- scale(data[samples_0, , drop=FALSE])
#   dat_1_obs <- scale(data[samples_1, , drop=FALSE])
# 
#   # Calculate Correlation Matrices
#   cor_0_obs <- cor(dat_0_obs, use="p")
#   cor_1_obs <- cor(dat_1_obs, use="p")
#   
#   # sLED: Case - Control Difference 
#   # Correlation
#   cor_diff <- cor_1_obs - cor_0_obs  
#   # Covariance
#   cov_0_obs <- cov(data[samples_0, , drop=FALSE])
#   cov_1_obs <- cov(data[samples_1, , drop=FALSE])
#   cov_diff <- cov_1_obs - cov_0_obs
#   
#   # Final Observed Statistics
#   obs_sLED_cor_obj <- sLED:::sLEDTestStat(cor_diff, rho = rho, sumabs.seq = sumabs.seq_cor)
#   obs_sLED_cor <- as.numeric(obs_sLED_cor_obj$stats)
#   obs_sLED_cov_obj <- sLED:::sLEDTestStat(cov_diff, rho = rho, sumabs.seq = sumabs.seq_cov)
#   obs_sLED_cov <- as.numeric(obs_sLED_cov_obj$stats)
#   obs_sLED_obj <- list('cor' = obs_sLED_cor_obj,
#                        'cov' = obs_sLED_cov_obj)
#   
#   # --- 2. PERMUTATION TEST ---
#   set.seed(seed)
#   perm_indices <- generate_paired_id_matrix(pair_vec, dx_vec, sample_ids, n_perm)
#   
#   if (is.null(numCores)) {
#     numCores <- detectCores() - 1
#   }
#   cl <- makeCluster(numCores)
#   
#   clusterExport(cl, varlist = c("data", "rho", "sumabs.seq"),
#                 envir = environment()) 
#   clusterEvalQ(cl, library(sLED))
#   
#   perm_results <- pbapply(perm_indices, 2, function(ids) {
#     
#     # Split IDs directly from the current permutation column (ids)
#     n0 <- length(samples_0)
#     p_ids0 <- ids[1:n0]                 # These act as "Fake Controls"
#     p_ids1 <- ids[(n0 + 1):length(ids)] # These act as "Fake Cases"
#     
#     # Extract and Scale Separately (Prevents Leakage)
#     d0_raw <- data[p_ids0, , drop=FALSE]
#     d1_raw <- data[p_ids1, , drop=FALSE]
#     
#     d0 <- scale(d0_raw); d1 <- scale(d1_raw)
#     d0[is.na(d0)] <- 0; d1[is.na(d1)] <- 0
#     
#     # Matrix Correlation
#     cm0 <- cor(d0, use="p"); cm1 <- cor(d1, use="p")
#     v0 <- cm0[upper.tri(cm0)]; v1 <- cm1[upper.tri(cm1)]
#     
#     # sLED Case - Control Difference 
#     # Correlation
#     cmdiff <- cm1 - cm0  
#     # Covariance
#     cv1 <- cov(data[p_ids1, , drop=FALSE])
#     cv0 <- cov(data[p_ids0, , drop=FALSE])
#     cvdiff <- cv1 - cv0
#     
#     c(sLED_cor = as.numeric(sLED:::sLEDTestStat(cmdiff, rho = rho, sumabs.seq = sumabs.seq_cor)$stats),
#       sLED_cov = as.numeric(sLED:::sLEDTestStat(cvdiff, rho = rho, sumabs.seq = sumabs.seq_cov)$stats))
#   }, cl = cl)
#   
#   # --- 3. P-VALUE CALCULATION ---
#   pval_sLED_cor <- sum(perm_results["sLED_cor",] >= obs_sLED_cor, na.rm=TRUE) / n_perm
#   pval_sLED_cov <- sum(perm_results["sLED_cov",] >= obs_sLED_cov, na.rm=TRUE) / n_perm
# 
#   return(list('obs'      = c(obs_sLED_cor, obs_sLED_cov),
#               'pval'     = c(pval_sLED_cor, pval_sLED_cov),
#               'perm_res' = perm_results,
#               'sLED_obj' = obs_sLED_obj))
#   
# }

paired_sLED <- function(data, pair_vec, dx_vec, sample_ids, n_perm, 
                        rho=1000, sumabs.seq=0.2, 
                        numCores=NULL, seed=42) {
  samples_0 <- sample_ids[which(dx_vec == 0)]
  samples_1 <- sample_ids[which(dx_vec == 1)]
  
  # --- 1. OBSERVED CALCULATION ---
  cov_0_obs <- cov(data[samples_0, , drop=FALSE])
  cov_1_obs <- cov(data[samples_1, , drop=FALSE])
  cov_diff <- cov_1_obs - cov_0_obs
  
  # Final Observed Statistics
  obs_sLED_cov_obj <- sLED:::sLEDTestStat(cov_diff, rho = rho, sumabs.seq = sumabs.seq)
  obs_sLED_cov <- as.numeric(obs_sLED_cov_obj$stats)
  
  # --- 2. PERMUTATION TEST ---
  set.seed(seed)
  perm_indices <- generate_paired_id_matrix(pair_vec, dx_vec, sample_ids, n_perm)
  
  if (is.null(numCores)) {
    numCores <- detectCores() - 1
  }
  cl <- makeCluster(numCores)
  
  clusterExport(cl, varlist = c("data", "rho", "sumabs.seq"),
                envir = environment()) 
  clusterEvalQ(cl, library(sLED))
  
  perm_results <- pbapply(perm_indices, 2, function(ids) {
    
    # Split IDs directly from the current permutation column (ids)
    n0 <- length(samples_0)
    p_ids0 <- ids[1:n0]                 # These act as "Fake Controls"
    p_ids1 <- ids[(n0 + 1):length(ids)] # These act as "Fake Cases"
    
    # Extract and Scale Separately (Prevents Leakage)
    d0_raw <- data[p_ids0, , drop=FALSE]
    d1_raw <- data[p_ids1, , drop=FALSE]
    
    d0 <- scale(d0_raw); d1 <- scale(d1_raw)
    d0[is.na(d0)] <- 0; d1[is.na(d1)] <- 0
    
    # Matrix Correlation
    cm0 <- cor(d0, use="p"); cm1 <- cor(d1, use="p")
    v0 <- cm0[upper.tri(cm0)]; v1 <- cm1[upper.tri(cm1)]
    
    # sLED Case - Control Difference 
    # Correlation
    cmdiff <- cm1 - cm0  
    # Covariance
    cv1 <- cov(data[p_ids1, , drop=FALSE])
    cv0 <- cov(data[p_ids0, , drop=FALSE])
    cvdiff <- cv1 - cv0
    
    as.numeric(sLED:::sLEDTestStat(cvdiff, rho = rho, sumabs.seq = sumabs.seq)$stats)
  }, cl = cl)
  
  # --- 3. P-VALUE CALCULATION ---
  pval_sLED_cov <- sum(perm_results >= obs_sLED_cov, na.rm=TRUE) / n_perm
  
  return(list('obs'      = obs_sLED_cov,
              'pval'     = pval_sLED_cov,
              'perm_res' = perm_results,
              'sLED_obj' = obs_sLED_cov_obj))
  
}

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

# Prepare data ----
samples_BLA <- samples
samples_BLA$SAMPLE_REG <- paste0(samples_BLA$SAMPLE, '_BLA')
samples_BLA$REGION <- rep('BLA', nrow(samples_BLA))

samples_sgACC <- samples
samples_sgACC$SAMPLE_REG <- paste0(samples_sgACC$SAMPLE, '_sgACC')
samples_sgACC$REGION <- rep('sgACC', nrow(samples_sgACC))

samples_orig <- samples
samples <- rbind(samples_BLA, samples_sgACC)

colnames(X_BLA) <- paste0(colnames(X_BLA), '_BLA')
colnames(X_sgACC) <- paste0(colnames(X_sgACC), '_sgACC')
X <- cbind(X_BLA, X_sgACC)

saveRDS(X, 'data/X_reg_DXremoved.rds')
write.csv(samples, 'data/samples_reg.csv', row.names=T)

X <- readRDS('data/X_reg_DXremoved.rds')
samples <- read.csv('data/samples_reg.csv', row.names = 1)

# Load selected features ----
method <- 'var'

if (method == 'cor') {
  proteins_top <- readRDS('data/proteins_top500_cor.rds')
} else if (method == 'var') {
  proteins_top <- readRDS('data/proteins_top500_var.rds')
} else {
  stop('invalid `method`')
}

figpath <- paste0('figs/', method, '/')
if (!file.exists(figpath)) dir.create(figpath)

if (!file.exists('slEDSparsTuning')) dir.create('slEDSparsTuning')
tunepath <- paste0('slEDSparsTuning/', method, '/')
if (!file.exists(tunepath)) dir.create(tunepath)

if (!file.exists('sLEDResults')) dir.create('sLEDResults')
respath <- paste0('sLEDResults/', method, '/')
if (!file.exists(respath)) dir.create(respath)

# Sparsity parameter tuning ----
# Prepare control BLA vs control sgACC
samples_controls <- samples[samples$DX == 'Control',]
data <- t(X[proteins_top, samples_controls$SAMPLE_REG])
# Same samples across regions
pair_vec <- samples_controls$PAIR
# Two conditions are the two regions
dx_vec <- ifelse(samples_controls$REGION == 'BLA', 0, 1)
sample_ids <- samples_controls$SAMPLE_REG

# Test
n_perm <- 10
test <- paired_sLED(data, pair_vec, dx_vec, sample_ids, n_perm, rho=1000, sumabs.seq=0.2, numCores=10, seed=42)

# sumabs.seq values
prop_diffs <- c(0.05, 0.075, 0.1, 0.125, 0.15, 0.175, 0.2, 0.225, 0.25, 0.275, 0.3)
spars_params <- sqrt(prop_diffs)

plot(prop_diffs, spars_params,
     xlab='Prop Diff Proteins',
     ylab='Spars Param',
     main='Proportion Different vs Sparsity Parameter')
lines(prop_diffs, spars_params)

# Find best sparsity parameter 
dir.create('slEDSparsTuning')
dir.create(paste0('slEDSparsTuning/', method, '/'))

n_perm <- 1000
num_cores <- 6

t0_total <- Sys.time()
pvals_sLED_cov <- c()
times <- c()
for (i in 1:length(prop_diffs)) {
  t0 <- Sys.time()
  
  prop_diff <- prop_diffs[i]
  spars_param <- sqrt(prop_diff)
  cat(paste0('prop_diff=', prop_diff, ' // sparsparam=', round(spars_param, 3)))
  
  res <- paired_sLED(data, pair_vec, dx_vec, sample_ids, n_perm, 
                     rho=1000, sumabs.seq=spars_param,
                     numCores=num_cores, seed=i)
  
  saveres <- list()
  saveres[['res']] <- res
  saveres[['prop_diff']] <- prop_diff
  saveres[['spars_param']] <- spars_param
  
  saveRDS(saveres, paste0(tunepath, i, '_res_pd', prop_diff, '.rds'))
  
  pvals_sLED_cov <- c(pvals_sLED_cov, res$pval)
  t1 <- Sys.time()
  print(t1-t0)
  times <- c(times, t1-t0)
}
t1_total <- Sys.time()
print(t1_total-t0_total)

prop_diffs
pvals_sLED_cov

## Stability check ----
samples_0 <- samples_controls[samples_controls$REGION == 'BLA',]$SAMPLE_REG
samples_1 <- samples_controls[samples_controls$REGION == 'sgACC',]$SAMPLE_REG

# --- 1. OBSERVED CALCULATION ---
# Split and scale cases and controls separately to remove mean shift/leakage
dat_0_obs <- scale(data[samples_0, , drop=FALSE])
dat_1_obs <- scale(data[samples_1, , drop=FALSE])

cov_0_obs <- cov(data[samples_0, , drop=FALSE])
cov_1_obs <- cov(data[samples_1, , drop=FALSE])
cov_diff <- cov_1_obs - cov_0_obs

# cov_0_vals <- cov_0_obs[upper.tri(cov_0_obs)]
# cov_1_vals <- cov_1_obs[upper.tri(cov_1_obs)]
# 
# pdf(file = "chp3_control_cov.pdf", width = 8, height = 8)
# plot(cov_0_vals, cov_1_vals, 
#      pch=19, cex=0.3, col=rgb(0, 0, 0, 0.2), 
#      xlim=c(-0.1, 0.2), ylim=c(-0.1, 0.2),
#      xlab='BLA Control Covariance', ylab='sgACC Control Covariance',
#      main='Control Covariance Comparison')
# abline(a=0, b=1, col='red', lty=3)
# dev.off()

# Save leverages
lev_list <- list()
for (i in 1:length(prop_diffs)) {
  prop_diff <- prop_diffs[i]
  spars_param <- sqrt(prop_diff)
  
  obs_sLED_cov <- sLED:::sLEDTestStat(cov_diff, rho = 1000, sumabs.seq = spars_param)
  lev_list[[i]] <- c(obs_sLED_cov$leverage)
}

# RMSE in leverages (stability)
rmse_lev <- c()
# Prop common proteins in leverages (stability)
comm_lev <- c()
# Jaccard Index (stability)
jacc_lev <- c()
# Number of proteins in leverages 
num_prots <- c()
for (i in 1:length(prop_diffs)) {
  
  i_prot <- which(lev_list[[i]] != 0)
  num_prot <- length(i_prot)
  
  if (i == 1) {
    rmse <- sqrt(mean((lev_list[[i]] - lev_list[[i+1]])**2))
    prop_comm <- length(intersect(which(lev_list[[i]] != 0), which(lev_list[[i+1]] != 0)))/num_prot
    right_prot <- which(lev_list[[i+1]] != 0)
    jacc <- length(intersect(i_prot, right_prot))/length(union(i_prot, right_prot))
  } else if (i == length(prop_diffs)) {
    rmse <- sqrt(mean((lev_list[[i-1]] - lev_list[[i]])**2))
    prop_comm <- length(intersect(which(lev_list[[i-1]] != 0), which(lev_list[[i]] != 0)))/num_prot
    left_prot <- which(lev_list[[i-1]] != 0)
    jacc <- length(intersect(i_prot, left_prot))/length(union(i_prot, left_prot))
  } else {
    rmse <- (sqrt(mean((lev_list[[i-1]] - lev_list[[i]])**2)) + sqrt(mean((lev_list[[i]] - lev_list[[i+1]])**2)))/2
    prop_comm <- (length(intersect(which(lev_list[[i-1]] != 0), which(lev_list[[i]] != 0)))/num_prot +
      length(intersect(which(lev_list[[i]] != 0), which(lev_list[[i+1]] != 0)))/num_prot)/2
    left_prot <- which(lev_list[[i-1]] != 0)
    right_prot <- which(lev_list[[i+1]] != 0)
    jacc <- mean(c(length(intersect(i_prot, left_prot))/length(union(i_prot, left_prot)),
                   length(intersect(i_prot, right_prot))/length(union(i_prot, right_prot))))
  }
  rmse_lev <- c(rmse_lev, rmse)
  comm_lev <- c(comm_lev, prop_comm)
  jacc_lev <- c(jacc_lev, jacc)
  num_prots <- c(num_prots, num_prot)
}

indx = 10
# 1. Set up the 1x3 grid
pdf(file = paste0(figpath, "tuning.pdf"), width = 8, height = 3)

par(mfrow = c(1, 3))

# 1. RMSE / Euclidean Stability
plot(prop_diffs, pvals_sLED_cov, type="b", pch=19, 
     main="p-Values", 
     xlab="Prop Diff", ylab="p-Value")
grid() 
abline(v=prop_diffs[indx], col='red', lty=3)


# 1. RMSE / Euclidean Stability
plot(prop_diffs, rmse_lev, type="b", pch=19, 
     main="Loading Stability (RMSE)", 
     xlab="Prop Diff", ylab="RMSE")
grid() 
abline(v=prop_diffs[indx], col='red', lty=3)

# 2. Jaccard Similarity
plot(prop_diffs, jacc_lev, type="b", pch=19, 
     main="Jaccard Index", 
     xlab="Prop Diff", ylab="Jaccard")
grid() 
abline(v=prop_diffs[indx], col='red', lty=3)

dev.off()

# 6. Reset the layout to 1x1 (important for future plots)
par(mfrow = c(1, 1))

## Select sparsity parameters ----

if (method == 'cor') {
  idx_cov <- 8
} else if (method == 'var') {
  idx_cov <- 10
}
spars_cov <- sqrt(prop_diffs[idx_cov])
spars_cov

# Run sLED on remaining 3 comparisons using selected sparsity parameters ----
n_perm <- 1000
num_cores <- 6
# 
# ## Re-run control BLA vs control sgACC ----
# 
# samples_controls <- samples[samples$DX == 'Control',]
# data <- t(X[proteins_top, samples_controls$SAMPLE_REG])
# # Same samples across regions
# pair_vec <- samples_controls$PAIR
# # Two conditions are the two regions
# dx_vec <- ifelse(samples_controls$REGION == 'BLA', 0, 1)
# sample_ids <- samples_controls$SAMPLE_REG
# 
# t0 <- Sys.time()
# res <- paired_sLED(data, pair_vec, dx_vec, sample_ids, n_perm, 
#                    rho=1000, sumabs.seq=spars_cov,
#                    numCores=num_cores, seed=100)
# t1 <- Sys.time()
# print(t1-t0)
# saveRDS(res, paste0(respath, '1_control_res.rds'))

## case BLA vs case sgACC ----
samples_cases <- samples[samples$DX == 'Case',]
data <- t(X[proteins_top, samples_cases$SAMPLE_REG])
# Same samples across regions
pair_vec <- samples_cases$PAIR
# Two conditions are the two regions
dx_vec <- ifelse(samples_cases$REGION == 'BLA', 0, 1)
sample_ids <- samples_cases$SAMPLE_REG

t0 <- Sys.time()
res <- paired_sLED(data, pair_vec, dx_vec, sample_ids, n_perm, 
                   rho=1000, sumabs.seq=spars_cov,
                   numCores=num_cores, seed=101)
t1 <- Sys.time()
print(t1-t0)
saveRDS(res, paste0(respath, '2_case_res.rds'))

## case BLA vs control BLA ----
samples_BLA <- samples[samples$REGION == 'BLA',]
data <- t(X[proteins_top, samples_BLA$SAMPLE_REG])
# Same samples across regions
pair_vec <- samples_BLA$PAIR
# Two conditions are case vs control
dx_vec <- ifelse(samples_BLA$DX == 'Control', 0, 1)
sample_ids <- samples_BLA$SAMPLE_REG

t0 <- Sys.time()
res <- paired_sLED(data, pair_vec, dx_vec, sample_ids, n_perm, 
                   rho=1000, sumabs.seq=spars_cov,
                   numCores=num_cores, seed=102)
t1 <- Sys.time()
print(t1-t0)
saveRDS(res, paste0(respath, '3_BLA_res.rds'))

## case sgACC vs control sgACC ----
samples_sgACC <- samples[samples$REGION == 'sgACC',]
data <- t(X[proteins_top, samples_sgACC$SAMPLE_REG])
# Same samples across regions
pair_vec <- samples_sgACC$PAIR
# Two conditions are case vs control
dx_vec <- ifelse(samples_sgACC$DX == 'Control', 0, 1)
sample_ids <- samples_sgACC$SAMPLE_REG

t0 <- Sys.time()
res <- paired_sLED(data, pair_vec, dx_vec, sample_ids, n_perm, 
                   rho=1000, sumabs.seq=spars_cov,
                   numCores=num_cores, seed=103)
t1 <- Sys.time()
print(t1-t0)
saveRDS(res, paste0(respath, '4_sgACC_res.rds'))

# sLED Results ----
res_control <- readRDS(paste0(tunepath, idx_cov, '_res_pd', prop_diffs[idx_cov], '.rds'))$res
# res_control <- readRDS(paste0(respath, '1_control_res.rds'))
res_case <- readRDS(paste0(respath, '2_case_res.rds'))
res_BLA <- readRDS(paste0(respath, '3_BLA_res.rds'))
res_sgACC <- readRDS(paste0(respath, '4_sgACC_res.rds'))

# Setup 2x2 grid
pdf(file = paste0(figpath, "sLED_res.pdf"), width = 8, height = 8)
par(mfrow = c(2, 2), oma = c(0, 0, 3, 0))

# List objects and labels for the loop
objs <- list(res_control, res_case, res_BLA, res_sgACC)
labels <- c("Control", "Case", "BLA", "sgACC")

for (i in 1:4) {
  null_dist <- objs[[i]]$perm_res
  obs_stat  <- objs[[i]]$obs
  p_val     <- objs[[i]]$pval
  print(p_val)
  
  # Create histogram
  # xlim ensures the red line is always included in the plot frame
  hist(null_dist, 
       main = paste0(labels[i], "\np = ", format.pval(p_val, digits = 4)),
       xlab = "sLED Test Statistic", 
       col = "lightblue", 
       border = "white",
       xlim = range(c(null_dist, obs_stat * 1.1))) 
  
  # Add visual aids
  grid()
  abline(v = obs_stat, col = "red", lty = 3, lwd = 2)
  
  # Optional: add text label for the observed value
  text(obs_stat, par("usr")[4]*0.9, labels = "Obs", pos = 2, col = "red", cex = 0.8)
}
mtext("sLED Permutation Test Results (Covariance Matrix)", 
      outer = TRUE, 
      cex = 1.2, 
      font = 2, 
      line = 1)
dev.off()

# Reset plotting parameters
par(mfrow = c(1, 1))

# Leverages ----
## Compare leverages for BLA vs sgACC ----

lev_BLA <- c(res_BLA$sLED_obj$leverage)
lev_sgACC <- c(res_sgACC$sLED_obj$leverage)

### All Proteins ----

# 1. Prepare data for the Histogram (Long Format)
df_hist <- data.frame(
  value = c(lev_BLA, lev_sgACC),
  group = rep(c("BLA", "sgACC"), c(length(lev_BLA), length(lev_sgACC)))
)

# 2. Prepare data for the Scatter Plot (Wide Format)
# Assumes vectors are the same length
df_scatter <- data.frame(BLA = lev_BLA, sgACC = lev_sgACC)

# 3. Create the Overlaid Histogram
p1 <- ggplot(df_hist, aes(x = value, fill = group)) +
  geom_histogram(alpha = 0.5, position = "identity", bins = 30, color = "white") +
  scale_fill_manual(values = c("BLA" = "#69b3a2", "sgACC" = "#404080")) +
  theme_minimal() +
  labs(title = "Leverage Distribution Comparison", x = "Leverages", y = "Frequency")

# 4. Create the Scatter Plot
p2 <- ggplot(df_scatter, aes(x = BLA, y = sgACC)) +
  geom_point(alpha = 0.3, color = "black", size=0.6) +
  theme_minimal() +
  labs(title = paste0("BLA vs sgACC Leverages\ncor=", round(cor(lev_sgACC, lev_BLA), 3)), x = "BLA Leverage", y = "sgACC Leverage")

# 5. Combine side-by-side
p1 + p2
ggsave(paste0(figpath, "BLA_sgACC_lev_comparison.pdf"), width = 10, height = 5, units = "in", dpi = 300)

### Non-Zero Leverage Proteins ----
# Only include proteins where at least one leverage is non-zero
# 1. Prepare data for the Histogram (Long Format)

idx_nonzero <- which((lev_BLA != 0) | (lev_sgACC != 0))
df_hist <- data.frame(
  value = c(lev_BLA[idx_nonzero], lev_sgACC[idx_nonzero]),
  group = rep(c("BLA", "sgACC"), c(length(lev_BLA[idx_nonzero]), length(lev_sgACC[idx_nonzero])))
)

# 2. Prepare data for the Scatter Plot (Wide Format)
# Assumes vectors are the same length
df_scatter <- data.frame(BLA = lev_BLA[idx_nonzero], sgACC = lev_sgACC[idx_nonzero])

# 3. Create the Overlaid Histogram
p1 <- ggplot(df_hist, aes(x = value, fill = group)) +
  geom_histogram(alpha = 0.5, position = "identity", bins = 30, color = "white") +
  scale_fill_manual(values = c("BLA" = "#69b3a2", "sgACC" = "#404080")) +
  theme_minimal() +
  labs(title = "Leverage Distribution Comparison", x = "Leverages", y = "Frequency")

# 4. Create the Scatter Plot
p2 <- ggplot(df_scatter, aes(x = BLA, y = sgACC)) +
  geom_point(alpha = 0.3, color = "black", size=0.6) +
  theme_minimal() +
  labs(title = paste0("BLA vs sgACC Leverages\ncor=", round(cor(lev_sgACC[idx_nonzero], lev_BLA[idx_nonzero]), 3)), x = "BLA Leverage", y = "sgACC Leverage")

# 5. Combine side-by-side
p1 + p2
ggsave(paste0(figpath, "BLA_sgACC_lev_comparison_nonzero.pdf"), width = 10, height = 5, units = "in", dpi = 300)


## Compare leverages for controls vs cases ----

lev_cntl <- c(res_control$sLED_obj$leverage)
lev_case <- c(res_case$sLED_obj$leverage)

### All Proteins ----
# 1. Prepare data for the Histogram (Long Format)
df_hist <- data.frame(
  value = c(lev_cntl, lev_case),
  group = rep(c("Control", "Case"), c(length(lev_cntl), length(lev_case)))
)

# 2. Prepare data for the Scatter Plot (Wide Format)
# Assumes vectors are the same length
df_scatter <- data.frame(Control = lev_cntl, Case = lev_case)

# 3. Create the Overlaid Histogram
p1 <- ggplot(df_hist, aes(x = value, fill = group)) +
  geom_histogram(alpha = 0.5, position = "identity", bins = 30, color = "white") +
  scale_fill_manual(values = c("Control" = "#69b3a2", "Case" = "#404080")) +
  theme_minimal() +
  labs(title = "Leverage Distribution Comparison", x = "Leverages", y = "Frequency")

# 4. Create the Scatter Plot
p2 <- ggplot(df_scatter, aes(x = Control, y = Case)) +
  geom_point(alpha = 0.3, color = "black", size=0.6) +
  theme_minimal() +
  labs(title = paste0("Control vs Case Leverages\ncor=", round(cor(lev_case, lev_cntl), 3)), x = "Control Leverage", y = "Case Leverage")

# 5. Combine side-by-side
p1 + p2
ggsave(paste0(figpath, "cntl_case_lev_comparison.pdf"), width = 10, height = 5, units = "in", dpi = 300)

cor(lev_case, lev_cntl)

### Non-Zero Leverage Proteins ----
# Only include proteins where at least one leverage is non-zero
# 1. Prepare data for the Histogram (Long Format)

idx_nonzero <- which((lev_case != 0) | (lev_cntl != 0))
# 1. Prepare data for the Histogram (Long Format)
df_hist <- data.frame(
  value = c(lev_cntl[idx_nonzero], lev_case[idx_nonzero]),
  group = rep(c("Control", "Case"), c(length(lev_cntl[idx_nonzero]), length(lev_case[idx_nonzero])))
)

# 2. Prepare data for the Scatter Plot (Wide Format)
# Assumes vectors are the same length
df_scatter <- data.frame(Control = lev_cntl[idx_nonzero], Case = lev_case[idx_nonzero])

# 3. Create the Overlaid Histogram
p1 <- ggplot(df_hist, aes(x = value, fill = group)) +
  geom_histogram(alpha = 0.5, position = "identity", bins = 30, color = "white") +
  scale_fill_manual(values = c("Control" = "#69b3a2", "Case" = "#404080")) +
  theme_minimal() +
  labs(title = "Leverage Distribution Comparison", x = "Leverages", y = "Frequency")

# 4. Create the Scatter Plot
p2 <- ggplot(df_scatter, aes(x = Control, y = Case)) +
  geom_point(alpha = 0.3, color = "black", size=0.6) +
  theme_minimal() +
  labs(title = paste0("Control vs Case Leverages\ncor=", round(cor(lev_case[idx_nonzero], lev_cntl[idx_nonzero]), 3)), x = "Control Leverage", y = "Case Leverage")

# 5. Combine side-by-side
p1 + p2
ggsave(paste0(figpath, "cntl_case_lev_comparison_nonzero.pdf"), width = 10, height = 5, units = "in", dpi = 300)

# Enrichment Analysis ----
# Identify protein sets using leverages, run GO and SynGO enrichment analyses on the sets

length(which(lev_case == 0))
length(which(lev_cntl == 0))
length(intersect(which(lev_case == 0), which(lev_cntl == 0)))
cor(lev_case[union(which(lev_case == 0), which(lev_cntl == 0))], lev_cntl[union(which(lev_case == 0), which(lev_cntl == 0))])

# Interested in Control vs Case sLED results
df_scatter <- data.frame(Control = lev_cntl, Case = lev_case)
rownames(df_scatter) <- proteins_top
df_scatter$Protein <- rownames(df_scatter) 
df_scatter <- merge(df_scatter, proteins, by.x = "Protein", by.y = "FEATURE")

df_scatter <- df_scatter[, c('Protein', 'GENE', 'GENE_ID', 'DESCRIPTION', 'Control', 'Case')]
df_scatter$Diff <- df_scatter$Case - df_scatter$Control
df_scatter$AbsDiff <- abs(df_scatter$Case - df_scatter$Control)

pdf(file = paste0(figpath, "case_cntl_lev_diff.pdf"), width = 8, height = 6)
hist(df_scatter$Diff, breaks=50,
     main='Difference Between Case and Control Leverage (Case - Control)',
     xlab='Difference')
dev.off()

pdf(file = paste0(figpath, "case_cntl_lev_absdiff.pdf"), width = 8, height = 6)
hist(df_scatter$AbsDiff, breaks=50,
     main='Absolute Difference Between Case and Control Leverage',
     xlab='Absolute Difference')
dev.off()

if (method == 'cor') {
  diff_thresh <- 0.005
} else if (method == 'var') {
  diff_thresh <- 0.003
}

pdf(file = paste0(figpath, "case_cntl_lev_diff_thresh.pdf"), width = 8, height = 6)
hist(df_scatter$Diff, breaks=50,
     main='Difference Between Case and Control Leverage (Case - Control)',
     xlab='Difference')
abline(v=-diff_thresh, col='red', lty=2)
abline(v=diff_thresh, col='red', lty=2)
dev.off()

# Gene set with abs difference > diff_thresh and case > control leverage
geneset_case <- df_scatter[df_scatter$Diff > diff_thresh,]$GENE_ID
geneset_case <- geneset_case[!is.na(geneset_case)]
length(geneset_case) # cor: 31, var: 25
# Gene set with abs difference > diff_thresh and case < control leverage
geneset_cntl <- df_scatter[df_scatter$Diff < -diff_thresh,]$GENE_ID
geneset_cntl <- geneset_cntl[!is.na(geneset_cntl)]
length(geneset_cntl) # cor: 36, var: 28

# Gene universe
gene_univ <- df_scatter$GENE_ID
gene_univ <- gene_univ[!is.na(gene_univ)]
length(gene_univ) # 498

## GO Enrichment ----
GO_res_case <- enrichGO(
  gene          = geneset_case,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENSEMBL", 
  ont           = "ALL",
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  universe      = gene_univ,
  qvalueCutoff  = 0.2,
  minGSSize     = 3,
  maxGSSize     = 500,
  readable      = FALSE
)
GO_df_case <- data.frame(GO_res_case)
View(GO_df_case)
write.csv(GO_df_case, paste0(respath, 'GO_lev_case.csv'), row.names=T)

GO_res_cntl <- enrichGO(
  gene          = geneset_cntl,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENSEMBL", 
  ont           = "ALL",
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  universe      = gene_univ,
  qvalueCutoff  = 0.2,
  minGSSize     = 3,
  maxGSSize     = 500,
  readable      = FALSE
)
GO_df_cntl <- data.frame(GO_res_cntl)
View(GO_df_cntl)
write.csv(GO_df_cntl, paste0(respath, 'GO_lev_cntl.csv'), row.names=T)

## Revigo ----

for (i in 1:nrow(GO_df_case)) {
  cat(unlist(GO_df_case[i,c('ID', 'qvalue')]), '\n')
}

for (i in 1:nrow(GO_df_cntl)) {
  cat(unlist(GO_df_cntl[i,c('ID', 'qvalue')]), '\n')
}

## SynGO Enrichment ----

# Gene Universe
for (ensembl in gene_univ) {
  cat(ensembl, '\n')
}

for (ensembl in geneset_case) {
  cat(ensembl, '\n')
}

for (ensembl in geneset_cntl) {
  cat(ensembl, '\n')
}

# Scratch ----
# Get everything past third bar of histogram
hist_bars <- data.frame(layer_data(p1))
hist_bars[1:5,]

thresh <- hist_bars[4,]$xmin
thresh
df_scatter_02 <- df_scatter[(df_scatter$Control >= thresh) | (df_scatter$Case >= thresh),]
df_scatter_02$Protein <- rownames(df_scatter_02)
df_scatter_02$AbsDiff <- abs(df_scatter_02$Case - df_scatter_02$Control)
df_scatter_02
write.csv(df_scatter_02, 'cntl_case_lev_thirdbar.csv', row.names = T)
df_scatter_02 <- read.csv('cntl_case_lev_thirdbar.csv', row.names = 1)
df_scatter_02

ggplot(df_scatter_02, aes(x = Control, y = Case)) +
  geom_point(alpha = 0.3, color = "#404080", size=0.6) +
  theme_minimal() +
  labs(title = paste0("Control vs Case Leverage (> ", round(thresh, 3), ")"), x = "Control Leverage", y = "Case Leverage")
ggsave("chp3_cntl_case_scatter_thirdbar.pdf", width = 5, height = 5, units = "in", dpi = 300)

GO_res <- enrichGO(
  gene          = df_scatter[df_scatter$AbsDiff > 0.01, ]$Gene,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",  # Note the capital 'T'
  ont           = "ALL",
  pvalueCutoff  = 0.05,
  pAdjustMethod = "BH",
  universe      = df_scatter$Gene,
  qvalueCutoff  = 0.2,
  minGSSize     = 3,
  maxGSSize     = 500,
  readable      = FALSE
)

# SynGO

for (gene in df_scatter[df_scatter$AbsDiff > 0.01, ]$Gene) {
  if (!is.na(gene)) {
    cat(gene, '\n')
  }
}

for (gene in df_scatter$Gene) {
  if (!is.na(gene)) {
    cat(gene, '\n')
  }
}
