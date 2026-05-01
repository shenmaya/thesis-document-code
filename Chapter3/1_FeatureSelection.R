library(readxl)
library(tibble)
library(limma)
library(pbapply)
library(parallel)
library(sLED)
library(ggplot2)
library(patchwork) 

# Load Data ----
samples <- read_excel("data/BD2-Maya-sgACC-BLA-residuals-plus-DX-2026-03-12.xlsx", sheet = 1)
samples <- column_to_rownames(samples, var = names(samples)[1])
proteins <- read_excel("data/BD2-Maya-sgACC-BLA-residuals-plus-DX-2026-03-12.xlsx", sheet = 2)
proteins <- column_to_rownames(proteins, var = names(proteins)[1])
X_sgACC <- read_excel("data/BD2-Maya-sgACC-BLA-residuals-plus-DX-2026-03-12.xlsx", sheet = 3)
X_sgACC <- column_to_rownames(X_sgACC, var = names(X_sgACC)[1])
# colnames(X_sgACC) <- paste0(colnames(X_sgACC), '_sgACC')
X_BLA <- read_excel("data/BD2-Maya-sgACC-BLA-residuals-plus-DX-2026-03-12.xlsx", sheet = 4)
X_BLA <- column_to_rownames(X_BLA, var = names(X_BLA)[1])
# colnames(X_BLA) <- paste0(colnames(X_BLA), '_BLA')

# Remove P89 pair due to strange behavior in CCA analysis
samples <- samples[samples$PAIR != 'P89',]
X_sgACC <- X_sgACC[,samples$SAMPLE]
X_BLA <- X_BLA[,samples$SAMPLE]

# Remove means within groups ----
# Four groups: case vs control, sgACC vs BLA

# Create the design matrix (DX effect)
# This assumes samples$DX contains "Case" and "Control"
design <- model.matrix(~ samples$DX)

# --- Process sgACC Region ---
fit_sgACC <- lmFit(X_sgACC, design)
# The 'Beta' (Mean Difference)
betas_sgACC <- fit_sgACC$coefficients[, 2] 
# The residuals (Case effect removed)
X_sgACC <- residuals(fit_sgACC, X_sgACC)
saveRDS(list('lmFit'=fit_sgACC,
             'betas'=betas_sgACC), 'data/fit_sgACC.rds')

# --- Process BLA Region ---
fit_BLA <- lmFit(X_BLA, design)
# The 'Beta' (Mean Difference)
betas_BLA <- fit_BLA$coefficients[, 2]
# The residuals (Case effect removed)
X_BLA <- residuals(fit_BLA, X_BLA)
saveRDS(list('lmFit'=fit_BLA,
             'betas'=betas_BLA), 'data/fit_BLA.rds')

## Save data ----
saveRDS(X_sgACC, 'data/X_sgACC_DXremoved.rds')
saveRDS(X_BLA, 'data/X_BLA_DXremoved.rds')

X_cor <- cor(t(X_sgACC), t(X_BLA))
dim(X_cor)

pdf(file = "figs/region_crosscorr.pdf", width = 8, height = 6)
hist(diag(X_cor), breaks=50,
     main='Protein Cross-Region Correlations (sgACC vs BLA)',
     xlab='Cross-Region Correlation')
dev.off()

# Estimating Posterior Probabilities ----
X_cor <- cor(t(X_sgACC), t(X_BLA))
N <- nrow(samples)
se_null <- 1 / sqrt(N - 3) # Recommended least biased SE

cors <- diag(X_cor)
N <- nrow(samples)
p_null <- 0.5

# Calculate SE using the Bonett formula from the paper [cite: 20, 88]
se_null <- 1 / sqrt(N - 3)

# 1. Null Likelihood
f_rn_null <- dnorm(cors, mean = 0, sd = se_null)

# 2. Empirical Likelihood (use a wider bandwidth if results are noisy)
emp_density_obj <- density(cors, bw = "nrd0") 
f_rn_empirical <- approx(emp_density_obj$x, emp_density_obj$y, xout = cors)$y

# 3. Posterior Probability
post_prob_null <- (p_null * f_rn_null) / f_rn_empirical

# 4. CRITICAL FIX: Cap the probability at 1.0
# Values > 1 mean the Null model explains the data BETTER than the empirical data
post_prob_null <- pmin(post_prob_null, 1.0)

# 5. Handle NAs (from values outside the density range)
post_prob_null[is.na(post_prob_null)] <- 0

pdf(file = "figs/postprobs.pdf", width = 8, height = 6)
plot(cors, post_prob_null, pch=19, cex=0.2, col=rgb(0, 0, 0, 0.2),
     main='Cross-Region Correlation vs Posterior Probability',
     xlab='Cross-Region Correlation (sgACC vs BLA)',
     ylab='Posterior Probability')
dev.off()

# Feature Selection ----
## Round 1: Subsetting using posterior probability ----
# 1. Define your specific thresholds
thresholds <- c(0.01, 0.005, 0.001, 0.0005, 0.0001, 0.00005, 
                0.00001, 0.000005, 0.000001, 0.0000005, 0.0000001)

# 2. Calculate gene counts automatically
gene_counts <- sapply(thresholds, function(t) sum(post_prob_null < t, na.rm = TRUE))

# 3. Create labels in scientific notation (e.g., 1e-02, 5e-03)
threshold_labels <- format(thresholds, scientific = TRUE)

# 4. Create the Line Plot
pdf(file = "figs/protcounts_PPthresh.pdf", width = 8, height = 6)
# Adjust margins to ensure the scientific notation labels aren't cut off
par(mar = c(6, 4, 4, 2) + 0.1) 

plot(1:length(gene_counts), gene_counts, 
     type = "b",               # "b" for both points and lines
     pch = 19,                 # Solid circle points
     col = "darkblue", 
     lwd = 2,
     xaxt = "n",               # Suppress the default x-axis
     xlab = "",                # Moving the label down manually
     ylab = "Number of Proteins",
     main = "Number of Proteins < Posterior Probability Threshold",
     ylim = c(0, max(gene_counts) * 1.1)) 

# 5. Add the custom, equally spaced x-axis labels
# las = 2 rotates labels vertically if they overlap; las = 1 is horizontal
axis(1, at = 1:length(gene_counts), labels = threshold_labels, las = 2, cex.axis = 0.8)

# Add the x-axis title lower to accommodate rotated labels
title(xlab = "Posterior Probability Threshold (PP < x)", line = 4.5)

# 6. Add exact count labels above the points
text(1:length(gene_counts), gene_counts, 
     labels = gene_counts, 
     pos = 3, 
     cex = 0.7, 
     col = "black")

# 7. Add a grid
grid(nx = NA, ny = NULL, col = "lightgray", lty = "dotted")
dev.off()

## Select proteins with posterior probability < 0.05 ----
pp_thresh <- 0.05
cor_min <- min(cors[which(post_prob_null < pp_thresh)])

pdf(file = "figs/postprobs_thresh.pdf", width = 8, height = 6)
plot(cors, post_prob_null, pch=19, cex=0.2, col=rgb(0, 0, 0, 0.2),
     main='Cross-Region Correlation vs Posterior Probability',
     xlab='Cross-Region Correlation (sgACC vs BLA)',
     ylab='Posterior Probability')
abline(h=pp_thresh, col='blue', lty=2)
abline(v=cor_min, col='blue', lty=2)
dev.off()

proteins_pp <- names(post_prob_null[post_prob_null < pp_thresh])
length(proteins_pp) # 2268

## Round 2: Second metric ----
## Sum of absolute correlations ----
# Averaged across regions
avgSumAbsCors <- (rowSums(abs(cor(t(X_BLA[proteins_pp, ])))) - 1 + rowSums(abs(cor(t(X_sgACC[proteins_pp, ])))) - 1)/2 
# -1s are to remove corr with self (diag), not necessary

pdf(file = "figs/avgsumabscorr.pdf", width = 8, height = 6)
hist(avgSumAbsCors, breaks=50, xlab='Summed Absolute Correlation Averaged Over Regions', main='Histogram of Summed Absolute Correlation Averaged Over Regions')
abline(v=sort(avgSumAbsCors, decreasing=T)[500], col='blue', lty=2)
dev.off()

## Largest variance ----
# Averaged across regions
avgVars <- (apply(X_BLA[proteins_pp, ], 1, var) + apply(X_sgACC[proteins_pp, ], 1, var))/2

pdf(file = "figs/avgvar.pdf", width = 8, height = 6)
hist(avgVars, breaks=100, xlab='Variances Averaged Over Regions', main='Histogram of Variances Averaged Over Regions',)
abline(v=sort(avgVars, decreasing=T)[500], col='blue', lty=2)
dev.off()

# Compare two feature selection methods
pdf(file = "figs/featsel_comp.pdf", width = 6, height = 6.5)
plot(avgSumAbsCors, avgVars, pch=19, cex=0.2, col=rgb(0, 0, 0, 0.2),
     main=paste0('Summed Absolute Correlation vs Variance Comparison\n r=',
                 round(cor(avgSumAbsCors, avgVars), 3)),
     xlab='Average Summed Absolute Correlation',
     ylab='Average Variance')
dev.off()
cor(avgSumAbsCors, avgVars)

# Save selected features ----
proteins_top <- names(sort(avgSumAbsCors, decreasing=T)[1:500])
saveRDS(proteins_top, 'data/proteins_top500_cor.rds')

proteins_top <- names(sort(avgVars, decreasing=T)[1:500])
saveRDS(proteins_top, 'data/proteins_top500_var.rds')
