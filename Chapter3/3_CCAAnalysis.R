library(readxl)
library(tibble)
library(limma)
library(pbapply)
library(parallel)
library(PMA)
library(ggplot2)
library(patchwork)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(clusterProfiler)
        
method <- 'cor'

# Set file paths ----

ext <- paste0('_', method)
figpath <- paste0('figs/', method, '/')
if (!file.exists(figpath)) dir.create(figpath)

# if (!file.exists('slEDSparsTuning')) dir.create('slEDSparsTuning')
# tunepath <- paste0('slEDSparsTuning/', method, '/')
# if (!file.exists(tunepath)) dir.create(tunepath)

if (!file.exists('sCCAResults')) dir.create('CCAResults')
respath <- paste0('sCCAResults/', method, '/')
if (!file.exists(respath)) dir.create(respath)

# Load data ----

if (method == 'cor') {
  proteins_top <- readRDS('data/proteins_top500_cor.rds')
} else if (method == 'var') {
  proteins_top <- readRDS('data/proteins_top500_var.rds')
} else {
  stop('invalid `method`')
}

X_full <- readRDS('data/X_reg_DXremoved.rds')
samples <- read.csv('data/samples_reg.csv', row.names=1)
samples$DX_str <- samples$DX
samples$DX <- ifelse(samples$DX == 'Control', 0, 1)
proteins <- read_excel("data/BD2-Maya-sgACC-BLA-residuals-plus-DX-2026-03-12.xlsx", sheet = 2)
proteins <- column_to_rownames(proteins, var = names(proteins)[1])

# Prepare data for CCA ----

# Make sure samples are in the same order
sample_ids <- unique(samples[samples$DX == 0,]$SAMPLE)
BLA_ids <- paste0(sample_ids, '_BLA')
sgACC_ids <- paste0(sample_ids, '_sgACC')

X1 <- t(X_full[proteins_top,BLA_ids])
X2 <- t(X_full[proteins_top,sgACC_ids])
X <- list(X1, X2)

# Sparsity parameter tuning ----

p <- length(proteins_top)
max_val <- sqrt(p) 
max_val # 22.36068
# Try a range from ~5% to ~50% of the max theoretical penalty
penalties <- c(1.1, 1.3, 1.5, 2, 3, 4, 6, 8, 10, 12, 15, 20)

# MultiCCA.permute ----
set.seed(42)
t0 <- Sys.time()
tuneRes <- MultiCCA.permute(xlist=X, 
                 penalties=penalties, 
                 type='standard',
                 nperms=100,
                 niter=3,
                 standardize=T)
t1 <- Sys.time()
print(t1-t0)

plot(tuneRes$zstat, ylab='z-statistic')
lines(tuneRes$zstat)

## Stability ----
# Get baselines

ws_list <- list()
actual_nz <- c()
for (i in 1:length(penalties)) {
  
  p <- penalties[i]
  res <- MultiCCA(X, penalty=c(p, p), ncomponents=1, trace=F)
  ws_list[[i]] <- c(res$ws[[1]], res$ws[[2]])
  actual_nz <- c(actual_nz, sum(res$ws[[1]] != 0) + sum(res$ws[[2]] != 0))
}
print(data.frame(penalty=penalties, z=tuneRes$zstat, nz=actual_nz))

# 1. Setup params
n_boots <- 100
subsample_pct <- 0.8
pair_ids <- unique(samples$PAIR)
n_pairs_to_keep <- floor(subsample_pct * length(pair_ids))
stability_results <- list()

set.seed(42)
t0 <- Sys.time()
for (i in 1:length(penalties)) {
  
  p <- penalties[i]
  weight_matrix <- matrix(0, nrow = length(proteins_top)*2, ncol = n_boots)
  
  for (b in 1:n_boots) {
    # Subsample Pairs
    sub_pairs <- sample(pair_ids, n_pairs_to_keep)
    
    # Identify the corresponding Sample IDs
    # (Using your previous logic to get Sample IDs from Pair IDs)
    sub_samples <- samples[samples$PAIR %in% sub_pairs, ]
    
    # Split into Mixed or DX-specific groups as needed
    # For a general stability check, run it on the Case group (DX=1)
    case_ids <- sub_samples[sub_samples$DX == 1, ]$SAMPLE
    
    # Run CCA (Keep the seed consistent for the solver initialization)
    set.seed(b) 
    res <- MultiCCA(xlist = list(t(X_full[proteins_top, paste0(case_ids, "_BLA")]),
                                 t(X_full[proteins_top, paste0(case_ids, "_sgACC")])),
                    penalty = c(p, p), ncomponents = 1, trace = FALSE)
    
    w <- c(res$ws[[1]][, 1], res$ws[[2]][, 1])
    if (b == 1) {
      ref_w <- w
    } else {
      if (cor(ref_w, w) < 0) {
        w <- -w
      }
    }
    # Store the weights for Region 1
    weight_matrix[, b] <- w
  }
  
  # Calculate Stability Metric: Average pairwise correlation of weights
  # Or: Selection Probability (how often is protein X non-zero?)
  selection_prob <- rowMeans(weight_matrix != 0)
  cor_weight_matrix <- cor(weight_matrix)
  avg_weight_cor <- mean(cor_weight_matrix[upper.tri(cor_weight_matrix)])
  
  stability_results[[i]] <- list(
    pen = p,
    avg_cor = avg_weight_cor,
    selection_probs = selection_prob,
    weight_mx = weight_matrix
  )
  print(Sys.time() - t0)
}
t1 <- Sys.time()
print(t1-t0)

avg_cors <- c()
prop_thresh <- c(0.5, 0.6, 0.7, 0.8, 0.9)
prop_sel <- list()
for (i in 1:length(penalties)) {
  print(i)
  # print(stability_results[[i]]$avg_cor)
  avg_cors <- c(avg_cors, stability_results[[i]]$avg_cor)
  # print(sum(stability_results[[i]]$selection_probs > prop_thresh1)/actual_nz[i])
  for (j in 1:length(prop_thresh)) {
    if (i == 1) {
      prop_sel[[j]] <- c(sum(stability_results[[i]]$selection_probs > prop_thresh[j])/actual_nz[i])
      
    } else {
      prop_sel[[j]] <- c(prop_sel[[j]], sum(stability_results[[i]]$selection_probs > prop_thresh[j])/actual_nz[i])
      
    }
  }
}
unlist(lapply(prop_sel, length))

indx = 8
# 1. Set up the 1x3 grid
pdf(file = paste0(figpath, "CCA_tuning", ext,".pdf"), width = 8, height = 3)

par(mfrow = c(1, 3))

# 1. RMSE / Euclidean Stability
plot(1:length(penalties), tuneRes$zstat, type="b", pch=19, 
     main="z-Statistics", 
     xlab="Sparsity Parameter Index", ylab="z-Statistic")
grid() 
abline(v=(1:length(penalties))[indx], col='red', lty=3)

# 1. RMSE / Euclidean Stability
plot(1:length(penalties), avg_cors, type="b", pch=19, 
     main="Average Correlation of Weights\nStability via Subsampling", 
     xlab="Sparsity Parameter Index", ylab="Correlation")
grid() 
abline(v=(1:length(penalties))[indx], col='red', lty=3)

# 3. Proportion Stable Proteins Plot
# Calculate the overall range first so no lines are cut off
y_min <- min(unlist(prop_sel))
y_max <- max(unlist(prop_sel))
colors <- hcl.colors(length(prop_thresh), "Viridis") # Better than all gray!

for (i in 1:length(prop_thresh)) {
  if (i == 1) {
    # Establish the coordinate system with the full Y range
    plot(1:length(penalties), prop_sel[[i]], type="b", pch=19, col=colors[i],
         ylim=c(y_min, y_max),
         main="Proportion Stable Proteins", 
         xlab="Sparsity Parameter Index", ylab="Proportion")
  } else {
    # Only add the lines/points
    lines(1:length(penalties), prop_sel[[i]], type="b", pch=19, col=colors[i])
  }
}

# Add a legend so the committee knows what the lines mean
legend("topleft", legend=paste0("Thresh: ", prop_thresh), 
       col=colors, lty=1, pch=19, cex=0.7)

grid() 
abline(v=indx, col='red', lty=3)

dev.off()

# 6. Reset the layout to 1x1 (important for future plots)
par(mfrow = c(1, 1))


penalties[indx] 
# Cases: Index = 6, spars param = 4
# Controls: Index = 6, spars param = 4

best_params <- c(penalties[indx], penalties[indx])

## Control ----
sample_ids <- unique(samples[samples$DX == 0,]$SAMPLE)
BLA_ids <- paste0(sample_ids, '_BLA')
sgACC_ids <- paste0(sample_ids, '_sgACC')

X1 <- t(X_full[proteins_top,BLA_ids])
X2 <- t(X_full[proteins_top,sgACC_ids])
X <- list(X1, X2)

set.seed(42)
t0 <- Sys.time()
smCCA_res_0 <- MultiCCA(xlist = X, 
                      penalty = best_params, 
                      type = 'standard',
                      ncomponents = length(unique(samples$PAIR)), # Number of canonical variates
                      standardize = T) 
t1 <- Sys.time()
print(t1-t0)

## Case ----
sample_ids <- unique(samples[samples$DX == 1,]$SAMPLE)
BLA_ids <- paste0(sample_ids, '_BLA')
sgACC_ids <- paste0(sample_ids, '_sgACC')

X1 <- t(X_full[proteins_top,BLA_ids])
X2 <- t(X_full[proteins_top,sgACC_ids])
X <- list(X1, X2)

set.seed(42)
t0 <- Sys.time()
smCCA_res_1 <- MultiCCA(xlist = X, 
                        penalty = best_params, 
                        type = 'standard',
                        ncomponents = length(unique(samples$PAIR)), # Number of canonical variates
                        standardize = T) 
t1 <- Sys.time()
print(t1-t0)

# Canonical correlations ----
idx_0 <- which.max(abs(smCCA_res_0$cors))
cor_0 <- abs(smCCA_res_0$cors)[idx_0]
cor_0

idx_1 <- which.max(abs(smCCA_res_1$cors))
cor_1 <- abs(smCCA_res_1$cors)[idx_1]
cor_1

# Collect canonical weights ----

ws_0 <- c(smCCA_res_0$ws[[1]][,idx_0], smCCA_res_0$ws[[2]][,idx_0])
ws_1 <- c(smCCA_res_1$ws[[1]][,idx_1], smCCA_res_1$ws[[2]][,idx_1])

## All Proteins ----
# 1. Prepare data for the Histogram (Long Format)
df_hist <- data.frame(
  value = abs(c(ws_0, ws_1)),
  group = rep(c("Control", "Case"), c(length(ws_0), length(ws_1)))
)

# 2. Prepare data for the Scatter Plot (Wide Format)
# Assumes vectors are the same length
df_scatter <- data.frame(Control = abs(ws_0), Case = abs(ws_1))

# 3. Create the Overlaid Histogram
p1 <- ggplot(df_hist, aes(x = value, fill = group)) +
  geom_histogram(alpha = 0.5, position = "identity", bins = 30, color = "white") +
  scale_fill_manual(values = c("Control" = "#69b3a2", "Case" = "#404080")) +
  theme_minimal() +
  labs(title = "Abs Canonical Weight Distribution Comparison", x = "Abs Canonical Weight", y = "Frequency")

# 4. Create the Scatter Plot
p2 <- ggplot(df_scatter, aes(x = Control, y = Case)) +
  geom_point(alpha = 0.3, color = "black", size=0.6) +
  theme_minimal() +
  labs(title = paste0("Control vs Case Abs Canonical Weights\ncor=", round(cor(ws_1, ws_0), 3)), 
       x = "Control Abs Canonical Weight", y = "Case Abs Canonical Weight")

# 5. Combine side-by-side
p1 + p2
ggsave(paste0(figpath, "cntl_case_ws_comparison.pdf"), width = 10, height = 5, units = "in", dpi = 300)

cor(ws_1, ws_0)

ws_df <- data.frame('Protein'=rep(proteins_top, 2),
                    'Region'=c(rep('BLA', length(proteins_top)), rep('sgACC', length(proteins_top))),
                    'Control'=ws_0,
                    'Case'=ws_1,
                    'DiffAbs'=abs(ws_1)-abs(ws_0))
head(ws_df)

df_scatter$Diff <- df_scatter$Case - df_scatter$Control
pdf(file = paste0(figpath, "case_cntl_ws_diff.pdf"), width = 8, height = 6)
hist(df_scatter$Diff, breaks=50,
     main='Difference Between Case and Control Abs Canonical Correlation (Case - Control)',
     xlab='Difference')
dev.off()

df_scatter$Protein <- rep(proteins_top, 2)
df_scatter$Region <- c(rep('BLA', length(proteins_top)), rep('sgACC', length(proteins_top)))
df_scatter$Prot_Reg <- paste0(df_scatter$Protein, '_', df_scatter$Prot_Reg)
df_scatter <- merge(df_scatter, proteins, by.x = "Protein", by.y = "FEATURE")

if (method == 'cor') {
  diff_thresh <- 0.05
} else if (method == 'var') {
  diff_thresh <- 0.05
}

pdf(file = paste0(figpath, "case_cntl_ws_diff_thresh.pdf"), width = 8, height = 6)
hist(df_scatter$Diff, breaks=50,
     main='Difference Between Case and Control Abs Canonical Correlation (Case - Control)',
     xlab='Difference')
abline(v=-diff_thresh, col='red', lty=2)
abline(v=diff_thresh, col='red', lty=2)
dev.off()

# Gene set with abs difference > diff_thresh and case > control leverage
geneset_case <- df_scatter[df_scatter$Diff > diff_thresh,]$GENE_ID
geneset_case <- geneset_case[!is.na(geneset_case)]
length(geneset_case) # cor: 107, var: 103
length(unique(geneset_case)) # cor: 94, var: 84
# Gene set with abs difference > diff_thresh and case < control leverage
geneset_cntl <- df_scatter[df_scatter$Diff < -diff_thresh,]$GENE_ID
geneset_cntl <- geneset_cntl[!is.na(geneset_cntl)]
length(geneset_cntl) # cor: 97, var: 87
length(unique(geneset_cntl)) # cor: 92, var: 62

# Gene universe
gene_univ <- df_scatter$GENE_ID
gene_univ <- gene_univ[!is.na(gene_univ)]
gene_univ <- unique(gene_univ)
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
write.csv(GO_df_case, paste0(respath, 'GO_ws_case.csv'), row.names=T)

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
write.csv(GO_df_cntl, paste0(respath, 'GO_ws_cntl.csv'), row.names=T)
