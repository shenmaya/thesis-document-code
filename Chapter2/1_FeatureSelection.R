library(matrixStats)

# Load data ----
omics.sets <- c("protein","phospho","lipid.neg","metabolic.neg","metabolic.pos")
load('data/Multi-Omics-Data-2024-09-19.RData')
# Not including positive lipids in analysis
DATA <- DATA[omics.sets]

datapath <- 'data/'

# Remove DX/disease effects ----
DATA_DX_list <- list()
for (omic in omics.sets) {
  print(omic)
  
  samples <- colnames(DATA[[omic]]$RES)
  feats <- rownames(DATA[[omic]]$RES)
  
  samples_DX <- meta.samples[samples, 'DX'] # need to modify cases = 1
  DX_mx <- t(replicate(length(feats), samples_DX))
  
  DX_effects <- DATA[[omic]]$DA[feats, ]$estimate
  DX_effects_mx <- replicate(length(samples), DX_effects) * DX_mx
  rownames(DX_effects_mx) <- feats
  colnames(DX_effects_mx) <- samples
  
  dat_DX_effects_mx <- DATA[[omic]]$RES - DX_effects_mx
  DATA_DX_list[[omic]] <- dat_DX_effects_mx
}
saveRDS(DATA_DX_list, paste0(datapath, 'DATA_DXremoved_list.rds'))

# Select features by variance ----
numFeats <- 500
featVar_list <- list()
for (omic in omics.sets) {
  print(omic)
  dat <- DATA[[omic]]$RES
  
  Var_dat <- rowSds(dat)
  hist(Var_dat, breaks=50, main=omic, xlab='Feature Variance')
  Sys.sleep(2)
  featVar_list[[omic]] <- names(Var_dat[order(Var_dat, decreasing=T)][1:min(numFeats, length(Var_dat))])
}
unlist(lapply(featVar_list, length))
saveRDS(featVar_list, paste0(datapath, '/featVar', numFeats, '_list.rds'))

# Subset data with DX effect removed to selected features ----
DATA_DX_featVar_list <- list()
for (omic in omics.sets) {
  DATA_DX_featVar_list[[omic]] <- DATA_DX_list[[omic]][featVar_list[[omic]], ]
}
saveRDS(DATA_DX_featVar_list, paste0(datapath, 'DATA_DXremoved_featVar', numFeats, '_list.rds'))


# Select more features ----
# Proportion of features to drop (lowest by variance)
propDropVar <- 0.1
# Imbalance ratio
imbRatio <- 2

minNumDropVar <- ceiling(min(unlist(lapply(DATA, function(x){nrow(x$RES)}))) * propDropVar)
minFeatSetSize <- min(unlist(lapply(DATA, function(x){nrow(x$RES)}))) - minNumDropVar
maxFeatSetSize <- minFeatSetSize * imbRatio
cat(paste0('For each omic... \n',
           'Drop at least ', minNumDropVar, ' features \n',
           'Minimum number of features: ', minFeatSetSize, '\n',
           'Maximum number of features: ', maxFeatSetSize, '\n'))

featImb_list <- list()
for (omic in omics.sets) {
  print(omic)
  dat <- DATA[[omic]]$RES
  omic_numFeats <- nrow(dat)
  omic_propDrop <- ceiling(omic_numFeats * propDropVar)
  omic_keepNumFeats <- omic_numFeats - omic_propDrop
  if (omic_keepNumFeats < minFeatSetSize) {
    stop('Problem... omic_keepNumFeats should be >= minFeatSetSize')
  } else if (omic_keepNumFeats > maxFeatSetSize) {
    omic_keepNumFeats <- maxFeatSetSize
  }
  Var_dat <- rowSds(dat)

  featImb_list[[omic]] <- names(Var_dat[order(Var_dat, decreasing=T)][1:omic_keepNumFeats])
}
unlist(lapply(featImb_list, length))
saveRDS(featImb_list, paste0(datapath, '/featImb', imbRatio, '_propDrop', propDropVar, '_list.rds'))

# Subset data with DX effect removed to selected features ----
DATA_DX_featImb_list <- list()
for (omic in names(DATA)) {
  DATA_DX_featImb_list[[omic]] <- DATA_DX_list[[omic]][featImb_list[[omic]], ]
}
saveRDS(DATA_DX_featImb_list, paste0(datapath, 'DATA_DXremoved_featImb', imbRatio, '_propDrop', propDropVar, '_list.rds'))

# Visualize different ways of picking features ----
vizpath <- 'data/viz/'
dir.create(vizpath)

feat_df <- data.frame('omic' = character(),
                      'feature' = character(),
                      'CV' = double(),
                      'Var'=double(),
                      'top500Var'=double())
for (omic in names(DATA)) {
  cat(omic)
  cat('\n')
  dat <- DATA[[omic]]$RES
  cat(dim(dat))
  Var_dat <- rowSds(dat)^2
  Var_top500 <- sort(Var_dat, decreasing=T)[500]
  
  intercepts <- read.csv(paste0('data/Intercept-adjustments-2024-10-09/', omic, '-Table 1.csv'))
  rownames(intercepts) <- intercepts$feature
  intercepts <- intercepts[rownames(dat),]
  intercepts_mx <- matrix(rep(intercepts$intercept, each = ncol(dat)), ncol = ncol(dat), byrow = TRUE)
  dat <- dat + intercepts_mx
  cat('\n')
  cat(paste0('dat min: ', round(min(dat), 3), ', dat max: ', round(max(dat), 3)))
  cat('\n')
  CV_dat <- rowSds(dat)/rowMeans(dat)
  cat(paste0('min: ', round(min(CV_dat), 3), ', max: ', round(max(CV_dat), 3), ', mean: ', round(mean(CV_dat), 3), ', sd: ', round(sd(CV_dat), 3)))
  cat('\n')
  hist(CV_dat, breaks=50, main=omic, xlab=omic)
  Sys.sleep(0.5)
  feat_df_omic <- data.frame('omic' = rep(omic, length(CV_dat)),
                             'feature' = rownames(dat),
                             'CV' = CV_dat,
                             'Var' = Var_dat, 
                             'pval' = DATA[[omic]]$DA[rownames(dat), ]$p.value)
  feat_df <- rbind(feat_df, feat_df_omic)
  cat('========= \n')
}
feat_df$omic <- factor(feat_df$omic, levels=c("protein","phospho","lipid.neg","lipid.pos","metabolic.neg","metabolic.pos"))
saveRDS(feat_df, paste0(vizpath, 'feat_df.rds'))

ggplot(feat_df, aes(x=CV)) +
  geom_histogram(bins = 50, fill = "olivedrab2", color = "black") +
  facet_wrap(~omic) +
  labs(title='Coefficient of Variation Across Omics: Same Scales')
ggsave(paste0(vizpath, 'CV.jpg'),
       width=7,
       height=5,
       units='in')

ggplot(feat_df, aes(x=CV)) +
  geom_histogram(bins = 50, fill = "olivedrab2", color = "black") +
  facet_wrap(~omic, scales = 'free') +
  labs(title='Coefficient of Variation Across Omics: Scale-Free')
ggsave(paste0(vizpath, 'CV_scalefree.jpg'),
       width=7,
       height=5,
       units='in')

ggplot(feat_df, aes(x=pval)) +
  geom_histogram(bins = 50, fill = "skyblue", color = "black") +
  facet_wrap(~omic) +
  labs(title='P-Values Across Omics: Same Scales')
ggsave(paste0(vizpath, 'pval.jpg'),
       width=7,
       height=5,
       units='in')

ggplot(feat_df, aes(x=pval)) +
  geom_histogram(bins = 50, fill = "skyblue", color = "black") +
  facet_wrap(~omic, scales = 'free') +
  labs(title='P-Values Across Omics: Scale-Free')
ggsave(paste0(vizpath, 'pval_scalefree.jpg'),
       width=7,
       height=5,
       units='in')

ggplot(feat_df, aes(x=Var)) +
  geom_histogram(bins = 50, fill = "salmon", color = "black") +
  facet_wrap(~omic) +
  labs(title='Variance Across Omics: Same Scales')
ggsave(paste0(vizpath, 'Var.jpg'),
       width=7,
       height=5,
       units='in')

ggplot(feat_df, aes(x=Var)) +
  geom_histogram(bins = 50, fill = "salmon", color = "black") +
  facet_wrap(~omic, scales = 'free') +
  labs(title='Variance Across Omics: Scale-Free')
ggsave(paste0(vizpath, 'Var_scalefree.jpg'),
       width=7,
       height=5,
       units='in')

ggplot(feat_df, aes(x=Var)) +
  geom_histogram(bins = 50, fill = "salmon", color = "black") +
  geom_vline(aes(xintercept = top500Var), color="blue", linetype = "dashed")+
  facet_wrap(~omic, scales = 'free') +
  labs(title='Variance Across Omics: Scale-Free')
ggsave(paste0(vizpath, 'Var_scalefree_top500.jpg'),
       width=7,
       height=5,
       units='in')


# Create bootstrap samples matrices ----
# Classic bootstrap
NumBootstrapMxs <- 3
BootstrapNum <- 1000

for (i in 1:NumBootstrapMxs) {
  seed <- 42+(i-1)
  set.seed(seed)
  bootstraps_mx <- c()
  for (b in 1:BootstrapNum) {
    bootstrap <- sample(1:length(samples), length(samples), replace=T)
    bootstraps_mx <- cbind(bootstraps_mx, bootstrap)
  }
  colnames(bootstraps_mx) <- NULL
  saveRDS(bootstraps_mx, paste0('final/bootstrap_samples/bootstraps', BootstrapNum, '_seed', seed, '.rds'))
}

# Paired bootstrap
for (i in 1:NumBootstrapMxs) {
  seed <- 42+(i-1)
  set.seed(seed)
  paired_bootstraps_mx <- c()
  for (b in 1:BootstrapNum) {
    paired_bootstrap <- sample(unique(meta.samples$PAIR), length(unique(meta.samples$PAIR)), replace=T)
    paired_bootstrap_IDs <- c()
    for (smp_pair in paired_bootstrap) {
      paired_bootstrap_IDs <- c(paired_bootstrap_IDs, meta.samples[meta.samples$PAIR == smp_pair,]$HU.ID)
    }
    paired_bootstraps_mx <- cbind(paired_bootstraps_mx, paired_bootstrap_IDs)
  }
  colnames(paired_bootstraps_mx) <- NULL
  saveRDS(paired_bootstraps_mx, paste0('final/bootstrap_samples/paired_bootstraps', BootstrapNum, '_seed', seed, '.rds'))
}

# Check that first bootstrap samples are the same
bootstraps_mx1 <- readRDS(paste0('final/bootstrap_samples/bootstraps', BootstrapNum, '.rds'))
bootstraps_mx2 <- readRDS(paste0('final/bootstrap_samples/bootstraps', BootstrapNum, '_seed42.rds'))
all(bootstraps_mx1 == bootstraps_mx2)

paired_bootstraps_mx1 <- readRDS(paste0('final/bootstrap_samples/paired_bootstraps', BootstrapNum, '.rds'))
paired_bootstraps_mx2 <- readRDS(paste0('final/bootstrap_samples/paired_bootstraps', BootstrapNum, '_seed42.rds'))
all(paired_bootstraps_mx1 == paired_bootstraps_mx2)

# Check that they're all different
paired_bootstraps_mx1 <- readRDS(paste0('final/bootstrap_samples/paired_bootstraps', BootstrapNum, '_seed42.rds'))
paired_bootstraps_mx2 <- readRDS(paste0('final/bootstrap_samples/paired_bootstraps', BootstrapNum, '_seed43.rds'))
paired_bootstraps_mx3 <- readRDS(paste0('final/bootstrap_samples/paired_bootstraps', BootstrapNum, '_seed44.rds'))
for (b in 1:BootstrapNum) {
  print(c(all(paired_bootstraps_mx1[,1] == paired_bootstraps_mx2[,1]), 
    all(paired_bootstraps_mx1[,1] == paired_bootstraps_mx3[,1]),
    all(paired_bootstraps_mx2[,1] == paired_bootstraps_mx3[,1])))
}

