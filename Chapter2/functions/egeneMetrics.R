# Eigengene metrics

cohens_d <- function(eigengene, group_labels) {
  x0 <- eigengene[group_labels == 0]
  x1 <- eigengene[group_labels == 1]
  
  pooled_sd <- sqrt(((length(x0)-1)*var(x0) + (length(x1)-1)*var(x1)) / 
                      (length(x0) + length(x1) - 2))
  
  d <- (mean(x1) - mean(x0)) / pooled_sd
  return(d)
}

auroc <- function(eigengene, group_labels) {
  x0 <- eigengene[group_labels == 0]
  x1 <- eigengene[group_labels == 1]
  
  # Wilcoxon U statistic normalized to [0,1]
  u_stat <- wilcox.test(x1, x0)$statistic
  auc <- u_stat / (length(x0) * length(x1))
  
  # Reflect so it's always >= 0.5
  auc <- max(auc, 1 - auc)
  return(auc)
}

overlap_coef <- function(eigengene, group_labels) {
  x0 <- eigengene[group_labels == 0]
  x1 <- eigengene[group_labels == 1]
  
  # Estimate densities over a shared grid
  range_vals <- range(eigengene)
  grid <- seq(range_vals[1], range_vals[2], length.out = 512)
  
  d0 <- density(x0, from = range_vals[1], to = range_vals[2], n = 512)$y
  d1 <- density(x1, from = range_vals[1], to = range_vals[2], n = 512)$y
  
  # Normalize so each integrates to 1
  d0 <- d0 / sum(d0)
  d1 <- d1 / sum(d1)
  
  # Overlap = area under the minimum of the two curves
  oc <- sum(pmin(d0, d1))
  return(oc)
}

plot_eigengene_distributions <- function(eigengene, group_labels, pair_str, subnetwork_j) {
  
  plot_df <- data.frame(
    eigengene = eigengene,
    group = factor(group_labels, levels = c(0, 1), labels = c("Control", "Case"))
  )
  
  # Compute group means for vertical lines
  group_means <- plot_df %>%
    group_by(group) %>%
    summarise(mean_val = mean(eigengene), .groups = "drop")
  
  p <- ggplot(plot_df, aes(x = eigengene, fill = group, color = group)) +
    geom_density(alpha = 0.35, linewidth = 0.8) +
    geom_vline(data = group_means,
               aes(xintercept = mean_val, color = group),
               linetype = "dashed", linewidth = 0.8) +
    scale_fill_manual(values = c("Control" = "#4575b4", "Case" = "#d73027")) +
    scale_color_manual(values = c("Control" = "#4575b4", "Case" = "#d73027")) +
    labs(
      title = sprintf("Eigengene Distribution: %s | Subnetwork %d", pair_str, subnetwork_j),
      x = "Eigengene Score",
      y = "Density",
      fill = "Group",
      color = "Group"
    ) +
    theme_classic(base_size = 13) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 12),
      legend.position = "top"
    )
  
  return(p)
}