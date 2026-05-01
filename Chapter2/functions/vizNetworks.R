# Functions to plot resulting networks

library(igraph)
library(RColorBrewer)

plot_correlation_network_casecontrol_diff <- function(pair_data_sub, sub_feats,
                                                      group_labels, pair_str, subnetwork_j,
                                                      res.folder,
                                                      cor_threshold_within = 0.3,
                                                      cor_threshold_across = 0.2,
                                                      cor_quant_within = 0.9,
                                                      cor_quant_across = 0.9,
                                                      drop_isolated = TRUE,
                                                      label_names = NULL,
                                                      long_title = TRUE,
                                                      return_graph = FALSE,
                                                      ext = '') {
  
  sub_mat     <- pair_data_sub[, sub_feats, drop = FALSE]
  case_mat    <- sub_mat[group_labels == 1, ]
  control_mat <- sub_mat[group_labels == 0, ]
  
  # --- Correlation matrices ---
  cor_case    <- cor(case_mat,    use = "pairwise.complete.obs")
  cor_control <- cor(control_mat, use = "pairwise.complete.obs")
  
  # --- Difference matrix (case minus control) ---
  cor_diff <- cor_case - cor_control
  
  # --- Identify omic membership per feature ---
  node_omics <- sapply(sub_feats, function(feat) {
    matched <- names(feats.list)[sapply(names(feats.list), function(o) feat %in% feats.list[[o]])]
    if (length(matched) > 0) matched[1] else "unknown"
  })
  names(node_omics) <- sub_feats
  
  pair_feats <- unique(node_omics)
  
  # --- Resolve thresholds (same logic as casecontrol, but applied to diff matrix) ---
  if (length(pair_feats) == 1) {
    cat("Note: only one omic in subnetwork, using within-omic threshold only\n")
    
    if (is.na(cor_threshold_within)) {
      diff_omic <- cor_diff[names(node_omics), names(node_omics)]
      within_diff <- diff_omic[upper.tri(diff_omic)]
      cor_threshold_within <- quantile(abs(within_diff), cor_quant_within)
    }
    cor_threshold_across <- cor_threshold_within
    
  } else {
    if (is.na(cor_threshold_within)) {
      feats_omic1 <- names(node_omics)[node_omics == pair_feats[1]]
      feats_omic2 <- names(node_omics)[node_omics == pair_feats[2]]
      
      within_diff <- c(
        cor_diff[feats_omic1, feats_omic1][upper.tri(cor_diff[feats_omic1, feats_omic1])],
        cor_diff[feats_omic2, feats_omic2][upper.tri(cor_diff[feats_omic2, feats_omic2])]
      )
      cor_threshold_within <- quantile(abs(within_diff), cor_quant_within)
    }
    
    if (is.na(cor_threshold_across)) {
      feats_omic1 <- names(node_omics)[node_omics == pair_feats[1]]
      feats_omic2 <- names(node_omics)[node_omics == pair_feats[2]]
      
      across_diff <- as.vector(cor_diff[feats_omic1, feats_omic2])
      cor_threshold_across <- quantile(abs(across_diff), cor_quant_across)
    }
  }
  
  # --- Threshold adjacency matrix on abs(diff) ---
  n   <- length(sub_feats)
  adj <- matrix(0, n, n, dimnames = list(sub_feats, sub_feats))
  for (r in 1:n) {
    for (c in 1:n) {
      if (r == c) next
      thresh <- if (node_omics[r] == node_omics[c]) cor_threshold_within else cor_threshold_across
      if (abs(cor_diff[r, c]) >= thresh) adj[r, c] <- 1
    }
  }
  
  # --- Build graph ---
  g <- graph_from_adjacency_matrix(adj, mode = "undirected", weighted = NULL)
  
  # --- Drop isolated nodes ---
  if (drop_isolated) g <- delete_vertices(g, which(degree(g) == 0))
  
  # --- Edge attributes ---
  el <- as_edgelist(g)
  if (nrow(el) > 0) {
    edge_diffs  <- apply(el, 1, function(e) cor_diff[e[1], e[2]])
    edge_thresh <- sapply(1:nrow(el), function(k) {
      if (node_omics[el[k,1]] == node_omics[el[k,2]]) cor_threshold_within else cor_threshold_across
    })
    # # Alpha scaled by how far the diff exceeds the threshold (max possible diff is 2)
    # alpha_vals  <- 0.1 + 0.9 * ((abs(edge_diffs) - edge_thresh) / (2 - edge_thresh))
    # Alpha scaled by obs max
    obs_max <- max(abs(edge_diffs))
    alpha_vals <- 0.1 + 0.9 * ((abs(edge_diffs) - edge_thresh) / (obs_max - edge_thresh))
    
    E(g)$weight <- edge_diffs
    # Positive diff = case stronger (red); negative diff = control stronger (blue)
    E(g)$color  <- mapply(function(d, alpha) {
      adjustcolor(ifelse(d > 0, "#d73027", "#4575b4"), alpha.f = alpha)
    }, edge_diffs, alpha_vals)
  }
  
  # --- Node omic colors ---
  remaining_feats <- V(g)$name
  remaining_omics <- node_omics[remaining_feats]
  
  omic_levels    <- unique(remaining_omics)
  omic_colors    <- setNames(brewer.pal(max(3, length(omic_levels)), "Set2")[1:length(omic_levels)],
                             omic_levels)
  V(g)$color <- omic_colors[remaining_omics[V(g)$name]]
  V(g)$size  <- 4
  
  if (long_title) {
    title_str <- paste0(pair_str, " | Subnetwork ", subnetwork_j,
                        " | Case \u2212 Control\n",
                        "n=", length(sub_feats), " feats total, ", vcount(g), " shown after thresholding\n",
                        " \u0394r_within>=", round(cor_threshold_within, 4),
                        ", \u0394r_across>=", round(cor_threshold_across, 4))
  } else {
    title_str <- paste0(pair_str, " | Subnetwork ", subnetwork_j,
                        " | Case \u2212 Control\n")
    print(paste0("n=", length(sub_feats), " feats total, ", vcount(g), " shown after thresholding\n"))
    print(paste0(" \u0394r_within>=", round(cor_threshold_within, 4),
          ", \u0394r_across>=", round(cor_threshold_across, 4)))
  }
  
  # --- Plot ---
  obs_max <- max(abs(edge_diffs))
  
  png(filename = paste0(res.folder, 'network_diff_', pair_str, '_subnet', subnetwork_j, ext, '.png'),
      width = 2400, height = 2400, res = 360)
  
  par(mar = c(2, 2, 3, 2), cex.main = 0.9)
  
  plot(g,
       layout             = layout_with_fr(g, weights = NA),
       vertex.size        = V(g)$size,
       vertex.color       = V(g)$color,
       vertex.label       = if (is.null(label_names) || all(is.na(label_names))) NA else label_names[V(g)$name],
       vertex.label.cex   = 0.5,
       vertex.label.color = "black",
       vertex.frame.color = "white",
       vertex.label.family = "sans",  # Options: "sans", "serif", "mono"
       vertex.label.font = 1,           # 1=plain, 2=bold, 3=italic, 4=bold-italic
       vertex.label.cex = 1,
       edge.color         = E(g)$color,
       edge.width         = 2,
       main               = title_str)
  
  legend("bottomleft",
         legend = names(omic_colors), fill = omic_colors,
         border = "white", bty = "n", cex = 0.8, title = "Omic")
  legend("bottomright",
         legend = c("Stronger in case", "Stronger in control"),
         col    = c("#d73027", "#4575b4"),
         lwd = 2, bty = "n", cex = 0.8, title = "\u0394 Correlation")
  
  thresh_min  <- min(cor_threshold_within, cor_threshold_across)
  step        <- 0.1
  break_start <- ceiling(thresh_min / step) * step
  break_end   <- floor(obs_max / step) * step
  
  if (break_end >= break_start) {
    diff_breaks  <- seq(break_start, break_end, by = step)
    alpha_breaks <- 0.1 + 0.9 * ((diff_breaks - thresh_min) / (obs_max - thresh_min))
    
    legend("topleft",
           legend = round(diff_breaks, 2),
           col    = sapply(alpha_breaks, function(a) adjustcolor("grey40", alpha.f = a)),
           lwd    = 2, bty = "n", cex = 0.8, title = "|Δr|")
  }
  
  dev.off()
  
  if (return_graph) {
    return(g)
  } else {
    return(NULL)
  }
}

plot_correlation_network <- function(pair_data_sub, sub_feats, pair_str, subnetwork_j,
                                     cor_threshold_within = 0.3,
                                     cor_threshold_across = 0.2,
                                     drop_isolated = TRUE,
                                     label_names = NULL,
                                     res.folder) {
  
  # --- Build correlation matrix ---
  sub_mat <- pair_data_sub[, sub_feats, drop = FALSE]
  cor_mat <- cor(sub_mat, use = "pairwise.complete.obs")
  
  # --- Identify omic membership per feature ---
  node_omics <- sapply(sub_feats, function(feat) {
    matched <- names(feats.list)[sapply(names(feats.list), function(o) feat %in% feats.list[[o]])]
    if (length(matched) > 0) matched[1] else "unknown"
  })
  
  # --- Threshold adjacency matrix with dual thresholds ---
  n <- length(sub_feats)
  adj_mat <- matrix(0, n, n, dimnames = list(sub_feats, sub_feats))
  for (r in 1:n) {
    for (c in 1:n) {
      if (r == c) next
      thresh <- if (node_omics[r] == node_omics[c]) cor_threshold_within else cor_threshold_across
      if (abs(cor_mat[r, c]) >= thresh) adj_mat[r, c] <- 1
    }
  }
  
  # --- Build graph ---
  g <- graph_from_adjacency_matrix(adj_mat, mode = "undirected", weighted = NULL)
  
  # --- Drop isolated nodes ---
  if (drop_isolated) g <- delete_vertices(g, which(degree(g) == 0))
  
  # --- Edge attributes ---
  el        <- as_edgelist(g)
  edge_cors <- apply(el, 1, function(e) cor_mat[e[1], e[2]])
  
  # Use appropriate threshold per edge for alpha scaling
  edge_thresh <- sapply(1:nrow(el), function(k) {
    if (node_omics[el[k,1]] == node_omics[el[k,2]]) cor_threshold_within else cor_threshold_across
  })
  alpha_vals  <- 0.1 + 0.9 * ((abs(edge_cors) - edge_thresh) / (1 - edge_thresh))
  
  E(g)$weight <- edge_cors
  E(g)$color  <- mapply(function(cor, alpha) {
    adjustcolor(ifelse(cor > 0, "#d73027", "#4575b4"), alpha.f = alpha)
  }, edge_cors, alpha_vals)
  
  # --- Node attributes ---
  remaining_feats <- V(g)$name
  remaining_omics <- node_omics[sub_feats %in% remaining_feats]
  names(remaining_omics) <- remaining_feats
  
  omic_levels <- unique(remaining_omics)
  omic_colors <- setNames(brewer.pal(max(3, length(omic_levels)), "Set2")[1:length(omic_levels)],
                          omic_levels)
  V(g)$color <- omic_colors[remaining_omics[V(g)$name]]
  V(g)$size  <- 4
  
  # --- Plot ---
  png(filename = paste0(res.folder, 'network_', pair_str, '_subnet', subnetwork_j, '.png'),
      width = 800, height = 800, res = 120)
  
  par(mar = c(2, 2, 3, 2))
  
  plot(g,
       layout             = layout_with_fr(g, weights = NA),
       vertex.size        = V(g)$size,
       vertex.color       = V(g)$color,
       vertex.label       = if (is.null(label_names) || all(is.na(label_names))) NA else label_names[V(g)$name],
       vertex.label.cex   = 0.5,
       vertex.label.color = "black",
       vertex.frame.color = "white",
       edge.color         = E(g)$color,
       edge.width         = 1,
       main               = paste0(pair_str, " | Subnetwork ", subnetwork_j, "\n",
                                   " (n=", vcount(g), " feats, r_within>=", cor_threshold_within,
                                   ", r_across>=", cor_threshold_across, ")"))
  
  legend("bottomleft",
         legend = names(omic_colors), fill = omic_colors,
         border = "white", bty = "n", cex = 0.8, title = "Omic")
  legend("bottomright",
         legend = c("Positive", "Negative"), col = c("#d73027", "#4575b4"),
         lwd = 2, bty = "n", cex = 0.8, title = "Correlation")
  
  dev.off()
}


plot_correlation_network_casecontrol <- function(pair_data_sub, sub_feats,
                                                 group_labels, pair_str, subnetwork_j,
                                                 cor_threshold_within = 0.3,
                                                 cor_threshold_across = 0.2,
                                                 cor_quant_within = 0.9,
                                                 cor_quant_across = 0.9,
                                                 drop_isolated = TRUE,
                                                 label_names = NULL,
                                                 res.folder) {
  
  sub_mat     <- pair_data_sub[, sub_feats, drop = FALSE]
  case_mat    <- sub_mat[group_labels == 1, ]
  control_mat <- sub_mat[group_labels == 0, ]
  
  # --- Correlation matrices ---
  cor_case    <- cor(case_mat,    use = "pairwise.complete.obs")
  cor_control <- cor(control_mat, use = "pairwise.complete.obs")
  
  # --- Identify omic membership per feature ---
  node_omics <- sapply(sub_feats, function(feat) {
    matched <- names(feats.list)[sapply(names(feats.list), function(o) feat %in% feats.list[[o]])]
    if (length(matched) > 0) matched[1] else "unknown"
  })
  names(node_omics) <- sub_feats
  
  pair_feats <- unique(node_omics)
  if (length(pair_feats) == 1) {
    # only one omic in this subnetwork, across threshold is irrelevant
    cat("Note: only one omic in subnetwork, using within-omic threshold only\n")
    
    if (is.na(cor_threshold_within)) {
      cor_case_omic1    <- cor_case[names(node_omics), names(node_omics)]
      cor_control_omic1 <- cor_control[names(node_omics), names(node_omics)]
      within_case    <- cor_case_omic1[upper.tri(cor_case_omic1)]
      within_control <- cor_control_omic1[upper.tri(cor_control_omic1)]
      cor_threshold_within <- max(quantile(abs(within_case),    cor_quant_within),
                                  quantile(abs(within_control), cor_quant_within))
    }
    cor_threshold_across <- cor_threshold_within  # irrelevant but needs a value for build_adj
    
  } else {
    if (is.na(cor_threshold_within)) {
      feats_omic1 <- names(node_omics)[node_omics == pair_feats[1]]
      feats_omic2 <- names(node_omics)[node_omics == pair_feats[2]]
      
      cor_case_omic1    <- cor_case[feats_omic1, feats_omic1]
      cor_case_omic2    <- cor_case[feats_omic2, feats_omic2]
      cor_control_omic1 <- cor_control[feats_omic1, feats_omic1]
      cor_control_omic2 <- cor_control[feats_omic2, feats_omic2]
      
      within_case    <- c(cor_case_omic1[upper.tri(cor_case_omic1)],
                          cor_case_omic2[upper.tri(cor_case_omic2)])
      within_control <- c(cor_control_omic1[upper.tri(cor_control_omic1)],
                          cor_control_omic2[upper.tri(cor_control_omic2)])
      
      cor_threshold_within <- max(quantile(abs(within_case),    cor_quant_within),
                                  quantile(abs(within_control), cor_quant_within))
    }
    
    if (is.na(cor_threshold_across)) {
      feats_omic1 <- names(node_omics)[node_omics == pair_feats[1]]
      feats_omic2 <- names(node_omics)[node_omics == pair_feats[2]]
      
      across_case    <- as.vector(cor_case[feats_omic1, feats_omic2])
      across_control <- as.vector(cor_control[feats_omic1, feats_omic2])
      
      cor_threshold_across <- max(quantile(abs(across_case),    cor_quant_across),
                                  quantile(abs(across_control), cor_quant_across))
    }
  }
  
  # --- Dual threshold adjacency matrices ---
  build_adj <- function(cor_mat) {
    n   <- length(sub_feats)
    adj <- matrix(0, n, n, dimnames = list(sub_feats, sub_feats))
    for (r in 1:n) {
      for (c in 1:n) {
        if (r == c) next
        thresh <- if (node_omics[r] == node_omics[c]) cor_threshold_within else cor_threshold_across
        if (abs(cor_mat[r, c]) >= thresh) adj[r, c] <- 1
      }
    }
    adj
  }
  
  adj_case    <- build_adj(cor_case)
  adj_control <- build_adj(cor_control)
  
  # --- Union adjacency for shared layout ---
  adj_union <- pmax(adj_case, adj_control)
  
  # --- Build graphs ---
  g_case    <- graph_from_adjacency_matrix(adj_case,    mode = "undirected", weighted = NULL)
  g_control <- graph_from_adjacency_matrix(adj_control, mode = "undirected", weighted = NULL)
  g_union   <- graph_from_adjacency_matrix(adj_union,   mode = "undirected", weighted = NULL)
  
  # --- Drop isolated nodes (based on union so both plots keep same nodes) ---
  if (drop_isolated) {
    isolated  <- which(degree(g_union) == 0)
    g_case    <- delete_vertices(g_case,    isolated)
    g_control <- delete_vertices(g_control, isolated)
    g_union   <- delete_vertices(g_union,   isolated)
  }
  
  # --- Shared layout ---
  layout_fix <- layout_with_fr(g_union, weights = NA)
  
  # --- Edge attributes ---
  assign_edge_attrs <- function(g, cor_mat) {
    el <- as_edgelist(g)
    if (nrow(el) > 0) {
      edge_cors   <- apply(el, 1, function(e) cor_mat[e[1], e[2]])
      edge_thresh <- sapply(1:nrow(el), function(k) {
        if (node_omics[el[k,1]] == node_omics[el[k,2]]) cor_threshold_within else cor_threshold_across
      })
      alpha_vals  <- 0.1 + 0.9 * ((abs(edge_cors) - edge_thresh) / (1 - edge_thresh))
      E(g)$weight <- edge_cors
      E(g)$color  <- mapply(function(cor, alpha) {
        adjustcolor(ifelse(cor > 0, "#d73027", "#4575b4"), alpha.f = alpha)
      }, edge_cors, alpha_vals)
      E(g)$width  <- 1
    }
    g
  }
  g_case    <- assign_edge_attrs(g_case,    cor_case)
  g_control <- assign_edge_attrs(g_control, cor_control)
  
  # --- Node omic colors ---
  remaining_feats <- V(g_union)$name
  remaining_omics <- node_omics[remaining_feats]
  
  omic_levels    <- unique(remaining_omics)
  omic_colors    <- setNames(brewer.pal(max(3, length(omic_levels)), "Set2")[1:length(omic_levels)],
                             omic_levels)
  node_color_vec <- omic_colors[remaining_omics]
  
  V(g_case)$color    <- node_color_vec
  V(g_control)$color <- node_color_vec
  V(g_case)$size     <- 4
  V(g_control)$size  <- 4
  
  # --- Plot ---
  png(filename = paste0(res.folder, 'network_casecontrol_', pair_str, '_subnet', subnetwork_j, '.png'),
      width = 1600, height = 900, res = 120)
  
  par(mfrow = c(1, 2), mar = c(2, 2, 3, 2), oma = c(0, 0, 3, 0))
  
  plot(g_control,
       layout             = layout_fix,
       vertex.size        = V(g_control)$size,
       vertex.color       = V(g_control)$color,
       vertex.label       = if (is.null(label_names) || all(is.na(label_names))) NA else label_names[V(g_control)$name],
       vertex.label.cex   = 0.5,
       vertex.label.color = "black",
       vertex.frame.color = "white",
       edge.color         = E(g_control)$color,
       edge.width         = if (ecount(g_control) > 0) E(g_control)$width else 1,
       main               = paste0("Control"))
  
  plot(g_case,
       layout             = layout_fix,
       vertex.size        = V(g_case)$size,
       vertex.color       = V(g_case)$color,
       vertex.label       = if (is.null(label_names) || all(is.na(label_names))) NA else label_names[V(g_case)$name],
       vertex.label.cex   = 0.5,
       vertex.label.color = "black",
       vertex.frame.color = "white",
       edge.color         = E(g_case)$color,
       edge.width         = if (ecount(g_case) > 0) E(g_case)$width else 1,
       main               = paste0("Case"))
  
  mtext(paste0(pair_str, " | Subnetwork ", subnetwork_j, "\n",
               " (n=", vcount(g_union), " feats, r_within>=", round(cor_threshold_within, 4),
               ", r_across>=", round(cor_threshold_across, 4), ")"),
        outer = TRUE, cex = 1.1, font = 2)
  
  legend("bottomleft",
         legend = names(omic_colors), fill = omic_colors,
         border = "white", bty = "n", cex = 0.8, title = "Omic")
  legend("bottomright",
         legend = c("Positive", "Negative"), col = c("#d73027", "#4575b4"),
         lwd = 2, bty = "n", cex = 0.8, title = "Correlation")
  
  dev.off()
}