plot_consensus_results <- function(
  results,
  combo = NULL,
  k = NULL,
  pac_bounds = c(0.1, 0.9),
  palette = colorRampPalette(c("white", "#2166AC"))(100)
) {
  # 1. Normalize input structure (handle single-combo vs. multi-combo outputs)
  is_single <- !is.null(results[[2]]) && is.list(results[[2]]) && !is.null(results[[2]]$consensusMatrix)
  if (is_single) {
    results <- list(single_run = results)
  }

  # 2. Helper to compute PAC & Cophenetic Correlation for a single combo
  calc_metrics <- function(res_obj, combo_name) {
    ks <- which(vapply(res_obj, function(x) is.list(x) && !is.null(x$consensusMatrix), logical(1)))
    do.call(rbind, lapply(ks, function(ki) {
      cmat <- res_obj[[ki]]$consensusMatrix
      vals <- cmat[upper.tri(cmat)]
      # PAC: fraction of sample pairs with intermediate consensus (between 0.1 and 0.9)
      pac <- mean(vals > pac_bounds[1] & vals < pac_bounds[2])
      # Cophenetic correlation: how faithfully consensusTree preserves consensus distances
      coph <- stats::cor(stats::as.dist(1 - cmat), stats::cophenetic(res_obj[[ki]]$consensusTree))
      data.frame(
        Combination = combo_name,
        k = ki,
        PAC = pac,
        Cophenetic = coph,
        stringsAsFactors = FALSE
      )
    }))
  }

  metrics_df <- do.call(rbind, Map(calc_metrics, results, names(results)))

  # 3. Mode A: Consensus Heatmap for a specific combination and k
  if (!is.null(combo) && !is.null(k)) {
    if (!combo %in% names(results)) {
      stop("Combination '", combo, "' not found. Available: ", paste(names(results), collapse = ", "), call. = FALSE)
    }
    res_k <- results[[combo]][[k]]
    if (is.null(res_k) || is.null(res_k$consensusMatrix)) {
      stop("Invalid k = ", k, " for combination '", combo, "'.", call. = FALSE)
    }

    cmat <- res_k$consensusMatrix
    tree <- res_k$consensusTree
    clusters <- factor(res_k$consensusClass)

    # Use pheatmap if available (supports clean cluster color bars), otherwise base heatmap
    if (requireNamespace("pheatmap", quietly = TRUE)) {
      ann_col <- data.frame(Cluster = clusters)
      rownames(ann_col) <- colnames(cmat) <- rownames(cmat) <- names(clusters)
      
      pheatmap::pheatmap(
        cmat,
        cluster_rows = tree,
        cluster_cols = tree,
        annotation_col = ann_col,
        show_rownames = FALSE,
        show_colnames = FALSE,
        color = palette,
        main = sprintf("Consensus Matrix: %s (k = %d | PAC = %.3f)", 
                       combo, k, metrics_df$PAC[metrics_df$Combination == combo & metrics_df$k == k])
      )
    } else {
      stats::heatmap(
        cmat,
        Rowv = stats::as.dendrogram(tree),
        Colv = stats::as.dendrogram(tree),
        symm = TRUE,
        col = palette,
        labRow = NA,
        labCol = NA,
        main = sprintf("Consensus Matrix: %s (k = %d)", combo, k)
      )
    }
    return(invisible(metrics_df))
  }

  # 4. Mode B: Benchmark Comparison Plot across all combinations & k
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for summary plots. Install via install.packages('ggplot2').", call. = FALSE)
  }

  # Reshape metrics for side-by-side faceting
  plot_df <- rbind(
    data.frame(metrics_df[, c("Combination", "k")], Metric = "PAC (Lower = More Stable)", Value = metrics_df$PAC),
    data.frame(metrics_df[, c("Combination", "k")], Metric = "Cophenetic Correlation (Higher = Better)", Value = metrics_df$Cophenetic)
  )

  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = k, y = Value, color = Combination, group = Combination)) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_point(size = 2) +
    ggplot2::facet_wrap(~ Metric, scales = "free_y", ncol = 1) +
    ggplot2::scale_x_continuous(breaks = sort(unique(plot_df$k))) +
    ggplot2::labs(
      title = "Consensus Clustering Stability Benchmark",
      subtitle = sprintf("PAC ambiguity window: [%.2f, %.2f]", pac_bounds[1], pac_bounds[2]),
      x = "Number of Clusters (k)",
      y = "Score",
      color = "Method"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "right")

  print(p)
  return(invisible(metrics_df))
}
