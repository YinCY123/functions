plot_consensus_report <- function(
  results,
  combo = NULL,
  output_dir = "consensus_plots",
  save_pdf = TRUE,
  pac_bounds = c(0.1, 0.9)
) {
  # Normalize single-run vs multi-combo results
  is_single <- !is.null(results[[2]]) && is.list(results[[2]]) && !is.null(results[[2]]$consensusMatrix)
  if (is_single) {
    results <- list(consensus_run = results)
  }

  # Filter to a specific combination if requested
  if (!is.null(combo)) {
    if (!combo %in% names(results)) {
      stop("Combination '", combo, "' not found. Available: ", paste(names(results), collapse = ", "), call. = FALSE)
    }
    results <- results[combo]
  }

  if (save_pdf && !dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  # Standard ConsensusClusterPlus color palette
  base_colors <- c(
    "#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99",
    "#E31A1C", "#FDBF6F", "#FF7F00", "#CAB2D6", "#6A3D9A",
    "#FFFF99", "#B15928"
  )

  for (cname in names(results)) {
    res <- results[[cname]]
    ks <- which(vapply(res, function(x) is.list(x) && !is.null(x$consensusMatrix), logical(1)))

    if (save_pdf) {
      pdf_file <- file.path(output_dir, paste0(cname, "_report.pdf"))
      grDevices::pdf(pdf_file, width = 8, height = 8)
      on.exit(if (grDevices::dev.cur() > 1) grDevices::dev.off(), add = TRUE)
    }

    # --- 1. Consensus Matrix Legend ---
    pal <- grDevices::colorRampPalette(c("white", "blue"))(100)
    graphics::par(mar = c(3, 3, 4, 5))
    graphics::image(
      x = 1, y = seq(0, 1, length.out = 100),
      z = matrix(seq(0, 1, length.out = 100), nrow = 1),
      col = pal, axes = FALSE, xlab = "", ylab = "",
      main = paste0(cname, ": consensus matrix legend")
    )
    graphics::axis(4, at = seq(0, 1, by = 0.1), las = 1, tick = FALSE)

    # --- 2. Consensus Matrix Heatmaps for k = 2..maxK ---
    for (k in ks) {
      cmat <- res[[k]]$consensusMatrix
      tree <- res[[k]]$consensusTree
      cl <- res[[k]]$consensusClass
      cols_k <- base_colors[((seq_len(k) - 1) %% length(base_colors)) + 1]
      sample_cols <- cols_k[cl]

      stats::heatmap(
        cmat,
        Rowv = stats::as.dendrogram(tree),
        Colv = "Rowv",
        symm = TRUE,
        col = pal,
        ColSideColors = sample_cols,
        labRow = NA,
        labCol = NA,
        margins = c(2, 2),
        main = sprintf("%s: consensus matrix k=%d", cname, k)
      )
      graphics::legend(
        "topright", legend = seq_len(k), fill = cols_k,
        bg = "white", cex = 0.9
      )
    }

    # --- 3. Consensus CDF Plot ---
    cdf_cols <- grDevices::rainbow(length(ks))
    x_grid <- seq(0, 1, length.out = 100)
    auc_vals <- numeric(length(ks))
    pac_vals <- numeric(length(ks))

    graphics::par(mar = c(5, 5, 4, 2))
    graphics::plot(
      NULL, xlim = c(0, 1), ylim = c(0, 1),
      xlab = "consensus index", ylab = "CDF",
      main = paste0(cname, ": consensus CDF")
    )

    for (idx in seq_along(ks)) {
      k <- ks[idx]
      cmat <- res[[k]]$consensusMatrix
      vals <- cmat[lower.tri(cmat)]
      ecdf_fn <- stats::ecdf(sort(vals))
      y_vals <- ecdf_fn(x_grid)
      graphics::lines(x_grid, y_vals, col = cdf_cols[idx], lwd = 2)
      # Trapezoidal AUC
      auc_vals[idx] <- sum(diff(x_grid) * (y_vals[-1] + y_vals[-length(y_vals)]) / 2)
      # PAC: proportion of ambiguous pairs in (pac_bounds[1], pac_bounds[2])
      pac_vals[idx] <- mean(vals > pac_bounds[1] & vals < pac_bounds[2])
    }
    graphics::legend("bottomright", legend = ks, fill = cdf_cols, bg = "white", cex = 0.85)

    # --- 4. Delta Area Plot ---
    delta_area <- numeric(length(ks))
    delta_area[1] <- auc_vals[1]
    if (length(ks) > 1) {
      for (idx in 2:length(ks)) {
        delta_area[idx] <- (auc_vals[idx] - auc_vals[idx - 1]) / auc_vals[idx - 1]
      }
    }

    graphics::plot(
      ks, delta_area, type = "b", pch = 1,
      xlab = "k", ylab = "relative change in area under CDF curve",
      main = paste0(cname, ": Delta area")
    )

    # --- 5. PAC Curve ---
    best_idx <- which.min(pac_vals)
    graphics::plot(
      ks, pac_vals, type = "b", pch = 19, col = "#1F78B4", lwd = 2,
      ylim = c(0, max(pac_vals, na.rm = TRUE) * 1.15),
      xlab = "k",
      ylab = sprintf("PAC (%.2f < consensus < %.2f)", pac_bounds[1], pac_bounds[2]),
      main = sprintf("%s: PAC curve (optimal k = %d, PAC = %.3f)", cname, ks[best_idx], pac_vals[best_idx])
    )
    # Highlight the global minimum k in red
    graphics::points(ks[best_idx], pac_vals[best_idx], pch = 19, col = "#E31A1C", cex = 1.6)
    graphics::abline(v = ks[best_idx], col = "#E31A1C", lty = 2)

    # --- 6. Tracking Plot ---
    ord <- res[[ks[1]]]$consensusTree$order
    track_mat <- do.call(rbind, lapply(ks, function(k) res[[k]]$consensusClass[ord]))
    
    n_samples <- ncol(track_mat)
    n_k <- nrow(track_mat)
    graphics::par(mar = c(5, 5, 4, 2))
    graphics::plot(
      NULL, xlim = c(0.5, n_samples + 0.5), ylim = c(n_k + 0.5, 0.5),
      axes = FALSE, xlab = "samples", ylab = "k",
      main = paste0(cname, ": tracking plot")
    )
    for (r in seq_len(n_k)) {
      for (c in seq_len(n_samples)) {
        cl_val <- track_mat[r, c]
        col_val <- base_colors[((cl_val - 1) %% length(base_colors)) + 1]
        graphics::rect(c - 0.5, r - 0.5, c + 0.5, r + 0.5, col = col_val, border = NA)
      }
    }
    graphics::axis(2, at = seq_len(n_k), labels = ks, las = 1, tick = FALSE)
    graphics::axis(1, at = seq_len(n_samples), labels = FALSE, tick = TRUE)

    if (save_pdf) {
      grDevices::dev.off()
      message("Saved report: ", pdf_file)
    }
  }
}
