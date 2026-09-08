#' Seurat-style JackStraw for SingleCellExperiment (fast, projection-based)
#'
#' Reproduces Seurat's JackStraw + ScoreJackStraw + JackStrawPlot workflow.
#' Computes gene-level empirical p-values per PC, an overall p-value per PC,
#' and the long-format data for the Q-Q plot.
#'
#' SPEED: instead of re-running PCA for every permutation (100x irlba), it runs
#' PCA once and PROJECTS shuffled gene vectors onto the fixed cell embedding.
#' Permuting ~1% of genes barely moves the PC space, so the projected loadings
#' are an accurate null. This turns 100 PCA runs into one PCA + a few matmuls.
#'
#' @param sce         SingleCellExperiment object
#' @param dims        Number of PCs to test (default 20)
#' @param prop_freq   Fraction of features permuted per replicate (default 0.01)
#' @param n_replicate Number of permutations (default 100, like Seurat)
#' @param assay_type  Assay to use for PCA (default "logcounts")
#' @param subset_row  Optional character/integer vector of features (e.g. HVGs)
#' @param workers     Unused; kept for backward compatibility
#'
#' @return list with:
#'   - empirical_p : gene x PC matrix of gene-level empirical p-values
#'   - overall_p   : named vector of per-PC overall p-values (ScoreJackStraw)
#'   - jack_df     : long data.frame (empirical, theoretical, PC) for JackStrawPlot
jackstraw_sce <- function(sce, dims = 20, prop_freq = 0.01, n_replicate = 100,
                          assay_type = "logcounts", subset_row = NULL, workers = NULL) {

  library(irlba)
  library(Matrix)
  library(SummarizedExperiment)

  # 1. Pull the expression matrix (features x cells)
  exp_matrix <- SummarizedExperiment::assay(sce, assay_type)
  if (!is.null(subset_row)) exp_matrix <- exp_matrix[subset_row, , drop = FALSE]
  if (!inherits(exp_matrix, "dgCMatrix")) exp_matrix <- as(exp_matrix, "dgCMatrix")

  n_genes <- nrow(exp_matrix)
  n_cells <- ncol(exp_matrix)
  n_perm  <- max(1L, as.integer(ceiling(n_genes * prop_freq)))

  # 2. Real PCA (ONCE). We keep the cell embedding U to project onto later.
  #    irlba centers each gene; loading_g = (x_g - mean_g) %*% U %*% diag(1/d).
  message("Computing baseline PCA (", dims, " PCs) ...")
  gene_means <- Matrix::rowMeans(exp_matrix)
  pca_real   <- irlba(t(exp_matrix), nv = dims, center = gene_means)
  real_load  <- abs(pca_real$v)                      # |loading|, gene x PC
  rownames(real_load) <- rownames(exp_matrix)
  colnames(real_load) <- paste0("PC", seq_len(dims))

  # Projector: cells x PC, already scaled by 1/d so a centered gene row
  # times `proj` yields loadings on the same scale as pca_real$v.
  U    <- pca_real$u                                 # cells x dims
  d    <- pca_real$d                                 # singular values
  proj <- sweep(U, 2, d, "/")                        # cells x dims, = U %*% diag(1/d)
  colsum_proj <- colSums(proj)                       # for fast centering term
  rm(pca_real); gc()

  # 3. Null distribution via PROJECTION of shuffled genes (no re-PCA).
  #    Draw n_perm*n_replicate shuffled gene vectors, project them, take |.|.
  message("Building null by projection (", n_replicate, " replicates) ...")
  t0 <- Sys.time()
  n_null <- n_perm * n_replicate
  null_mat <- matrix(0, n_null, dims)

  chunk   <- 2000L                                   # rows per batch (memory cap)
  starts  <- seq(1L, n_null, by = chunk)
  for (s in starts) {
    e   <- min(s + chunk - 1L, n_null)
    m   <- e - s + 1L
    gsel <- sample.int(n_genes, m, replace = TRUE)   # which real genes to shuffle
    # Build dense batch (m x cells): each row = a real gene, cells permuted.
    batch <- as.matrix(exp_matrix[gsel, , drop = FALSE])
    batch <- batch[, sample.int(n_cells), drop = FALSE]  # shuffle columns (per-batch)
    for (r in seq_len(m)) batch[r, ] <- batch[r, sample.int(n_cells)]  # per-row shuffle
    # Project & center: (batch - mean) %*% proj = batch %*% proj - mean * colsum_proj
    loaded <- batch %*% proj
    loaded <- loaded - outer(Matrix::rowMeans(batch), colsum_proj)
    null_mat[s:e, ] <- abs(as.matrix(loaded))
  }
  message("  done in ", round(difftime(Sys.time(), t0, units = "secs"), 1), "s")

  # 4. Gene-level empirical p-values per PC (like JackStraw)
  #    p = fraction of null |loadings| >= observed |loading|
  message("Computing gene-level empirical p-values ...")
  empirical_p <- matrix(NA_real_, n_genes, dims,
                        dimnames = list(rownames(exp_matrix), colnames(real_load)))
  for (pc in seq_len(dims)) {
    null_sorted <- sort(null_mat[, pc])
    empirical_p[, pc] <- (n_null - findInterval(real_load[, pc], null_sorted)) / n_null
  }
  empirical_p[empirical_p == 0] <- 1 / n_null        # avoid exact zeros

  # 5. Overall per-PC p-value (like ScoreJackStraw): one-sided KS vs uniform
  message("Scoring PCs (ScoreJackStraw) ...")
  overall_p <- vapply(seq_len(dims), function(pc) {
    suppressWarnings(ks.test(empirical_p[, pc], "punif", alternative = "greater")$p.value)
  }, numeric(1))
  names(overall_p) <- colnames(real_load)

  # 6. Long data for the Q-Q plot (like JackStrawPlot): one series per PC
  message("Building plot data ...")
  jack_df <- do.call(rbind, lapply(seq_len(dims), function(pc) {
    data.frame(
      empirical   = sort(empirical_p[, pc]),
      theoretical = ppoints(n_genes),
      PC          = factor(colnames(real_load)[pc], levels = colnames(real_load)),
      stringsAsFactors = FALSE
    )
  }))

  list(empirical_p = empirical_p, overall_p = overall_p, jack_df = jack_df)
}
