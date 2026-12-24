consensus_cluster <- function(
  data,
  normalize = TRUE,
  maxK = 10,
  reps = 100,
  pItem = 0.8,
  pFeature = 1,
  clusterAlg = c("hc", "pam", "km"),
  distance = c("pearson", "spearman", "euclidean", "manhattan", "binary", "maximum", "canberra", "minkowski"),
  finalLinkage = "ward.D2",
  innerLinkage = "average",
  seed = 101,
  plot = NULL,
  writeTable = FALSE,
  title = "consensus_cluster",
  ...
) {
  # 1. Dependency check
  if (!requireNamespace("ConsensusClusterPlus", quietly = TRUE)) {
    stop("Package 'ConsensusClusterPlus' is required. Install via BiocManager::install('ConsensusClusterPlus').", call. = FALSE)
  }

  # 2. Track whether arguments were explicitly supplied by the user
  user_supplied_alg <- !missing(clusterAlg)
  user_supplied_dist <- !missing(distance)

  valid_algs <- c("hc", "pam", "km", "kmdist")
  valid_dists <- c("pearson", "spearman", "euclidean", "manhattan", "binary", "maximum", "canberra", "minkowski")
  
  clusterAlg <- match.arg(clusterAlg, choices = valid_algs, several.ok = TRUE)
  distance <- match.arg(distance, choices = valid_dists, several.ok = TRUE)

  if (!is.matrix(data)) {
    data <- as.matrix(data)
  }

  # 3. Feature-wise Z-score normalization (safely drop zero-variance rows)
  if (normalize) {
    row_sds <- apply(data, 1, stats::sd, na.rm = TRUE)
    zero_var <- row_sds == 0 | is.na(row_sds)
    if (any(zero_var)) {
      warning("Removing ", sum(zero_var), " zero-variance features before scaling.", call. = FALSE)
      data <- data[!zero_var, , drop = FALSE]
    }
    data <- t(scale(t(data)))
  }

  # 4. Generate valid (clusterAlg, distance) combinations
  combos <- expand.grid(
    alg = clusterAlg,
    dist = distance,
    stringsAsFactors = FALSE
  )

  # 'km' only supports 'euclidean' distance
  invalid_km <- combos$alg == "km" & combos$dist != "euclidean"
  if (any(invalid_km)) {
    # Only warn if the user explicitly requested an invalid pairing
    if (user_supplied_alg && user_supplied_dist) {
      warning(
        "Skipping 'km' with non-Euclidean distances ('km' only supports 'euclidean'; use 'kmdist' for other metrics).",
        call. = FALSE
      )
    }
    combos <- combos[!invalid_km, , drop = FALSE]
  }

  if (nrow(combos) == 0) {
    stop("No valid (clusterAlg, distance) combinations remaining. Note that 'km' requires distance = 'euclidean'.", call. = FALSE)
  }

  # 5. Run ConsensusClusterPlus across all valid combinations
  results_list <- vector("list", nrow(combos))
  names(results_list) <- paste(combos$alg, combos$dist, sep = "_")

  for (i in seq_len(nrow(combos))) {
    alg_i <- combos$alg[i]
    dist_i <- combos$dist[i]
    combo_name <- names(results_list)[i]
    
    # Separate output folders per combination to prevent overwriting plots/tables
    sub_title <- if (!is.null(title)) file.path(title, combo_name) else combo_name

    message(sprintf("[%d/%d] Running ConsensusClusterPlus: alg = '%s', distance = '%s'", 
                    i, nrow(combos), alg_i, dist_i))

    results_list[[combo_name]] <- ConsensusClusterPlus::ConsensusClusterPlus(
      d = data,
      maxK = maxK,
      reps = reps,
      pItem = pItem,
      pFeature = pFeature,
      clusterAlg = alg_i,
      distance = dist_i,
      innerLinkage = innerLinkage,
      finalLinkage = finalLinkage,
      seed = seed,
      plot = plot,
      writeTable = writeTable,
      title = sub_title,
      ...
    )
  }

  if (length(results_list) == 1) {
    return(results_list[[1]])
  }
  return(results_list)
}
