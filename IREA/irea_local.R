################################################################################
## irea_local.R
##
## Localized (standalone) versions of the Immune Dictionary / IREA analysis
## functions.  These reproduce the core statistical logic of the web app
## (sourceFiles/irea-function.R) but can be run locally, outside of Shiny,
## with a configurable data directory.
##
## To use with the deployed app data, point `data_dir` at the directory that
## the app calls `dataFiles/` (it must contain `ireaData/`,
## `ireaPolarizationData/` and the helper spreadsheets listed below).
##
## To try everything immediately without the real reference data, run:
##     source("irea_local.R")
##     run_irea_demo()
## which builds a small synthetic dataset and runs every function on it.
##
## Dependencies: only `openxlsx` is required (for the reference .xlsx files).
## All statistics use base R + the `stats` package.
##
## Quick start:
##     source("irea_local.R")
##     res <- GeneSetEnrichmentScore(degs, "Macrophage", data_dir = "dataFiles")
################################################################################

`%notin%` <- Negate(`%in%`)

## ---------------------------------------------------------------------------
## Internal helpers (not part of the public API)
## ---------------------------------------------------------------------------

## Default reference cell types (mirrors sourceFiles/lig_seurat_data.txt).
.irea_default_celltypes <- c(
  "B_cell", "T_cell_CD4", "T_cell_CD8", "T_cell_gd", "Treg", "NK_cell", "ILC",
  "pDC", "cDC1", "cDC2", "MigDC", "Macrophage", "Monocyte", "Neutrophil",
  "Mast_cell"
)

## Valid reference cell types, read from the app's cell-type file if present.
.irea_celltypes <- function(celltype_file = "sourceFiles/lig_seurat_data.txt") {
  if (is.null(celltype_file) || !file.exists(celltype_file)) {
    return(unique(c("ILC", .irea_default_celltypes)))
  }
  unique(c("ILC", readLines(celltype_file, warn = FALSE)))
}

## Stop with a helpful message when a cell type is not recognised.
.irea_check_celltype <- function(input_celltype, celltypes) {
  if (length(input_celltype) != 1 || input_celltype %notin% celltypes) {
    stop("cell type must be one of the following: ",
         paste(celltypes, collapse = ", "))
  }
  invisible(TRUE)
}

## Base-R replacement for plyr::mapvalues() with the same semantics.
.mapvalues <- function(x, from, to, warn_missing = TRUE) {
  if (length(from) != length(to)) stop("`from` and `to` must be the same length.")
  if (warn_missing) {
    missing <- setdiff(unique(as.character(x)), as.character(from))
    if (length(missing) > 0) {
      warning("The following values were not present in `from`: ",
              paste(missing, collapse = ", "))
    }
  }
  out <- to[match(x, from)]
  out[is.na(out)] <- x[is.na(out)]
  out
}

## Read an R object saved with either saveRDS() or save().  The app mixes
## extensions (e.g. files named "*.RData"/"*.Rda" that are read with readRDS()).
.read_data <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path)
  obj <- tryCatch(readRDS(path), error = function(e) NULL)
  if (!is.null(obj)) return(obj)
  env <- new.env(parent = emptyenv())
  nm <- load(path, envir = env)
  if (length(nm) == 1) return(env[[nm]])
  as.list(env)
}

## Base-R replacement for reshape2::melt() on a matrix (Var1, Var2, value).
.melt_matrix <- function(mat) {
  as.data.frame.table(mat, stringsAsFactors = FALSE, responseName = "value")
}

## Map mouse gene symbols to human orthologues using the homolog table.
.to_human <- function(profiles, homolog_table) {
  rownames(profiles) <- .mapvalues(rownames(profiles),
                                   from = homolog_table$GeneSymbol1,
                                   to   = homolog_table$GeneSymbol2,
                                   warn_missing = FALSE)
  profiles <- profiles[!duplicated(rownames(profiles)), , drop = FALSE]
  keep <- unique(homolog_table$GeneSymbol2)
  keep <- keep[keep %in% rownames(profiles)]
  profiles[keep, , drop = FALSE]
}

## Cosine similarity between the columns of a matrix (as in the app).
.cosine_sim <- function(x) {
  crossprod(x) / sqrt(tcrossprod(colSums(x^2)))
}

## Append adjusted p-values and -log10(adjusted p-value) with a pseudocount.
.add_padj <- function(df) {
  df$padj <- stats::p.adjust(df$pval, method = "fdr")
  df$nlog10_padj <- pmax(0, -log10(df$padj + 10e-50))
  df
}

## ---------------------------------------------------------------------------
## Gene-set enrichment (rank-sum test)
## ---------------------------------------------------------------------------

#' IREA analysis for gene set input - rank sum test method.
#'
#' Performs a Wilcoxon rank-sum test for cytokine-response enrichment when the
#' user input is a list of differentially expressed genes (DEGs).
#'
#' @param degs           Character vector of differentially expressed genes.
#' @param input_celltype One of the reference cell types.
#' @param species        "mouse" (default) or "human".
#' @param data_dir       Directory holding `ireaData/` and the helper files
#'                       (`irea_cytokine_list.xlsx`, `ref_homolog_table.RData`).
#' @return data.frame with columns ES, pval, padj, nlog10_padj, Cytokine,
#'         Celltype (rownames are cytokine names).
GeneSetEnrichmentScore <- function(degs, input_celltype, species = "mouse",
                                   data_dir = "dataFiles") {
  set.seed(0)
  .irea_check_celltype(input_celltype, .irea_celltypes())

  lig_seurat <- readRDS(file.path(data_dir, "ireaData",
                                  paste0(input_celltype, ".RDS")))

  cytokine_spreadsheet <- openxlsx::read.xlsx(
    file.path(data_dir, "irea_cytokine_list.xlsx"))
  lig_seurat$sample <- .mapvalues(lig_seurat$sample,
                                  from = cytokine_spreadsheet$Cytokine_OriginalName,
                                  to   = cytokine_spreadsheet$Cytokine_DisplayName,
                                  warn_missing = FALSE)
  lig_seurat$Metadata$sample <- .mapvalues(lig_seurat$Metadata$sample,
                                           from = cytokine_spreadsheet$Cytokine_OriginalName,
                                           to   = cytokine_spreadsheet$Cytokine_DisplayName,
                                           warn_missing = FALSE)

  cytokines    <- setdiff(sort(unique(lig_seurat$Metadata$sample)), "PBS")
  profiles_cc  <- as.matrix(lig_seurat$RNA_data)

  if (tolower(species) == "human") {
    profiles_cc <- .to_human(profiles_cc,
                             .read_data(file.path(data_dir, "ref_homolog_table.RData")))
  }

  # Keep only DEGs that overlap with the reference genes.
  degs_to_include   <- degs[degs %in% rownames(profiles_cc)]
  profiles_cc_genes <- profiles_cc[degs_to_include, , drop = FALSE]

  # Mean gene-set score per sample, minus the PBS (control) baseline.
  scores_tmp <- stats::aggregate(t(profiles_cc_genes),
                                 by = list(lig_seurat$Metadata$sample), mean)
  rownames(scores_tmp) <- scores_tmp$Group.1
  scores_tmp$Group.1   <- NULL
  scores <- apply(scores_tmp, 1, sum)
  scores <- scores - scores["PBS"]

  df_irea <- data.frame(ES = scores[cytokines], row.names = cytokines)

  # Significance: Wilcoxon rank-sum test, gene-set scores (cytokine vs PBS).
  scores_pvals <- sapply(cytokines, function(x) {
    stats::wilcox.test(
      apply(profiles_cc_genes[, rownames(subset(lig_seurat$Metadata,
                                                sample == x)), drop = FALSE], 2, sum),
      apply(profiles_cc_genes[, rownames(subset(lig_seurat$Metadata,
                                                sample == "PBS")), drop = FALSE], 2, sum)
    )$p.value
  })
  df_irea$pval <- as.vector(scores_pvals)
  df_irea <- .add_padj(df_irea)

  df_irea$Cytokine <- rownames(df_irea)
  df_irea$Cytokine <- factor(df_irea$Cytokine,
                             levels = df_irea$Cytokine[order(df_irea$nlog10_padj)])
  df_irea$Celltype <- input_celltype
  df_irea
}
#' IREA polarization analysis for gene set input - rank sum test method.
#'
#' Performs a Wilcoxon rank-sum test for polarization-state enrichment when
#' the user input is a list of DEGs.
#'
#' @param degs           Character vector of DEGs.
#' @param input_celltype One of the reference cell types.
#' @param species        "mouse" (default) or "human".
#' @param data_dir       Directory holding `ireaPolarizationData/` and the
#'                       helper files.
#' @return data.frame with columns ES, pval, padj, nlog10_padj, Polarization,
#'         Celltype (rownames are polarization states).
PolarizationGeneSetEnrichmentScore <- function(degs, input_celltype,
                                               species = "mouse",
                                               data_dir = "dataFiles") {
  set.seed(0)
  .irea_check_celltype(input_celltype, .irea_celltypes())

  lig_seurat <- readRDS(file.path(data_dir, "ireaPolarizationData",
                                  paste0(input_celltype, ".RDS")))
  profiles_cc  <- lig_seurat$RNA_data
  metadata_cc  <- cbind(lig_seurat$Metadata, lig_seurat$Reductions)

  if (tolower(species) == "human") {
    profiles_cc <- .to_human(profiles_cc,
                             .read_data(file.path(data_dir, "ref_homolog_table.RData")))
  }

  # Annotate polarization states from subclusters.
  polarization_spreadsheet <- openxlsx::read.xlsx(
    file.path(data_dir, "list_map_subcluster_polarization.xlsx"))
  metadata_cc$polarization_name <- .mapvalues(
    paste0(input_celltype, "_", metadata_cc$subcluster),
    from = polarization_spreadsheet$Celltype_subcluster,
    to   = polarization_spreadsheet$Polarization,
    warn_missing = FALSE)

  degs_to_include   <- degs[degs %in% rownames(profiles_cc)]
  profiles_cc_genes <- profiles_cc[degs_to_include, , drop = FALSE]

  profiles_cc_agg <- stats::aggregate(t(profiles_cc_genes),
                                      by = list(metadata_cc$polarization_name), mean)
  rownames(profiles_cc_agg) <- profiles_cc_agg$Group.1
  profiles_cc_agg$Group.1   <- NULL

  # Keep only polarized subclusters (drop unpolarized "S01"/"S02" style ones).
  reference_samples <- setdiff(
    sort(unique(metadata_cc$polarization_name)),
    grep(paste0(input_celltype, "_S[0-9][0-9]"),
         unique(metadata_cc$polarization_name), value = TRUE))
  profiles_cc_agg <- profiles_cc_agg[reference_samples, , drop = FALSE]

  profile_cc_pbs     <- profiles_cc_genes[, rownames(subset(metadata_cc,
                                                            sample == "PBS")),
                                          drop = FALSE]
  profile_cc_pbs_agg <- apply(profile_cc_pbs, 1, mean)

  scores     <- apply(profiles_cc_agg, 1, sum)
  scores_pbs <- sum(profile_cc_pbs_agg)
  scores     <- scores - scores_pbs

  df_irea <- data.frame(ES = scores[reference_samples],
                        row.names = reference_samples)

  scores_pvals <- sapply(reference_samples, function(x) {
    stats::wilcox.test(
      apply(profiles_cc_genes[, rownames(subset(metadata_cc,
                                                polarization_name == x)),
                              drop = FALSE], 2, sum),
      apply(profiles_cc_genes[, rownames(subset(metadata_cc, sample == "PBS")),
                              drop = FALSE], 2, sum)
    )$p.value
  })
  df_irea$pval <- as.vector(scores_pvals)
  df_irea <- .add_padj(df_irea)

  df_irea$Polarization <- rownames(df_irea)
  df_irea$Celltype     <- input_celltype
  df_irea
}

## ---------------------------------------------------------------------------
## Gene-set enrichment (hypergeometric / Fisher's exact test)
## ---------------------------------------------------------------------------

#' IREA analysis for gene set input - Fisher's exact test method.
#'
#' Computes enrichment using the pathway over-representation (hypergeometric /
#' Fisher's exact) test against pre-computed cytokine signatures.
#'
#' @param degs           Character vector of DEGs.
#' @param input_celltype One of the reference cell types.
#' @param species        Accepted for interface compatibility; the signature
#'                       tables are mouse-based and `degs` is not remapped here.
#' @param data_dir       Directory holding the helper files
#'                       (`SuppTable3_CytokineSignatures.xlsx`,
#'                       `ref_expressed_genes_per_celltype.Rda`,
#'                       `irea_cytokine_list.xlsx`).
#' @return data.frame with columns Cytokine, ES, pval, padj, nlog10_padj,
#'         Celltype, ordered by p-value.
GeneSetEnrichmentHyperTest <- function(degs, input_celltype, species = "mouse",
                                       data_dir = "dataFiles") {
  set.seed(0)
  .irea_check_celltype(input_celltype, .irea_celltypes())

  ref_deg_sig_celltype <- openxlsx::read.xlsx(
    file.path(data_dir, "SuppTable3_CytokineSignatures.xlsx"),
    sheet = input_celltype)
  ref_expressed_genes <- .read_data(
    file.path(data_dir, "ref_expressed_genes_per_celltype.Rda"))
  ref_expressed_genes_celltype <- subset(ref_expressed_genes,
                                         celltype == input_celltype)

  samples <- setdiff(
    openxlsx::read.xlsx(file.path(data_dir, "irea_cytokine_list.xlsx"))$Cytokine_OriginalName,
    c("IL2+IL15", "IL2+IFNg"))

  res_pvals <- numeric()
  res_ess   <- numeric()

  for (ss in samples) {
    markers_ss <- subset(ref_deg_sig_celltype, Cytokine_Str == ss)

    num_overlap   <- length(intersect(degs, markers_ss$Gene))
    num_only_user <- length(degs) - num_overlap
    num_only_ref  <- nrow(markers_ss) - num_overlap
    num_neither   <- length(setdiff(ref_expressed_genes_celltype$genes_expressed,
                                    c(markers_ss$Gene, degs)))

    mat_test <- matrix(c(num_overlap, num_only_user,
                         num_only_ref, num_neither), nrow = 2)

    res_pvals <- c(res_pvals, stats::fisher.test(mat_test)$p.value)
    res_ess   <- c(res_ess, num_overlap / length(degs))
  }

  df_irea <- data.frame(Cytokine = samples, ES = res_ess, pval = res_pvals)
  df_irea <- .add_padj(df_irea)
  df_irea$Celltype <- input_celltype
  df_irea <- df_irea[order(df_irea$pval), ]

  cytokine_spreadsheet <- openxlsx::read.xlsx(
    file.path(data_dir, "irea_cytokine_list.xlsx"))
  df_irea$Cytokine <- .mapvalues(df_irea$Cytokine,
                                 from = cytokine_spreadsheet$Cytokine_OriginalName,
                                 to   = cytokine_spreadsheet$Cytokine_DisplayName,
                                 warn_missing = FALSE)
  df_irea
}

#' IREA polarization analysis for gene set input - Fisher's exact test method.
#'
#' Computes enrichment using the pathway over-representation (hypergeometric /
#' Fisher's exact) test against pre-computed polarization signatures.
#'
#' @param degs           Character vector of DEGs.
#' @param input_celltype One of the reference cell types.
#' @param species        Accepted for interface compatibility; the signature
#'                       tables are mouse-based and `degs` is not remapped here.
#' @param data_dir       Directory holding the helper files
#'                       (`SuppTable7_Polarization.xlsx`,
#'                       `celltype_list.xlsx`,
#'                       `ref_expressed_genes_per_celltype.Rda`).
#' @return data.frame with columns Polarization, ES, pval, padj, nlog10_padj,
#'         Celltype.
PolarizationGeneSetEnrichmentHyperTest <- function(degs, input_celltype,
                                                   species = "mouse",
                                                   data_dir = "dataFiles") {
  set.seed(0)
  .irea_check_celltype(input_celltype, .irea_celltypes())

  celltype_spreadsheet <- openxlsx::read.xlsx(
    file.path(data_dir, "celltype_list.xlsx"))
  input_celltype_display <- .mapvalues(input_celltype,
                                       from = celltype_spreadsheet$Celltype_OriginalName,
                                       to   = celltype_spreadsheet$Celltype_DisplayName,
                                       warn_missing = FALSE)

  ref_deg_sig_celltype <- openxlsx::read.xlsx(
    file.path(data_dir, "SuppTable7_Polarization.xlsx"),
    sheet = input_celltype_display)
  ref_expressed_genes <- .read_data(
    file.path(data_dir, "ref_expressed_genes_per_celltype.Rda"))
  ref_expressed_genes_celltype <- subset(ref_expressed_genes,
                                         celltype == input_celltype)

  polarization_states <- sort(unique(ref_deg_sig_celltype$Polarization))
  res_pvals <- numeric()
  res_ess   <- numeric()

  for (ss in polarization_states) {
    markers_ss <- subset(ref_deg_sig_celltype, Polarization == ss)

    num_overlap   <- length(intersect(degs, markers_ss$Gene))
    num_only_user <- length(degs) - num_overlap
    num_only_ref  <- nrow(markers_ss) - num_overlap
    num_neither   <- length(setdiff(ref_expressed_genes_celltype$genes_expressed,
                                    c(markers_ss$Gene, degs)))

    mat_test <- matrix(c(num_overlap, num_only_user,
                         num_only_ref, num_neither), nrow = 2)

    res_pvals <- c(res_pvals, stats::fisher.test(mat_test)$p.value)
    res_ess   <- c(res_ess, num_overlap / length(degs))
  }

  df_irea <- data.frame(Polarization = polarization_states,
                        ES = res_ess, pval = res_pvals)
  df_irea <- .add_padj(df_irea)
  df_irea$Celltype <- input_celltype
  df_irea
}

## ---------------------------------------------------------------------------
## Enrichment-score projection (transcriptome matrix input)
## ---------------------------------------------------------------------------

#' IREA analysis for transcriptome matrix input (cosine-similarity projection).
#'
#' Projects each input sample onto the cytokine reference panel using cosine
#' similarity, then tests whether the projections onto a cytokine's cells differ
#' from the projections onto control (PBS) cells (Wilcoxon rank-sum test).
#'
#' @param input_profile   Numeric matrix of gene expression, genes (rows) x
#'                        samples (columns), with rownames = gene symbols and
#'                        colnames = sample names.
#' @param input_celltype  One of the reference cell types.
#' @param genediff_cutoff Only genes whose mean expression differs from PBS by
#'                        more than this threshold are used (speeds things up).
#' @param species         "mouse" (default) or "human".
#' @param data_dir        Directory holding `ireaData/` and the helper files.
#' @return data.frame with columns Sample, Cytokine, pval, ES, padj, Celltype.
GetEnrichmentScoreProjection <- function(input_profile, input_celltype,
                                         genediff_cutoff = 0.25,
                                         species = "mouse",
                                         data_dir = "dataFiles") {
  set.seed(0)
  .irea_check_celltype(input_celltype, .irea_celltypes())

  lig_seurat_sub <- readRDS(file.path(data_dir, "ireaData",
                                      paste0(input_celltype, ".RDS")))

  cytokine_spreadsheet <- openxlsx::read.xlsx(
    file.path(data_dir, "irea_cytokine_list.xlsx"))
  lig_seurat_sub$sample <- .mapvalues(lig_seurat_sub$sample,
                                      from = cytokine_spreadsheet$Cytokine_OriginalName,
                                      to   = cytokine_spreadsheet$Cytokine_DisplayName,
                                      warn_missing = FALSE)
  lig_seurat_sub$Metadata$sample <- .mapvalues(lig_seurat_sub$Metadata$sample,
                                               from = cytokine_spreadsheet$Cytokine_OriginalName,
                                               to   = cytokine_spreadsheet$Cytokine_DisplayName,
                                               warn_missing = FALSE)

  profiles_cc <- as.matrix(lig_seurat_sub$RNA_data)
  metadata_cc <- lig_seurat_sub$Metadata

  homolog_table <- .read_data(file.path(data_dir, "ref_homolog_table.RData"))
  if (tolower(species) == "human") {
    profiles_cc    <- .to_human(profiles_cc, homolog_table)
    input_profile  <- .to_human(input_profile, homolog_table)
  }

  # Restrict to the genes shared between input and reference.
  genes_common <- intersect(rownames(input_profile), rownames(profiles_cc))
  profiles_cc  <- profiles_cc[genes_common, , drop = FALSE]
  input_profile <- input_profile[genes_common, , drop = FALSE]

  # Keep only genes that differ substantially from PBS in the reference.
  profiles_cc_agg <- stats::aggregate(t(profiles_cc),
                                      by = list(metadata_cc$sample), mean)
  rownames(profiles_cc_agg) <- profiles_cc_agg$Group.1
  profiles_cc_agg$Group.1   <- NULL
  gene_diff        <- apply(profiles_cc_agg, 2, function(x) max(x - x["PBS"]))
  genes_large_diff <- names(gene_diff)[gene_diff > genediff_cutoff]
  profiles_cc      <- profiles_cc[genes_large_diff, , drop = FALSE]
  input_profile    <- input_profile[genes_large_diff, , drop = FALSE]

  # Cosine similarity projection of input samples onto reference cells.
  dist_input_mat       <- cbind(input_profile, profiles_cc)
  projection_scores_raw <- .cosine_sim(dist_input_mat)
  n_input <- ncol(input_profile)
  projection_scores <- projection_scores_raw[seq_len(n_input),
                                             (n_input + 1):ncol(dist_input_mat),
                                             drop = FALSE]
  rownames(projection_scores) <- colnames(input_profile)
  colnames(projection_scores) <- colnames(profiles_cc)

  input_samples    <- colnames(input_profile)
  reference_samples <- setdiff(sort(unique(metadata_cc$sample)), "PBS")

  mat_pval <- matrix(NA, length(input_samples), length(reference_samples),
                     dimnames = list(input_samples, reference_samples))
  df_irea <- .melt_matrix(mat_pval)
  df_irea$ES <- NA
  names(df_irea) <- c("Sample", "Cytokine", "pval", "ES")

  for (ii in input_samples) {
    for (x in reference_samples) {
      cols_cytokine <- which(metadata_cc$sample == x)
      cols_pbs      <- which(metadata_cc$sample == "PBS")

      if (length(cols_cytokine) > 10 && length(cols_pbs) > 3) {
        test_res <- stats::wilcox.test(projection_scores[ii, cols_cytokine],
                                       projection_scores[ii, cols_pbs])
        pval     <- test_res$p.value
        meandiff <- mean(projection_scores[ii, cols_cytokine], na.rm = TRUE) -
                    mean(projection_scores[ii, cols_pbs],      na.rm = TRUE)
      } else {
        pval     <- NA
        meandiff <- NA
      }

      df_irea[df_irea$Sample == ii & df_irea$Cytokine == x, "pval"] <- pval
      df_irea[df_irea$Sample == ii & df_irea$Cytokine == x, "ES"]   <- meandiff
    }
  }

  df_irea$padj     <- stats::p.adjust(df_irea$pval, method = "fdr")
  df_irea$Celltype <- input_celltype
  df_irea$padj[is.na(df_irea$padj)] <- 1
  df_irea$ES[is.na(df_irea$ES)]     <- 0
  df_irea
}
#' IREA polarization analysis for transcriptome matrix input (projection).
#'
#' Projects each input sample onto the polarization-state reference panel using
#' cosine similarity, then tests whether projections onto a polarization state's
#' cells differ from projections onto control (PBS) cells (Wilcoxon test).
#'
#' @param input_profile   Numeric matrix of gene expression, genes (rows) x
#'                        samples (columns), with rownames = gene symbols.
#' @param input_celltype  One of the reference cell types.
#' @param genediff_cutoff Only genes whose mean expression differs from PBS by
#'                        more than this threshold are used (speeds things up).
#' @param species         "mouse" (default) or "human".
#' @param data_dir        Directory holding `ireaPolarizationData/` and the
#'                        helper files.
#' @return data.frame with columns Sample, Polarization, pval, ES, padj,
#'         Celltype.
PolarizationProjection <- function(input_profile, input_celltype,
                                   genediff_cutoff = 0.25, species = "mouse",
                                   data_dir = "dataFiles") {
  set.seed(0)
  .irea_check_celltype(input_celltype, .irea_celltypes())

  lig_seurat <- readRDS(file.path(data_dir, "ireaPolarizationData",
                                  paste0(input_celltype, ".RDS")))
  profiles_cc <- lig_seurat$RNA_data
  metadata_cc <- cbind(lig_seurat$Metadata, lig_seurat$Reductions)

  if (tolower(species) == "human") {
    profiles_cc <- .to_human(profiles_cc,
                             .read_data(file.path(data_dir, "ref_homolog_table.RData")))
  }

  # Annotate polarization states from subclusters.
  polarization_spreadsheet <- openxlsx::read.xlsx(
    file.path(data_dir, "list_map_subcluster_polarization.xlsx"))
  metadata_cc$polarization_name <- .mapvalues(
    paste0(input_celltype, "_", metadata_cc$subcluster),
    from = polarization_spreadsheet$Celltype_subcluster,
    to   = polarization_spreadsheet$Polarization,
    warn_missing = FALSE)

  # Restrict to shared genes.
  genes_common <- intersect(rownames(input_profile), rownames(profiles_cc))
  profiles_cc  <- profiles_cc[genes_common, , drop = FALSE]
  input_profile <- input_profile[genes_common, , drop = FALSE]

  # Keep only polarized subclusters (drop unpolarized "S01"/"S02" style ones).
  reference_samples <- setdiff(
    sort(unique(metadata_cc$polarization_name)),
    grep(paste0(input_celltype, "_S[0-9][0-9]"),
         unique(metadata_cc$polarization_name), value = TRUE))

  # Keep only genes that differ substantially from PBS in the reference.
  profiles_cc_agg <- stats::aggregate(t(profiles_cc),
                                      by = list(metadata_cc$polarization_name), mean)
  rownames(profiles_cc_agg) <- profiles_cc_agg$Group.1
  profiles_cc_agg$Group.1   <- NULL
  profiles_cc_agg <- profiles_cc_agg[reference_samples, , drop = FALSE]

  profile_cc_pbs     <- profiles_cc[, rownames(subset(metadata_cc,
                                                      sample == "PBS")),
                                    drop = FALSE]
  profile_cc_pbs_agg <- apply(profile_cc_pbs, 1, mean)

  gene_diff        <- apply(rbind(profiles_cc_agg, PBS = profile_cc_pbs_agg),
                            2, function(x) max(x - x["PBS"]))
  genes_large_diff <- names(gene_diff)[gene_diff > genediff_cutoff]
  profiles_cc      <- profiles_cc[genes_large_diff, , drop = FALSE]
  input_profile    <- input_profile[genes_large_diff, , drop = FALSE]

  # Cosine similarity projection of input samples onto reference cells.
  dist_input_mat        <- cbind(input_profile, profiles_cc)
  projection_scores_raw <- .cosine_sim(dist_input_mat)
  n_input <- ncol(input_profile)
  projection_scores <- projection_scores_raw[seq_len(n_input),
                                             (n_input + 1):ncol(dist_input_mat),
                                             drop = FALSE]
  rownames(projection_scores) <- colnames(input_profile)
  colnames(projection_scores) <- colnames(profiles_cc)

  input_samples <- colnames(input_profile)

  mat_pval <- matrix(NA, length(input_samples), length(reference_samples),
                     dimnames = list(input_samples, reference_samples))
  df_irea <- .melt_matrix(mat_pval)
  df_irea$ES <- NA
  names(df_irea) <- c("Sample", "Polarization", "pval", "ES")

  for (ii in input_samples) {
    for (x in reference_samples) {
      cols_state <- which(metadata_cc$polarization_name == x)
      cols_pbs   <- which(metadata_cc$sample == "PBS")

      if (length(cols_state) > 10) {
        test_res <- stats::wilcox.test(projection_scores[ii, cols_state],
                                       projection_scores[ii, cols_pbs])
        pval     <- test_res$p.value
        meandiff <- mean(projection_scores[ii, cols_state], na.rm = TRUE) -
                    mean(projection_scores[ii, cols_pbs],   na.rm = TRUE)
      } else {
        pval     <- NA
        meandiff <- NA
      }

      df_irea[df_irea$Sample == ii & df_irea$Polarization == x, "pval"] <- pval
      df_irea[df_irea$Sample == ii & df_irea$Polarization == x, "ES"]   <- meandiff
    }
  }

  df_irea$padj     <- stats::p.adjust(df_irea$pval, method = "fdr")
  df_irea$Celltype <- input_celltype
  df_irea$padj[is.na(df_irea$padj)] <- 1
  df_irea$ES[is.na(df_irea$ES)]     <- 0
  df_irea
}
## ---------------------------------------------------------------------------
## Ligand / receptor expression annotation
## ---------------------------------------------------------------------------

#' Create ligand expression column.
#'
#' Adds a `LigandExpressed` column ("Expressed"/"NotExpressed") to an IREA
#' result, indicating whether the cytokine ligand is expressed in any sample of
#' the input matrix.
#'
#' @param input_profile Numeric matrix of gene expression (genes x samples).
#' @param df_irea       IREA result data.frame to annotate (must have a
#'                      `Cytokine` column).
#' @param threshold     Expression cutoff used to call a gene "expressed".
#' @param species       "mouse" (default) or "human".
#' @param data_dir      Directory holding the gene-protein map
#'                      (`Fig4a-ExtFig22-gene-protein-map.xlsx`).
#' @return The input data.frame with an added `LigandExpressed` column.
AddLigandExpression <- function(input_profile, df_irea, threshold = 0.05,
                                species = "mouse", data_dir = "dataFiles") {
  cytokine_receptor_map <- openxlsx::read.xlsx(
    file.path(data_dir, "Fig4a-ExtFig22-gene-protein-map.xlsx"))

  cytokine_protein_list <- as.character(unique(df_irea$Cytokine))
  cytokine_protein_list <- cytokine_protein_list[!is.na(cytokine_protein_list)]

  ligandgene_colname <- if (tolower(species) == "human") {
    "Human.gene.symbol"
  } else {
    "Mouse.gene.symbol"
  }

  df_irea$LigandExpressed <- "NotExpressed"

  for (ii in cytokine_protein_list) {
    ligandgene_str <- cytokine_receptor_map[cytokine_receptor_map$Cytokine == ii,
                                            ligandgene_colname]
    ligandgene_str <- ligandgene_str[!is.na(ligandgene_str)]
    all_ligandgenes <- unlist(strsplit(ligandgene_str, ", "))

    any_ligandgene <- FALSE
    for (ll in all_ligandgenes) {
      if (ll %in% rownames(input_profile)) {
        ligandgene_ll_expressed <- any(input_profile[ll, ] > threshold)
        any_ligandgene <- any(any_ligandgene, ligandgene_ll_expressed)
      }
    }
    df_irea[df_irea$Cytokine == ii, "LigandExpressed"] <-
      ifelse(any_ligandgene, "Expressed", "NotExpressed")
  }
  df_irea
}

#' Create receptor expression column.
#'
#' Adds a `ReceptorExpressed` column ("Expressed"/"NotExpressed") to an IREA
#' result, indicating whether the cytokine's receptor genes are expressed in
#' the input matrix.
#'
#' @param input_profile Numeric matrix of gene expression (genes x samples).
#' @param df_irea       IREA result data.frame to annotate (must have a
#'                      `Cytokine` column).
#' @param threshold     Expression cutoff used to call a gene "expressed".
#' @param species       "mouse" (default) or "human".
#' @param data_dir      Directory holding the gene-protein map
#'                      (`Fig4a-ExtFig22-gene-protein-map.xlsx`).
#' @return The input data.frame with an added `ReceptorExpressed` column.
AddReceptorExpression <- function(input_profile, df_irea, threshold = 0.1,
                                  species = "mouse", data_dir = "dataFiles") {
  cytokine_receptor_map <- openxlsx::read.xlsx(
    file.path(data_dir, "Fig4a-ExtFig22-gene-protein-map.xlsx"))

  cytokine_protein_list <- as.character(unique(df_irea$Cytokine))
  cytokine_protein_list <- cytokine_protein_list[!is.na(cytokine_protein_list)]

  receptor_colname <- if (tolower(species) == "human") {
    "Human.main.receptor.gene(s)[Note.1]"
  } else {
    "Mouse.main.receptor.gene(s)[Note.1]"
  }

  df_irea$ReceptorExpressed <- "NotExpressed"

  for (ii in cytokine_protein_list) {
    receptor_str <- cytokine_receptor_map[cytokine_receptor_map$Cytokine == ii,
                                          receptor_colname]
    receptor_str <- receptor_str[!is.na(receptor_str)]
    all_receptors <- unlist(strsplit(receptor_str, "; "))

    any_receptor <- FALSE
    for (rr in all_receptors) {
      receptor_rr_genes <- unlist(strsplit(rr, ", "))
      if (all(receptor_rr_genes %in% rownames(input_profile))) {
        receptor_rr_expressed <- all(input_profile[receptor_rr_genes, ] > threshold)
        any_receptor <- any(any_receptor, receptor_rr_expressed)
      }
    }
    df_irea[df_irea$Cytokine == ii, "ReceptorExpressed"] <-
      ifelse(any_receptor, "Expressed", "NotExpressed")
  }
  df_irea
}

## ---------------------------------------------------------------------------
## Demo: synthetic reference data + end-to-end run
## ---------------------------------------------------------------------------

## Shared design for the synthetic demo dataset.
.demo_design <- function(n_genes = 80) {
  signatures <- list(
    Ifng = c("Ifng", "Cxcl9", "Cxcl10", "Irf1"),
    Il4  = c("Il4", "Il13", "Arg1", "Mrc1"),
    Il12 = c("Il12a", "Il12b", "Tbx21", "Stat4"),
    Tnfa = c("Tnfa", "Ccl2", "Ccl5", "Nfkb1"))
  background <- c("Actb", "Gapdh", "Hprt", "Rpl13a", "Tbp",
                  "Eef2", "Pgk1", "Ppia", "Rps18", "Ubc")
  sig_all <- unique(unlist(signatures))
  all_genes <- c(background, sig_all,
                 paste0("Gene", seq_len(n_genes - length(background) - length(sig_all))))
  all_genes <- all_genes[seq_len(min(n_genes, length(all_genes)))]

  list(signatures = signatures, background = background, all_genes = all_genes,
       celltype = "Macrophage",
       cytokines = c(Ifng = "IFNg", Il4 = "IL4", Il12 = "IL12", Tnfa = "TNFa"))
}

## Build a small synthetic reference dataset mirroring the app's data layout
## and return (invisibly) its directory.  This lets every function be run
## without the real reference data.
build_demo_data <- function(dir = NULL, seed = 1, n_genes = 80,
                            n_cells_per_cond = 40) {
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    stop("build_demo_data() needs the `openxlsx` package. ",
         "Install it with install.packages(\"openxlsx\").")
  }
  if (is.null(dir)) dir <- file.path(tempdir(), "irea_demo")
  set.seed(seed)

  dir.create(file.path(dir, "ireaData"), recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(dir, "ireaPolarizationData"),
             recursive = TRUE, showWarnings = FALSE)

  d  <- .demo_design(n_genes)
  ct <- d$celltype

  ## 1. cytokine name map
  cytokine_map <- data.frame(
    Cytokine_OriginalName = names(d$cytokines),
    Cytokine_DisplayName  = unname(d$cytokines),
    stringsAsFactors = FALSE)
  openxlsx::write.xlsx(cytokine_map, file.path(dir, "irea_cytokine_list.xlsx"))

  ## helper: expression matrix where each condition's signature genes are
  ## upregulated relative to a shared baseline.  `cond_labels` is a vector
  ## with one label per cell.
  .block_matrix <- function(cond_labels) {
    expr <- matrix(0, length(d$all_genes), length(cond_labels),
                   dimnames = list(d$all_genes, NULL))
    for (g in d$all_genes) {
      expr[g, ] <- stats::rnorm(length(cond_labels), mean = 2, sd = 0.5)
    }
    for (cond in names(d$signatures)) {
      idx <- which(cond_labels == cond)
      for (g in d$signatures[[cond]]) {
        expr[g, idx] <- stats::rnorm(length(idx), mean = 6, sd = 0.5)
      }
    }
    expr[expr < 0] <- 0
    expr
  }

  ## 2. cytokine reference (ireaData/{celltype}.RDS)
  sample_labels <- rep(c("PBS", names(d$signatures)), each = n_cells_per_cond)
  cell_names <- paste0(sample_labels, "_",
                       ave(seq_along(sample_labels), sample_labels,
                           FUN = seq_along))
  expr <- .block_matrix(sample_labels)
  colnames(expr) <- cell_names
  meta <- data.frame(sample = sample_labels, row.names = cell_names,
                     stringsAsFactors = FALSE)
  saveRDS(list(RNA_data = expr, Metadata = meta, sample = sample_labels),
          file.path(dir, "ireaData", paste0(ct, ".RDS")))

  ## 3. polarization reference (ireaPolarizationData/{celltype}.RDS)
  ##    PBS -> unpolarized subcluster S01; Ifng -> M1 (P01); Il4 -> M2 (P02).
  pol_conditions <- c("PBS", "Ifng", "Il4")
  pol_subcluster <- c("S01", "P01", "P02")
  pol_labels <- rep(pol_conditions, each = n_cells_per_cond)
  sub_labels <- rep(pol_subcluster, each = n_cells_per_cond)
  cell_names_p <- paste0(pol_labels, "_",
                         ave(seq_along(pol_labels), pol_labels, FUN = seq_along))

  expr_p <- matrix(0, length(d$all_genes), length(pol_labels),
                   dimnames = list(d$all_genes, NULL))
  for (g in d$all_genes) {
    expr_p[g, ] <- stats::rnorm(length(pol_labels), mean = 2, sd = 0.5)
  }
  for (cond in c("Ifng", "Il4")) {
    idx <- which(pol_labels == cond)
    for (g in d$signatures[[cond]]) {
      expr_p[g, idx] <- stats::rnorm(length(idx), mean = 6, sd = 0.5)
    }
  }
  expr_p[expr_p < 0] <- 0
  colnames(expr_p) <- cell_names_p
  meta_p <- data.frame(sample = pol_labels, row.names = cell_names_p,
                       stringsAsFactors = FALSE)
  red_p  <- data.frame(subcluster = sub_labels, row.names = cell_names_p,
                       stringsAsFactors = FALSE)
  saveRDS(list(RNA_data = expr_p, Metadata = meta_p, Reductions = red_p),
          file.path(dir, "ireaPolarizationData", paste0(ct, ".RDS")))

  ## 4. mouse -> human homolog table (identity for the demo)
  homolog <- data.frame(GeneSymbol1 = d$all_genes,
                        GeneSymbol2 = d$all_genes,
                        stringsAsFactors = FALSE)
  saveRDS(homolog, file.path(dir, "ref_homolog_table.RData"))

  ## 5. subcluster -> polarization-state map
  pol_map <- data.frame(
    Celltype_subcluster = c(paste0(ct, "_P01"), paste0(ct, "_P02")),
    Polarization = c("M1", "M2"), stringsAsFactors = FALSE)
  openxlsx::write.xlsx(pol_map,
                       file.path(dir, "list_map_subcluster_polarization.xlsx"))

  ## 6. cell type list
  openxlsx::write.xlsx(
    data.frame(Celltype_OriginalName = ct, Celltype_DisplayName = ct,
               stringsAsFactors = FALSE),
    file.path(dir, "celltype_list.xlsx"))

  ## 7. expressed genes per cell type
  ref_expressed <- data.frame(
    celltype = rep(ct, length(d$all_genes)),
    genes_expressed = d$all_genes, stringsAsFactors = FALSE)
  saveRDS(ref_expressed,
          file.path(dir, "ref_expressed_genes_per_celltype.Rda"))

  ## 8. cytokine signatures (Fisher's exact test reference)
  sig3 <- do.call(rbind, lapply(names(d$signatures), function(cn) {
    data.frame(Cytokine_Str = cn, Gene = d$signatures[[cn]],
               stringsAsFactors = FALSE)
  }))
  openxlsx::write.xlsx(stats::setNames(list(sig3), ct),
                       file.path(dir, "SuppTable3_CytokineSignatures.xlsx"))

  ## 9. polarization signatures (Fisher's exact test reference)
  sig7 <- rbind(
    data.frame(Polarization = "M1", Gene = d$signatures[["Ifng"]],
               stringsAsFactors = FALSE),
    data.frame(Polarization = "M2", Gene = d$signatures[["Il4"]],
               stringsAsFactors = FALSE))
  openxlsx::write.xlsx(stats::setNames(list(sig7), ct),
                       file.path(dir, "SuppTable7_Polarization.xlsx"))

  ## 10. gene-protein map (ligand / receptor annotation)
  gp_map <- data.frame(
    Cytokine = unname(d$cytokines),
    Mouse.gene.symbol = c("Ifng", "Il4", "Il12a, Il12b", "Tnfa"),
    Human.gene.symbol = c("IFNG", "IL4", "IL12A, IL12B", "TNF"),
    `Mouse.main.receptor.gene(s)[Note.1]` =
      c("Ifngr1, Ifngr2", "Il4ra, Il2rg", "Il12rb1, Il12rb2",
        "Tnfrsf1a, Tnfrsf1b"),
    `Human.main.receptor.gene(s)[Note.1]` =
      c("IFNGR1, IFNGR2", "IL4R, IL2RG", "IL12RB1, IL12RB2",
        "TNFRSF1A, TNFRSF1B"),
    check.names = FALSE, stringsAsFactors = FALSE)
  openxlsx::write.xlsx(gp_map,
                       file.path(dir, "Fig4a-ExtFig22-gene-protein-map.xlsx"))

  invisible(dir)
}

## Run every localized function end-to-end on synthetic data and print the
## results.  Returns (invisibly) a named list with all result objects.
run_irea_demo <- function(dir = NULL, seed = 1, verbose = TRUE) {
  dir <- build_demo_data(dir, seed = seed)
  if (verbose) cat("Demo reference data written to:", dir, "\n\n")

  d  <- .demo_design()
  ct <- d$celltype

  # Gene list: the IFNg signature plus a couple of housekeeping genes.
  degs <- c(d$signatures[["Ifng"]], "Actb", "Gapdh")
  results <- list()

  if (verbose) cat("== GeneSetEnrichmentScore (gene list, rank-sum) ==\n")
  results$gene_score <- GeneSetEnrichmentScore(degs, ct, data_dir = dir)
  if (verbose) print(results$gene_score[, c("Cytokine", "ES", "pval", "padj")])

  if (verbose) cat("\n== PolarizationGeneSetEnrichmentScore (gene list, rank-sum) ==\n")
  results$pol_score <- PolarizationGeneSetEnrichmentScore(degs, ct, data_dir = dir)
  if (verbose) print(results$pol_score[, c("Polarization", "ES", "pval", "padj")])

  if (verbose) cat("\n== GeneSetEnrichmentHyperTest (gene list, Fisher) ==\n")
  results$gene_hyper <- GeneSetEnrichmentHyperTest(degs, ct, data_dir = dir)
  if (verbose) print(results$gene_hyper[, c("Cytokine", "ES", "pval", "padj")])

  if (verbose) cat("\n== PolarizationGeneSetEnrichmentHyperTest (gene list, Fisher) ==\n")
  results$pol_hyper <- PolarizationGeneSetEnrichmentHyperTest(degs, ct, data_dir = dir)
  if (verbose) print(results$pol_hyper[, c("Polarization", "ES", "pval", "padj")])

  # Expression matrix: one IFNg-like and one IL4-like sample.
  input_profile <- matrix(2, length(d$all_genes), 2,
                          dimnames = list(d$all_genes,
                                          c("Sample_IFNg_like", "Sample_IL4_like")))
  input_profile[d$signatures[["Ifng"]], "Sample_IFNg_like"] <- 6
  input_profile[d$signatures[["Il4"]],  "Sample_IL4_like"]  <- 6

  if (verbose) cat("\n== GetEnrichmentScoreProjection (matrix, projection) ==\n")
  results$proj <- GetEnrichmentScoreProjection(input_profile, ct, data_dir = dir)
  if (verbose) {
    print(results$proj[results$proj$Sample == "Sample_IFNg_like",
                       c("Cytokine", "ES", "pval", "padj")])
  }

  if (verbose) cat("\n== PolarizationProjection (matrix, projection) ==\n")
  results$pol_proj <- PolarizationProjection(input_profile, ct, data_dir = dir)
  if (verbose) print(results$pol_proj[, c("Sample", "Polarization", "ES", "pval", "padj")])

  if (verbose) cat("\n== Ligand / receptor annotation (on projection result) ==\n")
  results$annotated <- AddLigandExpression(input_profile, results$proj, data_dir = dir)
  results$annotated <- AddReceptorExpression(input_profile, results$annotated,
                                             data_dir = dir)
  if (verbose) {
    print(unique(results$annotated[, c("Cytokine", "LigandExpressed",
                                       "ReceptorExpressed")]))
  }

  invisible(results)
}

