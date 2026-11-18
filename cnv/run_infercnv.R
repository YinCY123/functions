run_infercnv <- function(sces, 
    celltype_col = "celltype", 
    cells = NULL, 
    assay.type = "counts",
    out_dir = NULL, 

    num_cells = 50000, 

    EnsDb = "EnsDb.Hsapiens.v86",

    # infercnv args
    reference_cells = NULL, 
    max_cells_per_group = NULL, 
    min_max_counts_per_cell = c(100, +Inf), 
    chr_exclude = c("chrX", "chrY", "chrM"), 
    
    cutoff = 0.1, 
    cluster_by_groups = TRUE, 
    plot_steps = FALSE, 
    denoise = TRUE, 
    HMM = FALSE, 
    no_prelim_plot = TRUE, 
    png_res = 300, 
    ...){

    # loading required packages
    suppressPackageStartupMessages(library(magrittr))
    suppressPackageStartupMessages(library(rlang))
    suppressPackageStartupMessages(library(SingleCellExperiment))
    suppressPackageStartupMessages(library(qs2))
    suppressPackageStartupMessages(library(infercnv))

    # subset SingleCellExperiment
    if(is.null(cells)){
        cells <- sces[[celltype_col]] %>% unique
        sub <- sces
    }else{
        sub <- sces[, sces[[celltype_col]] %in% cells]
    }
    message(paste0("number of genes: ", nrow(sub), "; number of cells: ", ncol(sub), " after subset celltype."))


    # sample down if number of cells more than 50,000
    set.seed(101)
    if(ncol(sub) > num_cells){
        factors <- 1/(ncol(sub)/num_cells)
        sub <- sub[, sample(ncol(sub), ncol(sub)*factors)]
    }
    message(paste0("number of genes: ", nrow(sub), "; number of cells: ", ncol(sub), " after down sample."))

    # check reference cells
    if(is.null(reference_cells)){
        message("Please set reference cells...")
    }

    if(is.null(out_dir)){
        out_dir = getwd()
    }

    out_dir <- ifelse(grepl("/$", out_dir), out_dir, paste0(out_dir, "/"))


    # extract matrix
    mtx <- assay(sub, assay.type)
    message(paste0("number of genes: ", nrow(mtx), " and number of cells: ", ncol(mtx), " used for downstream analysis..."))

    # annotation data
    anno <- sub %>% colData %>% 
        as.data.frame %>% 
        # tibble::rownames_to_column("barcode")
        dplyr::select(!!sym(celltype_col))

    # gene order
    message("Using EnsDb to retrieve gene positions...")
    if(length(EnsDb) != 1L || !is.character(EnsDb) || is.na(EnsDb) || !nzchar(EnsDb)){
        stop("EnsDb must be the name of an installed EnsDb annotation package.", call. = FALSE)
    }
    if(!requireNamespace("ensembldb", quietly = TRUE)){
        stop("Package 'ensembldb' is required to retrieve gene coordinates.", call. = FALSE)
    }
    if(!requireNamespace(EnsDb, quietly = TRUE)){
        stop("EnsDb annotation package '", EnsDb, "' is not installed.", call. = FALSE)
    }
    ensdb <- getExportedValue(EnsDb, EnsDb)

    gene_order <- ensembldb::genes(ensdb, return.type = "DataFrame") %>%
        as.data.frame() %>%
        dplyr::filter(
            !is.na(gene_name),
            !is.na(seq_name),
            !is.na(gene_seq_start),
            !is.na(gene_seq_end),
            gene_name %in% rownames(mtx),
            !duplicated(gene_name)
        ) %>%
        dplyr::transmute(
            chromosome_name = seq_name,
            start_position = gene_seq_start,
            end_position = gene_seq_end,
            symbol = gene_name
        ) %>%
        tibble::column_to_rownames("symbol")
    if(nrow(gene_order) == 0L){
        stop("No genes in the expression matrix matched the selected EnsDb annotation.", call. = FALSE)
    }
    qs_save(gene_order, file = paste0(out_dir, "gene_order.qs2"))
    print(head(gene_order))

    message("create infercnv object...")
    obj <- CreateInfercnvObject(
        raw_counts_matrix = mtx, 
        gene_order_file = gene_order, 
        annotations_file = anno, 
        ref_group_names = reference_cells
    )

    message("run infercnv...")
    tmp <- infercnv::run(
        infercnv_obj = obj, 
        cutoff = cutoff, 
        out_dir = out_dir, 
        cluster_by_groups = cluster_by_groups, 
        plot_steps = plot_steps, 
        denoise = denoise, 
        HMM = HMM, 
        no_prelim_plot = no_prelim_plot, 
        png_res = png_res, 
        ...
    )
}
