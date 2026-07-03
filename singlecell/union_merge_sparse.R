library(Matrix)

union_merge_sparse <- function(matrix_list) {
  # 1. Generate the absolute union of all unique row and column names
  all_rows <- unique(unlist(lapply(matrix_list, rownames)))
  all_cols <- unique(unlist(lapply(matrix_list, colnames)))
  
  # 2. Extract and translate triplets safely using TsparseMatrix standards
  global_triplets <- lapply(matrix_list, function(m) {
    # Coerce to generic T-representation to satisfy modern Matrix package API
    t_mat <- as(m, "TsparseMatrix")
    
    # Extract structural 1-indexed triplets safely via summary()
    df_triplet <- summary(t_mat)
    
    # Map old local index strings onto the new global layout coordinates
    new_i <- match(rownames(m)[df_triplet$i], all_rows)
    new_j <- match(colnames(m)[df_triplet$j], all_cols)
    
    data.frame(i = new_i, j = new_j, x = df_triplet$x)
  })
  
  # 3. Flatten the coordinate items into a single data frame
  combined <- do.call(rbind, global_triplets)
  
  # 4. Construct the unified master sparse matrix
  # CRITICAL FIX: 'dims' must be a standard vector c(), NOT a list()
  sparseMatrix(
    i = combined$i,
    j = combined$j,
    x = combined$x,
    dims = c(length(all_rows), length(all_cols)), 
    dimnames = list(all_rows, all_cols)
  )
}
