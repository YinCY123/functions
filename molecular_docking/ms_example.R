# Example workflow: Vina docking followed by GROMACS MD simulation
library(magrittr)
library(fs)
library(stringr)

# Source the functions
source("run_vina.R")
source("run_gromacs.R")

# =============================================================================
# Part 1: Run Vina docking (from your existing workflow)
# =============================================================================

# Setup paths and run docking as before
# pdb_ids <- c("1iep", "4hg7")
# cids <- c("2244", "5090")
pdb_ids <- c("Entpd1", "Nos3", "Plat")

paths <- c("results/data/md/receptors/raw",
    "results/data/md/receptors/trimmed",
    "results/data/md/receptors/split_alt",
    "results/data/md/receptors/prepared",
    "results/data/md/ligands/raw",
    "results/data/md/ligands/mol2",
    "results/data/md/ligands/prepared",
    "results/data/md/configs",
    "results/data/md/docked")

dir_create(paths)

# ... (your existing docking code from run_md.R)

# =============================================================================
# Part 2: Convert docking results to MD simulations
# =============================================================================

# After docking completes, get all docked results
docked_files <- dir_ls("../results/data/md/docked", glob = "*.pdbqt")
docked_files <- dir_ls("../../../works/partime/2026/260821/results/data/ms", 
  type = "file", 
  regexp = "pdbqt$")

# For each docked complex, run MD simulation
for (i in seq_along(docked_files)) {
  docked_ligand <- docked_files[i]

  # Match receptor to ligand
  ligand_basename <- path_file(docked_ligand) %>%
    stringr::str_remove(".pdbqt")

  # Find corresponding receptor
  receptor_pdb <- dir_ls("../../../works/partime/2026/260821/results/data/md/receptors/split_alt",
                         regexp = str_extract(basename(docked_files[1]), "^[:alnum:]+"), 
                         type = "file", 
                         ignore.case = TRUE)

  # Create MD output directory
  md_output <- path("md_simulations", 
      path_file(receptor_pdb) %>% path_ext_remove(),
      ligand_basename)

  message(glue::glue("Running MD for: {path_file(docked_ligand)}"))

  # Run the MD simulation
  tryCatch({
    prod_dir <- run_gromacs_md(
      receptor_pdb = receptor_pdb,
      docked_pdbqt = docked_ligand,
      output_dir = md_output,
      gromacs_bin = "/usr/local/gromacs/bin/gmx",           # or full path
      acpype_bin = "/home/yincy/miniconda3/envs/biopy/bin/acpype",         # or full path
      obabel_bin = "/usr/local/bin/obabel",         # or full path
      md_length_ns = 10,             # 10 ns production run
      temperature = 300,             # 300 K
      pressure = 1.0,                # 1 bar
      cpu = 8                        # number of threads
    )

    # Analyze the trajectory
    message("Analyzing MD trajectory...")
    analysis_results <- analyze_md(prod_dir, gromacs_bin = "gmx")

    # Save analysis info
    saveRDS(analysis_results, path(prod_dir, "analysis_results.rds"))

    message(glue::glue("MD simulation completed: {prod_dir}"))

  }, error = function(e) {
    message(glue::glue("Error in MD for {path_file(docked_ligand)}: {e$message}"))
  })
}

# =============================================================================
# Part 3: Compare multiple MD simulations
# =============================================================================

#' Read GROMACS XVG file
#' @param xvg_file Path to XVG file
#' @return data.frame with time and value columns
read_xvg <- function(xvg_file) {
  lines <- readLines(xvg_file)
  data_lines <- lines[!grepl("^[@#]", lines)]

  data <- read.table(text = data_lines,
                     col.names = c("time", "value"))
  return(data)
}

#' Plot RMSD comparison across multiple MD runs
plot_rmsd_comparison <- function(md_dirs, labels = NULL) {
  library(ggplot2)

  if (is.null(labels)) {
    labels <- basename(md_dirs)
  }

  # Collect all RMSD data
  rmsd_data <- purrr::map2_dfr(md_dirs, labels, function(md_dir, label) {
    rmsd_file <- path(md_dir, "rmsd.xvg")
    if (file_exists(rmsd_file)) {
      df <- read_xvg(rmsd_file)
      df$system <- label
      return(df)
    }
    return(NULL)
  })

  # Plot
  p <- ggplot(rmsd_data, aes(x = time, y = value, color = system)) +
    geom_line(linewidth = 0.8) +
    labs(x = "Time (ns)",
         y = "RMSD (nm)",
         title = "Backbone RMSD Comparison",
         color = "System") +
    theme_minimal() +
    theme(legend.position = "bottom")

  return(p)
}

# Example: Compare RMSD across all simulations
md_prod_dirs <- dir_ls("md_simulations",
                       recurse = TRUE,
                       type = "directory",
                       glob = "*/production")

if (length(md_prod_dirs) > 0) {
  p <- plot_rmsd_comparison(md_prod_dirs)
  ggsave("rmsd_comparison.png", p, width = 10, height = 6, dpi = 300)
  message("RMSD comparison plot saved: rmsd_comparison.png")
}

# =============================================================================
# Part 4: Extract binding free energy (MM-PBSA or similar)
# =============================================================================

#' Calculate binding free energy using gmx energy
#' Note: This is a simplified approach. For accurate binding free energy,
#' use gmx_MMPBSA or g_mmpbsa tools
calculate_interaction_energy <- function(prod_dir, gromacs_bin = "gmx") {
  md_edr <- path(prod_dir, "md.edr")
  md_tpr <- path(prod_dir, "md.tpr")

  # Extract Coulomb and LJ interaction energies
  energy_xvg <- path(prod_dir, "interaction_energy.xvg")

  # Select energy terms (typically 11 for Coul-SR and 12 for LJ-SR)
  system2(gromacs_bin,
          args = c("energy",
                   "-f", md_edr,
                   "-o", energy_xvg),
          input = "Coul-SR:Protein-LIG\nLJ-SR:Protein-LIG\n0\n",
          stdout = TRUE,
          stderr = TRUE)

  return(energy_xvg)
}

# Example usage for interaction energy calculation
# for (prod_dir in md_prod_dirs) {
#   tryCatch({
#     energy_file <- calculate_interaction_energy(prod_dir)
#     message(glue::glue("Interaction energy calculated: {energy_file}"))
#   }, error = function(e) {
#     message(glue::glue("Error calculating energy for {prod_dir}: {e$message}"))
#   })
# }
