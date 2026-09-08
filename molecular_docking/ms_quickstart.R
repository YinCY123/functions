#!/usr/bin/env Rscript
# Quick start script for running MD simulations from Vina results

library(magrittr)

# Check if required packages are installed
required_packages <- c("magrittr", "fs", "glue", "purrr")
missing_packages <- required_packages[!sapply(required_packages, requireNamespace, quietly = TRUE)]

if (length(missing_packages) > 0) {
  cat("Installing missing packages:", paste(missing_packages, collapse = ", "), "\n")
  install.packages(missing_packages)
}

# Source the main functions
script_dir <- dirname(sys.frame(1)$ofile)
source(file.path(script_dir, "run_gromacs.R"))

# Parse command line arguments
args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  cat("Usage: Rscript md_quickstart.R <receptor.pdb> <docked.pdbqt> <output_dir> [options]\n")
  cat("\nOptions:\n")
  cat("  --md-length <ns>     Length of production MD (default: 10)\n")
  cat("  --temperature <K>    Temperature in Kelvin (default: 300)\n")
  cat("  --cpu <n>           Number of CPU threads (default: 4)\n")
  cat("  --gromacs <path>    Path to gmx binary (default: gmx)\n")
  cat("  --acpype <path>     Path to acpype binary (default: acpype)\n")
  cat("  --obabel <path>     Path to obabel binary (default: obabel)\n")
  cat("\nExample:\n")
  cat("  Rscript md_quickstart.R receptor.pdb docked.pdbqt md_output --cpu 8 --md-length 20\n")
  quit(status = 1)
}

receptor_pdb <- args[1]
docked_pdbqt <- args[2]
output_dir <- args[3]

# Default parameters
md_length <- 10
temperature <- 300
pressure <- 1.0
cpu <- 4
gromacs_bin <- "gmx"
acpype_bin <- "acpype"
obabel_bin <- "obabel"

# Parse optional arguments
i <- 4
while (i <= length(args)) {
  if (args[i] == "--md-length" && i < length(args)) {
    md_length <- as.numeric(args[i + 1])
    i <- i + 2
  } else if (args[i] == "--temperature" && i < length(args)) {
    temperature <- as.numeric(args[i + 1])
    i <- i + 2
  } else if (args[i] == "--cpu" && i < length(args)) {
    cpu <- as.integer(args[i + 1])
    i <- i + 2
  } else if (args[i] == "--gromacs" && i < length(args)) {
    gromacs_bin <- args[i + 1]
    i <- i + 2
  } else if (args[i] == "--acpype" && i < length(args)) {
    acpype_bin <- args[i + 1]
    i <- i + 2
  } else if (args[i] == "--obabel" && i < length(args)) {
    obabel_bin <- args[i + 1]
    i <- i + 2
  } else {
    cat("Unknown option:", args[i], "\n")
    i <- i + 1
  }
}

# Check if files exist
if (!file.exists(receptor_pdb)) {
  stop("Receptor PDB file not found: ", receptor_pdb)
}
if (!file.exists(docked_pdbqt)) {
  stop("Docked PDBQT file not found: ", docked_pdbqt)
}

# Print configuration
cat("\n=== MD Simulation Configuration ===\n")
cat("Receptor:     ", receptor_pdb, "\n")
cat("Ligand:       ", docked_pdbqt, "\n")
cat("Output:       ", output_dir, "\n")
cat("MD Length:    ", md_length, "ns\n")
cat("Temperature:  ", temperature, "K\n")
cat("CPU threads:  ", cpu, "\n")
cat("GROMACS:      ", gromacs_bin, "\n")
cat("ACPYPE:       ", acpype_bin, "\n")
cat("OpenBabel:    ", obabel_bin, "\n")
cat("===================================\n\n")

# Run MD simulation
tryCatch({
  prod_dir <- run_gromacs_md(
    receptor_pdb = receptor_pdb,
    docked_pdbqt = docked_pdbqt,
    output_dir = output_dir,
    gromacs_bin = gromacs_bin,
    acpype_bin = acpype_bin,
    obabel_bin = obabel_bin,
    md_length_ns = md_length,
    temperature = temperature,
    pressure = pressure,
    cpu = cpu
  )

  cat("\n=== Running trajectory analysis ===\n")
  analysis_results <- analyze_md(prod_dir, gromacs_bin = gromacs_bin)

  # Save results
  saveRDS(analysis_results, file.path(prod_dir, "analysis_results.rds"))

  cat("\n=== Simulation Complete ===\n")
  cat("Production MD directory: ", prod_dir, "\n")
  cat("Analysis files:\n")
  cat("  - RMSD:     ", analysis_results$rmsd, "\n")
  cat("  - RMSF:     ", analysis_results$rmsf, "\n")
  cat("  - H-bonds:  ", analysis_results$hbond, "\n")
  cat("  - Gyration: ", analysis_results$gyrate, "\n")
  cat("\nVisualize trajectory:\n")
  cat("  pymol", file.path(prod_dir, "md.gro"), file.path(prod_dir, "md.xtc"), "\n")

}, error = function(e) {
  cat("\n=== ERROR ===\n")
  cat("Simulation failed:", e$message, "\n")
  quit(status = 1)
})
