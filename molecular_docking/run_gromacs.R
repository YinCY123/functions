Sys.setenv(PATH = paste("/usr/local/gromacs/bin", Sys.getenv("PATH"), sep = ":"))
library(magrittr)
library(fs)
library(glue)
library(purrr)

#' Run GROMACS MD simulation from Vina docking results
#'
#' @param receptor_pdb Path to receptor PDB file
#' @param docked_pdbqt Path to docked ligand PDBQT file (Vina output)
#' @param output_dir Directory for MD simulation outputs
#' @param gromacs_bin Path to GROMACS binaries (default: system path)
#' @param acpype_bin Path to ACPYPE for ligand parameterization
#' @param obabel_bin Path to OpenBabel binary
#' @param md_length_ns Length of production MD in nanoseconds (default: 10)
#' @param temperature Temperature in Kelvin (default: 300)
#' @param pressure Pressure in bar (default: 1.0)
#' @param cpu Number of CPU threads to use
#' @return Path to production MD outputs
run_gromacs_md <- function(receptor_pdb,
                           docked_pdbqt,
                           output_dir,
                           gromacs_bin = "gmx",
                           acpype_bin = "acpype",
                           obabel_bin = "obabel",
                           md_length_ns = 10,
                           temperature = 300,
                           pressure = 1.0,
                           cpu = 4) {

  # Validate inputs
  if (!file_exists(receptor_pdb)) {
    stop("Receptor PDB file not found: ", receptor_pdb)
  }
  if (!file_exists(docked_pdbqt)) {
    stop("Docked PDBQT file not found: ", docked_pdbqt)
  }

  # Create directory structure
  dir_create(output_dir)
  prep_dir <- path(output_dir, "prep")
  topol_dir <- path(output_dir, "topol")
  solvate_dir <- path(output_dir, "solvate")
  minimize_dir <- path(output_dir, "minimize")
  equil_dir <- path(output_dir, "equilibrate")
  prod_dir <- path(output_dir, "production")

  walk(c(prep_dir, topol_dir, solvate_dir, minimize_dir, equil_dir, prod_dir),
       dir_create)

  ligand_name <- path_ext_remove(path_file(docked_pdbqt))

  message("=== Step 1: Converting PDBQT to PDB ===")
  # Extract best pose from Vina output
  ligand_pdb <- path(prep_dir, glue("{ligand_name}.pdb"))
  convert_pdbqt_to_pdb(docked_pdbqt, ligand_pdb)

  message("=== Step 2: Parameterizing ligand with ACPYPE ===")
  ligand_mol2 <- path(prep_dir, glue("{ligand_name}.mol2"))

  # Convert to MOL2 with hydrogens
  system2(obabel_bin,
          args = c(ligand_pdb,
                   "-O", ligand_mol2,
                   "-h"),
          stdout = TRUE,
          stderr = TRUE)

  # Run ACPYPE for GAFF parameterization.
  # ACPYPE writes its output into the current working directory, so it must run
  # from prep_dir. Pass only the basename to `-i` (the relative path computed
  # above no longer resolves after setwd()), and restore the working directory
  # afterwards so the relative paths used by the rest of the workflow stay valid.
  old_wd <- getwd()
  on.exit(setwd(old_wd), add = TRUE)
  setwd(prep_dir)
  system2(acpype_bin,
          args = c("-i", glue("{ligand_name}.mol2"),
                   "-n", "0",
                   "-o", "gmx",
                   "-b", ligand_name),
          stdout = TRUE,
          stderr = TRUE)
  setwd(old_wd)

  # Move topology files
  acpype_dir <- path(prep_dir, glue("{ligand_name}.acpype"))
  file_copy(path(acpype_dir, glue("{ligand_name}_GMX.gro")),
            path(prep_dir, "ligand.gro"),
            overwrite = TRUE)
  # Copy the moleculetype definition (.itp), not the standalone .top.
  file_copy(path(acpype_dir, glue("{ligand_name}_GMX.itp")),
            path(topol_dir, "ligand.itp"),
            overwrite = TRUE)

  message("=== Step 3: Preparing protein topology ===")
  protein_gro <- path(prep_dir, "protein.gro")
  protein_top <- path(topol_dir, "protein.top")

  # Generate protein topology (AMBER99SB-ILDN)
  # Write the position-restraint file next to the topology (the topology
  # includes "posre.itp" relative to its own directory).
  posre_itp <- path(topol_dir, "posre.itp")
  system2(gromacs_bin,
          args = c("pdb2gmx",
                   "-f", receptor_pdb,
                   "-o", protein_gro,
                   "-p", protein_top,
                   "-i", posre_itp,
                   "-ignh",
                   "-ff", "amber99sb-ildn",
                   "-water", "tip3p"),
          input = "1\n1\n",  # Force field and water model selection
          stdout = TRUE,
          stderr = TRUE)

  message("=== Step 4: Combining protein and ligand ===")
  complex_gro <- path(prep_dir, "complex.gro")
  combine_structures(protein_gro, path(prep_dir, "ligand.gro"), complex_gro)

  # Create system topology
  create_system_topology(topol_dir, protein_top)

  message("=== Step 5: Defining simulation box ===")
  box_gro <- path(solvate_dir, "box.gro")
  system2(gromacs_bin,
          args = c("editconf",
                   "-f", complex_gro,
                   "-o", box_gro,
                   "-c",
                   "-d", "1.0",
                   "-bt", "dodecahedron"),
          stdout = TRUE,
          stderr = TRUE)

  message("=== Step 6: Solvating the system ===")
  solvated_gro <- path(solvate_dir, "solvated.gro")
  system2(gromacs_bin,
          args = c("solvate",
                   "-cp", box_gro,
                   "-cs", "spc216.gro",
                   "-o", solvated_gro,
                   "-p", path(topol_dir, "topol.top")),
          stdout = TRUE,
          stderr = TRUE)

  message("=== Step 7: Adding ions for neutralization ===")
  ions_mdp <- path(solvate_dir, "ions.mdp")
  write_ions_mdp(ions_mdp)

  ions_tpr <- path(solvate_dir, "ions.tpr")
  system2(gromacs_bin,
          args = c("grompp",
                   "-f", ions_mdp,
                   "-c", solvated_gro,
                   "-p", path(topol_dir, "topol.top"),
                   "-o", ions_tpr,
                   "-maxwarn", "2"),
          stdout = TRUE,
          stderr = TRUE)

  system_gro <- path(solvate_dir, "system.gro")
  system2(gromacs_bin,
          args = c("genion",
                   "-s", ions_tpr,
                   "-o", system_gro,
                   "-p", path(topol_dir, "topol.top"),
                   "-pname", "NA",
                   "-nname", "CL",
                   "-neutral",
                   "-conc", "0.15"),
          input = "SOL\n",
          stdout = TRUE,
          stderr = TRUE)

  message("=== Step 8: Energy minimization ===")
  em_mdp <- path(minimize_dir, "em.mdp")
  write_em_mdp(em_mdp)

  em_tpr <- path(minimize_dir, "em.tpr")
  system2(gromacs_bin,
          args = c("grompp",
                   "-f", em_mdp,
                   "-c", system_gro,
                   "-p", path(topol_dir, "topol.top"),
                   "-o", em_tpr,
                   "-maxwarn", "2"),
          stdout = TRUE,
          stderr = TRUE)

  system2(gromacs_bin,
          args = c("mdrun",
                   "-v",
                   "-deffnm", path(minimize_dir, "em"),
                   "-nt", cpu),
          stdout = TRUE,
          stderr = TRUE)

  message("=== Step 9: NVT equilibration (100 ps) ===")
  nvt_mdp <- path(equil_dir, "nvt.mdp")
  write_nvt_mdp(nvt_mdp, temperature)

  nvt_tpr <- path(equil_dir, "nvt.tpr")
  system2(gromacs_bin,
          args = c("grompp",
                   "-f", nvt_mdp,
                   "-c", path(minimize_dir, "em.gro"),
                   "-r", path(minimize_dir, "em.gro"),
                   "-p", path(topol_dir, "topol.top"),
                   "-o", nvt_tpr,
                   "-maxwarn", "2"),
          stdout = TRUE,
          stderr = TRUE)

  system2(gromacs_bin,
          args = c("mdrun",
                   "-deffnm", path(equil_dir, "nvt"),
                   "-nt", cpu),
          stdout = TRUE,
          stderr = TRUE)

  message("=== Step 10: NPT equilibration (100 ps) ===")
  npt_mdp <- path(equil_dir, "npt.mdp")
  write_npt_mdp(npt_mdp, temperature, pressure)

  npt_tpr <- path(equil_dir, "npt.tpr")
  system2(gromacs_bin,
          args = c("grompp",
                   "-f", npt_mdp,
                   "-c", path(equil_dir, "nvt.gro"),
                   "-r", path(minimize_dir, "em.gro"),
                   "-t", path(equil_dir, "nvt.cpt"),
                   "-p", path(topol_dir, "topol.top"),
                   "-o", npt_tpr,
                   "-maxwarn", "2"),
          stdout = TRUE,
          stderr = TRUE)

  system2(gromacs_bin,
          args = c("mdrun",
                   "-deffnm", path(equil_dir, "npt"),
                   "-nt", cpu),
          stdout = TRUE,
          stderr = TRUE)

  message(glue("=== Step 11: Production MD ({md_length_ns} ns) ==="))
  md_mdp <- path(prod_dir, "md.mdp")
  nsteps <- as.integer(round(md_length_ns * 500000))  # 2 fs timestep; keep integer to avoid "5e+06" scientific notation in the .mdp
  write_production_mdp(md_mdp, nsteps, temperature, pressure)

  md_tpr <- path(prod_dir, "md.tpr")
  system2(gromacs_bin,
          args = c("grompp",
                   "-f", md_mdp,
                   "-c", path(equil_dir, "npt.gro"),
                   "-t", path(equil_dir, "npt.cpt"),
                   "-p", path(topol_dir, "topol.top"),
                   "-o", md_tpr,
                   "-maxwarn", "2"),
          stdout = TRUE,
          stderr = TRUE)

  system2(gromacs_bin,
          args = c("mdrun",
                   "-deffnm", path(prod_dir, "md"),
                   "-nt", cpu),
          stdout = TRUE,
          stderr = TRUE)

  message("=== MD Simulation Complete ===")
  message(glue("Results are in: {prod_dir}"))

  return(prod_dir)
}


#' Convert PDBQT to PDB format
convert_pdbqt_to_pdb <- function(pdbqt_file, output_pdb) {
  lines <- readLines(pdbqt_file)

  # Extract first model (best pose)
  model_start <- which(grepl("^MODEL", lines))[1]
  model_end <- which(grepl("^ENDMDL", lines))[1]

  if (is.na(model_start)) {
    # No MODEL record, process entire file
    pdb_lines <- lines[grepl("^ATOM|^HETATM", lines)]
  } else {
    pdb_lines <- lines[(model_start+1):(model_end-1)]
    pdb_lines <- pdb_lines[grepl("^ATOM|^HETATM", pdb_lines)]
  }

  # Remove charge columns (keep only first 66 characters)
  pdb_lines <- substr(pdb_lines, 1, 66)

  writeLines(c(pdb_lines, "END"), output_pdb)
}


#' Combine protein and ligand structures
combine_structures <- function(protein_gro, ligand_gro, output_gro) {
  protein_lines <- readLines(protein_gro)
  ligand_lines <- readLines(ligand_gro)

  # Remove last line (box) from protein, skip first 2 lines from ligand
  protein_atoms <- protein_lines[1:(length(protein_lines)-1)]
  ligand_atoms <- ligand_lines[3:(length(ligand_lines)-1)]
  box_line <- protein_lines[length(protein_lines)]

  combined <- c(protein_atoms, ligand_atoms, box_line)

  # Update total atom count
  total_atoms <- length(protein_atoms) + length(ligand_atoms) - 2
  combined[2] <- as.character(total_atoms)

  writeLines(combined, output_gro)
}


#' Create system topology file
create_system_topology <- function(topol_dir, protein_top) {
  # pdb2gmx writes a standalone topology (protein.top) that already contains the
  # forcefield include, the protein moleculetype, water/ion includes and its own
  # [ system ]/[ molecules ] sections. Reuse the protein body and only replace
  # the trailing [ system ]/[ molecules ] sections with the merged complex.
  protein_lines <- readLines(protein_top)

  system_idx <- grep("^\\[ system \\]", protein_lines)[1]
  if (is.na(system_idx)) {
    stop("Could not find [ system ] section in protein topology: ", protein_top)
  }
  protein_body <- protein_lines[seq_len(system_idx - 1)]

  # pdb2gmx writes the position-restraint include path exactly as passed to
  # `-i` (here a workspace-relative path like ./gromacs_outs/topol/posre.itp).
  # GROMACS resolves `#include` relative to the directory of the topology file
  # itself (topol_dir), so a bare `posre.itp` is the correct reference.
  # Normalize it so the `-DPOSRES` equilibration stages can find the file.
  protein_body <- gsub(
    '^#include[[:space:]]+"[^"]*posre\\.itp"',
    '#include "posre.itp"',
    protein_body
  )

  # Keep the protein molecule listing (handles single- or multi-chain proteins).
  mol_sec <- grep("^\\[ molecules \\]", protein_lines)[1]
  if (is.na(mol_sec)) {
    stop("Could not find [ molecules ] section in protein topology: ", protein_top)
  }
  mol_entries <- protein_lines[(mol_sec + 1):length(protein_lines)]
  mol_entries <- mol_entries[!grepl("^\\s*;", mol_entries)]
  mol_entries <- trimws(mol_entries[nzchar(trimws(mol_entries))])

  # Insert the ligand moleculetype include right after the forcefield include.
  ff_idx <- grep('^#include "amber99sb-ildn.ff/forcefield.itp"', protein_body)[1]
  if (is.na(ff_idx)) {
    stop("Could not find forcefield include in protein topology: ", protein_top)
  }
  protein_body <- append(protein_body,
                         c("#include \"ligand.itp\"", ""),
                         after = ff_idx)

  # Read the ligand moleculetype name actually written by ACPYPE.
  ligand_itp_lines <- readLines(path(topol_dir, "ligand.itp"))
  lmt <- grep("^\\[ moleculetype \\]", ligand_itp_lines)[1]
  if (is.na(lmt)) {
    stop("Could not find [ moleculetype ] section in ligand.itp")
  }
  ligand_moltype <- strsplit(trimws(ligand_itp_lines[lmt + 2]), "\\s+")[[1]][1]

  topol_content <- c(
    "; System topology file",
    protein_body,
    "",
    "[ system ]",
    "; Name",
    "Protein-Ligand Complex",
    "",
    "[ molecules ]",
    "; Compound        #mols",
    mol_entries,
    paste0(ligand_moltype, "     1")
  )

  writeLines(topol_content, path(topol_dir, "topol.top"))
}


# MDP file writers
write_ions_mdp <- function(output_file) {
  content <- c(
    "; ions.mdp - used for generating the input for genion",
    "integrator  = steep",
    "emtol       = 1000.0",
    "emstep      = 0.01",
    "nsteps      = 50000",
    "nstlist     = 1",
    "cutoff-scheme = Verlet",
    "ns_type     = grid",
    "coulombtype = cutoff",
    "rcoulomb    = 1.0",
    "rvdw        = 1.0",
    "pbc         = xyz"
  )
  writeLines(content, output_file)
}

write_em_mdp <- function(output_file) {
  content <- c(
    "; em.mdp - Energy minimization",
    "integrator  = steep",
    "emtol       = 1000.0",
    "emstep      = 0.01",
    "nsteps      = 50000",
    "nstlist     = 10",
    "cutoff-scheme = Verlet",
    "ns_type     = grid",
    "coulombtype = PME",
    "rcoulomb    = 1.0",
    "rvdw        = 1.0",
    "pbc         = xyz"
  )
  writeLines(content, output_file)
}

write_nvt_mdp <- function(output_file, temperature) {
  content <- c(
    "; nvt.mdp - NVT equilibration",
    "define      = -DPOSRES",
    "integrator  = md",
    "nsteps      = 50000",
    "dt          = 0.002",
    "nstxout     = 500",
    "nstvout     = 500",
    "nstenergy   = 500",
    "nstlog      = 500",
    "continuation = no",
    "constraint_algorithm = lincs",
    "constraints = h-bonds",
    "cutoff-scheme = Verlet",
    "ns_type     = grid",
    "nstlist     = 10",
    "rcoulomb    = 1.0",
    "rvdw        = 1.0",
    "coulombtype = PME",
    "pme_order   = 4",
    "fourierspacing = 0.16",
    "tcoupl      = V-rescale",
    "tc-grps     = Protein non-Protein",
    glue("tau_t       = 0.1   0.1"),
    glue("ref_t       = {temperature}   {temperature}"),
    "pcoupl      = no",
    "pbc         = xyz",
    "DispCorr    = EnerPres",
    "gen_vel     = yes",
    glue("gen_temp    = {temperature}"),
    "gen_seed    = -1"
  )
  writeLines(content, output_file)
}

write_npt_mdp <- function(output_file, temperature, pressure) {
  content <- c(
    "; npt.mdp - NPT equilibration",
    "define      = -DPOSRES",
    "integrator  = md",
    "nsteps      = 50000",
    "dt          = 0.002",
    "nstxout     = 500",
    "nstvout     = 500",
    "nstenergy   = 500",
    "nstlog      = 500",
    "continuation = yes",
    "constraint_algorithm = lincs",
    "constraints = h-bonds",
    "cutoff-scheme = Verlet",
    "ns_type     = grid",
    "nstlist     = 10",
    "rcoulomb    = 1.0",
    "rvdw        = 1.0",
    "coulombtype = PME",
    "pme_order   = 4",
    "fourierspacing = 0.16",
    "tcoupl      = V-rescale",
    "tc-grps     = Protein non-Protein",
    glue("tau_t       = 0.1   0.1"),
    glue("ref_t       = {temperature}   {temperature}"),
    "pcoupl      = Parrinello-Rahman",
    "pcoupltype  = isotropic",
    "tau_p       = 2.0",
    glue("ref_p       = {pressure}"),
    "compressibility = 4.5e-5",
    "refcoord_scaling = com",
    "pbc         = xyz",
    "DispCorr    = EnerPres",
    "gen_vel     = no"
  )
  writeLines(content, output_file)
}

write_production_mdp <- function(output_file, nsteps, temperature, pressure) {
  content <- c(
    "; md.mdp - Production MD",
    "integrator  = md",
    glue("nsteps      = {nsteps}"),
    "dt          = 0.002",
    "nstxout     = 5000",
    "nstvout     = 5000",
    "nstxout-compressed = 5000",
    "compressed-x-grps = System",
    "nstenergy   = 5000",
    "nstlog      = 5000",
    "continuation = yes",
    "constraint_algorithm = lincs",
    "constraints = h-bonds",
    "cutoff-scheme = Verlet",
    "ns_type     = grid",
    "nstlist     = 10",
    "rcoulomb    = 1.0",
    "rvdw        = 1.0",
    "coulombtype = PME",
    "pme_order   = 4",
    "fourierspacing = 0.16",
    "tcoupl      = V-rescale",
    "tc-grps     = Protein non-Protein",
    glue("tau_t       = 0.1   0.1"),
    glue("ref_t       = {temperature}   {temperature}"),
    "pcoupl      = Parrinello-Rahman",
    "pcoupltype  = isotropic",
    "tau_p       = 2.0",
    glue("ref_p       = {pressure}"),
    "compressibility = 4.5e-5",
    "pbc         = xyz",
    "DispCorr    = EnerPres",
    "gen_vel     = no"
  )
  writeLines(content, output_file)
}


#' Analyze MD trajectory
#'
#' @param md_dir Production MD directory
#' @param gromacs_bin Path to GROMACS binary
#' @return List of analysis results
analyze_md <- function(md_dir, gromacs_bin = "gmx") {
  md_tpr <- path(md_dir, "md.tpr")
  md_xtc <- path(md_dir, "md.xtc")

  results <- list()

  # RMSD analysis
  message("Calculating RMSD...")
  rmsd_xvg <- path(md_dir, "rmsd.xvg")
  system2(gromacs_bin,
          args = c("rms",
                   "-s", md_tpr,
                   "-f", md_xtc,
                   "-o", rmsd_xvg,
                   "-tu", "ns"),
          input = "Backbone\nBackbone\n",
          stdout = TRUE,
          stderr = TRUE)
  results$rmsd <- rmsd_xvg

  # RMSF analysis
  message("Calculating RMSF...")
  rmsf_xvg <- path(md_dir, "rmsf.xvg")
  system2(gromacs_bin,
          args = c("rmsf",
                   "-s", md_tpr,
                   "-f", md_xtc,
                   "-o", rmsf_xvg,
                   "-res"),
          input = "Backbone\n",
          stdout = TRUE,
          stderr = TRUE)
  results$rmsf <- rmsf_xvg

  # Hydrogen bonds
  message("Analyzing hydrogen bonds...")
  hbond_xvg <- path(md_dir, "hbond.xvg")
  # Use the legacy hbond tool. The new `gmx hbond` (GROMACS 2024+) determines
  # donors/acceptors by ELEMENT, but ACPYPE's GAFF ligand atom types (e.g.
  # "os", "oh", "c3") are not mapped to elements by GROMACS, so the ligand ends
  # up with 0 donors and 0 acceptors and hbond aborts. hbond-legacy uses
  # atom-name/atom-type-based detection, which works for GAFF ligands.
  system2(gromacs_bin,
          args = c("hbond-legacy",
                   "-s", md_tpr,
                   "-f", md_xtc,
                   "-num", hbond_xvg),
          input = "Protein\nOther\n",
          stdout = TRUE,
          stderr = TRUE)
  results$hbond <- hbond_xvg

  # Radius of gyration
  message("Calculating radius of gyration...")
  gyrate_xvg <- path(md_dir, "gyrate.xvg")
  system2(gromacs_bin,
          args = c("gyrate",
                   "-s", md_tpr,
                   "-f", md_xtc,
                   "-o", gyrate_xvg),
          input = "Protein\n",
          stdout = TRUE,
          stderr = TRUE)
  results$gyrate <- gyrate_xvg

  message("Analysis complete!")
  return(results)
}
