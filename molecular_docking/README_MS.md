# Molecular Dynamics Pipeline for Vina Docking Results

This pipeline converts AutoDock Vina docking results into GROMACS molecular dynamics simulations for validation and refinement of protein-ligand binding.

## Overview

**Workflow:**
1. Run Vina docking (existing `run_md.R` workflow)
2. Convert docked poses (PDBQT) to MD-ready format
3. Parameterize ligand with GAFF force field (ACPYPE)
4. Setup protein with AMBER99SB-ILDN force field
5. Solvate, neutralize, minimize
6. Equilibrate (NVT → NPT)
7. Run production MD
8. Analyze trajectory (RMSD, RMSF, H-bonds)

## Requirements

### Software Dependencies

```bash
# GROMACS (>= 2020)
sudo apt install gromacs

# OpenBabel (for format conversion)
sudo apt install openbabel

# ACPYPE (for ligand parameterization)
pip install acpype

# Or install manually:
git clone https://github.com/alanwilter/acpype.git
cd acpype
python setup.py install
```

### R Packages

```r
install.packages(c("magrittr", "fs", "glue", "purrr", "ggplot2"))

# For docking
devtools::install_github("yourusername/gluedocking")
```

## File Structure

```
molecular_docking/
├── run_md.R                    # Your existing Vina docking workflow
├── run_gromacs.R               # MD simulation functions
├── md_example.R                # Complete workflow example
├── md_pipeline.sh              # Bash version of MD pipeline
├── README_MD.md                # This file
├── receptors/
│   ├── raw/                    # Original PDB files
│   ├── trimmed/                # Cleaned PDB files
│   ├── split_alt/              # Alternative conformations resolved
│   └── prepared/               # PDBQT format for docking
├── ligands/
│   ├── raw/                    # Original SDF files
│   ├── mol2/                   # MOL2 format
│   └── prepared/               # PDBQT format for docking
├── configs/                    # Vina config files
├── docked/                     # Vina docking results (PDBQT)
└── md_simulations/             # MD simulation outputs
    └── <receptor>_<ligand>/
        ├── prep/               # Converted structures
        ├── topol/              # Topology files
        ├── solvate/            # Solvated system
        ├── minimize/           # Energy minimization
        ├── equilibrate/        # NVT and NPT equilibration
        └── production/         # Production MD trajectory
```

## Usage

### Option 1: R Workflow (Recommended)

```r
source("run_gromacs.R")

# Run MD simulation from docked result
prod_dir <- run_gromacs_md(
  receptor_pdb = "receptors/raw/1iep.pdb",
  docked_pdbqt = "docked/1iep_2244_docked.pdbqt",
  output_dir = "md_simulations/1iep_2244",
  gromacs_bin = "gmx",
  acpype_bin = "acpype",
  obabel_bin = "obabel",
  md_length_ns = 10,
  temperature = 300,
  pressure = 1.0,
  cpu = 8
)

# Analyze trajectory
results <- analyze_md(prod_dir, gromacs_bin = "gmx")

# Results include:
# - RMSD (backbone stability)
# - RMSF (residue flexibility)
# - Hydrogen bonds (protein-ligand interactions)
# - Radius of gyration (protein compactness)
```

### Option 2: Bash Script

```bash
chmod +x md_pipeline.sh

./md_pipeline.sh \
  receptors/raw/1iep.pdb \
  docked/1iep_2244_docked.pdbqt \
  md_simulations/1iep_2244
```

### Option 3: Complete Automated Workflow

```r
# Run the full example workflow
source("md_example.R")

# This will:
# 1. Run Vina docking on all receptor-ligand pairs
# 2. Convert each docked pose to MD format
# 3. Run MD simulation for each complex
# 4. Analyze all trajectories
# 5. Generate comparison plots
```

## Key Functions

### `run_gromacs_md()`

Main function to run the complete MD pipeline from a docked PDBQT file.

**Parameters:**
- `receptor_pdb`: Path to receptor PDB file
- `docked_pdbqt`: Path to Vina output PDBQT file
- `output_dir`: Directory for MD outputs
- `md_length_ns`: Production MD length in nanoseconds (default: 10)
- `temperature`: Temperature in Kelvin (default: 300)
- `pressure`: Pressure in bar (default: 1.0)
- `cpu`: Number of CPU threads

**Returns:** Path to production MD directory

### `analyze_md()`

Analyze completed MD trajectory.

**Outputs:**
- `rmsd.xvg`: Backbone RMSD over time
- `rmsf.xvg`: Per-residue flexibility
- `hbond.xvg`: Hydrogen bonds count
- `gyrate.xvg`: Radius of gyration

### Helper Functions

- `convert_pdbqt_to_pdb()`: Extract best pose from Vina output
- `combine_structures()`: Merge protein and ligand coordinates
- `create_system_topology()`: Generate GROMACS topology
- `write_*_mdp()`: Create MDP parameter files
- `read_xvg()`: Parse GROMACS XVG output files
- `plot_rmsd_comparison()`: Visualize multiple trajectories

## Simulation Parameters

### Force Fields

- **Protein:** AMBER99SB-ILDN (excellent for proteins)
- **Ligand:** GAFF (General AMBER Force Field via ACPYPE)
- **Water:** TIP3P
- **Ions:** Na⁺ and Cl⁻ (0.15 M concentration)

### Simulation Protocol

1. **Energy Minimization**
   - Steepest descent, 50,000 steps
   - Tolerance: 1000 kJ/mol/nm

2. **NVT Equilibration** (100 ps)
   - Constant volume and temperature
   - V-rescale thermostat
   - Position restraints on heavy atoms

3. **NPT Equilibration** (100 ps)
   - Constant pressure and temperature
   - Parrinello-Rahman barostat
   - Position restraints on heavy atoms

4. **Production MD** (10 ns default)
   - No position restraints
   - 2 fs time step
   - Coordinates saved every 10 ps

### Periodic Boundary Conditions

- Box type: Dodecahedron (most efficient for globular proteins)
- Minimum distance to box edge: 1.0 nm
- PME for long-range electrostatics

## Output Files

### Critical Output Files

- `md.tpr`: Portable binary run input file
- `md.xtc`: Compressed trajectory (coordinates)
- `md.edr`: Energy file
- `md.log`: Simulation log
- `md.gro`: Final structure

### Analysis Output Files

- `rmsd.xvg`: RMSD values
- `rmsf.xvg`: RMSF values
- `hbond.xvg`: H-bond statistics
- `gyrate.xvg`: Radius of gyration

## Visualization

### Using PyMOL

```bash
# Load trajectory in PyMOL
pymol md_simulations/1iep_2244/production/md.gro \
      md_simulations/1iep_2244/production/md.xtc
```

### Using VMD

```bash
# Load in VMD
vmd md_simulations/1iep_2244/production/md.gro \
    md_simulations/1iep_2244/production/md.xtc
```

### Plot XVG files in R

```r
source("md_example.R")

# Read and plot RMSD
rmsd_data <- read_xvg("md_simulations/1iep_2244/production/rmsd.xvg")

library(ggplot2)
ggplot(rmsd_data, aes(x = time, y = value)) +
  geom_line() +
  labs(x = "Time (ns)", y = "RMSD (nm)") +
  theme_minimal()
```

## Advanced Analysis

### Binding Free Energy

For accurate binding free energy calculations, use specialized tools:

```bash
# Install gmx_MMPBSA
pip install gmx_MMPBSA

# Run MM-PBSA analysis
gmx_MMPBSA -O \
  -i mmpbsa.in \
  -cs md.tpr \
  -ci index.ndx \
  -cg 1 13 \
  -ct md.xtc
```

### Contact Analysis

```bash
# Protein-ligand contacts
gmx mindist -s md.tpr -f md.xtc -od contacts.xvg -pi
```

### SASA (Solvent Accessible Surface Area)

```bash
gmx sasa -s md.tpr -f md.xtc -o sasa.xvg -or sasa_res.xvg
```

## Troubleshooting

### ACPYPE Errors

**Issue:** "Cannot find atom type"
**Solution:** Convert ligand to MOL2 format first with proper atom typing:
```bash
obabel ligand.pdb -O ligand.mol2 -h --partialcharge gasteiger
```

### Topology Errors

**Issue:** "Atomtype not found"
**Solution:** Ensure GAFF parameters are properly included in topology. Check `ligand.itp` file.

### Simulation Crashes

**Issue:** System "blows up" during equilibration
**Solution:**
1. Run longer energy minimization
2. Use smaller time step (0.001 ps)
3. Increase position restraint force constants
4. Check initial structure for clashes

### Memory Issues

**Issue:** Out of memory during large simulations
**Solution:**
1. Reduce box size (minimum padding)
2. Use fewer trajectory frames (`nstxout-compressed`)
3. Run on HPC cluster

## Performance Tips

1. **Use GPU acceleration**
   ```bash
   gmx mdrun -deffnm md -nb gpu -pme gpu -bonded gpu
   ```

2. **Optimize thread count**
   ```bash
   gmx mdrun -deffnm md -nt 16 -ntmpi 1 -ntomp 16
   ```

3. **Run multiple replicates in parallel**
   ```r
   # Use parallel processing
   library(parallel)
   mclapply(docked_files, function(f) {
     run_gromacs_md(...)
   }, mc.cores = 4)
   ```

## Best Practices

1. **Run multiple replicates** with different initial velocities (`gen_seed = -1`)
2. **Test convergence** by checking RMSD plateau
3. **Validate with experimental data** (if available)
4. **Compare multiple docking poses** - run MD on top 3-5 poses
5. **Check system integrity**:
   - Temperature/pressure stability
   - Energy conservation
   - Box volume equilibration

## References

1. GROMACS: [https://www.gromacs.org/](https://www.gromacs.org/)
2. ACPYPE: [https://github.com/alanwilter/acpype](https://github.com/alanwilter/acpype)
3. AMBER force fields: [http://ambermd.org/](http://ambermd.org/)
4. AutoDock Vina: [http://vina.scripps.edu/](http://vina.scripps.edu/)

## Citation

If you use this pipeline in your research, please cite:

- GROMACS: Abraham et al., SoftwareX 1-2 (2015) 19-25
- AutoDock Vina: Trott & Olson, J. Comput. Chem. 31 (2010) 455-461
- AMBER force field: Lindorff-Larsen et al., Proteins 78 (2010) 1950-1958
