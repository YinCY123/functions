#!/bin/bash
# Molecular Dynamics Pipeline for GROMACS
# Converts Vina docking results to MD-ready format and runs simulation
# Usage: ./md_pipeline.sh <receptor_pdb> <docked_ligand_pdbqt> <output_dir>

set -e  # Exit on error

# Input validation
if [ "$#" -ne 3 ]; then
    echo "Usage: $0 <receptor_pdb> <docked_ligand_pdbqt> <output_dir>"
    echo "Example: $0 receptor.pdb docked_ligand.pdbqt md_output"
    exit 1
fi

RECEPTOR_PDB=$1
LIGAND_PDBQT=$2
OUTPUT_DIR=$3
LIGAND_NAME=$(basename "$LIGAND_PDBQT" .pdbqt)

# Create output directory structure
mkdir -p "${OUTPUT_DIR}"/{prep,topol,solvate,minimize,equilibrate,production}

echo "=== Step 1: Convert PDBQT to PDB ==="
# Extract the best pose (first model) from Vina output
grep -v "^REMARK\|^ROOT\|^ENDROOT\|^TORSDOF\|^BRANCH\|^ENDBRANCH" "$LIGAND_PDBQT" | \
    awk '/^MODEL 1/,/^ENDMDL/ {if (!/^MODEL|^ENDMDL/) print}' | \
    cut -c-66 > "${OUTPUT_DIR}/prep/${LIGAND_NAME}.pdb"

echo "=== Step 2: Parameterize ligand with ACPYPE ==="
# Convert ligand PDB to MOL2 first for better atom typing
obabel "${OUTPUT_DIR}/prep/${LIGAND_NAME}.pdb" \
    -O "${OUTPUT_DIR}/prep/${LIGAND_NAME}.mol2" \
    -h  # Add hydrogens

# Generate GROMACS topology using ACPYPE (GAFF force field)
acpype -i "${OUTPUT_DIR}/prep/${LIGAND_NAME}.mol2" \
    -n 0 \
    -o gmx \
    -b "${LIGAND_NAME}"

# Move topology files
mv "${LIGAND_NAME}.acpype" "${OUTPUT_DIR}/topol/"
cp "${OUTPUT_DIR}/topol/${LIGAND_NAME}.acpype/${LIGAND_NAME}_GMX.gro" \
    "${OUTPUT_DIR}/prep/ligand.gro"
cp "${OUTPUT_DIR}/topol/${LIGAND_NAME}.acpype/${LIGAND_NAME}_GMX.top" \
    "${OUTPUT_DIR}/topol/ligand.itp"

echo "=== Step 3: Prepare protein topology ==="
# Generate protein topology (using AMBER99SB-ILDN force field)
gmx pdb2gmx -f "$RECEPTOR_PDB" \
    -o "${OUTPUT_DIR}/prep/protein.gro" \
    -p "${OUTPUT_DIR}/topol/protein.top" \
    -ignh \
    -ff amber99sb-ildn \
    -water tip3p

echo "=== Step 4: Combine protein and ligand ==="
# Merge protein and ligand coordinates
cat "${OUTPUT_DIR}/prep/protein.gro" > "${OUTPUT_DIR}/prep/complex_temp.gro"
# Remove the last line (box vectors) and merge
head -n -1 "${OUTPUT_DIR}/prep/complex_temp.gro" > "${OUTPUT_DIR}/prep/complex.gro"
tail -n +3 "${OUTPUT_DIR}/prep/ligand.gro" >> "${OUTPUT_DIR}/prep/complex.gro"
tail -n 1 "${OUTPUT_DIR}/prep/protein.gro" >> "${OUTPUT_DIR}/prep/complex.gro"

# Update atom count in header
TOTAL_ATOMS=$(grep -c "^[[:space:]]*[0-9]" "${OUTPUT_DIR}/prep/complex.gro" || true)
sed -i "2s/.*/${TOTAL_ATOMS}/" "${OUTPUT_DIR}/prep/complex.gro"

# Create system topology file
cat > "${OUTPUT_DIR}/topol/topol.top" << 'EOF'
; System topology file
#include "amber99sb-ildn.ff/forcefield.itp"

; Include ligand parameters
#include "ligand.itp"

; Include protein topology (without header)
#include "protein.top"

[ system ]
; Name
Protein-Ligand Complex

[ molecules ]
; Compound        #mols
Protein_chain_A     1
LIG                 1
EOF

echo "=== Step 5: Define simulation box ==="
# Create a dodecahedron box with 1.0 nm minimum distance to box edge
gmx editconf -f "${OUTPUT_DIR}/prep/complex.gro" \
    -o "${OUTPUT_DIR}/solvate/box.gro" \
    -c \
    -d 1.0 \
    -bt dodecahedron

echo "=== Step 6: Solvate the system ==="
gmx solvate -cp "${OUTPUT_DIR}/solvate/box.gro" \
    -cs spc216.gro \
    -o "${OUTPUT_DIR}/solvate/solvated.gro" \
    -p "${OUTPUT_DIR}/topol/topol.top"

echo "=== Step 7: Add ions for neutralization ==="
# Create ions.mdp
cat > "${OUTPUT_DIR}/solvate/ions.mdp" << 'EOF'
; ions.mdp - used for generating the input for genion
integrator  = steep
emtol       = 1000.0
emstep      = 0.01
nsteps      = 50000
nstlist     = 1
cutoff-scheme = Verlet
ns_type     = grid
coulombtype = cutoff
rcoulomb    = 1.0
rvdw        = 1.0
pbc         = xyz
EOF

gmx grompp -f "${OUTPUT_DIR}/solvate/ions.mdp" \
    -c "${OUTPUT_DIR}/solvate/solvated.gro" \
    -p "${OUTPUT_DIR}/topol/topol.top" \
    -o "${OUTPUT_DIR}/solvate/ions.tpr" \
    -maxwarn 2

# Add ions to neutralize (select SOL group, typically group 13)
echo "SOL" | gmx genion -s "${OUTPUT_DIR}/solvate/ions.tpr" \
    -o "${OUTPUT_DIR}/solvate/system.gro" \
    -p "${OUTPUT_DIR}/topol/topol.top" \
    -pname NA \
    -nname CL \
    -neutral \
    -conc 0.15

echo "=== Step 8: Energy minimization ==="
cat > "${OUTPUT_DIR}/minimize/em.mdp" << 'EOF'
; em.mdp - Energy minimization
integrator  = steep
emtol       = 1000.0
emstep      = 0.01
nsteps      = 50000
nstlist     = 10
cutoff-scheme = Verlet
ns_type     = grid
coulombtype = PME
rcoulomb    = 1.0
rvdw        = 1.0
pbc         = xyz
EOF

gmx grompp -f "${OUTPUT_DIR}/minimize/em.mdp" \
    -c "${OUTPUT_DIR}/solvate/system.gro" \
    -p "${OUTPUT_DIR}/topol/topol.top" \
    -o "${OUTPUT_DIR}/minimize/em.tpr" \
    -maxwarn 2

gmx mdrun -v -deffnm "${OUTPUT_DIR}/minimize/em"

echo "=== Step 9: NVT equilibration (100 ps) ==="
cat > "${OUTPUT_DIR}/equilibrate/nvt.mdp" << 'EOF'
; nvt.mdp - NVT equilibration
define      = -DPOSRES
integrator  = md
nsteps      = 50000
dt          = 0.002
nstxout     = 500
nstvout     = 500
nstenergy   = 500
nstlog      = 500
continuation = no
constraint_algorithm = lincs
constraints = h-bonds
cutoff-scheme = Verlet
ns_type     = grid
nstlist     = 10
rcoulomb    = 1.0
rvdw        = 1.0
coulombtype = PME
pme_order   = 4
fourierspacing = 0.16
tcoupl      = V-rescale
tc-grps     = Protein_LIG Water_and_ions
tau_t       = 0.1   0.1
ref_t       = 300   300
pcoupl      = no
pbc         = xyz
DispCorr    = EnerPres
gen_vel     = yes
gen_temp    = 300
gen_seed    = -1
EOF

gmx grompp -f "${OUTPUT_DIR}/equilibrate/nvt.mdp" \
    -c "${OUTPUT_DIR}/minimize/em.gro" \
    -r "${OUTPUT_DIR}/minimize/em.gro" \
    -p "${OUTPUT_DIR}/topol/topol.top" \
    -o "${OUTPUT_DIR}/equilibrate/nvt.tpr" \
    -maxwarn 2

gmx mdrun -deffnm "${OUTPUT_DIR}/equilibrate/nvt"

echo "=== Step 10: NPT equilibration (100 ps) ==="
cat > "${OUTPUT_DIR}/equilibrate/npt.mdp" << 'EOF'
; npt.mdp - NPT equilibration
define      = -DPOSRES
integrator  = md
nsteps      = 50000
dt          = 0.002
nstxout     = 500
nstvout     = 500
nstenergy   = 500
nstlog      = 500
continuation = yes
constraint_algorithm = lincs
constraints = h-bonds
cutoff-scheme = Verlet
ns_type     = grid
nstlist     = 10
rcoulomb    = 1.0
rvdw        = 1.0
coulombtype = PME
pme_order   = 4
fourierspacing = 0.16
tcoupl      = V-rescale
tc-grps     = Protein_LIG Water_and_ions
tau_t       = 0.1   0.1
ref_t       = 300   300
pcoupl      = Parrinello-Rahman
pcoupltype  = isotropic
tau_p       = 2.0
ref_p       = 1.0
compressibility = 4.5e-5
refcoord_scaling = com
pbc         = xyz
DispCorr    = EnerPres
gen_vel     = no
EOF

gmx grompp -f "${OUTPUT_DIR}/equilibrate/npt.mdp" \
    -c "${OUTPUT_DIR}/equilibrate/nvt.gro" \
    -r "${OUTPUT_DIR}/minimize/em.gro" \
    -t "${OUTPUT_DIR}/equilibrate/nvt.cpt" \
    -p "${OUTPUT_DIR}/topol/topol.top" \
    -o "${OUTPUT_DIR}/equilibrate/npt.tpr" \
    -maxwarn 2

gmx mdrun -deffnm "${OUTPUT_DIR}/equilibrate/npt"

echo "=== Step 11: Production MD (10 ns) ==="
cat > "${OUTPUT_DIR}/production/md.mdp" << 'EOF'
; md.mdp - Production MD
integrator  = md
nsteps      = 5000000
dt          = 0.002
nstxout     = 5000
nstvout     = 5000
nstxout-compressed = 5000
compressed-x-grps = System
nstenergy   = 5000
nstlog      = 5000
continuation = yes
constraint_algorithm = lincs
constraints = h-bonds
cutoff-scheme = Verlet
ns_type     = grid
nstlist     = 10
rcoulomb    = 1.0
rvdw        = 1.0
coulombtype = PME
pme_order   = 4
fourierspacing = 0.16
tcoupl      = V-rescale
tc-grps     = Protein_LIG Water_and_ions
tau_t       = 0.1   0.1
ref_t       = 300   300
pcoupl      = Parrinello-Rahman
pcoupltype  = isotropic
tau_p       = 2.0
ref_p       = 1.0
compressibility = 4.5e-5
pbc         = xyz
DispCorr    = EnerPres
gen_vel     = no
EOF

gmx grompp -f "${OUTPUT_DIR}/production/md.mdp" \
    -c "${OUTPUT_DIR}/equilibrate/npt.gro" \
    -t "${OUTPUT_DIR}/equilibrate/npt.cpt" \
    -p "${OUTPUT_DIR}/topol/topol.top" \
    -o "${OUTPUT_DIR}/production/md.tpr" \
    -maxwarn 2

gmx mdrun -deffnm "${OUTPUT_DIR}/production/md"

echo "=== MD Simulation Complete ==="
echo "Results are in: ${OUTPUT_DIR}/production/"
echo ""
echo "To analyze:"
echo "  RMSD: gmx rms -s ${OUTPUT_DIR}/production/md.tpr -f ${OUTPUT_DIR}/production/md.xtc -o rmsd.xvg"
echo "  RMSF: gmx rmsf -s ${OUTPUT_DIR}/production/md.tpr -f ${OUTPUT_DIR}/production/md.xtc -o rmsf.xvg"
echo "  H-bonds: gmx hbond -s ${OUTPUT_DIR}/production/md.tpr -f ${OUTPUT_DIR}/production/md.xtc"
