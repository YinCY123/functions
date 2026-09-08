#!/bin/bash
# run_gromacs_md.sh — Full protein MD workflow with GROMACS
# Usage: ./run_gromacs_md.sh -i protein.pdb -o run_dir [-t 10ns] [-f amber99sb-ildn]

set -euo pipefail

# ── Defaults ──────────────────────────────────────────────────────────
INPUT_PDB=""
OUTPUT_DIR=""
SIM_TIME="10ns"
FORCE_FIELD="amber99sb-ildn"
WATER_MODEL="tip3p"
GMX="gmx"          # change to gmx_mpi if using MPI build

# ── Parse args ────────────────────────────────────────────────────────
while getopts "i:o:t:f:" opt; do
  case $opt in
    i) INPUT_PDB="$OPTARG" ;;
    o) OUTPUT_DIR="$OPTARG" ;;
    t) SIM_TIME="$OPTARG" ;;
    f) FORCE_FIELD="$OPTARG" ;;
    *) echo "Usage: $0 -i input.pdb -o output_dir [-t 10ns] [-f forcefield]"
       exit 1 ;;
  esac
done

[[ -z "$INPUT_PDB" || -z "$OUTPUT_DIR" ]] && {
  echo "Error: -i and -o are required"
  echo "Usage: $0 -i input.pdb -o output_dir [-t 10ns] [-f amber99sb-ildn]"
  exit 1
}

[[ -f "$INPUT_PDB" ]] || { echo "Error: PDB not found: $INPUT_PDB"; exit 1; }

# ── Compute production steps (2 fs timestep) ────────────────────────
TIME_VALUE=$(echo "$SIM_TIME" | grep -oE '[0-9]+')
TIME_UNIT=$(echo "$SIM_TIME" | grep -oE '[a-zA-Z]+')
case $TIME_UNIT in
  ns) SIM_TIME_NS=$TIME_VALUE ;;
  ps) SIM_TIME_NS=$(echo "scale=6; $TIME_VALUE / 1000" | bc) ;;
  *)  echo "Error: use ns or ps for -t"; exit 1 ;;
esac
TOTAL_STEPS=$(awk "BEGIN { printf \"%d\", $SIM_TIME_NS * 1e6 / 2 }")

BASENAME=$(basename "$INPUT_PDB" .pdb)
mkdir -p "$OUTPUT_DIR"
cp "$INPUT_PDB" "$OUTPUT_DIR/"
cd "$OUTPUT_DIR"

echo "=== GROMACS MD: $BASENAME | $SIM_TIME ($TOTAL_STEPS steps) ==="

# ── Helper: grompp + mdrun with optional checkpoint resume ────────────
run_stage() {
  local mdp=$1 gro=$2 top=$3 prefix=$4
  shift 4
  local extra_grompp=("$@")

  if [[ -f "${prefix}.gro" && ! -f "${prefix}.cpt" ]]; then
    echo "  [skip] ${prefix} already finished"
    return 0
  fi

  $GMX grompp -f "$mdp" -c "$gro" -p "$top" -o "${prefix}.tpr" \
    "${extra_grompp[@]}" -maxwarn 1

  if [[ -f "${prefix}.cpt" ]]; then
    echo "  [resume] ${prefix} from checkpoint"
    $GMX mdrun -v -deffnm "$prefix" -cpi "${prefix}.cpt"
  else
    $GMX mdrun -v -deffnm "$prefix"
  fi
}

TOP="${BASENAME}_topol.top"

# ── 1. Topology (pdb2gmx) ───────────────────────────────────────────
echo "[1/8] pdb2gmx — generate topology"
$GMX pdb2gmx -f "${BASENAME}.pdb" -o "${BASENAME}_processed.gro" \
  -p "$TOP" -water "$WATER_MODEL" -ff "$FORCE_FIELD" -ignh

# ── 2. Simulation box ───────────────────────────────────────────────
echo "[2/8] editconf — define box"
$GMX editconf -f "${BASENAME}_processed.gro" -o "${BASENAME}_box.gro" \
  -c -d 1.0 -bt cubic

# ── 3. Solvation ────────────────────────────────────────────────────
echo "[3/8] solvate — add water"
$GMX solvate -cp "${BASENAME}_box.gro" -cs spc216.gro \
  -o "${BASENAME}_solv.gro" -p "$TOP"

# ── 4. Neutralize / add ions ────────────────────────────────────────
echo "[4/8] genion — add ions"
cat > ions.mdp << 'EOF'
integrator  = steep
emtol       = 1000.0
nsteps      = 500
EOF
$GMX grompp -f ions.mdp -c "${BASENAME}_solv.gro" -p "$TOP" -o ions.tpr
echo "SOL" | $GMX genion -s ions.tpr -o "${BASENAME}_solv_ions.gro" \
  -p "$TOP" -pname NA -nname CL -neutral

# ── 5. Energy minimization ──────────────────────────────────────────
echo "[5/8] energy minimization"
cat > em.mdp << 'EOF'
integrator      = steep
nsteps          = 50000
emtol           = 1000.0
emstep          = 0.01
nstlist         = 10
cutoff-scheme   = Verlet
coulombtype     = PME
rcoulomb        = 1.0
rvdw            = 1.0
pbc             = xyz
EOF
run_stage em.mdp "${BASENAME}_solv_ions.gro" "$TOP" "${BASENAME}_em"

# ── 6. NVT equilibration (300 K) ────────────────────────────────────
echo "[6/8] NVT equilibration"
cat > nvt.mdp << 'EOF'
integrator          = md
nsteps              = 50000
dt                  = 0.002
nstenergy           = 500
nstlog              = 500
continuation        = no
constraint_algorithm = lincs
constraints         = h-bonds
cutoff-scheme       = Verlet
coulombtype         = PME
rcoulomb            = 1.0
rvdw                = 1.0
tcoupl              = V-rescale
tc-grps             = Protein Non-Protein
tau_t               = 0.1  0.1
ref_t               = 300  300
gen_vel             = yes
gen_temp            = 300
gen_seed            = -1
pbc                 = xyz
EOF
run_stage nvt.mdp "${BASENAME}_em.gro" "$TOP" "${BASENAME}_nvt" \
  -r "${BASENAME}_em.gro"

# ── 7. NPT equilibration (1 bar) ────────────────────────────────────
echo "[7/8] NPT equilibration"
cat > npt.mdp << 'EOF'
integrator          = md
nsteps              = 50000
dt                  = 0.002
nstenergy           = 500
nstlog              = 500
continuation        = yes
constraint_algorithm = lincs
constraints         = h-bonds
cutoff-scheme       = Verlet
coulombtype         = PME
rcoulomb            = 1.0
rvdw                = 1.0
tcoupl              = V-rescale
tc-grps             = Protein Non-Protein
tau_t               = 0.1  0.1
ref_t               = 300  300
pcoupl              = Parrinello-Rahman
pcoupltype          = isotropic
tau_p               = 2.0
ref_p               = 1.0
compressibility     = 4.5e-5
refcoord_scaling    = com
pbc                 = xyz
EOF
run_stage npt.mdp "${BASENAME}_nvt.gro" "$TOP" "${BASENAME}_npt" \
  -r "${BASENAME}_nvt.gro" -t "${BASENAME}_nvt.cpt"

# ── 8. Production MD ────────────────────────────────────────────────
echo "[8/8] production MD ($SIM_TIME)"
cat > md.mdp << EOF
integrator          = md
nsteps              = $TOTAL_STEPS
dt                  = 0.002
nstxout-compressed  = 5000
nstenergy           = 5000
nstlog              = 5000
continuation        = yes
constraint_algorithm = lincs
constraints         = h-bonds
cutoff-scheme       = Verlet
coulombtype         = PME
rcoulomb            = 1.0
rvdw                = 1.0
tcoupl              = V-rescale
tc-grps             = Protein Non-Protein
tau_t               = 0.1  0.1
ref_t               = 300  300
pcoupl              = Parrinello-Rahman
pcoupltype          = isotropic
tau_p               = 2.0
ref_p               = 1.0
compressibility     = 4.5e-5
gen_vel             = no
pbc                 = xyz
EOF
run_stage md.mdp "${BASENAME}_npt.gro" "$TOP" "${BASENAME}_md" \
  -t "${BASENAME}_npt.cpt"

echo "=== Done. Trajectory: ${BASENAME}_md.xtc | Topology: $TOP ==="

# usage
# chmod +x run_gromacs_md.sh

# Basic: 10 ns production run
# ./run_gromacs_md.sh -i protein.pdb -o md_run1

# Custom simulation time and force field
#./run_gromacs_md.sh -i protein.pdb -o md_run1 -t 100ns -f charmm36-jul2022
