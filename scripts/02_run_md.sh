#!/usr/bin/env bash
set -euo pipefail

usage() {
  cat << USAGE
Usage:
  bash scripts/02_run_md.sh \\
    --workdir <workdir> \\
    --target <target_fixed.pdb> \\
    --config-dir <configs_dir> \\
    --mdp <md_5ns.mdp|md_50ns.mdp> \\
    [--background-md]

Example:
  bash scripts/02_run_md.sh \\
    --workdir /root/autodl-tmp/md_test_run \\
    --target /root/autodl-tmp/peptide-design-pipeline/test_output/prepare_01/target_fixed.pdb \\
    --config-dir /root/autodl-tmp/peptide-design-pipeline/configs \\
    --mdp /root/autodl-tmp/peptide-design-pipeline/configs/md_5ns.mdp \\
    --background-md
USAGE
}

WORKDIR=""
TARGET_PDB=""
CONFIG_DIR=""
MDP_FILE=""
BACKGROUND_MD=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    -w|--workdir)
      WORKDIR="$2"
      shift 2
      ;;
    -t|--target)
      TARGET_PDB="$2"
      shift 2
      ;;
    -c|--config-dir)
      CONFIG_DIR="$2"
      shift 2
      ;;
    -m|--mdp)
      MDP_FILE="$2"
      shift 2
      ;;
    --background-md)
      BACKGROUND_MD=1
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Unknown argument: $1" >&2
      usage
      exit 1
      ;;
  esac
done

if [[ -z "$WORKDIR" || -z "$TARGET_PDB" || -z "$CONFIG_DIR" || -z "$MDP_FILE" ]]; then
  echo "Error: missing required arguments." >&2
  usage
  exit 1
fi

export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
hash -r

for required_file in \
  "$TARGET_PDB" \
  "$CONFIG_DIR/ions.mdp" \
  "$CONFIG_DIR/em.mdp" \
  "$CONFIG_DIR/nvt.mdp" \
  "$CONFIG_DIR/npt.mdp" \
  "$MDP_FILE"
do
  if [[ ! -f "$required_file" ]]; then
    echo "Required file not found: $required_file" >&2
    exit 1
  fi
done

mkdir -p "$WORKDIR"
cd "$WORKDIR"

echo "=== MD Pipeline Start ==="
echo "Workdir       : $WORKDIR"
echo "Target PDB    : $TARGET_PDB"
echo "Config dir    : $CONFIG_DIR"
echo "Production mdp: $MDP_FILE"
echo "OMP threads   : $OMP_NUM_THREADS"

echo "=== Step 1: pdb2gmx ==="
echo "6 1" | gmx pdb2gmx \
  -f "$TARGET_PDB" \
  -o processed.gro \
  -water tip3p \
  -ignh \
  -merge all

echo "=== Step 2: editconf ==="
gmx editconf \
  -f processed.gro \
  -o boxed.gro \
  -c \
  -d 1.2 \
  -bt dodecahedron

echo "=== Step 3: solvate ==="
gmx solvate \
  -cp boxed.gro \
  -cs spc216.gro \
  -o solvated.gro \
  -p topol.top

echo "=== Step 4: grompp ions ==="
gmx grompp \
  -f "$CONFIG_DIR/ions.mdp" \
  -c solvated.gro \
  -p topol.top \
  -o ions.tpr \
  -maxwarn 2

echo "=== Step 5: genion ==="
echo "SOL" | gmx genion \
  -s ions.tpr \
  -o ionized.gro \
  -p topol.top \
  -pname NA \
  -nname CL \
  -neutral \
  -conc 0.15

echo "=== Step 6: energy minimization grompp ==="
gmx grompp \
  -f "$CONFIG_DIR/em.mdp" \
  -c ionized.gro \
  -p topol.top \
  -o em.tpr

echo "=== Step 7: energy minimization mdrun ==="
gmx mdrun \
  -deffnm em \
  -ntmpi 1 \
  -ntomp "$OMP_NUM_THREADS" \
  -v

echo "=== Step 8: NVT grompp ==="
gmx grompp \
  -f "$CONFIG_DIR/nvt.mdp" \
  -c em.gro \
  -r em.gro \
  -p topol.top \
  -o nvt.tpr

echo "=== Step 9: NVT mdrun ==="
gmx mdrun \
  -deffnm nvt \
  -ntmpi 1 \
  -ntomp "$OMP_NUM_THREADS" \
  -v

echo "=== Step 10: NPT grompp ==="
gmx grompp \
  -f "$CONFIG_DIR/npt.mdp" \
  -c nvt.gro \
  -r nvt.gro \
  -t nvt.cpt \
  -p topol.top \
  -o npt.tpr

echo "=== Step 11: NPT mdrun ==="
gmx mdrun \
  -deffnm npt \
  -ntmpi 1 \
  -ntomp "$OMP_NUM_THREADS" \
  -v

echo "=== Step 12: production MD grompp ==="
gmx grompp \
  -f "$MDP_FILE" \
  -c npt.gro \
  -t npt.cpt \
  -p topol.top \
  -o md.tpr

echo "=== Step 13: production MD mdrun ==="
if [[ "$BACKGROUND_MD" -eq 1 ]]; then
  nohup gmx mdrun \
    -deffnm md \
    -ntmpi 1 \
    -ntomp "$OMP_NUM_THREADS" \
    -v > md_log.txt 2>&1 &
  echo "Production MD started in background."
  echo "Check progress with: tail -f $WORKDIR/md_log.txt"
else
  gmx mdrun \
    -deffnm md \
    -ntmpi 1 \
    -ntomp "$OMP_NUM_THREADS" \
    -v
fi

echo "=== MD Pipeline Finished ==="
