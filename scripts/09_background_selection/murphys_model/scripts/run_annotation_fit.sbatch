#!/usr/bin/env bash
# Build arrays and fit the model for one target annotation.
# Submit from the background_selection_io directory with the venv active:
#   sbatch scripts/run_annotation_fit.sbatch bsanno          # baseline (current targets, config/analysis.json)
#   sbatch scripts/run_annotation_fit.sbatch cds_no4d        # uses config/analysis_cds_no4d.json
# Outputs: results/annotations/<name>/{arrays.npz, fit_global.json, fit_chr1..5.json}
#SBATCH --job-name=annfit
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --output=annfit_%x_%j.out

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?Submit with sbatch from the project directory}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
PY="${BGS_PYTHON:-python3}"

NAME="${1:?usage: sbatch scripts/run_annotation_fit.sbatch <annotation name>}"
if [ "$NAME" = "bsanno" ]; then CFG=config/analysis.json; else CFG=config/analysis_${NAME}.json; fi
OUT=results/annotations/$NAME
mkdir -p "$OUT"
[ -f "$CFG" ] || { echo "missing $CFG (run scripts/make_bmap_configs.py first)"; exit 1; }

# every B map must exist before building arrays
missing=$("$PY" -c "
import json,os,sys
c=json.load(open('$CFG'))
m=[p for ch in c['chromosomes'].values() for p in ch['b_maps'] if not os.path.isfile(p)]
print(len(m)); [print(p, file=sys.stderr) for p in m[:5]]")
[ "$missing" = "0" ] || { echo "$missing B maps missing; has the calc_bkgd array job finished?"; exit 1; }

if [ ! -f "$OUT/arrays.npz" ]; then
  echo "== prepare $NAME"; "$PY" -m bgs prepare --config "$CFG" --out "$OUT/arrays.npz"
fi
# each fit starts with all nine classes active, then restarts once from its own result
fit_twice () {  # $1 = label, remaining args = extra options
  local L=$1; shift
  echo "== fit $L (pass 1)"; "$PY" -m bgs fit --data "$OUT/arrays.npz" "$@" --out "$OUT/fit_${L}_pass1.json"
  echo "== fit $L (pass 2)"; "$PY" -m bgs fit --data "$OUT/arrays.npz" "$@" --initial "$OUT/fit_${L}_pass1.json" --out "$OUT/fit_${L}.json"
}
fit_twice global
for C in chr1 chr2 chr3 chr4 chr5; do fit_twice "$C" --chrom "$C"; done
echo DONE
