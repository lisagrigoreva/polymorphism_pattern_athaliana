#!/bin/bash
#SBATCH --job-name=bkgd_redo
#SBATCH --array=0-44
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=08:00:00
#SBATCH --output=logs_redo/bkgd_%A_%a.out
set -euo pipefail
cd /groups/nordborg/projects/genome_organization/manuscript/polymorphism_pattern_athaliana/scripts/09_background_selection
mapfile -t CFGS < <(ls cfg_bkgd_redo/*.cfg | sort)
CFG=${CFGS[$SLURM_ARRAY_TASK_ID]}
TOKEN=$(awk -F= '$1=="OUTPUT_TOKEN"{print $2}' "$CFG")
echo "CFG $CFG  TOKEN $TOKEN  start $(date)"
/groups/nordborg/projects/selfing/bckg_sel/HumanLinkedSelectionMaps/debug_bkgd/src/calc_bkgd "$CFG" "$TOKEN"
echo "DONE $(date)"
