#!/bin/bash
#SBATCH --job-name=bd_size
#SBATCH --partition=cpu
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-71%10
#SBATCH --mem=2100M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
id=$SLURM_ARRAY_TASK_ID
mode=${1:-fit}
case "$mode" in
 verify) group=$((id*6));;
 fit) group=$(((id%36)/4));;
 collect) group=$id;;
esac
if test "$group" -lt 6;then export BD_LINKS=flex;else export BD_LINKS=1;fi
python -u scripts/resolved_amplitude.py "$mode" "$id"
date -u
