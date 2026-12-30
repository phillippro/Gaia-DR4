#!/bin/bash
#SBATCH --job-name=bd_anchor
#SBATCH --partition=cpu
#SBATCH --time=02:45:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-73%9
#SBATCH --mem=2450M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
BD_LINKS=more python -u scripts/gl_anchors.py "$@" "$SLURM_ARRAY_TASK_ID"
date -u
