#!/bin/bash
#SBATCH --job-name=bd_diagnostics
#SBATCH --partition=cpu
#SBATCH --time=00:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1500M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
BD_LINKS=flex python -u scripts/activity_scan.py 4096
date -u
