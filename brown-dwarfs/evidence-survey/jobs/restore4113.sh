#!/bin/bash
#SBATCH --job-name=bd_4113read
#SBATCH --partition=cpu
#SBATCH --time=00:35:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2650M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
BD_LINKS=more python -u scripts/restore4113.py
date -u
