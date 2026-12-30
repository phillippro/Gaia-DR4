#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --time=00:30:00
#SBATCH --mem=3100M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [ "$1" = build ];then
    bash paired/build_renew.sh
    for k in j15 hy cir bc inner;do python -u paired/renew.py check "$k" saved;done
else
    python -u paired/renew_path.py "$@"
fi
date -u
