#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3400M
#SBATCH --time=04:20:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == build ]];then
 bash extended/build_aprofile.sh
 shift
fi
python -u extended/anchor_regions.py "$@"
date -u
