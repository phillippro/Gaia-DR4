#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3500M
#SBATCH --time=02:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == build ]]; then
    bash extended/build_double_source.sh
    shift
fi
python -u extended/double_source.py "$@"
