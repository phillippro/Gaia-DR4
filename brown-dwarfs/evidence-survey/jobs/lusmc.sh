#!/bin/bash
#SBATCH --job-name=bd_lusmc
#SBATCH --partition=cpu
#SBATCH --time=02:55:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2100M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
if [[ "$1" == check ]]; then
    bash twins/build_smc.sh
    python -u twins/physical.py extended,exblue,blue,colour 128 posterior
    python -u twins/physical.py extended,exblue,blue,colour 32
    python -u twins/temper.py 0 extended:02:all:1 0 256 2 .65 test
else
    python -u twins/temper.py "$SLURM_ARRAY_TASK_ID" "$@"
fi
date -u
