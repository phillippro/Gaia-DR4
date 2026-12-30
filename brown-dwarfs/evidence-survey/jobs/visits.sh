#!/bin/bash
#SBATCH --job-name=bd_visit
#SBATCH --partition=cpu
#SBATCH --time=04:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-3%3
#SBATCH --mem=3650M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
i="$SLURM_ARRAY_TASK_ID"
for v in "$i" "$((i+4))" "$((i+8))" "$((i+12))" "$((i+16))" "$((i+20))";do
 python -u gravity/astrometric.py "$1" "$2" "$v"
done
for v in "$i" "$((i+4))";do
 python -u gravity/raw_bootstrap.py "$1" "$2" "$v" "${3:-1024}"
done
if [[ $i -le 1 ]];then
 python -u gravity/raw_null.py "$1" "$2" "$i"
fi
date -u
