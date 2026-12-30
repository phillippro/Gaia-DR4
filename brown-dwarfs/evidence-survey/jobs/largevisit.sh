#!/bin/bash
#SBATCH --job-name=bd_uvmap
#SBATCH --partition=cpu
#SBATCH --time=04:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3900M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_UV=fast
i="$SLURM_ARRAY_TASK_ID"
if [[ "$1" == pilot ]];then
    shift
    target="$1"; night="$2"; shift 2
    if [[ $i == 0 ]];then
        python -u gravity/astrometric.py "$target" "$night" 0 --tag "pilot_$night" --ids "$@"
    else
        python -u gravity/raw_bootstrap.py "$target" "$night" 3 128 "$@"
    fi
elif [[ $i -lt 24 ]];then
    python -u gravity/astrometric.py "$1" "$2" "$i" --ds "${4:-.32}"
elif [[ $i -lt 32 ]];then
    python -u gravity/raw_bootstrap.py "$1" "$2" "$((i-24))" "${3:-1024}"
else
    python -u gravity/raw_null.py "$1" "$2" "$((i-32))"
fi
date -u
