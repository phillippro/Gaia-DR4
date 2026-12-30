#!/bin/bash
#SBATCH --job-name=bd_cpalt
#SBATCH --partition=cpu
#SBATCH --time=01:50:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --array=0-31%3
#SBATCH --mem=3100M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export BD_LINKS=more
i=$SLURM_ARRAY_TASK_ID
k=(vary vary_shared night night_shared)
if [[ $1 == reduction ]]; then k=(omit omit_shared scale scale_shared);fi
if [[ $1 == repeat ]]; then k=(base shared);fi
kind=${k[i/8]}
rep=$((i/2%2))
mode=$((1-i/4%2))
sat=$((i%2))
python -u gl229/bridge_pair.py "$kind" "$mode" "$rep" "$sat" "$2" "${3:-12288}" "${4:-8}"
python -u gl229/history.py "$kind" "$mode" "$rep" "$sat" "$2"
date -u
