#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3500M
#SBATCH --time=04:20:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
if [[ -n "${SLURM_JOB_ID:-}" ]];then source operations/common.sh; fi
if [[ "$1" == build ]];then
 inc=()
 if [[ $(uname -s) == Darwin ]];then inc=(-isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1");fi
 ${CXX:=c++} "${inc[@]}" -DBD_SURFACE -DBD_LOCATION -DBD_COMPRESS -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared lib/orbit.cpp -o lib/compressed_tmp.so
 mv lib/compressed_tmp.so lib/compressed.so
 shift
fi
if [[ $# -gt 0 ]];then python -u scripts/compressed.py "$@";fi
