#!/bin/bash
#SBATCH --job-name=bd_outer
#SBATCH --partition=cpu
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3800M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export GJ_PHASES=all GJ_CLOCK=bary BD_LINKS=more BD_GL_PROPOSAL=1
if [[ "$1" == compile ]];then
 g++ -DBD_MORE -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared lib/gl_proposal.cpp -o lib/gl_proposal_new.so
 mv lib/gl_proposal_new.so lib/gl_proposal.so
else
 python -u gl229/outer_smc.py "$SLURM_ARRAY_TASK_ID" "$@"
 if [[ "$1" == resolve && "$2" != pilot ]];then
    python -u gl229/extra_velocity.py base "$((2*SLURM_ARRAY_TASK_ID+1))" "$6" 4 16384
 fi
fi
date -u
