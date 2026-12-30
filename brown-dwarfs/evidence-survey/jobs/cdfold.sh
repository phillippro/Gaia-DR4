#!/bin/bash
#SBATCH --job-name=bd_cdfold
#SBATCH --partition=cpu
#SBATCH --time=03:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2300M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
export CD_GENERAL=1 CD_FREE=1
i=$SLURM_ARRAY_TASK_ID
if [[ $1 == check ]];then
 a=(pubhold1 pubhold2 pubhold3 seg90hold3)
 if [[ $# -ge 2 ]];then a=($2);fi
 cat=${a[i]}
else
 cat=$1
fi
if [[ $cat == *seg* ]];then export CD_SEGMENTS=1;else export CD_SEGMENTS=0;fi
if [[ $1 == check ]];then
 CD_GP=0 python -u spectral/free_noise.py check "$cat"
 CD_GP=1 python -u spectral/rgp.py "$cat" check
else
 # Consecutive blocks of four represent one full set of physical hypotheses.
 g=$((i/4%7))
 r=$((i/28*4+i%4))
 if [[ $g -lt 5 ]];then
    CD_GP=1 python -u spectral/rgp.py "$cat" $((8*g+r%4)) "$2" $((r/4))
 else
    law=(broad annual)
    CD_GP=0 python -u spectral/free_noise.py "$cat" "${law[g-5]}" grouped "$r" "$2" 0
 fi
fi
date -u
