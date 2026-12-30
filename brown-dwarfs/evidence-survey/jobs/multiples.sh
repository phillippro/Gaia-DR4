#!/bin/bash
#SBATCH --job-name=bd_multiples
#SBATCH --partition=cpu
#SBATCH --time=04:30:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2400M
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
source operations/common.sh
i=$SLURM_ARRAY_TASK_ID
if [[ $1 == build ]];then
    g++ -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared multiples/conditional.cpp -o lib/multiple.tmp.so
    mv lib/multiple.tmp.so lib/multiple.so
    python -u multiples/verify.py
elif [[ $1 == paired ]];then
    g++ -DPAIRED_GAIA -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared multiples/conditional.cpp -o lib/paired.tmp.so
    mv lib/paired.tmp.so lib/paired.so
    python -u multiples/verify.py paired
elif [[ $1 == odds ]];then
    python -u multiples/odds.py "$2" "$3" "$i" "$4"
elif [[ $1 == trialtest ]];then
    python -u multiples/scan_power.py test
elif [[ $1 == curve ]];then
    python -u multiples/range_power.py "$i" ${2:+test}
elif [[ $1 == trial ]];then
    python -u multiples/scan_power.py "$i" "$2" "$3"
elif [[ $1 == compare ]];then
    python -u multiples/compare.py "$i"
elif [[ $1 == spectrum ]];then
    python -u multiples/conditional_rv.py "$i" "$2" "$3"
else
    python -u multiples/infer.py "$1" "$2" "$3" "$i" "$4" "$5"
fi
date -u
