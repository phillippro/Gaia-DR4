#!/bin/bash
#SBATCH -p cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --output=logs/%x_%j.log
set -eo pipefail
umask 077
module purge
module load gcc/12.3.0
set -u
sha256sum --quiet -c work/verified.sha256
CC=gcc bash build.sh full_check
./work/full_check
d=work/full_test_$SLURM_JOB_ID
mkdir -p "$d"
for j in 56 57; do
    ./work/direct "$j" "$d" 40000 0 0 1e-8 10000 1
    tail -1 "$d/0$j/latest.tsv"
done
