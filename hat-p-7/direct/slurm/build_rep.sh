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
sha256sum -c rep.sha256
CC=gcc bash build.sh rep rep_anchor
folder=work/rep_test_$SLURM_JOB_ID
mkdir -p "$folder"
for j in 0 1 191; do
    ./work/rep "$j" "$folder" 1000 0 0 1e-8 10000 0
    ./work/rep_anchor "$j" "$folder" "$folder/anchor$j.txt"
    head -n 1 "$folder/anchor$j.txt"
done
sha256sum rep_input.h rep.c rep_anchor.c work/rep work/rep_anchor inputs/rep_states.txt > work/rep.sha256
