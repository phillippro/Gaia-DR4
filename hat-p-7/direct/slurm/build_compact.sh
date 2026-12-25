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
CC=gcc bash build.sh validation compact
./work/validation export/anchors/*_check.txt
mkdir -p work/example_$SLURM_JOB_ID
d=work/example_$SLURM_JOB_ID
for n in 16 32;do
    ./work/compact export/anchors/main_097_check.txt "$d/full$n" 560600 "$n" 0
    ./work/compact export/anchors/main_097_check.txt "$d/part$n" 560600 "$n" .03
    ./work/compact export/anchors/main_097_check.txt "$d/part$n" 560600 "$n" 0
    diff <(tail -1 "$d/full$n.tsv"|cut -f1-26) <(tail -1 "$d/part$n.tsv"|cut -f1-26)
    tail -1 "$d/full$n.tsv"
done
sha256sum compact.c compact.h model.h work/compact > work/compact.sha256
echo 'Validation complete'
