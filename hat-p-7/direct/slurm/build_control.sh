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
sha256sum -c no_c.sha256
CC=gcc bash build.sh no_c
for j in 124 125;do
    ./work/no_c "$j" 15000
done
sha256sum no_c.c work/no_c > work/no_c.sha256
