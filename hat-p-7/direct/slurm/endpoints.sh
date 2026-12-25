#!/bin/bash
#SBATCH -N 1
#SBATCH -p cpu
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --output=logs/%x_%j.log
# Read only the final paired checkpoint in each run directory.
set -eo pipefail
umask 077
module purge
module load gcc/12.3.0
set -u
sha256sum --quiet -c work/verified.sha256
sha256sum --quiet -c endpoints.sha256
gcc -std=c99 -O3 -fno-math-errno -ffp-contract=off -D_GNU_SOURCE -DLIBREBOUND -DLIBREBOUNDX \
    -Wno-unknown-pragmas -Iwork/vendor/rebound-4.6.0/src -Iwork/vendor/reboundx-4.6.2/src \
    -Wall -Wextra endpoints.c work/obj/lib.a -lm -o work/endpoints
./work/endpoints "$@" | gzip -n -9 > export/endpoints.tsv.gz.part
gzip -t < export/endpoints.tsv.gz.part
mv export/endpoints.tsv.gz.part export/endpoints.tsv.gz
sha256sum endpoints.c slurm/endpoints.sh work/endpoints export/endpoints.tsv.gz
wc -c export/endpoints.tsv.gz
