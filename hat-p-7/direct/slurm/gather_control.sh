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
sha256sum --quiet -c work/no_c.sha256
files=(omitted/*.tsv)
test "${#files[@]}" -eq 104
awk 'NR==1 || FNR>1' "${files[@]}" > export/no_c.tsv.tmp
mv export/no_c.tsv.tmp export/no_c.tsv
wc -l export/no_c.tsv
