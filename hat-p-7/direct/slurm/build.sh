#!/bin/bash
#SBATCH -p cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --time=00:08:00
#SBATCH --job-name=hp7_build
#SBATCH --output=logs/%x_%j.log
set -eo pipefail
umask 077
module purge
module load gcc/12.3.0
module list
set -u
date; hostname
tar -xzf campaign.tar.gz
sha256sum -c protocol.sha256
sha256sum inputs/states.txt
CC=gcc bash build.sh bench checks direct
cat work/build.txt
./work/checks
mkdir -p work/test/$SLURM_JOB_ID/{all,part}
a=work/test/$SLURM_JOB_ID/all
b=work/test/$SLURM_JOB_ID/part
./work/direct 57 "$a" 4000 0 0 1e-8 10000 0
./work/direct 57 "$b" 4000 .05 0 1e-8 10000 0
./work/direct 57 "$b" 4000 0 0 1e-8 10000 0
diff <(cut -f1-58 "$a/057/latest.tsv") <(cut -f1-58 "$b/057/latest.tsv")
diff <(tail -n1 "$a/057/trace.tsv") <(tail -n1 "$b/057/trace.tsv")
./work/bench 56 12000 0 0
./work/bench 57 12000 0 0
./work/bench 0 30 .04 .01
sha256sum direct.c model.h work/direct inputs/states.txt > work/verified.sha256
date
echo "Compiled and validated"
