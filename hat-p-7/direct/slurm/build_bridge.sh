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
sha256sum --quiet -c work/rep.sha256
sha256sum --quiet -c work/compact.sha256
CC=gcc bash build.sh handoff bridge rep_bridge
d=work/bridge_test_$SLURM_JOB_ID
mkdir -p "$d"
./work/compact export/anchors/main_097_check.txt "$d/early" 560220 16 0
./work/handoff export/anchors/main_097_check.txt "$d/early.bin" "$d/start.txt"
./work/bridge "$d/start.txt" "$d"
./work/direct 97 "$d" 560250 0 0 1e-8 10000 0
./work/compact export/anchors/main_097_check.txt "$d/early" 560250 16 0
tail -1 "$d/early.tsv"
tail -1 "$d/097/latest.tsv"
sha256sum bridge.c handoff.c rep_bridge.c work/bridge work/handoff work/rep_bridge > work/bridge.sha256
