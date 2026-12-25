#!/bin/bash
#SBATCH -p cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --output=logs/%x_%j.log
set -eo pipefail
umask 077
module purge
module load gcc/12.3.0 python/3.11.7-gcc-12.3.0
set -u
sha256sum --quiet -c work/verified.sha256
sha256sum --quiet -c work/compact.sha256
sha256sum --quiet -c work/bridge.sha256
sha256sum -c retro.sha256
CC=gcc python3 build_allmass.py
code=work/allmass
"$code/validation" export/anchors/full_*_check.txt
"$code/test" export/anchors/full_*_check.txt
d=work/maptest_$SLURM_JOB_ID
mkdir -p "$d"
a=export/anchors/full_125_check.txt
for n in 16 32; do
    "$code/compact" "$a" "$d/base$n" 686600 "$n" 0
    "$code/compact" "$a" "$d/test$n" 686600 "$n" .03
    "$code/compact" "$a" "$d/test$n" 686600 "$n" 0
    diff <(tail -1 "$d/base$n.tsv" | cut -f1-26) <(tail -1 "$d/test$n.tsv" | cut -f1-26)
    tail -1 "$d/base$n.tsv"
done
"$code/handoff" "$a" "$d/base32.bin" "$d/start.txt"
"$code/bridge" "$d/start.txt" "$d"
./work/direct 125 "$d" 686630 0 0 1e-8 10000 1
"$code/compact" "$a" "$d/base32" 686630 32 0
tail -1 "$d/base32.tsv"
tail -1 "$d/125/latest.tsv"
sha256sum build_allmass.py allmass.h allmass_test.c anchor.c validation.c work/allmass/{test,compact,anchor,bridge,handoff,validation} >work/allmass.sha256
echo "Validation complete"
