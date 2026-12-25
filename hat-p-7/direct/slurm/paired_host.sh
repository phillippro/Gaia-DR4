#!/bin/bash
#SBATCH -p cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --output=logs/%x_%A_%a.log
#SBATCH --signal=USR1@120
# Conditional stellar tide. Use a distinct tree and the shared Cartesian input.
set -eo pipefail
umask 077
module purge
module load gcc/12.3.0
set -u
test "$SLURM_ARRAY_TASK_ID" -eq 125
n=$1
total=$2
cap=$3
case "$n" in 16|32) ;; *) exit 2;; esac
test "$total" -le 2000000
dir=work/conditional
anchor=export/anchors/full_125_check.txt
for f in work/verified.sha256 work/allmass.sha256 "$dir/source.sha256"; do
    sha256sum --quiet -c "$f"
done
exe="$dir/compact$n"
if ! test -e "$exe"; then
    gcc -std=c99 -O3 -fno-math-errno -ffp-contract=off -D_GNU_SOURCE -DLIBREBOUND -DLIBREBOUNDX \
        -Wno-unknown-pragmas -I. -Iwork/vendor/rebound-4.6.0/src -Iwork/vendor/reboundx-4.6.2/src \
        -Wall -Wextra "$dir/compact.c" work/obj/lib.a -lm -o "$exe"
    sha256sum "$exe" > "$exe.sha256"
fi
sha256sum -c "$exe.sha256"
exec "$exe" "$anchor" "$dir/weak$n" "$total" "$n" "$cap"
