#!/bin/bash
#SBATCH -p cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --output=logs/%x_%A_%a.log
#SBATCH --signal=USR1@120
set -eo pipefail
umask 077
module purge
module load gcc/12.3.0
set -u
sha256sum --quiet -c work/verified.sha256
sha256sum --quiet -c work/bridge.sha256
sha256sum --quiet -c work/compact.sha256
id=$SLURM_ARRAY_TASK_ID
branch=$(printf '%03d' "$id")
group=$1
resolution=$2
name=${group}_${branch}_check
tree=runs/bridge${group}${resolution}
state=export/anchors/${group}_${branch}_guard${resolution}.txt
code=./work/direct
init=./work/bridge
eps=1e-8
qp=10000
if [ "$group" = tight ]; then eps=1e-10; fi
if [ "$group" = weak ]; then qp=1000000; fi
if [ "$group" = rep ]; then
    sha256sum --quiet -c work/rep.sha256
    code=./work/rep
    init=./work/rep_bridge
fi
mkdir -p "$tree"
if [ ! -d "$tree/$branch" ]; then
    case $(tail -1 "continuations/${name}_${resolution}.tsv" | cut -f2) in
        guard_*|midpoint_failed) ;;
        *) echo "Not paused at a guard" >&2; exit 1 ;;
    esac
    ./work/handoff "export/anchors/$name.txt" "continuations/${name}_${resolution}.bin" "$state"
    "$init" "$state" "$tree"
fi
exec "$code" "$id" "$tree" "$3" "$4" 0 "$eps" "$qp" 0
