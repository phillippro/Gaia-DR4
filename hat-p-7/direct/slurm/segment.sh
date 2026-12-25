#!/bin/bash
#SBATCH -p cpu
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 1
#SBATCH --output=logs/%x_%A_%a.log
#SBATCH --signal=USR1@120
# Continue a guarded orbit. Every stage gets distinct output files.
# bridge: IAS15 after a guard in the indicated split leg.
# back:   the next split leg after an IAS15 pause, once the hierarchy recovers.
set -eo pipefail
umask 077
module purge
module load gcc/12.3.0
set -u
sha256sum --quiet -c work/verified.sha256
sha256sum --quiet -c work/compact.sha256
sha256sum --quiet -c work/bridge.sha256
action=$1
group=$2
resolution=$3
leg=$4
target=$5
budget=$6
id=$SLURM_ARRAY_TASK_ID
branch=$(printf '%03d' "$id")
test "$leg" -ge 1
case "$resolution" in 16|32) ;; *) exit 2 ;; esac
tag=check
suffix=
if [ "$leg" -gt 1 ]; then
    tag="back${leg}m$resolution"
    suffix="x$leg"
fi
prefix=${group}_${branch}
tree=runs/bridge${group}${resolution}${suffix}
state=export/anchors/${prefix}_guard${resolution}${suffix}.txt
code=./work/direct
tools=./work
init=./work/bridge
extract=./work/anchor
eps=1e-8
qp=10000
gr=0
case "$group" in
    main) ;;
    tight) eps=1e-10 ;;
    weak) qp=1000000 ;;
    rep) sha256sum --quiet -c work/rep.sha256
         code=./work/rep
         init=./work/rep_bridge
         extract=./work/rep_anchor ;;
    full|retro9|retro10|retro11|retro12)
        sha256sum --quiet -c work/allmass.sha256
        tools=./work/allmass
        init=$tools/bridge
        extract=$tools/anchor
        if [ "$group" != full ]; then eps=1e-${group#retro}; fi
        gr=1 ;;
    *) exit 2 ;;
esac
case "$action" in
    bridge)
        anchor=export/anchors/${prefix}_${tag}.txt
        previous=continuations/${prefix}_${tag}_${resolution}
        mkdir -p "$tree"
        if [ ! -d "$tree/$branch" ]; then
            case $(tail -1 "$previous.tsv" | cut -f2) in
                guard_*|midpoint_failed) ;;
                *) echo 'The split solution has no unresolved guard' >&2; exit 1 ;;
            esac
            "$tools/handoff" "$anchor" "$previous.bin" "$state"
            "$init" "$state" "$tree"
        fi
        exec "$code" "$id" "$tree" "$target" "$budget" 0 "$eps" "$qp" "$gr" ;;
    back)
        tag="back$((leg+1))m$resolution"
        anchor=export/anchors/${prefix}_${tag}.txt
        next=continuations/${prefix}_${tag}_${resolution}
        if [ ! -f "$anchor" ]; then
            awk -F'\t' 'NR==2 {ok=($10=="active" && $11=="budget" && $55==1 &&
                         $15>0 && $15<.1 && $16<.1 && $17>1.1*$26 &&
                         $20>8.5*$15)} END{exit !ok}' "$tree/$branch/latest.tsv"
            "$extract" "$id" "$tree" "$anchor"
        fi
        exec "$tools/compact" "$anchor" "$next" "$target" "$resolution" "$budget" ;;
    *) exit 2 ;;
esac
