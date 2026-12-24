#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
case_name=$1
out=../work/posterior/gravity/$case_name
mkdir -p "$out"
batch() {
    action=$1
    shift
    pids=""
    for idx in 0 1 2 3; do
        python3 gravity.py "$case_name" "$action" "$idx" "$@" > "$out/${action}$idx.log" 2>&1 &
        pids="$pids $!"
    done
    failed=0
    for pid in $pids; do wait "$pid" || failed=1; done
    if [ "$failed" -ne 0 ]; then tail -n 12 "$out"/"$action"*.log; exit 1; fi
}
case "$case_name" in
    global|wide) test -f ../work/posterior/gravity/local/proposal.npz ;;
    *) batch pilot --chunks 6 ;;
esac
python3 gravity.py "$case_name" train
batch production --steps 16000
