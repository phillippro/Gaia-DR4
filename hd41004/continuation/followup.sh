#!/bin/sh
# Run from the continuation directory. Inputs stay read-only.
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MPLBACKEND=Agg
python="${PYTHON:-python3}"
data="${HD41004_DATA:-../../../../dwarfs/data/combined/HD41004}"
hip="${HD41004_HIP:-$data/../hip1/hip1.csv}"
imaging="${HD41004_IMAGING:-$data/../../../imaging}"
hgca="${HD41004_HGCA:-$data/../../HGCA_vEDR3.csv}"
base="${HD41004_OUT:-results}"
out="${1:-work/followup}"
work="${HD41004_WORK:-work/followup_cache}"
export HD41004_DATA="$data" HD41004_HIP="$hip" HD41004_IMAGING="$imaging"
export HD41004_HGCA="$hgca"
export HD41004_DR3="${HD41004_DR3:-$data/../../../periodogram/data/nasa}"
export HD41004_OUT="$base" HD41004_FOLLOWUP="$out"

run_stage() {
    case "$1" in
        holdouts)
            "$python" holdouts.py --data "$data" --work "$work/holdouts" --out "$out" \
                --workers "${HD41004_WORKERS:-1}"
            ;;
        catalogue)
            "$python" epoch_audit.py --data "$data" --hip "$hip" --base "$base" --out "$out"
            ;;
        speckle)
            "$python" speckle.py --data "$data" --hip "$hip" --imaging "$imaging" \
                --base "$base" --out "$out"
            "$python" inclination.py --data "$data" --hip "$hip" --imaging "$imaging" --out "$out"
            ;;
        scans)
            "$python" hip_scan.py --data "$data" --base "$base" --out "$out"
            "$python" hip_joint.py --data "$data" --imaging "$imaging" --out "$out"
            ;;
        pairs)
            "$python" pairs.py --data "$data" --out "$out"
            ;;
        design)
            "$python" rv_design.py --data "$data" --base "$base" --work "$work/rv" --out "$out"
            "$python" discriminate.py --work "$work/rv" --out "$out"
            "$python" cadence.py --work "$work/rv" --out "$out"
            ;;
        search)
            "$python" hip_search.py --data "$data" --imaging "$imaging" --work "$work/rv" --out "$out"
            "$python" hip_refine.py --data "$data" --imaging "$imaging" --out "$out"
            ;;
        motion)
            "$python" hgca.py --data "$data" --hgca "$hgca" --base "$base" --out "$out"
            "$python" hgca_blend.py --data "$data" --hgca "$hgca" --base "$base" --out "$out"
            "$python" hgca_joint.py --data "$data" --hgca "$hgca" --imaging "$imaging" \
                --base "$base" --out "$out"
            "$python" motion_stress.py --data "$data" --hgca "$hgca" --imaging "$imaging" \
                --base "$base" --out "$out"
            ;;
        sampling)
            "$python" gaia_check.py --data "$data" --hgca "$hgca" --other "$HD41004_DR3" \
                --base "$base" --out "$out"
            ;;
        figures)
            "$python" sky_plan.py --base "$base" --out "$out"
            "$python" followup_figure.py --out "$out"
            "$python" motion_figure.py --out "$out"
            ;;
        check)
            "$python" -m unittest -v test_continuation test_followup
            ;;
        *) printf 'Unknown stage %s\n' "$1" >&2; exit 2 ;;
    esac
}
if [ "$#" -gt 0 ]; then shift; fi
if [ "$#" -eq 0 ]; then
    set -- holdouts catalogue speckle scans pairs design search motion sampling figures check
fi
for stage do run_stage "$stage"; done
