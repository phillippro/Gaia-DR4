#!/bin/sh
# Drive the analysis from any directory. Only "fetch" accesses the network.
set -eu
cd "$(dirname "$0")"
python_exec="${PYTHON:-python3}"
print_exec="${PRINT_PYTHON:-$python_exec}"
export PYTHONPATH="$PWD:$PWD/../continuation"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
export MPLCONFIGDIR="${MPLCONFIGDIR:-$PWD/work/matplotlib}"
export PYTHONDONTWRITEBYTECODE=1
export PYTHONUNBUFFERED=1

verify_results() {
    "$python_exec" -m unittest -v test_paper test_results test_gaia_fit
}
render_paper() {
    "$print_exec" draft.py
}
run_stage() {
    printf '\n--- %s ---\n' "$1"
    "$python_exec" "$@"
}

case "${1:-verify}" in
    verify) verify_results ;;
    fetch)
        run_stage observations.py --fetch --manifest
        "$print_exec" figure_audit.py --fetch
        ;;
    full)
        run_stage observations.py --manifest
        run_stage lineage.py
        if [ -f work/checks/huang2025.pdf ]; then
            "$print_exec" figure_audit.py
        else
            printf '%s\n' 'Using the supplied figure audit. The private PDF cache is empty.'
        fi
        for step in reduce diagnostics selection doppler drift predict \
                    replacement spectroscopy injection power convergence \
                    stress calibration coupled boundaries comparison matched \
                    next_rv gaia_fit scan_bias blend_null blend_diagnostics \
                    blend_trials orientation blend_signal pair_transfer
        do
            run_stage "$step.py"
        done
        run_stage pair_transfer.py --north
        run_stage peak_test.py
        run_stage angle_test.py
        run_stage frequency_control.py
        run_stage flag_controls.py
        run_stage resolved_check.py
        run_stage figures.py
        run_stage epoch_view.py
        verify_results
        render_paper
        ;;
    render) render_paper ;;
    figures) run_stage figures.py ;;
    viewer) run_stage epoch_view.py ;;
    tex) "$print_exec" draft.py --tex-only ;;
    audit) "$print_exec" figure_audit.py ;;
    *) printf '%s\n' 'Usage: sh run.sh {verify|fetch|full|render|figures|viewer|tex|audit}' >&2; exit 2 ;;
esac
