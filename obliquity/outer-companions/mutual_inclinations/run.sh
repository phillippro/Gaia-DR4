#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="${TMPDIR:-/tmp}/mpl_obliq_dr4"
mkdir -p results/draws logs
run_stage(){
  stage="$1"
  shift
  printf 'Running %s\n' "$stage"
  "$@" > "logs/$stage.log" 2>&1 || { tail -25 "logs/$stage.log"; exit 1; }
}
run_python(){
  pyname="$1"
  shift
  run_stage "$pyname" python3 -u "$pyname.py" "$@"
}
run_stage inputs python3 -u verify.py --inputs
if [ "${1:-}" = "--check" ]; then
    python3 -u verify.py
    if command -v node >/dev/null 2>&1; then node test_controls.js; fi
    exit 0
fi
run_stage compile cc -O3 -std=c99 -fPIC -shared orbit_kernel.c -lm -o orbit_kernel.new.so
mv orbit_kernel.new.so orbit_kernel.so
if [ "${1:-}" != "--summarize" ]; then
    for pyname in ranks extended figures_check geometry robustness precession survey power_observed followup spin_prior spin arcs astrometry detection
    do
        run_python "$pyname"
    done
    run_stage quick python3 -u smc.py
    run_stage deep python3 -u smc.py --n 2048 --steps 14 --key deep
    run_stage refined python3 -u smc.py --n 4096 --steps 24 --key refined
    run_stage combine python3 -u combine.py
    run_stage intermediate python3 -u combine.py --intermediate
    run_stage intermediate_psi python3 -u psi_checks.py deep intermediate
    run_python validate_math
    run_python validate_draws
fi
run_stage astro python3 -u combine.py --primary
run_python psi_checks
run_python catalog
run_stage spin_gaia python3 -u spin.py gaia refined
run_python plots
run_python inference_plot
run_python report
run_stage verify python3 -u verify.py
if command -v node >/dev/null 2>&1; then run_stage controls node test_controls.js; fi
cat logs/verify.log
