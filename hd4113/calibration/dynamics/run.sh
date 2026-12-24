#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
out="$PWD/../work/dynamics"
export MPLBACKEND=Agg MPLCONFIGDIR="$out/mpl"
if [ -d "$out/nosp" ] || [ -f "$out/global_past.npz" ] || [ -f "$out/global_fourth.npz" ]; then
    echo "Use a fresh work/dynamics directory to protect existing fits." >&2
    exit 1
fi
mkdir -p "$out"
./build.sh
python3 -m unittest -v test_dynamics
(
    cd ../posterior
    ./build.sh
    python3 -m unittest -v test_posterior test_gravity
    python3 verify_gravity.py
)
for fit in nosp sp15 sp16 anchor anchor2; do
    python3 holdout.py "$fit"
done
python3 holdout_report.py
python3 joint_prediction.py
./experiments.sh
python3 variants.py
python3 fourth.py fourth --workers 3
python3 fourth.py cold4
for test in q02_4 q05_4 random4 long4; do
    python3 fourth.py "$test" --workers 2
done
python3 precession.py
python3 apsides.py
python3 wide.py
python3 validate_direct.py ias15 --workers 3
python3 validate_direct.py whfast --workers 3
python3 direct_report.py
python3 baseline.py
python3 response.py
python3 astrometry.py
python3 influence.py
python3 physical_checks.py
python3 imaging.py
python3 statistics_report.py
python3 plot_results.py
python3 viewer.py
if command -v node >/dev/null 2>&1; then
    node check_viewer.js "$out/HD4113.html"
fi
python3 verify.py
