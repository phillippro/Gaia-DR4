#!/bin/bash
# Recompute forecasts without a network connection or a parent survey checkout.
set -eu
cd "$(dirname "$0")/.."
mkdir -p tmp/pdfs output/pdf
export MPLCONFIGDIR="$PWD/tmp/mpl"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OMP_NUM_THREADS=1
if [ ! -f results/windows.csv ] || [ "${1:-}" = "--new-geometry" ]; then
    python3 design/visibility.py
fi
for step in cd robust phase scatter hd spacing mocks feasibility coherence targets sequence etc figures verify; do
    echo "Running $step"
    python3 "design/$step.py"
done
for key in cd pilot monitor; do
    (cd science && pdflatex -halt-on-error -interaction=nonstopmode -output-directory=../tmp/pdfs "$key.tex" >../tmp/pdfs/"$key".txt)
    if grep -q 'Overfull' tmp/pdfs/"$key".txt; then
        echo "Check $key typesetting before distributing." >&2
        exit 1
    fi
    cp "tmp/pdfs/$key.pdf" output/pdf/
done
python3 design/guide.py
python3 design/audit_pdf.py
