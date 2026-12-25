#!/bin/sh
# Optional. Run python3 sources.py under direct/ once if either source is absent.
set -eu
cd "$(dirname "$0")"/../direct
mkdir -p ../paper/work
bash build.sh
"${CC:-cc}" -std=c99 -O3 -fno-math-errno -ffp-contract=off -D_GNU_SOURCE \
    -DLIBREBOUND -DLIBREBOUNDX -Wno-unknown-pragmas -I. \
    -Iwork/vendor/rebound-4.6.0/src -Iwork/vendor/reboundx-4.6.2/src \
    ../paper/analysis/force_check.c work/obj/lib.a -lm -o ../paper/work/force_check
../paper/work/force_check
