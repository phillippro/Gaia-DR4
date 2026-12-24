#!/bin/sh
# Public Gaia workflow. The separate joint and posterior analyses require local velocity inputs.
set -eu
cd "$(dirname "$0")"
py=${PYTHON:-python3}
export OPENBLAS_NUM_THREADS=1
export MPLCONFIGDIR="${MPLCONFIGDIR:-$PWD/work/mpl}"
mkdir -p work
if [ ! -f work/epoch.xml ]; then
    if [ "${OFFLINE:-0}" = 1 ]; then
        echo "Missing work/epoch.xml in offline mode" >&2
        exit 1
    fi
    url=$("$py" -c 'from orbit import URL; print(URL)')
    curl -fL --retry 2 --connect-timeout 30 --max-time 240 "$url" -o work/epoch.xml.part
    "$py" -c 'from orbit import read_epoch; read_epoch("work/epoch.xml.part")'
    mv work/epoch.xml.part work/epoch.xml
fi
"$py" -m unittest -v test_calibration
"$py" calibrate.py
"$py" inclination.py
"$py" plot.py
