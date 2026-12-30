#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p tmp
if [[ "$(uname -s)" = Darwin ]] && command -v xcrun > /dev/null; then export SDKROOT="$(xcrun --show-sdk-path)"; export CPLUS_INCLUDE_PATH="$SDKROOT/usr/include/c++/v1${CPLUS_INCLUDE_PATH:+:$CPLUS_INCLUDE_PATH}"; fi
dir="${1:-}"
if [[ ! -e "$dir/VBMicrolensingLibrary.cpp" ]]; then
    dir=$(python3 -c 'import VBMicrolensing as m, pathlib; print(pathlib.Path(m.__file__).parent / "lib")')
fi
"${CXX:-c++}" -std=c++14 -fPIC -shared -O3 -I"$dir" src/vbm_wrapper.cpp "$dir"/VBMicrolensingLibrary.cpp -o tmp/vbm.so
