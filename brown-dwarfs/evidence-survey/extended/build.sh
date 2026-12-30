#!/bin/bash
set -euo pipefail
inc=()
if [[ $(uname -s) == Darwin ]]; then
    inc=(-isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1")
fi
${CXX:=c++} "${inc[@]}" -DBD_EXTRA_PAIR -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared paired/model.cpp -o lib/pairs14.part.so
mv lib/pairs14.part.so lib/pairs14.so
