#!/bin/bash
set -euo pipefail
inc=()
if [[ $(uname -s) == Darwin ]]; then
    inc=(-isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1")
fi
${CXX:=c++} "${inc[@]}" -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared extended/marginal.cpp -o lib/marginal.part.so
mv lib/marginal.part.so lib/marginal.so
