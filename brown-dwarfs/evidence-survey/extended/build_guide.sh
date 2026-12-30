#!/bin/bash
set -euo pipefail
inc=()
if [[ $(uname -s) == Darwin ]]; then
    inc=(-isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1")
fi
${CXX:=c++} "${inc[@]}" -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared extended/guide.cpp -o lib/guide.part.so
mv lib/guide.part.so lib/guide.so
