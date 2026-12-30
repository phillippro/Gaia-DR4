#!/bin/bash
set -euo pipefail
inc=()
if [[ $(uname -s) == Darwin ]]; then
    inc=(-isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1")
fi
c++ "${inc[@]}" -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared cold/photo.cpp -o lib/photo.part.so
mv lib/photo.part.so lib/photo.so
