#!/bin/bash
set -euo pipefail
inc=()
if [[ $(uname -s) == Darwin ]]; then
    inc=(-isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1")
fi
${CXX:=c++} "${inc[@]}" -DBD_EXTRA_PAIR -DBD_PROFILE_PAIR -DBD_ANCHOR_PAIR -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared paired/model.cpp -o lib/aprofile.part.so
mv lib/aprofile.part.so lib/aprofile.so
