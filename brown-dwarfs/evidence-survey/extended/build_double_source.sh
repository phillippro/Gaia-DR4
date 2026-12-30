#!/bin/bash
set -euo pipefail
inc=()
if [[ $(uname -s) == Darwin ]]; then
    inc=(-isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1")
fi
${CXX:=c++} "${inc[@]}" -DBD_EXTRA_PAIR -DBD_DOUBLE_SOURCE -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared paired/model.cpp -o lib/double_source.part.so
mv lib/double_source.part.so lib/double_source.so
