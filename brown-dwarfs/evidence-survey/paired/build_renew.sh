#!/bin/bash
set -euo pipefail
inc=()
if [[ $(uname -s) == Darwin ]]; then
    inc=(-isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1")
fi
for k in base trend; do
    flag=(-DRENEW_BASE)
    if [[ $k == trend ]];then flag=(-DRENEW_TREND);fi
    ${CXX:=c++} "${inc[@]}" "${flag[@]}" -std=c++17 -O3 -ffp-contract=off -fno-math-errno -fPIC -shared paired/renew.cpp -o lib/renew_$k.part.so
    mv lib/renew_$k.part.so lib/renew_$k.so
done
