#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p tmp
set -- -std=c++17 -O3 -Wall -Wextra -fPIC -pthread
if [ "$(uname -s)" = Darwin ]; then
    set -- "$@" -dynamiclib -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1"
else
    set -- "$@" -shared
fi
"${CXX:-c++}" "$@" src/fit.cpp src/tracks.cpp -o "tmp/fit.$$.so"
mv "tmp/fit.$$.so" tmp/fit.so
