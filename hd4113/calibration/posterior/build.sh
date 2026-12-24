#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p ../work/posterior
if [ "$(uname)" = Darwin ]; then
    sdk=$(xcrun --show-sdk-path)
    set -- -isysroot "$sdk" -isystem "$sdk/usr/include/c++/v1"
else
    set --
fi
"${CXX:-c++}" "$@" -std=c++17 -O3 -shared -fPIC -Wall -Wextra likelihood.cpp -o ../work/posterior/likelihood.so
