#!/bin/sh
set -eu
cd "$(dirname "$0")/../posterior"
mkdir -p ../work/inference
if [ "$(uname)" = Darwin ]; then
    sdk=$(xcrun --show-sdk-path)
    set -- -isysroot "$sdk" -isystem "$sdk/usr/include/c++/v1"
else
    set --
fi
out=../work/inference/likelihood.so
"${CXX:-c++}" "$@" -std=c++17 -O3 -shared -fPIC -Wall -Wextra likelihood.cpp -o "$out.$$"
mv "$out.$$" "$out"
