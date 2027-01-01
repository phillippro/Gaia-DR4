#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p tmp
lib=$(python3 -c "import rebound; assert rebound.__version__.startswith('4.');print(rebound.__libpath__)")
inc=$(python3 -c "import rebound,pathlib;print(pathlib.Path(rebound.__file__).parent)")
"${CC:-cc}" -std=gnu11 -O3 -fPIC -I"$inc" -c src/rebound_c.c -o "tmp/cshim.$$.o"
trap 'rm -f "tmp/cshim.$$.o"' EXIT
set -- -std=c++17 -Wall -Wextra -fPIC -O3 -pthread
if [ "$(uname -s)" = Darwin ]; then
    set -- "$@" -dynamiclib -isystem "$(xcrun --show-sdk-path)/usr/include/c++/v1"
else
    set -- "$@" -shared
fi
"${CXX:-c++}" "$@" src/newton.cpp "tmp/cshim.$$.o" "$lib" -Wl,-rpath,"$(dirname "$lib")" -o "tmp/newton.$$.so"
mv "tmp/newton.$$.so" tmp/newton.so
