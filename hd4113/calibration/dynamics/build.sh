#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p ../work/dynamics
if [ "$(uname)" = Darwin ]; then
    sdk=$(xcrun --show-sdk-path)
    set -- -isysroot "$sdk" -isystem "$sdk/usr/include/c++/v1"
else
    set --
fi
"${CXX:-c++}" "$@" -std=c++17 -O3 -shared -fPIC -Wall -Wextra secular.cpp -o ../work/dynamics/secular.so
"${CXX:-c++}" "$@" -DFOURTH -std=c++17 -O3 -shared -fPIC -Wall -Wextra secular.cpp -o ../work/dynamics/fourth.so
"${CXX:-c++}" "$@" -DFOURTH -DBULGES -std=c++17 -O3 -shared -fPIC -Wall -Wextra secular.cpp -o ../work/dynamics/bulges.so
"${CXX:-c++}" "$@" -std=c++17 -O3 -shared -fPIC -Wall -Wextra wide.cpp -o ../work/dynamics/wide.so
inc=$(python3 -c 'import rebound, pathlib; print(pathlib.Path(rebound.__file__).parent)')
"${CC:-cc}" -I"$inc" -std=gnu11 -O3 -shared -fPIC -Wall -Wextra inner_pn.c -o ../work/dynamics/inner_pn.so
