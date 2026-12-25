#!/bin/bash
# Build the pinned PyPI distributions directly as C libraries. No network needed.
set -eu
cd "$(dirname "$0")"
export LC_ALL=C
mkdir -p work/obj
(
 cd work/vendor
 if command -v sha256sum >/dev/null; then sha256sum -c ../../sources.sha256; else shasum -a 256 -c ../../sources.sha256; fi
 for name in rebound-4.6.0 reboundx-4.6.2; do
  if [ ! -d "$name" ]; then tar -xzf "$name.tar.gz"; fi
 done
)
rb=work/vendor/rebound-4.6.0/src
rx=work/vendor/reboundx-4.6.2/src
export CC=${CC:-cc}
flags=(-std=c99 -O3 -fno-math-errno -ffp-contract=off -D_GNU_SOURCE -DLIBREBOUND -DLIBREBOUNDX -Wno-unknown-pragmas -I"$rb" -I"$rx")
echo "$CC ${flags[*]}" > work/build.txt
"$CC" --version >> work/build.txt
if [ ! -f work/obj/lib.a ] || [ build.sh -nt work/obj/lib.a ]; then
 for path in "$rb"/*.c "$rx"/*.c; do
  object=work/obj/$(basename "$(dirname "$(dirname "$path")")")_$(basename "$path" .c).o
  "$CC" "${flags[@]}" -c "$path" -o "$object"
 done
 ar rcs work/obj/lib.a work/obj/*.o
fi
for src in "$@"; do
 "$CC" "${flags[@]}" -Wall -Wextra "$src.c" work/obj/lib.a -lm -o "work/$src"
done
