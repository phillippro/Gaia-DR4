#!/bin/bash
# Build the ESO CLI from the official kit, in an isolated scratch tree.
# Usage: bash operations/eso_build.sh /absolute/work /absolute/gravity-kit-1.9.7-8.tar.gz
set -euo pipefail
work=$1
kit=$2
test "`printf %s "$work"|cut -c1`" = /
test -f "$kit"
test "$(cksum "$kit"|awk '{print $1, $2}')" = "3562455099 205436615"
mkdir -p "$work"/{src,local,logs,home,tmp}
export HOME="$work/home" TMPDIR="$work/tmp"
p=$work/local
export PATH="$p/bin:/usr/bin:/bin:/usr/sbin:/sbin:/usr/local/bin"
export CFLAGS="${BD_OPT:--O1} -std=gnu11 -Wno-error=implicit-function-declaration -Wno-error=incompatible-function-pointer-types -Wno-error=int-conversion" CC=clang CXX=clang++
export CPPFLAGS="-I$p/include" LDFLAGS="-L$p/lib -Wl,-rpath,$p/lib"
export DYLD_FALLBACK_LIBRARY_PATH="$p/lib:/usr/lib:/usr/local/lib"
export PKG_CONFIG_PATH="$p/lib/pkgconfig"
export LC_ALL=C TZ=UTC
# sysctl is unavailable in some restricted macOS sessions. If libtool
# detects no maximum it runs a succession of ld -r commands that corrupt
# local CPL symbol references. getconf ARG_MAX is 1048576 on this machine.
export lt_cv_sys_max_cmd_len=131072
cd "$work/src"
kitdir=gravity-kit-1.9.7-8
if ! test -f extracted; then
  tar -xzf "$kit" --strip-components=1 "$kitdir"/{cfitsio-4.6.3.tar.gz,wcslib-8.4.tar.bz2,erfa-2.0.1.tar.gz,gsl-2.8.tar.gz,fftw-3.3.11.tar.gz,cpl-7.4.tar.gz,esorex-3.14.1.tar.gz,gravity-1.9.7.tar.gz,gravity-pipeline-manual-1.9.7.pdf,README}
  for a in *.tar.*;do
    dir=${a%.tar.*}; mkdir -p "$dir"; tar -xf "$a" --strip-components=1 -C "$dir"
  done
  touch extracted
fi
jobs=${BD_JOBS:-2}
run(){
  dir="$1"; shift
  if test -f "$work/logs/$dir.done"; then return 0;fi
  echo "Start  $(date -u) $dir"
  (
    set -ex
    cd "$work/src/$dir"
    if test "$dir" = cpl-7.4;then export CPPFLAGS="$CPPFLAGS -DCX_DISABLE_ASSERT -DL2_CACHE_BYTES=0";fi
    if test ! -f "$work/logs/$dir.configured"; then
      ./configure --prefix="$p" "$@"
      touch "$work/logs/$dir.configured"
    fi
    for t in libtool libcext/libtool libltdl/libtool; do
      if test -f "$t" && grep -q '^max_cmd_len=$' "$t"; then
        sed -i.bak 's/^max_cmd_len=$/max_cmd_len=131072/' "$t"
      fi
    done
    case "$dir" in
      cfitsio*) make -j"$jobs" ;;
      wcslib*) make -j"$jobs" build ;;
      *) make -j"$jobs";;
    esac
    make install
  ) > "$work/logs/$dir.log" 2>&1
  touch "$work/logs/$dir.done"
  echo "Done   $(date -u) $dir"
}
common=(--disable-static --enable-shared)
extra=(--with-extra-includes="$p/include" --with-extra-libs="$p/lib")
run cfitsio-4.6.3 --enable-reentrant --disable-curl --disable-static --enable-shared
run wcslib-8.4 --disable-fortran --with-cfitsiolib="$p/lib" --with-cfitsioinc="$p/include" --without-pgplot
run erfa-2.0.1 "${common[@]}"
run gsl-2.8 "${common[@]}"
if ! test -d fftwf; then mkdir fftwf;tar -xzf fftw-3.3.11.tar.gz --strip-components=1 -C fftwf;fi
run fftw-3.3.11 "${common[@]}" --disable-fortran
run fftwf "${common[@]}" --enable-float --disable-fortran
run cpl-7.4 "${common[@]}" "${extra[@]}" --with-wcslib="$p" --with-fftw="$p" --with-cfitsio="$p" --with-system-cext=no --enable-gasgano=no
export SDKROOT="$(xcrun --show-sdk-path)"
export CPLUS_INCLUDE_PATH="$SDKROOT/usr/include/c++/v1"
export CPLDIR="$p" GSLDIR="$p" ERFADIR="$p" LIBRARY_PATH="$p/lib"
run esorex-3.14.1 "${extra[@]}" --with-cext="$p" --with-cpl="$p" --disable-python-recipes
if ! command -v pkg-config >/dev/null; then
  # https://distfiles.ariadne.space/pkgconf/pkgconf-2.3.0.tar.xz
  pkgpath=$(dirname "$kit")/pkgconf-2.3.0.tar.xz
  test "$(shasum -a 256 "$pkgpath" | cut -f1 -d' ')" = 3a9080ac51d03615e7c1910a0a2a8df08424892b5f13b0628a204d3fcce0ea8b
  if test ! -d pkgconf-2.3.0; then tar -xf "$pkgpath"; fi
  run pkgconf-2.3.0 --disable-static
  if test ! -e "$p/bin/pkg-config"; then ln -s pkgconf "$p/bin/pkg-config"; fi
fi
export LIBCURL_CFLAGS="-I$SDKROOT/usr/include" LIBCURL_LIBS="$(curl-config --libs)"
run gravity-1.9.7 "${extra[@]}" --with-cpl="$p" --with-gsl="$p" --with-erfa="$p"
cd "$work"
"$p/bin/esorex" --version
"$p/bin/esorex" --recipe-dir="$p/lib" --recipes
