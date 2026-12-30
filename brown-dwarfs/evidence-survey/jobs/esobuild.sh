#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=6
#SBATCH --ntasks=1
#SBATCH --mem=7400M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
source operations/pi_eso_env.sh
set -u
root=$PWD
tag=$(basename "$kit")
if ! test -f "$dst/$tag"; then
    curl -fsSL --connect-timeout 40 --retry 3 --max-time 1800 "$kit" -o "$dst/$tag.download"
    test "$(sha256sum "$dst/$tag.download" |cut -d' ' -f1)" = "$(head -1 operations/eso_kit.sha256|cut -d' ' -f1)"
    mv "$dst/$tag.download" "$dst/$tag"
fi
grep "$tag" "$root/operations/eso_kit.sha256" | (cd "$dst"; sha256sum -c -)
work="$dst/toolchain"
p="$work/local"
mkdir -p "$work"/{logs,src,home,tmp,local}
export HOME="$work/home" TMPDIR="$work/tmp" LC_ALL=C TZ=UTC
export CC=gcc CXX=g++ CFLAGS="-O2 -std=gnu11 -ffp-contract=off"
export CPPFLAGS="-I$p/include" LDFLAGS="-L$p/lib -Wl,-rpath,$p/lib"
export PATH="$p/bin:$PATH" LD_LIBRARY_PATH="$p/lib:$LD_LIBRARY_PATH"
export PKG_CONFIG_PATH="$p/lib/pkgconfig:$p/lib64/pkgconfig:${PKG_CONFIG_PATH:-}"
gcc --version |head -1
cd "$work/src"
if ! test -f extracted; then
    k=gravity-kit-1.9.7-8
    tar -xzf "$dst/$tag" --strip-components=1 "$k"/{cfitsio-4.6.3.tar.gz,wcslib-8.4.tar.bz2,erfa-2.0.1.tar.gz,gsl-2.8.tar.gz,fftw-3.3.11.tar.gz,cpl-7.4.tar.gz,esorex-3.14.1.tar.gz,gravity-1.9.7.tar.gz,README}
    tail -n +2 "$root/operations/eso_kit.sha256"|sha256sum -c -
    for f in *.tar.*;do
        dir=${f%.tar.*};mkdir -p "$dir";tar -xf "$f" --strip-components=1 -C "$dir"
    done
    mkdir -p fftwf;tar -xf fftw-3.3.11.tar.gz --strip-components=1 -C fftwf
    touch extracted
fi
jobs=$SLURM_CPUS_PER_TASK
compilekit(){
    dir="$1";shift
    if test -f "$work/logs/$dir.done";then return 0;fi
    echo Begin "$dir" $(date -u)
    (
        set -ex
        cd "$work/src/$dir"
        if ! test -f "$work/logs/$dir.configured";then
            ./configure --prefix="$p" "$@"
            touch "$work/logs/$dir.configured"
        fi
        case "$dir" in
            wcslib*) make -j"$jobs" build;;
            *) make -j"$jobs";;
        esac
        make install
    ) > "$work/logs/$dir.log" 2>&1
    touch "$work/logs/$dir.done"
    echo Finish "$dir" $(date -u)
}
common=(--disable-static --enable-shared)
extra=(--with-extra-includes="$p/include" --with-extra-libs="$p/lib")
compilekit cfitsio-4.6.3 --enable-reentrant --disable-curl "${common[@]}"
compilekit wcslib-8.4 --disable-fortran --with-cfitsiolib="$p/lib" --with-cfitsioinc="$p/include" --without-pgplot
compilekit erfa-2.0.1 "${common[@]}"
compilekit gsl-2.8 "${common[@]}"
compilekit fftw-3.3.11 "${common[@]}" --disable-fortran
compilekit fftwf "${common[@]}" --enable-float --disable-fortran
compilekit cpl-7.4 "${common[@]}" "${extra[@]}" --with-wcslib="$p" --with-fftw="$p" --with-cfitsio="$p" --with-system-cext=no --enable-gasgano=no
export CPLDIR="$p" GSLDIR="$p" ERFADIR="$p"
compilekit esorex-3.14.1 "${extra[@]}" --with-cext="$p" --with-cpl="$p" --disable-python-recipes
compilekit gravity-1.9.7 "${extra[@]}" --with-cpl="$p" --with-gsl="$p" --with-erfa="$p"
cd "$work"
"$p/bin/esorex" --version
"$p/bin/esorex" --recipe-dir="$p/lib" --recipes|tee "$work/recipes.log"
grep gravity_vis "$work/recipes.log"
date -u
