#!/bin/bash
#SBATCH --job-name=bd_gravity
#SBATCH --partition=cpu
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=4
#SBATCH --ntasks=1
#SBATCH --mem=6500M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
umask 077
# Install a version-pinned official software distribution, never raw observations.
if [ -z "${https_proxy:-}" ] && [ -z "${HTTPS_PROXY:-}" ]; then
    export http_proxy=http://proxy.pi.sjtu.edu.cn:3004/ https_proxy=http://proxy.pi.sjtu.edu.cn:3004/
fi
top="$PWD/eso"
mkdir -p "$top"/{software,calib,home,source}
export HOME="$top/home"
cd "$top/source"
kit=gravity-kit-1.9.7-1.tar.gz
url="https://ftp.eso.org/pub/dfs/pipelines/instruments/gravity/$kit"
if [ ! -f "$kit" ]; then
    /usr/bin/curl --cacert /etc/pki/tls/certs/ca-bundle.crt -fSL --connect-timeout 15 --max-time 1800 --silent --show-error --retry 2 "$url" -o "$kit.part"
    mv "$kit.part" "$kit"
fi
echo "3e7e2595030ffa0223a26b6eee8a3030396ce9a6a80baffe646e5b9a3d1bb208  $kit" | sha256sum -c -
tar -xzf "$kit"
cd gravity-kit-1.9.7-1
perl ./install_pipeline -ignore_esorex_rc -makeopts=-j4 "$top/software" "$top/calib" >"$top/install.log" 2>&1 || { tail -50 "$top/install.log"; exit 2; }
export PATH="$top/software/bin:$PATH" LD_LIBRARY_PATH="$top/software/lib:$top/software/lib64:$LD_LIBRARY_PATH"
esorex --version
esorex --recipes |grep gravity
date -u

