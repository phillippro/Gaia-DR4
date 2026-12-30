#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=00:08:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=1024M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
source operations/pi_eso_env.sh
for url in "$kit" "https://dataportal.eso.org/dataPortal/file/$test_id";do
    file="$dst/bonus_$(basename "$url").head"
    if curl -fsSL --connect-timeout 15 --max-time 55 --range 0-4095 --max-filesize 16384 -D "$file.txt" "$url" -o "$file";then
        wc -c "$file"
        file "$file"
    else
        echo "Public product header unavailable"
    fi
    grep -iE '^HTTP/|^content-(length|range|type)' "$file.txt" || true
done
command -v pkg-config || true
module -t avail py-astropy 2>&1|head -10
date -u
