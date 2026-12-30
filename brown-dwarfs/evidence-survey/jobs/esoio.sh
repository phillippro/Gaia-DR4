#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=00:40:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2700M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
source operations/pi_eso_env.sh
mkdir -p "$dst/io"
export PYTHONPATH="$dst/io"
if ! python -c 'from astropy.io import fits' 2>/dev/null;then
    python -m pip install --disable-pip-version-check --no-cache-dir --timeout 45 --retries 2 --only-binary=:all: --no-deps --target "$dst/io" astropy==6.1.7 pyerfa==2.0.1.5 astropy-iers-data PyYAML packaging
fi
python -c 'import numpy, scipy, astropy; from astropy.io import fits; print(numpy.__version__,scipy.__version__,astropy.__version__)'
python -m pip freeze --path "$dst/io" > "$dst/requirements.txt"
date -u
