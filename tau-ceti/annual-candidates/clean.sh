set -eu
cd "$(dirname "$0")"
python reduce.py
bash run.sh
