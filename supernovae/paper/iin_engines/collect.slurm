#!/bin/bash
#SBATCH --job-name=sn15da-export
#SBATCH --partition=cpu
#SBATCH --time=00:15:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1500M
#SBATCH -o logs/export-%j.out
#SBATCH -e logs/export-%j.err
set -eo pipefail
umask 077
export PYTHONDONTWRITEBYTECODE=1
sha256sum --check runner.sha
sha256sum --check controls/checks.sha
sha256sum --check extra/checks.sha
python3 --version
python3 collect.py
python3 verify.py --tables
tar -czf fit_tables.tgz output/runs.csv output/parameters.csv output/derived.csv output/predictions.csv.gz output/trace.csv.gz output/heldout.csv output/forecast.csv output/comparison.csv output/sampler_check.csv
sha256sum fit_tables.tgz
ls -lh fit_tables.tgz
