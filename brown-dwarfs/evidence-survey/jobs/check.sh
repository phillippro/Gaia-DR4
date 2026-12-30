#!/bin/bash
#SBATCH --job-name=bd_check
#SBATCH --partition=cpu
#SBATCH --time=00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=2400M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
bash operations/build.sh
sha256sum lib/orbit.cpp inputs/*.npz
python -u scripts/check_model.py validation/cluster_math.csv
python -u scripts/proposal_test.py
date -u

