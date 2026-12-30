#!/bin/bash
#SBATCH --partition=cpu
#SBATCH --time=00:22:00
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --mem=3200M
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
source operations/common.sh
bash cold/photo_build.sh
ls -l lib/photo.so
date -u
