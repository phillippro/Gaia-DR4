#!/bin/bash
#SBATCH --job-name=sn15da-check
#SBATCH --partition=debug
#SBATCH --time=00:05:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1500M
#SBATCH -o logs/check-%j.out
#SBATCH -e logs/check-%j.err
set -eo pipefail
umask 077
module load gcc/12.3.0
module list
g++ --version
hostname
date -u
sha256sum inputs.dat model.hpp tests.cpp
g++ -O3 -std=c++17 -Wall -o tests tests.cpp
./tests
