#!/bin/bash
# Target-period checks. Run after building engine.so and preparing the inputs.
set -eu
workers=${1:-1}
for variant in clean drift f606 independent
do
    python3 -u campaign.py --workers "$workers" --out "work/$variant" \
        --data "work/$variant.npz" --periods 214.48 --null 8000 --holdout 2000 \
        --target 800 --coarse
done
python3 -u campaign.py --workers "$workers" --out work/visit --periods 214.48 \
    --laws visit --null 8000 --holdout 2000 --target 800 --coarse
python3 -u campaign.py --workers "$workers" --out work/eccentric --periods 214.48 \
    --ecc 0.5 --null 0 --holdout 0 --target 1000 --coarse
python3 -u campaign.py --workers "$workers" --out work/observed --periods 214.48 \
    --laws observed --null 0 --holdout 0 --target 1000 --coarse
