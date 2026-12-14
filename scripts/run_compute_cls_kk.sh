#!/bin/bash

PYTHON=/home/dljarque/miniforge3/envs/IFAE/bin/python}
SCRIPT=./scripts/compute_colore_cls.py

# Set the test box, sources prefix, and output filename
test_box='ensemble_1'

$PYTHON $SCRIPT 'cmb_lensing_auto' \
    --kappa_map ./data/$test_box/results/out_kappa_z000.fits \
    --noise_map ./data/noise_files/nlkk_SO_MV.dat \
    --noise_seed 0 \
    --lmin 2 \
    --nbins 30 \
    --out_dir ./data/$test_box/cls
