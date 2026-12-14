#!/bin/bash

PYTHON=${PYTHON:-/home/dljarque/miniforge3/envs/IFAE/bin/python}
SCRIPT=./scripts/compute_colore_cls.py

# Boxes to process: ensembles/ensemble_1 ... ensembles/ensemble_10
boxes=$(seq 1 10)

for i in $boxes; do
    test_box="ensembles/ensemble_$i"

    # Noise seed = CoLoRe seed of the box (read from its param.cfg), so each box gets an independent noise realization
    noise_seed=$(grep -E '^\s*seed\s*=' ./data/$test_box/param.cfg | head -1 | sed -E 's/[^0-9]//g')
    if [ -z "$noise_seed" ]; then
        echo "Could not read the CoLoRe seed from ./data/$test_box/param.cfg" >&2
        exit 1
    fi

    # CMB lensing auto-spectrum with SO MV reconstruction noise
    $PYTHON $SCRIPT 'cmb_lensing_auto' \
        --kappa_map ./data/$test_box/results/out_kappa_z000.fits \
        --noise_map ./data/noise_files/nlkk_SO_MV.dat \
        --noise_seed $noise_seed \
        --lmin 2 \
        --nbins 30 \
        --out_dir ./data/$test_box/cls
done
