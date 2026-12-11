# Soil moisture: six Blackwell estimation runs

Fit the **400,000 training residuals** in the existing 400K/100K soil split.
The 100,000 test observations are **not used for estimation**. Prediction and
uncertainty will be computed separately with the returned parameters.

## Build and prepare

Use the HiCMA-X/CUDA/OpenBLAS installation described in `tests/test27/README.md`.
All six native configurations require Blackwell and the supported CUDA/cuBLAS
version (CUDA 13.x for the tuned BF16x9 paths). Preserve scheduler GPU visibility.
In your checkout of `feature/hicma-x-six-mp-configurations`:

```bash
git pull --ff-only
# Existing configured PaRSEC build, with the original build environment loaded:
export EXA_BUILD=/path/to/build-exageostat
cmake --build "$EXA_BUILD" --target Soil_MP --parallel 8

# Folder containing the standalone 400K training CSV:
export DATA_DIR=/path/to/dataset-folder
python3 scripts/prepare-soil-inputs.py "$DATA_DIR" soil-inputs \
  --train-file Soil-400K-Training-Residuals.csv --test 0 --nb 960
```

Dataset: https://www.overleaf.com/project/6af44a5a1f36219cf9f69de6/blob/4ca816bdbab2eb6e0b4dc4b14c3b063f5d70f394

Use `Soil-400K-Training-Residuals.csv` (400000 rows), no header,
columns **latitude degrees, longitude degrees, residual soil moisture**. Use the
provided residuals unchanged; do not subtract the mean again. The 100K test file is
not required for estimation. If using the original split ZIP, its training file is
`train-exageostat.csv`; pass that name with `--train-file`. Preparation writes
hashed paired input files and an input manifest. It refuses existing output paths.

## Six commands

Run inside the GPU allocation, **one MPI rank on one node**, enough host/device
memory for 400K fitting. `GPUS` is the number of allocated visible GPUs, not a
physical GPU index. These are sequential commands; do not run them concurrently
on the same GPUs. `--launcher "mpirun -np 1"` can be added if required by the site.

```bash
export GPUS=2 CORES=12
common=(--exe "$EXA_BUILD/Soil_MP" --inputs "$PWD/soil-inputs" --gpus "$GPUS" --cores "$CORES" --accuracy 6 --nb 960 --hnb 240 --maxeval 2000)
python3 scripts/soil-estimation.py "${common[@]}" --preset offline-base     --out results/soil-offline-base
python3 scripts/soil-estimation.py "${common[@]}" --preset online-base      --out results/soil-online-base
python3 scripts/soil-estimation.py "${common[@]}" --preset offline-tuned    --out results/soil-offline-tuned
python3 scripts/soil-estimation.py "${common[@]}" --preset online-tuned     --out results/soil-online-tuned
python3 scripts/soil-estimation.py "${common[@]}" --preset offline-tuned-mx --out results/soil-offline-tuned-mx
python3 scripts/soil-estimation.py "${common[@]}" --preset online-tuned-mx  --out results/soil-online-tuned-mx
```

All six use matrix accuracy **1e-6**, NB=960/HNB=240 (matching the real-data FP64
protocol), great-circle distance in **km** (Earth radius 6371 km), zero nugget,
start `[0.005,100,0.5]`, bounds `[1e-6,0.1,0.1]` to `[1,5000,2]`, BOBYQA with
absolute LL tolerance 1e-9, relative parameter-step tolerance 1e-8, and cap 2000.
`--accuracy 4` or `8` changes the matrix accuracy only. The physical padded size is
400320, with identity padding and its LL constant removed. The default is 2 GPUs;
set `GPUS` to the allocation size and memory capacity available on your system.

## Return these files

```bash
tar -czf soil-estimation-results.tar.gz results/soil-*
```

Each output directory contains `summary.json`, input hashes, executable hash,
`CONFIGURATION/command.json`, `raw.log`, and `fitted-theta.txt`. Parameters are
ordered **sigma squared, beta in km, nu**. Keep full machine precision in returned
files. `CONVERGED` means NLopt status 1--4; status 5 is capped and must not be
reported as a converged fit. Errors/unsupported hardware return nonzero; retain
logs and diagnose rather than automatically retrying or changing accuracy.
The launcher refuses to overwrite outputs and checks the actual backend preset,
GPU count, matrix size, accuracy, native FP8/MX availability, and finite estimates.
There are **no prediction or uncertainty computations** in `Soil_MP`.

## Validation scope

The stopping helper passed flat/rounded and improving-objective tests; an isolated
PaRSEC GFS fit matched on 1/2 MPI ranks and an independent FP64 likelihood. Earlier
soil subset tests on two GV100 GPUs validated base offline/online paths with FP16
fallback (not native FP8 or MX). The estimation-only driver is checked again on
those two base paths. Native tuned/MX full400K execution must be validated on
Blackwell; no claim is made that the full six400K fits have already been run.

## Temperature datasets

- [Six 2D temperature commands](GFS-2D.md): latitude/longitude, great-circle km.
- [Six 3D temperature commands](GFS-3D.md): XYZ km, Euclidean distance, fixed 1e-6 nugget.

All workflows return estimation logs and parameters only. The native PaRSEC
prediction/Fisher port used in the current Shaheen experiments remains isolated
while full-scale Fisher validation is pending; it is not included in these
estimation-only Blackwell instructions.
