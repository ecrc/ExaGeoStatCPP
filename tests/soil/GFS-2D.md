# GFS 2D temperature: estimation only

Use the same Soil_MP executable: its stationary 2D Matérn/GCD input path accepts
soil or temperature residuals. This workflow uses the existing GFS starting point
and bounds. Only 400K training rows are needed; no test observations, prediction,
or Fisher calculation is used. Mean removal is already applied: do not repeat it.

```bash
git pull --ff-only
export EXA_BUILD=/path/to/build-exageostat
cmake --build "$EXA_BUILD" --target Soil_MP --parallel 8
export DATA_DIR=/path/to/folder-containing-the-CSV
python3 scripts/prepare-soil-inputs.py "$DATA_DIR" gfs2d-inputs --train-file Temperature-2D-400K-Training-Residuals.csv --test 0 --nb 960
export GPUS=2 CORES=12
common=(--exe "$EXA_BUILD/Soil_MP" --inputs "$PWD/gfs2d-inputs" --gpus "$GPUS" --cores "$CORES" --accuracy 6 --nb 960 --hnb 240 --maxeval 2000 --starting-theta 400:1000:0.5 --lb 0.0001:1:0.1 --ub 100000:20000:2)
python3 scripts/soil-estimation.py "${common[@]}" --preset offline-base     --out results/gfs2d-offline-base
python3 scripts/soil-estimation.py "${common[@]}" --preset online-base      --out results/gfs2d-online-base
python3 scripts/soil-estimation.py "${common[@]}" --preset offline-tuned    --out results/gfs2d-offline-tuned
python3 scripts/soil-estimation.py "${common[@]}" --preset online-tuned     --out results/gfs2d-online-tuned
python3 scripts/soil-estimation.py "${common[@]}" --preset offline-tuned-mx --out results/gfs2d-offline-tuned-mx
python3 scripts/soil-estimation.py "${common[@]}" --preset online-tuned-mx  --out results/gfs2d-online-tuned-mx
tar -czf gfs2d-estimation-results.tar.gz results/gfs2d-*
```

Run sequentially in a one-node/one-MPI-rank Blackwell allocation with suitable
memory and visible GPUs, preserving scheduler CUDA_VISIBLE_DEVICES. Set GPUS and
CORES to your allocation. Input has no header: latitude degrees, longitude degrees,
temperature residual in Celsius. Parameters returned are variance in Celsius²,
beta in km, and nu. Matrix accuracy1e-6; optimizer absolute LL tolerance1e-9 and
relative parameter tolerance1e-8. Other matrix accuracies: --accuracy4 or8.
Keep full precision in parameters/logs. Capped or failed fits are not converged.
Native all-six full400K execution remains for validation on Blackwell. See
[soil instructions](README.md) for hardware/build requirements and log contents.
