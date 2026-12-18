# GFS 3D temperature: six estimation-only runs

Use `GFS3D_MP`, the explicit XYZ input driver. Coordinates are x,y,z in km;
distance is Euclidean sqrt(dx²+dy²+dz²), NOT great-circle. The Matérn model uses
fixed nugget1e-6 Celsius², matching the existing Shaheen3D model. The training mean
has already been removed; use the supplied residuals unchanged. Input has400000
rows, no header, columns x_km,y_km,z_km,temperature_residual_C. No test data are
needed, and no prediction or uncertainty functions are called.

```bash
git pull --ff-only
export EXA_BUILD=/path/to/build-exageostat
cmake --build "$EXA_BUILD" --target Soil_MP GFS3D_MP --parallel 8
export DATA_DIR=/path/to/temperature-CSV-folder
python3 scripts/prepare-gfs3d-inputs.py "$DATA_DIR/Temperature-3D-400K-Training-Residuals.csv" gfs3d-inputs --nb 960
export GPUS=2 CORES=12
common=(--exe "$EXA_BUILD/GFS3D_MP" --inputs "$PWD/gfs3d-inputs" --gpus "$GPUS" --cores "$CORES" --accuracy 6 --nb 960 --hnb 240 --maxeval 2000 --starting-theta 400:1000:0.5 --lb 0.0001:1:0.1 --ub 100000:20000:2)
python3 scripts/soil-estimation.py "${common[@]}" --preset offline-base     --out results/gfs3d-offline-base
python3 scripts/soil-estimation.py "${common[@]}" --preset online-base      --out results/gfs3d-online-base
python3 scripts/soil-estimation.py "${common[@]}" --preset offline-tuned    --out results/gfs3d-offline-tuned
python3 scripts/soil-estimation.py "${common[@]}" --preset online-tuned     --out results/gfs3d-online-tuned
python3 scripts/soil-estimation.py "${common[@]}" --preset offline-tuned-mx --out results/gfs3d-offline-tuned-mx
python3 scripts/soil-estimation.py "${common[@]}" --preset online-tuned-mx  --out results/gfs3d-online-tuned-mx
tar -czf gfs3d-estimation-results.tar.gz results/gfs3d-*
```

Run sequentially inside a one-node,one-MPI-rank Blackwell allocation, with allocated
GPUs and enough memory. Preserve schedulerCUDA_VISIBLE_DEVICES. ChangeGPUS/CORES
to your allocation. Accuracy6 means1e-6; NB960/HNB240, physicalN400320 with identity
padding/LL constant removed, absolute LLH tolerance 1e-9 and max 2000 evaluations, with parameter-change stopping disabled.
The launcher detects3D from the hashed input manifest, checksEuclidean audit and
nugget, and saves full-precision parameters in order sigma²,beta_km,nu plus LL,
status,evaluationcount,timing and rawlogs. Return the entire results archive.
Failures/cappedfits are not converged. Never feed XYZ data to the2D preparation.

Validation: the newdriver and sharedloader/runtime compiled; real64point3Dbase
modes passed2GV100GPU one-evaluation checks (FP16fallback). IndependentXYZLL was
-355.6975572201085, versus -355.98148815431625 whenZisignored. Allsixlauncherpaths
were tested for soil,2Dtemperature and3Dtemperature. NativeFP8/tuned/MX and full400K
execution still require Blackwell validation. The stoppinghelper has separate
flat-objective and one/two-rank realdatafit validation. Existingproductionbinaries
are unchanged. See GFS-2D.md for the corresponding2Dcommands.
