# Figures 2–4: offline six-configuration parameter fits

Each correlation regime is one figure with three parameter rows and seven method
groups: Dense, Offline base, Online base, Offline tuned, Online tuned, Offline tuned
MX, and Online tuned MX. Three colored sub-boxes per MP group denote matrix
accuracies 1e-4, 1e-6, and 1e-8. Dense has one box. Individual points are omitted.
Captions are short; per-method completion/failure counts are in `counts.json`.

## Before disconnecting

Build this updated source against the Blackwell HiCMA-X installation using
`tests/test27/README.md`. The new paired-input loader requires rebuilding the app. After pulling this branch, rebuild your existing configured Blackwell build with `cmake --build /path/to/build-exageostat --parallel 8`.
The earlier GB200 report validated test27; the full optimizer campaign and this
new loader still need a hardware pilot before all 2,700 fits.

Install Python 3, NumPy, and the Python `nlopt` package in your offline environment.
To prepare wheels, use a connected machine with the **same OS, CPU architecture,
and Python version** as the offline node (GB200 usually aarch64):

```bash
python3 -m pip download --dest wheels numpy nlopt
# Copy wheels to the offline machine, then:
python3 -m pip install --no-index --find-links wheels numpy nlopt
```

Changing tile size does not regenerate or modify these datasets. Use a fresh output directory; older 4096-tile results cannot be resumed with these settings.

Use the separately supplied `blackwell-mp-boxplots.tar.gz` bundle's `paired-inputs` directory (150 datasets; not stored in Git) to match the existing
Dense campaign exactly. Each directory contains an input manifest, FP64 x-then-y
coordinate array and observations. The runner verifies byte sizes and hashes.
Do not use test27's default normal-observation smoke data for parameter boxplots.
No network access or downloads occur during the fit runner.

## Hardware pilot

Load the same runtime library paths used by test27. Set `EXE` to the rebuilt
`Example_Data_Generation_and_Modeling` executable. Allocate one MPI rank and two
Blackwell GPUs. Preserve the scheduler GPU mask. Run from the repository root:

```bash
export EXE=/absolute/path/to/Example_Data_Generation_and_Modeling
python3 scripts/run-mp-boxplots.py --exe "$EXE" --inputs /path/to/paired-inputs \
  --out pilot --regimes weak --seeds 0 --accuracies 6 --maxeval 10
```

This intentionally short pilot will normally be CAPPED (exit 2). Check that all
six methods produce valid evaluations with the supplied inputs and correct
precision audit; a cap is not a converged estimate. Each callback uses a fresh
application process; NLopt BOBYQA runs in Python so backend state is never reused.

## Full experiment (MP only; no Dense runs)

```bash
python3 scripts/run-mp-boxplots.py --exe "$EXE" --inputs /path/to/paired-inputs \
  --out figures-2-4 --gpus 2 --cores 12 --maxeval 2000
```

Default scope: 3 regimes × 50 seeds × 3 matrix accuracies × 6 configurations =
2,700 fits, sequential, two GPUs per fit. N=40960, NB=2048, HNB=512; fixed nugget
1e-6; truths (1, β, .5), β=.03/.1/.3. True parameters are medium (1,.1,.5), weak (1,.03,.5), and strong (1,.3,.5). Start (.8,.08,.8), bounds
(.01,.005,.1)–(5,1,2), absolute likelihood-change tolerance 1e-9.
Native FP8 and native MX configuration checks are mandatory. Zero FP8-tier tiles
mean that callback did not exercise FP8/MX arithmetic.

Optional `--launcher 'srun --ntasks=1'` launches each callback through Slurm.
For separate allocations, use disjoint selectors such as `--regimes medium` or
`--seeds 0 1 2` and distinct output directories; avoid duplicate case identities.

The same command/output directory resumes by skipping **all existing case
folders**, including failed, capped, and interrupted attempts. It never retries
or overwrites them automatically. Settings must match exactly. Keep every log
when using a new directory for an explicitly selected retry. Conflicting results
are rejected by the plotter and need an explicit attempt selection.

## Log to return

```bash
gzip -k figures-2-4/campaign.jsonl
```

Send **campaign.jsonl.gz**. This contains settings, input/executable hashes,
software/GPU provenance, every evaluation's full raw stdout/stderr, exact command,
theta, LLH, precision audit, and final optimizer result. Each record is flushed
and fsynced. Also retain the complete output directory and original datasets.
Only final NLopt statuses 1–4 contribute to boxplots. Status 5 is capped; failures
and interrupted fits have no accepted final estimate. It may take substantial
compute time; the script does not promise every fit converges.

## Plot after transferring logs

The plotting machine needs NumPy and matplotlib; it does not need GPUs or NLopt.

```bash
python3 scripts/plot-mp-boxplots.py --logs figures-2-4/campaign.jsonl.gz \
  --dense /path/to/verified-dense4096-fits.csv --out figures
```

You can pass multiple logs after `--logs`. Outputs: one PNG and PDF each for
Figures 2–4, `captions.txt`, and `counts.json`. With no logs, only the verified Dense
boxes appear; the six missing MP groups say Awaiting fits. Weak axes retain the
requested limits. No missing MP estimates are fabricated.

## Only try the three parameter vectors (no optimization)

```bash
export EXE=/path/to/Example_Data_Generation_and_Modeling
export OUT=mp-three-regimes
bash scripts/run-mp-three-regimes.sh
```

Runs one LLH per configuration at medium `(1,0.1,0.5)`, weak `(1,0.03,0.5)`,
and strong `(1,0.3,0.5)`: 18 evaluations total, NB=2048, N=40960, no Dense.
Defaults: two GPUs, 12 cores, matrix accuracy 1e-6, seed 0. Override with `GPUS`,
`CORES`, `ACCURACY`, `SEED`, or `LAUNCHER` environment variables. This smoke test
uses test27's default normal observations; it is not the paired-data scientific
boxplot campaign. Each regime has raw logs and CSV/JSON summaries. A nonzero exit
means at least one configuration did not pass. Use the full fit runner above
when you need converged parameter estimates across 50 paired datasets.
