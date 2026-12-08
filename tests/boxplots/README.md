# Blackwell: 18 MP parameter-fitting jobs

Use `scripts/mp-boxplots/`: one script per MP configuration and correlation
regime. Each script runs **50 seeds at each of three matrix accuracies**
(1e-5, 1e-6, 1e-8), for 150 fits. All 18 scripts cover 2700 fits; no Dense runs.
Each accuracy supplies 50 converged estimates for a boxplot of each fitted
parameter (variance, range, smoothness). Weak, medium and strong all use three
accuracies. These scripts run full optimization, not single-LLH smoke tests.

| Configuration | Weak | Medium | Strong |
| --- | --- | --- | --- |
| Offline base | `offline-base-weak.sh` | `offline-base-medium.sh` | `offline-base-strong.sh` |
| Online base | `online-base-weak.sh` | `online-base-medium.sh` | `online-base-strong.sh` |
| Offline tuned | `offline-tuned-weak.sh` | `offline-tuned-medium.sh` | `offline-tuned-strong.sh` |
| Online tuned | `online-tuned-weak.sh` | `online-tuned-medium.sh` | `online-tuned-strong.sh` |
| Offline tuned MX | `offline-tuned-mx-weak.sh` | `offline-tuned-mx-medium.sh` | `offline-tuned-mx-strong.sh` |
| Online tuned MX | `online-tuned-mx-weak.sh` | `online-tuned-mx-medium.sh` | `online-tuned-mx-strong.sh` |

## Prepare

Pull this branch and rebuild the existing configured Blackwell app:

```bash
git checkout feature/hicma-x-six-mp-configurations
git pull --ff-only
cmake --build /path/to/build-exageostat --parallel 8
```

Use the Blackwell HiCMA-X installation and library environment described in
`tests/test27/README.md`. Install Python 3, NumPy and Python `nlopt` before
disconnecting. For offline installation, download wheels on a connected machine
with the same OS, CPU architecture and Python version, then transfer them:

```bash
python3 -m pip download --dest wheels numpy nlopt
python3 -m pip install --no-index --find-links wheels numpy nlopt
```

Extract `paired-inputs` from the separately supplied
`blackwell-mp-boxplots.tar.gz`. The 150 scientific datasets are not in Git.
Use **current GitHub scripts**, not the old bundle's scripts or source patch.
Changing tile size does not modify the datasets. Manifests and file hashes are
verified. Do not use test27's default normal observations for the boxplot fits.

## Run any one of the 18 jobs

Allocate one MPI rank with two Blackwell GPUs and 12 CPU workers. Preserve the
scheduler's GPU mask. From the repository root:

```bash
export EXE=/path/to/build-exageostat/examples/end-to-end/Example_Data_Generation_and_Modeling
export INPUTS=/path/to/paired-inputs
export OUT_ROOT=/path/to/mp-results-2048-a568
bash scripts/mp-boxplots/online-base-weak.sh
```

Change the filename to select another configuration/regime. Defaults are two
GPUs, 12 cores, 2000 evaluations per fit, 1800 seconds per likelihood. Override
with `GPUS`, `CORES`, `MAXEVAL`, `TIMEOUT`; use `LAUNCHER='srun --ntasks=1'` if
required inside your allocation. Each job processes its 150 fits sequentially.
Do not launch all scripts simultaneously on the same GPUs. Use disjoint GPU
allocations if running different scripts concurrently. Do not launch the same
script twice against different output roots for the same intended attempt.

For all 18 jobs sequentially in one sufficiently long allocation:

```bash
for script in scripts/mp-boxplots/*.sh; do
  bash "$script" || printf 'Incomplete job: %s\n' "$script"
done
```

All runs use N=40960, **NB=2048**, HNB=512, fixed nugget 1e-6. True parameter
vectors: medium `(1,0.1,0.5)`, weak `(1,0.03,0.5)`, strong `(1,0.3,0.5)`.
NLopt BOBYQA starts at `(0.8,0.08,0.8)`, bounds `(0.01,0.005,0.1)`–`(5,1,2)`,
absolute LLH-change tolerance 1e-9. Matrix accuracy is separate from optimizer
tolerance. Each objective runs a fresh application process and checks exact
paired input hashes, one finite LLH, and resolved precision configuration.
Native FP8/MX configuration checks are mandatory; zero FP8-tier tiles do not
prove FP8/MX arithmetic coverage.

## Completion and logs

Each script writes to `$OUT_ROOT/CONFIGURATION-REGIME/`:

- `campaign.jsonl`: settings, hashes, provenance, every LLH's full raw output,
  command, parameter vector, precision audit and final optimizer result.
- `completion.json`: converged counts and missing seeds for each accuracy.
- Case directories: detailed logs and final `result.json`.

**A job is complete only at 50/50 converged for each accuracy.** Exit 0 and
`ALL_SELECTED_FITS_CONVERGED` indicate all selected fits converged. Exit 2 and
`INCOMPLETE` indicate failed/capped/partial fits remain. Statuses 1–4 are accepted;
status 5 is capped. Convergence cannot be guaranteed by an evaluation budget.
Failures and caps never become boxplot estimates or zeros. Existing attempt
folders are preserved and skipped on rerun; no automatic retry or overwrite.
Use a fresh output root for changed settings or an explicitly selected retry,
retain all original evidence, and investigate failures before rerunning.
Never mix older NB4096 or accuracy1e-4 results with this campaign.

Compress and send all 18 `campaign.jsonl` files plus completion reports:

```bash
find "$OUT_ROOT" -name campaign.jsonl -exec gzip -k {} \;
(cd "$OUT_ROOT" && tar -czf ../mp-boxplot-logs.tar.gz \
  */campaign.jsonl.gz */completion.json)
```

Retain the entire result directory and original datasets. The plotter accepts
multiple JSONL or JSONL.gz files and rejects conflicting final attempts:

```bash
python3 scripts/plot-mp-boxplots.py --logs "$OUT_ROOT"/*/campaign.jsonl.gz \
  --dense /path/to/verified-dense4096-fits.csv --out figures
```

The existing Dense NB4096 CSV is a separately labeled reference; MP runs use
NB2048. Outputs are PNG/PDF per regime, captions and `counts.json`. No individual
points or fabricated missing estimates. Three MP accuracy boxes are drawn per
method and parameter. Dense is only read from existing CSV, never rerun.

The earlier GB200 test27 success covered single likelihoods. The paired-input
loader and full optimization campaign still require a Blackwell hardware pilot.
For an optional short pilot use `run-mp-boxplots.py` directly with disjoint
`--out pilot --presets online-base --regimes weak --seeds 0 --accuracies 5 6 8
--maxeval 10`; a short pilot may cap and does not supply converged estimates.
