# Test27: Blackwell installation and six-configuration LLH test

This guide builds HiCMA-X and the ExaGeoStatCPP feature branch, then runs
one likelihood evaluation for each of six precision configurations.
The build script is [build-blackwell.sh](build-blackwell.sh); the runner is
[../../scripts/test27.py](../../scripts/test27.py).

## Supported target and prerequisites

The supplied build commands target **B200/GB200, compute capability 10.0**, with
CUDA architecture **100a**. A different GPU architecture requires a matching
HiCMA-X build; do not reuse a GV100-only backend installation.

Load your site's compatible compiler, MPI and library modules before building:

- CUDA **13.1** with cuBLAS 13; `CUDA_HOME` must point to this toolkit.
- GCC/G++ and GFortran; GCC 14 is a suitable choice with this toolkit.
- OpenMPI with `MPI_THREAD_MULTIPLE` and wrappers `mpicc` and `mpicxx` on PATH.
- CMake 3.21 or newer, Make, Git, Python 3, Flex, Bison and pkg-config.
- GSL and hwloc development packages, discoverable through pkg-config.
- Internet access for Git repositories and CMake's dependency downloads.
- A writable installation directory and adequate host memory for dense N=40960
  matrices and the FP64 copy of the mixed factor used by the likelihood solve.

Module names and allocation/account names are site-specific. The script does
not install a CUDA toolkit, driver, MPI or system packages and does not require
root access. It builds a private LP64 OpenBLAS/LAPACKE installation.

## Versions and directories

- HiCMA-X commit: `e1f791fc987bf4f37f9b0e8494d8b54d6359686a`, including recursive submodules.
- OpenBLAS: `v0.3.30`, sequential with `USE_LOCKING=1` for PaRSEC worker safety.
- ExaGeoStatCPP branch: `feature/hicma-x-six-mp-configurations`.
- Default installation root: `$HOME/exageostat-blackwell-test27`.

The ExaGeoStatCPP build fetches missing NLopt, BLAS++, nlohmann JSON and Catch2
dependencies. The source checkout commits are printed by the build.

## 1. Get the branch

Use a fresh checkout directory, or switch/pull the branch in an existing clean
checkout instead of repeating `git clone`.

```bash
git clone --single-branch \
  --branch feature/hicma-x-six-mp-configurations \
  https://github.com/ecrc/ExaGeoStatCPP.git \
  "$HOME/ExaGeoStatCPP"

cd "$HOME/ExaGeoStatCPP"
```

## 2. Build HiCMA-X and ExaGeoStatCPP

Set `CUDA_HOME` to the actual toolkit directory on your machine. Use a fresh
`BW_ROOT`: existing source directories are deliberately not overwritten.
The build stage needs the CUDA toolkit but does not need an allocated GPU.

```bash
export CUDA_HOME=/usr/local/cuda-13.1
export BW_ROOT="$HOME/exageostat-blackwell-test27"
export JOBS=8

bash tests/test27/build-blackwell.sh --build-only
```

This performs the following steps:

1. Builds private LP64 OpenBLAS with CBLAS/LAPACKE.
2. Checks out the pinned HiCMA-X source and its submodules.
3. Builds HiCMA-X with CUDA enabled, architecture 100a and PaRSEC development headers.
4. Installs HiCMA-X under `$BW_ROOT/install/hicma`.
5. Clones the ExaGeoStatCPP feature branch under `$BW_ROOT/src/ExaGeoStatCPP`.
6. Builds its PaRSEC examples and tests against the new HiCMA-X installation.
7. Runs the application configuration tests and test27 reporter regression tests.

ExaGeoStatCPP uses `RUNTIME_TYPE=PARSEC` and `USE_CUDA=OFF`. This combination is
intentional: GPU Cholesky is provided by the CUDA-enabled HiCMA-X backend;
the application's separate legacy CUDA toolchain is not needed.

If the build is interrupted, its source/build directories are preserved.
Continue the failed build manually or select a new `BW_ROOT` for another full
installation. The script never deletes an earlier installation automatically.

## 3. Obtain a Blackwell compute-node allocation

Run the GPU test in a compute-node shell with **one GPU, one MPI rank and at
least 12 CPU workers**. Preserve the scheduler's `CUDA_VISIBLE_DEVICES`.

For a Slurm system, an example interactive allocation is:

```bash
# Replace both site-specific values.
srun --account=YOUR_ACCOUNT --partition=YOUR_BLACKWELL_PARTITION \
  --nodes=1 --ntasks=1 --gpus-per-task=1 --cpus-per-task=12 \
  --time=00:30:00 --pty bash
```

On a directly accessible GPU server, use its normal GPU shell instead. In that
shell, load the same compatible runtime modules and check the visible device:

```bash
nvidia-smi --query-gpu=name,compute_cap --format=csv
```

## 4. Run all six configurations

From the compute-node shell:

```bash
cd "$HOME/ExaGeoStatCPP"
export CUDA_HOME=/usr/local/cuda-13.1
export BW_ROOT="$HOME/exageostat-blackwell-test27"
export TEST27_OUT="$BW_ROOT/test27-blackwell-run-001"

bash tests/test27/build-blackwell.sh --run-only
```

The helper establishes the private library paths and invokes:

```bash
python3 "$BW_ROOT/src/ExaGeoStatCPP/scripts/test27.py" \
  --exe "$BW_ROOT/build-exageostat/examples/end-to-end/Example_Data_Generation_and_Modeling" \
  --n 40960 --nb 4096 --hnb 512 \
  --gpus 1 --cores 12 --accuracy 6 --theta 1:0.1:0.5 \
  --out "$TEST27_OUT"
```

An existing result directory is never overwritten. Change `TEST27_OUT` for a
second run. To build and run in one already allocated GPU shell, omit
`--build-only`/`--run-only` on a fresh installation.

## Configurations and numerical settings

| Configuration | Cholesky mode | FP8 tier | FP32 GEMM | Operand cache |
|---|---:|---|---|---|
| offline-base | 8 | unscaled FP8 | native FP32 | off |
| online-base | 10 | unscaled FP8 | native FP32 | off |
| offline-tuned | 8 | unscaled FP8 | bf16x9 | automatic |
| online-tuned | 10 | unscaled FP8 | bf16x9 | automatic |
| offline-tuned-mx | 8 | MXFP8 | bf16x9 | automatic |
| online-tuned-mx | 10 | MXFP8 | bf16x9 | automatic |

All six enable adaptive precision and adaptive memory, with DP band 1000.
The script runs them sequentially in fresh processes. N=40960, NB=4096, HNB=512,
seed 0 and external theta (variance, range, smoothness)=(1,0.1,0.5) are fixed.
The nugget is 1e-6. Matrix accuracy 6 means 1e-6. Optimizer tolerance 9 means 1e-9,
but `max_mle_iterations=1` requests only one objective callback; this is not a
converged parameter fit. The first evaluation is set to the requested theta.

The existing synthetic generator supplies normal observations for this smoke
test; no validated correlated-GP simulation result is claimed. Exact coordinate
and observation files are archived and checked for matching hashes across
successful configurations.

## Outputs and success criteria

Each configuration directory contains `command.json`, `raw.log`, `x.bin`,
`y.bin` and `observations.bin` when initialization/generation succeeds.
The top-level reports are `summary.csv` and `summary.json`.

```bash
cat "$TEST27_OUT/summary.csv"
python3 -m json.tool "$TEST27_OUT/summary.json"
```

Overall success requires **`ALL_SIX_CONFIGURATIONS_PASSED` and exit code 0**.
Every row must have status `OK`, exit 0 and exactly one finite LLH. The runner
also verifies actual mode 8/10, resolved MX/GEMM settings, native FP8 enablement,
cache policy, theta, dimensions, accuracy, nugget and full lower-triangle tile
counts. It checks identical input hashes across successful modes.

Exit 2 indicates a failure, timeout, unsupported configuration or diagnostic
fallback. Do not add `--allow-fp16-fallback` for Blackwell validation. That
option exists only for diagnostic runs and never yields overall success.

Precision selection is data-dependent. The console and reports include the
number of FP8-tier tiles selected. If that count is zero, the format was enabled
but that run did not exercise FP8/MX arithmetic. A nonzero-tier workload is
needed to validate those kernels specifically. Matrix accuracy is not a bound
on LLH error.

## MPI compatibility and log parsing

Both CMake builds set `-DOMPI_SKIP_MPICXX -DMPICH_SKIP_MPICXX` in
`CMAKE_CXX_FLAGS` to disable legacy MPI C++ bindings. With Open MPI 4.1.6,
a binding link error can otherwise appear as the misleading configure error
"HiCMA-X is too old". These flags also apply on other GPU architectures.

The reporter selects the native factorization line using the literal tab after
`: hicma_parsec_cholesky\t`. A space also matches the wrapper timing line,
which previously caused false `FAILED` results despite successful likelihoods.

## Validation status

A user-supplied GB200 test report confirms that branch commit `f27294b`, with
the two compatibility/parser fixes above, builds and runs all six configurations
and prints `ALL_SIX_CONFIGURATIONS_PASSED`. The reported six LLHs agree with
an FP64 reference of approximately -584732.556 to within 0.44 absolute LLH.
Raw GB200 logs and individual LLHs were not supplied here; this records the
reported result rather than a new independently inspected GPU run. This is a
single-evaluation test, not evidence of optimizer convergence or a bound on LLH
error for other inputs. Inspect FP8-tier tile counts to establish kernel coverage.

Earlier application tests and independent CPU comparisons are recorded in
[../../docs/test27-validation.json](../../docs/test27-validation.json).
The local reporter regression suite includes both the native tab-delimited
factorization line and the wrapper timing line in the same log.

## Real soil data: estimation only

See [the six soil estimation commands](../soil/README.md) for the 400K training split, logs and parameter export. Prediction and uncertainty are separate.
