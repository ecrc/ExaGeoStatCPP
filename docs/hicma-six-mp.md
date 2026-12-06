# Six HiCMA-X mixed precision configurations

Select the PaRSEC GPU backend with `--mp_configuration=NAME` (CLI arguments
use `--name=value`). The six names are:

| Name | Runtime decisions | FP8 tier | Operand cache | FP32 GEMM |
|---|---|---|---|---|
| offline-base | offline, kind 8 | unscaled | off | native |
| online-base | online | unscaled | off | native |
| offline-tuned | offline, kind 8 | unscaled | automatic | bf16x9 |
| online-tuned | online | unscaled | automatic | bf16x9 |
| offline-tuned-mx | offline, kind 8 | MXFP8 | automatic | bf16x9 |
| online-tuned-mx | online | MXFP8 | automatic | bf16x9 |

`none` preserves the existing application arguments and backend defaults.
The presets enable adaptive precision and adaptive memory and set the DP band
to 1000, matching the six configurations in the reference note. They are expanded
into argv **before** `hicma_parsec_init`, including the string-valued
`--gemm_sp` and `--mx_format`, so backend capability checks run normally.
They do not change the optimizer tolerance, input data or tile size.

Example application arguments:

```
--N=40960 --dts=4096 --gpus=1 --cores=64 --accuracy=6 --mp_configuration=offline-tuned
```

`--accuracy=6` remains the matrix accuracy exponent (backend `--fixedacc 1e-6`).
It is independent of the optimizer tolerance. Online mode requires N divisible
by dts. Presets require a positive matrix accuracy and at least one GPU.

## Build

Install upstream `ecrc/hicma-x`, tested source commit
`e1f791fc987bf4f37f9b0e8494d8b54d6359686a`, with its recursive submodules.
Build it for the actual GPU architecture (90a for GH200, 100a for GB200).
Set `CMAKE_PREFIX_PATH` or `HICMAParsec_DIR` to the installed exported package
when configuring ExaGeoStatCPP with `RUNTIME_TYPE=PARSEC`.
The application now checks that the package has the six-configuration API;
it no longer auto-builds the obsolete hicma-x-dev branch in PaRSEC mode.

Tuned requires cuBLAS 13. MX requires Blackwell compute capability 10.0 and
CUDA >=12.9 with block-scaled cuBLASLt. GH200 does not execute MXFP8.
Unsupported settings must fail in HiCMA-X; no fallback to ordinary FP8 is
introduced. MX execution validation remains pending Blackwell hardware.

The supplied December 3 configuration note measured NB2048. NB4096 is used
here by user request; its results must be measured independently.

## Single-likelihood test (test27)

Run in a configured PaRSEC runtime environment, within a one-rank GPU allocation:

```bash
python3 scripts/test27.py --exe /path/to/Example_Data_Generation_and_Modeling --out test27-results
```

Defaults: N40960, NB4096, HNB512, one GPU, 12 CPU workers, seed0,
external theta1:0.1:0.5, matrix accuracy1e-6, exactly one objective callback.
This is an LLH smoke test, not an optimizer convergence experiment. The current
synthetic generator supplies its existing normal observations; this test does
not claim a correlated Gaussian-process simulation validation.

Each configuration runs in a fresh process. The script requires exit0, exactly
one finite LLH, the expected reported mode8/offline or10/online and resolved
precision flags, and identical archived coordinate/observation hashes. Raw logs,
commands, inputs and CSV/JSON summaries are retained; an existing output directory
is never overwritten. Unsupported configurations have no LLH. Native FP8 is required by default.
The optional `--allow-fp16-fallback` diagnostic flag permits `OK_FP16_FALLBACK`
rows but never an overall success. Exit2 means at least one preset
is unsupported, failed, timed out or used the FP16 fallback; exit0 requires all
six native configurations to succeed.

The likelihood adapter expands the computed mixed factor to FP64 for logdet and
solve operations and copies its host tiles into a standard PaRSEC descriptor for
DPLASMA. This preserves the mixed factor rather than recomputing an FP64
Cholesky. The backend's adaptive descriptor is not passed directly into DPLASMA's
datatype/memory-registration wrapper. Additional host memory is therefore used.
The MP Matern kernel uses a fixed nugget1e-6 and converts the external range to
STARSH's range convention (backend beta=external beta*sqrt(2*nu)).

For all six on Blackwell, build HiCMA-X for the actual Blackwell architecture
(e.g.100a for GB200), using CUDA13/cuBLAS13, and rebuild this ExaGeoStatCPP
branch against that installation. Do not reuse a GV100-only backend build.
On a one-rank allocated GPU run `test27` without `--allow-fp16-fallback`.
Success requires `ALL_SIX_CONFIGURATIONS_PASSED` and exit0. The script verifies
resolved GEMM policy, MX-native enablement, cache policy, external theta and the
complete lower-triangle precision tile counts as well as the existing checks.
Recorded FP8-tier tile counts distinguish a format being enabled from actually
selecting that tier. Zero selected FP8-tier tiles does not validate MX arithmetic;
that requires a workload where the policy selects FP8-tier GEMMs. Actual Blackwell
execution has not yet been observed by this agent.
