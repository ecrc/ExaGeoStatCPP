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
