#!/usr/bin/env bash
# Fresh installation for B200/GB200 (sm_100a). Load compatible GCC/MPI/GSL/hwloc first.
# Usage: bash tests/test27/build-blackwell.sh [--build-only|--run-only]
set -euo pipefail
phase="${1:---all}"
case "$phase" in --all|--build-only|--run-only) ;; *) echo 'Use --build-only, --run-only, or no argument' >&2; exit 1;; esac
export CUDA_HOME="${CUDA_HOME:-/usr/local/cuda-13.1}"
export BW_ROOT="${BW_ROOT:-$HOME/exageostat-blackwell-test27}"
JOBS="${JOBS:-8}"
export PATH="$CUDA_HOME/bin:$PATH"
OB="$BW_ROOT/install/openblas"
HICMA_PREFIX="$BW_ROOT/install/hicma"
EXA_PREFIX="$BW_ROOT/install/exageostat"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export BLAS_DIR="$OB" CBLAS_DIR="$OB" LAPACK_DIR="$OB" LAPACKE_DIR="$OB"
export PATH="$HICMA_PREFIX/bin:$PATH"
export LD_LIBRARY_PATH="$HICMA_PREFIX/lib:$HICMA_PREFIX/lib64:$OB/lib:$CUDA_HOME/lib64:$EXA_PREFIX/NLOPT/lib:$EXA_PREFIX/NLOPT/lib64:$EXA_PREFIX/BLASPP/blaspp-build:${LD_LIBRARY_PATH:-}"
export PKG_CONFIG_PATH="$HICMA_PREFIX/lib/pkgconfig:$HICMA_PREFIX/lib64/pkgconfig:$OB/lib/pkgconfig:$EXA_PREFIX/NLOPT/lib/pkgconfig:$EXA_PREFIX/NLOPT/lib64/pkgconfig:${PKG_CONFIG_PATH:-}"

if [[ "$phase" != --run-only ]]; then
    for tool in git cmake make gcc g++ gfortran mpicc mpicxx pkg-config nvcc python3 flex bison; do
        command -v "$tool" >/dev/null || { echo "Missing required tool: $tool" >&2; exit 1; }
    done
    pkg-config --exists gsl hwloc
    GSL_PREFIX="$(pkg-config --variable=prefix gsl)"
    export CMAKE_PREFIX_PATH="$HICMA_PREFIX:$OB:$GSL_PREFIX:$EXA_PREFIX/NLOPT:$EXA_PREFIX/NLOHMANN_JSON:${CMAKE_PREFIX_PATH:-}"
    nvcc --version
    mpicxx --version
    mkdir -p "$BW_ROOT/src"
    # Clone commands intentionally fail if these source directories already exist.
    # Choose a fresh BW_ROOT to repeat the entire installation.
    case "$(uname -m)" in
        aarch64) OB_TARGET=NEOVERSEN2 ;;
        x86_64) OB_TARGET=HASWELL ;;
        *) echo 'Unsupported CPU architecture' >&2; exit 1 ;;
    esac
    git clone --depth 1 --branch v0.3.30 https://github.com/OpenMathLib/OpenBLAS.git "$BW_ROOT/src/OpenBLAS"
    make -C "$BW_ROOT/src/OpenBLAS" -j"$JOBS" TARGET="$OB_TARGET" CC=gcc FC=gfortran BINARY=64 INTERFACE64=0 USE_THREAD=0 USE_LOCKING=1 USE_OPENMP=0
    make -C "$BW_ROOT/src/OpenBLAS" install PREFIX="$OB" TARGET="$OB_TARGET" BINARY=64 INTERFACE64=0 USE_THREAD=0 USE_LOCKING=1 USE_OPENMP=0

    git clone https://github.com/ecrc/hicma-x.git "$BW_ROOT/src/hicma-x"
    git -C "$BW_ROOT/src/hicma-x" checkout e1f791fc987bf4f37f9b0e8494d8b54d6359686a
    git -C "$BW_ROOT/src/hicma-x" submodule update --init --recursive
    cmake -S "$BW_ROOT/src/hicma-x" -B "$BW_ROOT/build-hicma" \
        -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$HICMA_PREFIX" \
        -DCMAKE_C_COMPILER=gcc -DCMAKE_CXX_COMPILER=g++ -DCMAKE_Fortran_COMPILER=gfortran \
        -DCMAKE_CUDA_COMPILER="$CUDA_HOME/bin/nvcc" -DCMAKE_CUDA_ARCHITECTURES=100a \
        -DHICMA_PARSEC_HAVE_CUDA=ON -DGIT_SUBMODULE=OFF -DBUILD_SHARED_LIBS=ON \
        -DBUILD_TESTING=ON -DBUILD_TOOLS=ON -DPARSEC_WITH_DEVEL_HEADERS=ON \
        -DPARSEC_MAX_DEP_OUT_COUNT=16 '-DDPLASMA_PRECISIONS=s;d' -DBLA_VENDOR=OpenBLAS \
        "-DCMAKE_PREFIX_PATH=$OB;$GSL_PREFIX" "-DGSL_CBLAS_LIBRARY=$OB/lib/libopenblas.so" \
        "-DCMAKE_C_FLAGS=-DLAPACKE_UTILS -I$OB/include -Wno-error=incompatible-pointer-types -Wno-error=implicit-function-declaration -Wno-error=int-conversion" \
        "-DCMAKE_CXX_FLAGS=-DOMPI_SKIP_MPICXX -DMPICH_SKIP_MPICXX -I$OB/include" "-DCMAKE_CUDA_FLAGS=-I$OB/include"
    cmake --build "$BW_ROOT/build-hicma" --parallel "$JOBS"
    cmake --install "$BW_ROOT/build-hicma"

    git clone --single-branch --branch feature/hicma-x-six-mp-configurations \
        https://github.com/ecrc/ExaGeoStatCPP.git "$BW_ROOT/src/ExaGeoStatCPP"
    git -C "$BW_ROOT/src/ExaGeoStatCPP" rev-parse HEAD
    cmake -S "$BW_ROOT/src/ExaGeoStatCPP" -B "$BW_ROOT/build-exageostat" \
        -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$EXA_PREFIX" \
        -DRUNTIME_TYPE=PARSEC -DUSE_CUDA=OFF -DBUILD_TESTS=ON -DBUILD_EXAMPLES=ON -DBUILD_DOCS=OFF \
        -DBLA_VENDOR=OpenBLAS "-DCMAKE_C_FLAGS=-I$OB/include" "-DCMAKE_CXX_FLAGS=-DOMPI_SKIP_MPICXX -DMPICH_SKIP_MPICXX -I$OB/include" \
        "-DBLAS_LIBRARIES=$OB/lib/libopenblas.so" "-DLAPACK_LIBRARIES=$OB/lib/libopenblas.so" \
        "-DLAPACKE_LIBRARIES=$OB/lib/libopenblas.so" "-DLAPACKE_INCLUDE_DIRS=$OB/include"
    cmake --build "$BW_ROOT/build-exageostat" --parallel "$JOBS"
    "$BW_ROOT/build-exageostat/tests/cpp-tests/exageostat-tests" 'HiCMA-X*,Configurations Tests'
    python3 "$BW_ROOT/src/ExaGeoStatCPP/tests/test27/test_reporter.py"
fi
[[ "$phase" == --build-only ]] && exit 0

# This section requires an allocated Blackwell GPU, one MPI rank and 12 CPU workers.
# Preserve CUDA_VISIBLE_DEVICES supplied by the scheduler.
nvidia-smi --query-gpu=name,compute_cap --format=csv
TEST27_OUT="${TEST27_OUT:-$BW_ROOT/test27-blackwell}"
if [[ -e "$TEST27_OUT" ]]; then
    echo "Result path already exists; choose a fresh TEST27_OUT: $TEST27_OUT" >&2
    exit 1
fi
set +e
python3 "$BW_ROOT/src/ExaGeoStatCPP/scripts/test27.py" \
    --exe "$BW_ROOT/build-exageostat/examples/end-to-end/Example_Data_Generation_and_Modeling" \
    --n 40960 --nb 4096 --hnb 512 --gpus 1 --cores 12 --accuracy 6 --theta 1:0.1:0.5 \
    --out "$TEST27_OUT"
test27_rc=$?
set -e
if [[ -f "$TEST27_OUT/summary.csv" ]]; then cat "$TEST27_OUT/summary.csv"; fi
exit "$test27_rc"
