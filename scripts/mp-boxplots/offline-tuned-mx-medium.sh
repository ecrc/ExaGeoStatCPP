#!/usr/bin/env bash
# 50 paired seeds at each matrix accuracy: 1e-4, 1e-6, 1e-8. No Dense runs.
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
: "${EXE:?Set EXE to the rebuilt Example_Data_Generation_and_Modeling}"
: "${INPUTS:?Set INPUTS to the paired-inputs directory}"
exec python3 "$HERE/../run-mp-boxplots.py" \
  --exe "$EXE" --inputs "$INPUTS" --out "${OUT_ROOT:-mp-results-2048}/offline-tuned-mx-medium" \
  --presets offline-tuned-mx --regimes medium --accuracies 4 6 8 \
  --gpus "${GPUS:-2}" --cores "${CORES:-12}" --maxeval "${MAXEVAL:-2000}" \
  --timeout "${TIMEOUT:-1800}" --launcher "${LAUNCHER:-}"
