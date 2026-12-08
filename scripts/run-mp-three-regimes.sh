#!/usr/bin/env bash
# One likelihood at each requested theta for every MP configuration; no Dense fits.
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
: "${EXE:?Set EXE to Example_Data_Generation_and_Modeling}"
OUT="${OUT:-mp-three-regimes-$(date +%Y%m%d-%H%M%S)}"
if [[ -e "$OUT" ]]; then echo "Output already exists: $OUT" >&2; exit 1; fi
mkdir -p "$OUT"
rc=0
for item in medium:0.1 weak:0.03 strong:0.3; do
  regime="${item%%:*}"; beta="${item#*:}"
  python3 "$HERE/test27.py" --exe "$EXE" --out "$OUT/$regime" \
    --theta "1:$beta:0.5" --n 40960 --nb 2048 --hnb 512 \
    --gpus "${GPUS:-2}" --cores "${CORES:-12}" --accuracy "${ACCURACY:-6}" \
    --seed "${SEED:-0}" --launcher "${LAUNCHER:-}" || rc=1
done
printf 'Raw logs and CSV/JSON summaries: %s\n' "$OUT"
exit "$rc"
