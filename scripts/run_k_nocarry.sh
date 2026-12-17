#!/usr/bin/env bash
# Main method WITHOUT the carry-over prior on the satellite-limited runs (K1-K3 at T30/S30 events):
#   results_test/CARRY/c3/<DRIVE>/K<k>_<run>/M_nocarry      (ablation "- carry-over prior" for Table K)
#   bash scripts/run_k_nocarry.sh <DRIVE> [<DRIVE> ...]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
PY="${PY:-$ROOT/.amp/in/envs/gnss/bin/python}"
JOBS="${JOBS:-14}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SYNC_MODE=raw
COMMON=(--systems G --window 1.0 --window-epochs 25 --causal --causal-history 0 --no-long-prior --cno-template causal)
VOFIX=(--scale-hold 0.01 --heading-hold 2 --yaw-gain-auto)
run_one() {
    local drive="$1" out="$2"; shift 2
    (
        DRIVE="$drive"; source scripts/drives.sh
        [ -f "$out/track.csv" ] && exit 0
        mkdir -p "$out/cache"
        cp -p results_test/EVAL/"$drive"/cache/*_raw_v*.npz "$out/cache/" 2>/dev/null || true
        "$PY" scripts/spp_vo_window.py --ubx "$UBX" --poses "$POSES" "${DRIVE_ARGS[@]}" "${COMMON[@]}" "${VOFIX[@]}" \
            "$@" --out "$out" > "$out/run.log" 2>&1 && echo "done $out" || echo "FAILED $out"
        rm -rf "$out/cache"
    )
}
running=0
launch() { run_one "$@" & if ((++running >= JOBS)); then wait -n || true; running=$((running - 1)); fi; }
for drive in "$@"; do
    SO="results_test/CARRY/c3/$drive"
    while IFS=$'\t' read -r run ev; do
        case "$run" in
            [TS]30_*) for k in 1 2 3; do launch "$drive" "$SO/K${k}_$run/M_nocarry" --limit-gps "$ev" --limit-sats "$k"; done ;;
        esac
    done < <("$PY" -c "import json; [print(k, v, sep='\t') for k, v in json.load(open('$SO/events.json'))['runs'].items()]")
done
wait
