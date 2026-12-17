#!/usr/bin/env bash
# Main-paper ablations / EKF baseline WITHOUT satellite screening, next to the main method
# (results_test/CARRY/c3/<DRIVE>/.../S3_vofix = window + OpenVO corrections + --carry-prior 3):
#   M_no_gain  M_no_headhold  M_no_holds  M_rawvo   (window, --carry-prior 3, outages + NORMAL)
#   M_ekf      (ekf_vo.py, same models, no screening; outages + K<k> + NORMAL)
#   bash scripts/run_main_ablate.sh <DRIVE> [<DRIVE> ...]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
PY="${PY:-$ROOT/.amp/in/envs/gnss/bin/python}"
JOBS="${JOBS:-14}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SYNC_MODE=raw
COMMON=(--systems G --window 1.0 --window-epochs 25 --causal --causal-history 0 --no-long-prior --cno-template causal)
declare -A CFG=(
  [M_no_gain]="spp_vo_window.py --scale-hold 0.01 --heading-hold 2 --carry-prior 3"
  [M_no_headhold]="spp_vo_window.py --scale-hold 0.01 --yaw-gain-auto --carry-prior 3"
  [M_no_holds]="spp_vo_window.py --yaw-gain-auto --carry-prior 3"
  [M_rawvo]="spp_vo_window.py --carry-prior 3"
  [M_ekf]="ekf_vo.py --scale-hold 0.01 --heading-hold 2 --yaw-gain-auto"
)
OUT_CFGS="M_no_gain M_no_headhold M_no_holds M_rawvo M_ekf"
run_one() {
    local drive="$1" out="$2" cfg="$3"; shift 3
    (
        DRIVE="$drive"; source scripts/drives.sh
        [ -f "$out/track.csv" ] && exit 0
        mkdir -p "$out/cache"
        cp -p results_test/EVAL/"$drive"/cache/*_raw_v*.npz "$out/cache/" 2>/dev/null || true
        set -- ${CFG[$cfg]} "$@"
        local script="$1"; shift
        "$PY" "scripts/$script" --ubx "$UBX" --poses "$POSES" "${DRIVE_ARGS[@]}" "${COMMON[@]}" "$@" \
            --out "$out" > "$out/run.log" 2>&1 && echo "done $out" || echo "FAILED $out"
        rm -rf "$out/cache"
    )
}
running=0
launch() { run_one "$@" & if ((++running >= JOBS)); then wait -n || true; running=$((running - 1)); fi; }
for drive in "$@"; do
    SO="results_test/CARRY/c3/$drive"
    for cfg in $OUT_CFGS; do launch "$drive" "$SO/NORMAL/$cfg" "$cfg"; done
    while IFS=$'\t' read -r run ev; do
        for cfg in $OUT_CFGS; do launch "$drive" "$SO/$run/$cfg" "$cfg" --outage-gps "$ev"; done
        case "$run" in
            [TS]30_*) for k in 1 2 3; do launch "$drive" "$SO/K${k}_$run/M_ekf" M_ekf --limit-gps "$ev" --limit-sats "$k"; done ;;
        esac
    done < <("$PY" -c "import json; [print(k, v, sep='\t') for k, v in json.load(open('$SO/events.json'))['runs'].items()]")
done
wait
