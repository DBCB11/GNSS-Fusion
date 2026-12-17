#!/usr/bin/env bash
# Protocol v3 (turn-targeted outages, scripts/turn_stress.py): every run of results_test/STRESS_V3/<DRIVE>/events.json
# with the proposed method and the baselines -> results_test/STRESS_V3/<DRIVE>/<run>/<config>/
#   S1_gnss_only  sliding window, no OpenVO               S3_vofix  + OpenVO with the fixes
#   S4_full       proposed (OpenVO fixes + screening)      K_S4_full iterated EKF, same models as S4 (ekf_vo.py)
#   E_spp         conventional EKF on SPP + Doppler        E_spp_vo  + raw OpenVO (ekf_spp.py)
#   bash scripts/run_stress_v3.sh <DRIVE> [<DRIVE> ...]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
PY="${PY:-$ROOT/.amp/in/envs/gnss/bin/python}"
JOBS="${JOBS:-14}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
COMMON=(--systems G --window 1.0 --window-epochs 25 --causal --causal-history 0 --no-long-prior)
VOFIX="--scale-hold 0.01 --heading-hold 2 --yaw-gain-auto"
FILTER="--sat-select cpl --hard-cut 2 --cut-max-hdop 2 --sat-relative 1 --atten-detect"
declare -A CFG=( [S1_gnss_only]="spp_vo_window.py --no-vo" [S3_vofix]="spp_vo_window.py $VOFIX"
                 [S4_full]="spp_vo_window.py $VOFIX $FILTER" [K_S4_full]="ekf_vo.py $VOFIX $FILTER"
                 [E_spp]="ekf_spp.py --mode spp" [E_spp_vo]="ekf_spp.py --mode spp_vo" )
run_one() {   # drive run cfg outage
    local drive="$1" run="$2" cfg="$3" ev="$4"
    (
        DRIVE="$drive"; source scripts/drives.sh
        out="results_test/STRESS_V3/$drive/$run/$cfg"
        [ -f "$out/track.csv" ] && { echo "skip $out"; exit 0; }
        mkdir -p "$out/cache"
        cp -p results_test/EVAL/"$drive"/cache/*_raw_v*.npz "$out/cache/" 2>/dev/null || true
        set -- ${CFG[$cfg]}
        local script="$1"; shift
        # shellcheck disable=SC2086
        "$PY" "scripts/$script" --ubx "$UBX" --poses "$POSES" "${DRIVE_ARGS[@]}" "${COMMON[@]}" "$@" \
            --outage-gps "$ev" --out "$out" > "$out/run.log" 2>&1 && echo "done $out" || echo "FAILED $out"
        rm -rf "$out/cache"
    )
}
running=0
for drive in "$@"; do
    EV="results_test/STRESS_V3/$drive/events.json"
    while IFS=$'\t' read -r run ev; do
        for cfg in S4_full S3_vofix S1_gnss_only K_S4_full E_spp E_spp_vo; do
            run_one "$drive" "$run" "$cfg" "$ev" &
            if ((++running >= JOBS)); then wait -n || true; running=$((running - 1)); fi
        done
    done < <("$PY" -c "import json; [print(k, v, sep='\t') for k, v in json.load(open('$EV'))['runs'].items()]")
done
wait
