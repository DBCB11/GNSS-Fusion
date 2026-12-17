#!/usr/bin/env bash
# Kalman baseline (scripts/ekf_vo.py: iterated robust EKF, same inputs and models as the sliding window) on
#   - the main evaluation configurations   -> results_test/EKF/<DRIVE>/<config>/
#   - the protocol-v2 stress tests (same events as results_test/STRESS/<DRIVE>/events.json)
#                                          -> results_test/STRESS_EKF/<DRIVE>/<experiment>/<config>/
#   bash scripts/run_ekf.sh <DRIVE> [<DRIVE> ...]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
PY="${PY:-$ROOT/.amp/in/envs/gnss/bin/python}"
JOBS="${JOBS:-6}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
COMMON=(--systems G --window 1.0 --window-epochs 25 --causal --causal-history 0 --no-long-prior)
VOFIX="--scale-hold 0.01 --heading-hold 2 --yaw-gain-auto"
FILTER="--sat-select cpl --hard-cut 2 --cut-max-hdop 2 --sat-relative 1 --atten-detect"
declare -A CFG=( [B1_gnss_only]="--no-vo" [B6_vofix]="$VOFIX" [P_full]="$VOFIX $FILTER" [A6_novo_filter]="--no-vo $FILTER"
                 [S1_gnss_only]="--no-vo" [S3_vofix]="$VOFIX" [S4_full]="$VOFIX $FILTER" )

run_one() {   # drive out cfg extra-args...
    local drive="$1" out="$2" cfg="$3"; shift 3
    (
        DRIVE="$drive"; source scripts/drives.sh
        mkdir -p "$out/cache"
        cp -p results_test/EVAL/"$drive"/cache/*_raw_v*.npz "$out/cache/" 2>/dev/null || true
        # shellcheck disable=SC2086
        "$PY" scripts/ekf_vo.py --ubx "$UBX" --poses "$POSES" "${DRIVE_ARGS[@]}" "${COMMON[@]}" ${CFG[$cfg]} "$@" \
            --out "$out" > "$out/run.log" 2>&1 && echo "done $out" || echo "FAILED $out"
    )
}
running=0
launch() { run_one "$@" & if ((++running >= JOBS)); then wait -n || true; running=$((running - 1)); fi; }

for drive in "$@"; do
    for cfg in B1_gnss_only B6_vofix P_full A6_novo_filter; do
        launch "$drive" "results_test/EKF/$drive/$cfg" "$cfg"
    done
    EV="results_test/STRESS/$drive/events.json"
    SO="results_test/STRESS_EKF/$drive"
    mkdir -p "$SO" && cp "$EV" "$SO/"
    evs() { "$PY" -c "import json; print(','.join(f'{a}-{b}' for a, b in json.load(open('$EV'))['events']['$1']))"; }
    E10=$(evs 10); E30=$(evs 30); E60=$(evs 60)
    for cfg in S1_gnss_only S3_vofix S4_full; do
        [ -n "$E10" ] && launch "$drive" "$SO/O10/$cfg" "$cfg" --outage-gps "$E10"
        [ -n "$E30" ] && launch "$drive" "$SO/O30/$cfg" "$cfg" --outage-gps "$E30"
        [ -n "$E60" ] && launch "$drive" "$SO/O60/$cfg" "$cfg" --outage-gps "$E60"
        if [ -n "$E30" ]; then
            for k in 1 2 3; do launch "$drive" "$SO/K${k}_L30/$cfg" "$cfg" --limit-gps "$E30" --limit-sats "$k"; done
        fi
    done
done
wait
