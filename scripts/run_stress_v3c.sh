#!/usr/bin/env bash
# Protocol v3, causal variant: same events as results_test/STRESS_V3/<DRIVE>/events.json, but every run uses
# the causal C/N0 template (--cno-template causal) and, on 23/10 and 16/10, the video sync from the frame table
# alone (SYNC_MODE=raw, no offset aligned with the reference). -> results_test/STRESS_V3C/<DRIVE>/...
#   <run>/<cfg>        simulated outages (all GNSS removed) for every run of events.json, all configurations
#   K<k>_<run>/<cfg>   the same 30 s intervals with only the k = 1, 2, 3 strongest satellites kept
#   NORMAL/<cfg>       whole drive, no simulated event (normal conditions)
#   bash scripts/run_stress_v3c.sh <DRIVE> [<DRIVE> ...]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
PY="${PY:-$ROOT/.amp/in/envs/gnss/bin/python}"
JOBS="${JOBS:-14}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SYNC_MODE=raw
COMMON=(--systems G --window 1.0 --window-epochs 25 --causal --causal-history 0 --no-long-prior --cno-template causal)
VOFIX="--scale-hold 0.01 --heading-hold 2 --yaw-gain-auto"
FILTER="--sat-select cpl --hard-cut 2 --cut-max-hdop 2 --sat-relative 1 --atten-detect"
declare -A CFG=(
  [S4_full]="spp_vo_window.py $VOFIX $FILTER"                       # proposed
  [S3_vofix]="spp_vo_window.py $VOFIX"                              # - screening
  [S1_gnss_only]="spp_vo_window.py --no-vo"                         # - VO - screening
  [S5_novo_filter]="spp_vo_window.py --no-vo $FILTER"               # - VO
  [X_no_gain]="spp_vo_window.py --scale-hold 0.01 --heading-hold 2 $FILTER"     # - turn gain
  [X_no_headhold]="spp_vo_window.py --scale-hold 0.01 --yaw-gain-auto $FILTER"  # - heading hold
  [X_no_holds]="spp_vo_window.py --yaw-gain-auto $FILTER"           # - scale/bias/heading holds
  [X_rawvo]="spp_vo_window.py $FILTER"                              # window + raw OpenVO (no corrections)
  [K_S4_full]="ekf_vo.py $VOFIX $FILTER"                            # EKF, same models
  [E_spp]="ekf_spp.py --mode spp"
  [E_spp_vo]="ekf_spp.py --mode spp_vo"
  [E_spp_vo_gain]="ekf_spp.py --mode spp_vo --yaw-gain-auto"        # EKF + SPP + OpenVO with the turn gain
)
OUTAGE_CFGS="S4_full S3_vofix S1_gnss_only S5_novo_filter X_no_gain X_no_headhold X_no_holds X_rawvo K_S4_full E_spp E_spp_vo E_spp_vo_gain"
LIMIT_CFGS="S4_full S1_gnss_only S5_novo_filter K_S4_full E_spp"
run_one() {   # drive outdir cfg extra-args...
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
    SO="results_test/STRESS_V3C/$drive"
    mkdir -p "$SO" && cp results_test/STRESS_V3/"$drive"/events.json "$SO/"
    for cfg in $OUTAGE_CFGS; do launch "$drive" "$SO/NORMAL/$cfg" "$cfg"; done
    while IFS=$'\t' read -r run ev; do
        for cfg in $OUTAGE_CFGS; do launch "$drive" "$SO/$run/$cfg" "$cfg" --outage-gps "$ev"; done
        case "$run" in
            [TS]30_*) for k in 1 2 3; do for cfg in $LIMIT_CFGS; do
                          launch "$drive" "$SO/K${k}_$run/$cfg" "$cfg" --limit-gps "$ev" --limit-sats "$k"; done; done ;;
        esac
    done < <("$PY" -c "import json; [print(k, v, sep='\t') for k, v in json.load(open('$SO/events.json'))['runs'].items()]")
done
wait
