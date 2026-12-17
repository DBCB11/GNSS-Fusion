#!/usr/bin/env bash
# Carry-over prior test (--carry-prior SIG) on the protocol v3 causal set (run_stress_v3c.sh settings):
#   results_test/CARRY/c<SIG>/<DRIVE>/{NORMAL,<run>,K<k>_<run>}/<cfg>
#   bash scripts/run_carry.sh "<SIG ...>" "<CFG ...>" <DRIVE> [<DRIVE> ...]
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
PY="${PY:-$ROOT/.amp/in/envs/gnss/bin/python}"
JOBS="${JOBS:-14}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SYNC_MODE=raw
SIGS="$1"; CFGS="$2"; shift 2
COMMON=(--systems G --window 1.0 --window-epochs 25 --causal --causal-history 0 --no-long-prior --cno-template causal)
VOFIX="--scale-hold 0.01 --heading-hold 2 --yaw-gain-auto"
FILTER="--sat-select cpl --hard-cut 2 --cut-max-hdop 2 --sat-relative 1 --atten-detect"
declare -A CFG=([S4_full]="$VOFIX $FILTER" [S3_vofix]="$VOFIX" [S5_novo_filter]="--no-vo $FILTER" [S1_gnss_only]="--no-vo")
run_one() {   # drive outdir cfg sig extra-args...
    local drive="$1" out="$2" cfg="$3" sig="$4"; shift 4
    (
        DRIVE="$drive"; source scripts/drives.sh
        [ -f "$out/track.csv" ] && exit 0
        mkdir -p "$out/cache"
        cp -p results_test/EVAL/"$drive"/cache/*_raw_v*.npz "$out/cache/" 2>/dev/null || true
        "$PY" scripts/spp_vo_window.py --ubx "$UBX" --poses "$POSES" "${DRIVE_ARGS[@]}" "${COMMON[@]}" ${CFG[$cfg]} \
            --carry-prior "$sig" "$@" --out "$out" > "$out/run.log" 2>&1 && echo "done $out" || echo "FAILED $out"
        rm -rf "$out/cache"
    )
}
running=0
launch() { run_one "$@" & if ((++running >= JOBS)); then wait -n || true; running=$((running - 1)); fi; }
for sig in $SIGS; do for drive in "$@"; do
    SO="results_test/CARRY/c$sig/$drive"
    mkdir -p "$SO" && cp results_test/STRESS_V3/"$drive"/events.json "$SO/"
    for cfg in $CFGS; do launch "$drive" "$SO/NORMAL/$cfg" "$cfg" "$sig"; done
    while IFS=$'\t' read -r run ev; do
        for cfg in $CFGS; do launch "$drive" "$SO/$run/$cfg" "$cfg" "$sig" --outage-gps "$ev"; done
        case "$run" in
            [TS]30_*) for k in 1 2 3; do for cfg in $CFGS; do
                          launch "$drive" "$SO/K${k}_$run/$cfg" "$cfg" "$sig" --limit-gps "$ev" --limit-sats "$k"; done; done ;;
        esac
    done < <("$PY" -c "import json; [print(k, v, sep='\t') for k, v in json.load(open('$SO/events.json'))['runs'].items()]")
done; done
wait
