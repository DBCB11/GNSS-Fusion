#!/usr/bin/env bash
# Separate the two causal changes of run_stress_v3c.sh on 23/10 and 16/10 (NORMAL, S4_full and S3_vofix):
#   raw_drive    raw frame-table sync, C/N0 template from the whole drive
#   tuned_causal reference-aligned sync, causal C/N0 template
# -> results_test/SEP_V3C/<drive>/<variant>/<cfg>
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
PY="${PY:-$ROOT/.amp/in/envs/gnss/bin/python}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
BASE=(--systems G --window 1.0 --window-epochs 25 --causal --causal-history 0 --no-long-prior)
VOFIX="--scale-hold 0.01 --heading-hold 2 --yaw-gain-auto"
FILTER="--sat-select cpl --hard-cut 2 --cut-max-hdop 2 --sat-relative 1 --atten-detect"
one() {  # drive variant cfg
    local drive="$1" var="$2" cfg="$3" out="results_test/SEP_V3C/$1/$2/$3"
    (
        [ "$var" = raw_drive ] && export SYNC_MODE=raw || unset SYNC_MODE
        DRIVE="$drive"; source scripts/drives.sh
        [ -f "$out/track.csv" ] && exit 0
        mkdir -p "$out/cache"; cp -p results_test/EVAL/"$drive"/cache/*_raw_v*.npz "$out/cache/" 2>/dev/null || true
        tmpl=drive; [ "$var" = tuned_causal ] && tmpl=causal
        extra="$VOFIX"; [ "$cfg" = S4_full ] && extra="$VOFIX $FILTER"
        "$PY" scripts/spp_vo_window.py --ubx "$UBX" --poses "$POSES" "${DRIVE_ARGS[@]}" "${BASE[@]}" \
            --cno-template $tmpl $extra --out "$out" > "$out/run.log" 2>&1 && echo "done $out" || echo "FAILED $out"
        rm -rf "$out/cache"
    ) &
}
for d in 23102026 16102026; do for v in raw_drive tuned_causal; do for c in S4_full S3_vofix; do one $d $v $c; done; done; done
wait
