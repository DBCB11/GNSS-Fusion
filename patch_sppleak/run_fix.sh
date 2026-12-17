#!/opt/homebrew/bin/bash
# Rerun the SPP-restart ablation runs with the leak-patched solver; mirror of CARRY/c3 in results_test/SPPLEAK_FIX/c3
cd /Users/huy/Documents/NCS/OpenVO/OpenVO
ROOT=$PWD; S=.amp/in/scratch/sppleak; M=results_test/SPPLEAK_FIX/c3
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SYNC_MODE=raw
export PYTHONPATH=$ROOT/.amp/in/scratch/nanshim:$ROOT/scripts
PY=$ROOT/.amp/in/envs/gnss/bin/python
COMMON=(--systems G --window 1.0 --window-epochs 25 --causal --causal-history 0 --no-long-prior --cno-template causal)
declare -A CFG=([M_no_holds]="--yaw-gain-auto --carry-prior 3" [M_rawvo]="--carry-prior 3")
# mirror: symlink every run/config of c3, replaced dirs are real
for drive in 23102026 16102026 10092026_g1 03092026_g2; do
  mkdir -p $M/$drive; cp results_test/CARRY/c3/$drive/events.json $M/$drive/
  for r in results_test/CARRY/c3/$drive/*/; do r=$(basename $r); mkdir -p $M/$drive/$r
    for c in results_test/CARRY/c3/$drive/$r/*/; do c=$(basename $c); [ -e $M/$drive/$r/$c ] || ln -s $ROOT/results_test/CARRY/c3/$drive/$r/$c $M/$drive/$r/$c; done; done; done
while read drive run cfg; do
  ( DRIVE=$drive; source scripts/drives.sh
    out=$M/$drive/$run/$cfg; rm -rf $out; mkdir -p $out/cache
    cp -p results_test/EVAL/$drive/cache/*_raw_v*.npz $out/cache/ 2>/dev/null || true
    ev=$($PY -c "import json;print(json.load(open('$M/$drive/events.json'))['runs']['$run'])")
    $PY $S/spp_vo_window_noleak.py --ubx "$UBX" --poses "$POSES" "${DRIVE_ARGS[@]}" "${COMMON[@]}" ${CFG[$cfg]} \
       --outage-gps "$ev" --out $out > $out/run.log 2>&1 && echo "done $out" || echo "FAILED $out"; rm -rf $out/cache ) &
done < $S/runs.txt
wait
