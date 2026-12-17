#!/opt/homebrew/bin/bash
# Paper batch for the given drives, in the old order: carry (c3) -> main ablations -> K without carry -> V3C.
cd /Users/huy/Documents/NCS/OpenVO/OpenVO
export JOBS=10 PATH=/opt/homebrew/bin:$PATH
B=/opt/homebrew/bin/bash; L=.amp/in/logs; tag="$1"; shift
t0=$(date +%s)
$B scripts/run_carry.sh "3" "S4_full S3_vofix S1_gnss_only" "$@" > $L/run_carry_$tag.log 2>&1; echo "carry $(( $(date +%s)-t0 )) s"
$B scripts/run_main_ablate.sh "$@" > $L/run_main_ablate_$tag.log 2>&1; echo "ablate $(( $(date +%s)-t0 )) s"
$B scripts/run_k_nocarry.sh "$@" > $L/run_k_nocarry_$tag.log 2>&1; echo "k_nocarry $(( $(date +%s)-t0 )) s"
$B scripts/run_stress_v3c.sh "$@" > $L/run_v3c_$tag.log 2>&1; echo "v3c $(( $(date +%s)-t0 )) s"
for f in $L/run_*_$tag.log; do echo "$f done $(grep -c '^done' $f) FAILED $(grep -c FAILED $f)"; done
