#!/opt/homebrew/bin/bash
cd /Users/huy/Documents/NCS/OpenVO/OpenVO
export JOBS=10 PATH=/opt/homebrew/bin:$PATH
L=.amp/in/logs
while pgrep -f "batch.sh AB" >/dev/null; do sleep 30; done
echo "AB batch ended $(date)"
t0=$(date +%s); /opt/homebrew/bin/bash scripts/run_carry.sh "3" "S4_full S3_vofix S1_gnss_only" 23102026 16102026 > $L/run_carry_AB2.log 2>&1
echo "AB carry rerun $(( $(date +%s)-t0 )) s"
/opt/homebrew/bin/bash .amp/in/scratch/batch.sh CD 10092026_g1 03092026_g2 > $L/batch_CD.log 2>&1
echo "CD batch ended $(date)"
