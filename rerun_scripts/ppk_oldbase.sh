#!/opt/homebrew/bin/bash
# Rerun the PPK step of run_ppk.sh with the OLD static-PPP base coordinates (rover/base obs, nav, confs otherwise as run_ppk.sh made them).
cd /Users/huy/Documents/NCS/OpenVO/OpenVO
BIN=tools/rtklib_v2.5.1; P=.amp/in/envs/gnss/bin/python; R=.amp/in/data_stage/GNSS_T8_T9_RINEX
one() { W=$1; OUT=$2; BNAV=$3; X=$4; Y=$5; Z=$6; NAVPVT=$7; CHK=$8
  for SOL in combined forward backward; do
    sed -i '' -e "s/^ant2-pos1 .*/ant2-pos1          =$X/" -e "s/^ant2-pos2 .*/ant2-pos2          =$Y/" -e "s/^ant2-pos3 .*/ant2-pos3          =$Z/" $W/ppk_$SOL.conf
    $BIN/rnx2rtkp -k $W/ppk_$SOL.conf -o $W/ppk_$SOL.pos $W/rover.obs $W/base.obs $W/rover.nav $BNAV >/dev/null 2>&1 &
  done; wait
  grep ant2-pos $W/ppk_combined.conf
  cp $W/ppk_combined.pos $OUT
  awk '!/^%/{n++;q[$6]++} END{printf "PPK: fix %.1f%%  float %.1f%%  other %.1f%%  n=%d\n",100*q[1]/n,100*q[2]/n,100*(n-q[1]-q[2])/n,n}' $OUT
  $P scripts/ppk_validate.py --work $W --navpvt $NAVPVT --out $CHK
}
one data/MyData/10092026/ppk_work_gps1_COM24_ppk_rtklib data/MyData/10092026/gps1_COM24_ppk_rtklib.pos $R/JNAV260910a/JNAV260910a.26N \
    -1626587.2377 5730532.4519 2271874.1207 data/MyData/10092026/gps1_COM24_navpvt_rtk.pos data/MyData/10092026/gps1_COM24_ppk_checked.pos > .amp/in/logs/ppk_C_oldbase.log 2>&1 &
one data/MyData/030926/ppk_work_gps2_COM24_ppk_rtklib data/MyData/030926/gps2_COM24_ppk_rtklib.pos $R/JNAV260903a/JNAV260903a.26N \
    -1626586.6341 5730529.8867 2271872.5218 data/MyData/030926/gps2_COM24_navpvt_rtk.pos data/MyData/030926/gps2_COM24_ppk_checked.pos > .amp/in/logs/ppk_D_oldbase.log 2>&1 &
wait
