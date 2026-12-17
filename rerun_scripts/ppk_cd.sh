#!/opt/homebrew/bin/bash
cd /Users/huy/Documents/NCS/OpenVO/OpenVO
R=.amp/in/data_stage/GNSS_T8_T9_RINEX; P=.amp/in/envs/gnss/bin/python
( s=$(date +%s); bash scripts/run_ppk.sh data/MyData/10092026/gps1_COM24.ubx $R/JNAV260910a 2026/09/10 data/MyData/10092026/gps1_COM24_ppk_rtklib.pos; echo "C ppk $(( $(date +%s)-s )) s"
  $P scripts/ppk_validate.py --work data/MyData/10092026/ppk_work_gps1_COM24_ppk_rtklib --navpvt data/MyData/10092026/gps1_COM24_navpvt_rtk.pos --out data/MyData/10092026/gps1_COM24_ppk_checked.pos ) > .amp/in/logs/ppk_C.log 2>&1 &
( s=$(date +%s); bash scripts/run_ppk.sh dataGPS/gps2_COM24.ubx $R/JNAV260903a 2026/09/03 data/MyData/030926/gps2_COM24_ppk_rtklib.pos; echo "D ppk $(( $(date +%s)-s )) s"
  $P scripts/ppk_validate.py --work data/MyData/030926/ppk_work_gps2_COM24_ppk_rtklib --navpvt data/MyData/030926/gps2_COM24_navpvt_rtk.pos --out data/MyData/030926/gps2_COM24_ppk_checked.pos ) > .amp/in/logs/ppk_D.log 2>&1 &
wait
