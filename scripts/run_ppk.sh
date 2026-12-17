#!/usr/bin/env bash
# Post-processed kinematic (PPK) reference for a drive, with RTKLIB demo5 v2.5.1 (tools/rtklib_v2.5.1):
#   1. rover UBX (RXM-RAWX) -> RINEX 3 with convbin
#   2. base JAVAD DELTA RINEX (/mnt/k/GNSS_T8_T9_RINEX/JNAVyymmdda) cut to the drive window (+-5 min)
#   3. base coordinates from static PPP (iono-free, broadcast orbits, GPS+GAL, 6 h at 30 s, 00-06 GPST)
#   4. kinematic PPK, combined forward+backward, GPS L1+L2, fix-and-hold, plus forward and backward alone
#      (a fix is trusted only where forward and backward fixes agree; scripts check this)
# Base L2 is forced to L2X (-GL2X): the base logs L2W and L2X, the u-blox rover only L2X, and RTKLIB's default
# pick (L2W) is a quarter cycle off, which gave fixes 2 m apart between forward and backward.
#
#   bash scripts/run_ppk.sh <rover.ubx> <JNAV RINEX dir> <yyyy/mm/dd> <out.pos>
set -euo pipefail
UBX="$1"; BASEDIR="$2"; DAY="$3"; OUT="$4"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BIN="$ROOT/tools/rtklib_v2.5.1"
WORK="$(dirname "$OUT")/ppk_work_$(basename "$OUT" .pos)"
mkdir -p "$WORK"
BOBS=$(ls "$BASEDIR"/*.26o); BNAV=$(ls "$BASEDIR"/*.26N); BGAL=$(ls "$BASEDIR"/*.26L)

"$BIN/convbin" -r ubx -v 3.04 -od -os -oi -ot -ol -tr "$DAY" 00:00:00 -o "$WORK/rover.obs" -n "$WORK/rover.nav" "$UBX" >/dev/null 2>&1
read H0 M0 H1 M1 <<< "$(awk '/TIME OF FIRST OBS/{h0=$4;m0=$5} /TIME OF LAST OBS/{h1=$4;m1=$5} END{print h0+0,m0+0,h1+0,m1+0}' "$WORK/rover.obs")"
T0=$((H0 * 60 + M0 - 5)); T1=$((H1 * 60 + M1 + 5))
awk -v a=$T0 -v b=$T1 'BEGIN{h=1} h{print; if(/END OF HEADER/)h=0; next}
     /^>/{t=$5*60+$6; keep=(t>=a && t<=b); if(t>b) exit} keep' "$BOBS" > "$WORK/base.obs"
awk 'BEGIN{h=1} h{print; if(/END OF HEADER/)h=0; next} /^>/{keep=($5<6) && ($7+0==0 || $7+0==30); if($5>=6) exit} keep' \
    "$BOBS" > "$WORK/base_ppp.obs"

cat > "$WORK/ppp.conf" <<'EOF'
pos1-posmode       =ppp-static
pos1-frequency     =l1+l2
pos1-soltype       =forward
pos1-elmask        =10
pos1-ionoopt       =dual-freq
pos1-tropopt       =est-ztd
pos1-sateph        =brdc
pos1-navsys        =9
pos1-tidecorr      =on
pos2-armode        =off
out-solformat      =xyz
out-outhead        =on
out-timeform       =tow
EOF
"$BIN/rnx2rtkp" -k "$WORK/ppp.conf" -o "$WORK/base_ppp.pos" "$WORK/base_ppp.obs" "$BNAV" "$BGAL" >/dev/null 2>&1
read X Y Z <<< "$(awk '!/^%/{x=$3;y=$4;z=$5} END{print x,y,z}' "$WORK/base_ppp.pos")"
echo "base (static PPP): $X $Y $Z"

for SOL in combined forward backward; do
cat > "$WORK/ppk_$SOL.conf" <<EOF
pos1-posmode       =kinematic
pos1-frequency     =l1+l2
pos1-soltype       =$SOL
pos1-elmask        =15
pos1-snrmask_r     =on
pos1-snrmask_b     =on
pos1-snrmask_L1    =30,30,30,30,30,30,30,30,30
pos1-snrmask_L2    =30,30,30,30,30,30,30,30,30
pos1-dynamics      =on
pos1-ionoopt       =brdc
pos1-tropopt       =saas
pos1-sateph        =brdc
pos1-navsys        =1
pos2-armode        =fix-and-hold
pos2-arthres       =3
pos2-arminfix      =20
pos2-elmaskar      =15
pos2-elmaskhold    =15
pos2-maxage        =30
pos2-slipthres     =0.05
pos2-varholdamb    =0.1
out-solformat      =llh
out-outhead        =on
out-timesys        =gpst
out-timeform       =hms
out-height         =ellipsoidal
stats-eratio1      =300
stats-eratio2      =300
stats-errphase     =0.003
stats-errphaseel   =0.003
stats-prnaccelh    =3
stats-prnaccelv    =1
ant2-postype       =xyz
ant2-pos1          =$X
ant2-pos2          =$Y
ant2-pos3          =$Z
misc-timeinterp    =on
misc-rnxopt2       =-GL2X
EOF
"$BIN/rnx2rtkp" -k "$WORK/ppk_$SOL.conf" -o "$WORK/ppk_$SOL.pos" "$WORK/rover.obs" "$WORK/base.obs" "$WORK/rover.nav" "$BNAV" >/dev/null 2>&1 &
done
wait
cp "$WORK/ppk_combined.pos" "$OUT"
awk '!/^%/{n++;q[$6]++} END{printf "PPK: fix %.1f%%  float %.1f%%  other %.1f%%  n=%d\n",100*q[1]/n,100*q[2]/n,100*(n-q[1]-q[2])/n,n}' "$OUT"
echo "-> $OUT (forward/backward runs in $WORK)"
