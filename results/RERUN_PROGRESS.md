# Rerun progress (OpenVO + GPS paper reproduction)

Updated: 2026-12-14 ~23:45 (Asia/Ho_Chi_Minh). Thread: https://ampcode.com/threads/T-01a274c0-f8ab-7125-80ba-4b8471ad659a
Rule from owner: if the Claude plan runs out, stop and wait; no other model, no API/Amp credit. Next session reads this file.
Nothing is committed (owner said: do not commit or push).

## Environments (all under .amp/in/envs, uv venvs, Python 3.9)
- `gnss`: numpy 1.26.4, scipy 1.13.1, opencv, matplotlib 3.5.3 -> all scripts/*.py GNSS / scoring / plotting.
- `openvo`: torch 2.0.1 / torchvision 0.15.2, timm 1.0.16 (+ vision_transformer_cross.py copied in), pytorch3d 0.7.5
  (built from source), pyviz3d (no deps). Run with `PYTORCH_ENABLE_MPS_FALLBACK=1`.
- `processor`: being installed (log .amp/in/logs/env_processor.log; mmcv 1.7.2 needs --no-build-isolation + setuptools<70).
- bash 5 at /opt/homebrew/bin/bash (run_*.sh need declare -A / wait -n). Run batch scripts with `/opt/homebrew/bin/bash`.
- Scripts default PY to .amp/in/envs/gnss (run_*.sh) and CONDA_ENVS to .amp/in/envs (run_clip.sh).

## Weights (upstream GDrive, public) -> .amp/in/dl/base, symlinked into weights/
- OK: OpenVO/openvo_kitti_nusc_av2_gt_heavy/model_ep-001.pt (Heavy-v1, 2.65 GB), Metric3D/metric_depth_vit_large_800k.pth,
  init_weights/8caNov12-1532_300000.pth + kitti.yaml.
- Rebuilt too: scripts/plot_paper.py (panel/legend/example/grid bodies were lost), configs/openvo_myvideo_full.py,
  processor/depth_processor_myvideo_full.py (drive D). turn_per_drive.tex is written by paper_tex_tables.py (exists).
- Downloading: WildCamera/wild_camera_all.pth (gdown id 1QyQUSM8ttcGQQtaQwg0cKg-CjEOckwu1, log .amp/in/dl/wild.log)
  -> then `ln -sf $PWD/.amp/in/dl/base/WildCamera/wild_camera_all.pth weights/WildCamera/`

## Code restored / rewritten (uncommitted)
- Recovered files copied in (scripts/, docs/, paper/, configs/openvo_clip.py, src/my_inference*.py). Owner diffs applied to
  configs/openvo.py (same blob hash 40242c0) and data/process_ytb.py (paths -> data/MyData/cam2.mp4, data/MYVIDEO).
- Rewritten lost modules: scripts/ubx_raw.py, gps_spp.py, ubx_pvt.py, gps_openvo_compare.py, compare_rtk.py,
  stress_events.py (rtk_on), extract_frames.py, stabilize_video.py (pass 2 sigma/zoom are GUESSES),
  processor/depth_processor_clip.py (upstream + owner diff + MPS device).
- drives.sh: /mnt/k/Data/{231026,161026} -> data/MyData/{231026,161026}.
- Mac port of OpenVO (numerics unchanged): correlation.py pure-PyTorch fallback (checked exact vs CUDA indexing),
  .cuda() -> DEVICE (mps) in my_inference_utils.py, vomodelpp.py, fisher_utils.py, between_bingham_fisher.py,
  MaskFlownet.py; DataLoader num_workers=0 on MPS (forked workers deadlock).

## Data: ALL downloaded and laid out (symlinks into .amp/in/data_stage; nothing copied into git)
- Sources in ~/Downloads: Ublox+Camera-...-00{1,3,4,5,7,8}.zip (A, B, C RINEX, D RINEX), data-002.rar (D raw),
  10092026-006.rar (C raw). Only the files drives.sh needs were extracted (cam1.mp4 of C/D skipped to save disk).
- A data/MyData/231026: gps1_COM14.ubx, gps2_COM21.ubx, cam1.mp4 (+ cam1_stab.mp4/_motion.npy made here), csvs.
- B data/MyData/161026: gps1_COM24.ubx, gps2_COM25.ubx, cam2.mp4 (+ cam2_stab), csvs.
- C data/MyData/10092026: gps1_COM24.ubx, gps2_COM25.ubx, cam2.mp4 (37475 frames = old MYVIDEO_10092026), rover RINEX.
- D dataGPS/gps1_COM23.ubx, dataGPS/gps2_COM24.ubx, data/MyData/cam2.mp4 (+ cam2_frames.csv),
  data/MyData/030926/rinex (rover RINEX from Rinex.rar), *_time.csv.
- D frame index results_test/GPS_COMPARE/frame_idx_ytb.npy: 38923 images, 1635 pairs 2 frames apart = audit exactly.
- Weights: WildCamera/wild_camera_all.pth now complete and linked in weights/WildCamera (not used, owner decision).
- Disk: 39 GB free.

## Validation so far
- Drive A GNSS (ubx_raw + gps_spp): RAWX 2291 epochs, 16376 PR, ephemerides G 11 / J 3, Klobuchar ok, SPP 93.9%,
  window span 2289 epochs / 2288 s -> all equal to old run.log. SPP track length 16.560 km vs old 16.507 km (0.3%):
  some detail of the lost solve_spp differs (fragment line 47 `ok[R["m"]] = (R["w"] > 0.3) & good` hints at an extra pass).
- Drive A turns/events: 8 turns + 1 noise; turn events 5/5/6 (matches audit). Ref .pos made with navpvt_to_pos.py for A, B.
- B GNSS: RAWX 2045 epochs, SPP 95.5%; NORMAL scores with dummy poses: Window-VO 2.17/34.7 (paper 2.18/34.8),
  E_spp 2.16/38.7 (paper 2.19/38.8). A: Window-VO 4.34/23.4 (paper 4.41/23.7), E_spp 4.38/25.1 (paper 4.51/25.4).
  ubx_raw fix: ephemerides are stored as decoded (not one per satellite after the parse); eph.count() counts satellites.
- C (10092026_g1) GNSS: RAWX 17682 epochs, span 17629 epochs / 3742 s, SPP 99.0%. D (03092026_g2): RAWX 20300,
  span 20251 epochs / 4050 s, SPP 95.9%. Span epochs = Table II exactly (A 2288*, B 2045, C 17629, D 20251).
- Turns (turn_events.py): A 8+1, B 6+1, C 12+4, D 14+2 noise -> 48 total, 8 noise = audit. Events placed for A (5/5/6)
  and B (5/5/5); C/D events NOT placed: turn_stress.py place needs the PPK reference *_ppk_checked.pos, which needs the
  base station RINEX (/mnt/k/GNSS_T8_T9_RINEX/JNAVyymmdda, JAVAD) + RTKLIB demo5 (tools/rtklib_v2.5.1). Neither is here.
- SPP-only fingerprint still off: A SPP track 16.560 km vs old 16.507 km. Tried (scratch .amp/in/scratch/spp_variants*.py):
  no TGD/relativity/tropo/Sagnac variants, all worse or equal; cause still unknown (lost solve_spp detail).
- OpenVO Heavy-v1 on MPS works: ~4 s per batch of 16 -> ~1.6 h for drive A inference.

## OWNER DECISION (14/12 ~22:15): do NOT run OpenVO, Metric3D or WildCamera on this Mac for any drive, A included.
Allowed: finish downloads (C/D zips, WildCamera weights), lay files out in data/MyData/<drive>, CPU-only steps if fast
(stabilise, frame cut, GNSS/SPP, event placement), update this file, report to T-01a272c1, then wait for instructions.
chain_AB.sh was stopped before it started any GPU step (it was still waiting for the WildCamera weights).

## Background chain (STOPPED, kept for later; was started ~21:50 14/12)
- `.amp/in/scratch/chain_AB.sh` (log `.amp/in/logs/chain_AB.log`): waits for WildCamera weights, links them, then
  `run_clip.sh` for A then B (intrinsics <=300 frames, Metric3D depth, OpenVO). Per-drive logs: `logs/run_<NAME>.log`.
  run_clip.sh step 4 (openvo_map.py, lost, not needed) fails after 00.txt is written; the chain checks 00.txt itself.
  If interrupted: rerun the chain; every step resumes (existing depth PNGs are skipped).
- Measured speed on M4/MPS: Metric3D ViT-L 3.2 s/frame (torch 2.5 tried: 3.85 s, identical output -> kept 2.0.1);
  OpenVO ~4 s per 16 frames. Expected: A depth ~20 h + OpenVO ~1.6 h; B ~26 h + ~2 h; C ~33 h; D ~35 h.
- Metric3D Mac port (no-op for results): disabled CUDA autocast -> cpu device type when no CUDA; depth bins on mps.
- Disk: 46 GB free at chain start; depth PNG ~0.55 MB/frame (A 13 GB, B 16 GB). C/D need space freed first.

## Pipeline status per drive
- A: stabilised (data/MyData/231026/cam1_stab.mp4, motion npy same size as old), frames cut (22886, data/MYVIDEO_23102026_CAM1).
  NEXT: depth_processor_clip.py --root ./data/MYVIDEO_23102026_CAM1 (needs WildCamera + processor env), then inference
  via `bash scripts/run_clip.sh data/MyData/231026/cam1_stab.mp4 0 "" MYVIDEO_23102026_CAM1` (skips done steps).
- B: stabilised (motion npy 696200 B = old), 29003 frames cut (data/MYVIDEO_16102026); turns/events placed (5/5/5 = audit).
  In chain_AB after A.
- C, D: data laid out, GNSS/turns done; stabilise (C) / frames not started (CPU but ~5 min each, waits for instructions).

## Remaining (waiting for owner's next instruction)
0. Owner to provide base RINEX (JNAV) for 03/09 and 10/09 + RTKLIB, or the old *_ppk_checked.pos files.
1. Depth + inference A, B (then C, D; D = process_ytb.py on unstabilised cam2.mp4 + depth_processor on all frames,
   est_intrs_0-1.json, configs/openvo_myvideo_full.py — that config must be rebuilt from the fragment).
2. Validate drive A NORMAL S3_vofix carry 3 vs reference (10.478 km, PR down 11.43%, turn gain 1.26).
3. turns/events for B, C, D; batch runs; scoring; tables; plot_paper.py; turn_per_drive.tex; compare with PDF.
4. C/D references need PPK (base RINEX Rinex.rar for D? check) -> run_ppk.sh needs RTKLIB (tools/rtklib not here).

## 2026-12-15: Claude backup mined
See recovered_from_claude/README.md. gps_spp.py v4 (file-history) is byte-identical to the final; with ubx_raw.py from 11-02 it gives 16.507409 km on drive A (old value). The repo rewrite is not swapped in yet (awaiting decision).

## 2026-12-15: Elements drive for WSL
The Elements drive is NTFS but macOS mounts it read-only (no NTFS write driver), so OpenVO_wsl/ could not be written to it. Copied the base JNAV2609{03,10}a.jps (sha256 verified, SHA256SUMS) to .amp/in/data_stage/GNSS_T8_T9/. No symlink pointed into the drive. Drive not ejected.

## 2026-12-15: WSL code package
.amp/in/OpenVO_wsl_code.tar.gz (10.6 MB, sha256 330f1301...): code + RUN_ON_WSL.md + MANIFEST.sha256 (457 files, verified after extract) + big_files.sha256 (weights/videos on Mac). WSL downloads weights (gdown) and videos, remakes stab with --sigma 1.0 --zoom 1.08 (pass explicitly; script defaults are still the guesses).

## 2026-12-16: vision results from WSL + recovered GNSS code + NORMAL c3 milestone
- Fetched from WSL (/mnt/f/OpenVO/export): 4 x 00.txt into results_test/MYVIDEO_*/... (lines/sizes = expected: A 22886/5367219,
  B 29003/6844174, C 37475/8735965, D 38923/9154465), data/MYVIDEO*/est_intrs*.json, and {A,B,C}_stab_motion.npy
  (sigma 1.0, zoom 1.08; old wrong Mac A/B copies moved to .amp/in/old_mac_stab_motion/). D has no cam2_stab_motion.npy:
  not needed, --img-motion is accepted but unused by spp_vo_window.py.
- Intrinsics: D identical to old; A/B/C differ < 0.6% (e.g. A fx 1020.14 vs 1018.97, B fy 1071.77 vs 1065.64).
- Code: scripts/gps_spp.py = recovered final (sha c6ccb9...), scripts/ubx_raw.py = recovered 11-02 (sha 3012dd42...),
  scripts/glare_metric.py = recovered (repo copy had make_tables_vi.py appended). Rewrites kept in .amp/in/rewrite_backup/.
  No compatibility edits needed: every script imports; all G.* calls in spp_vo_window/ekf_*/turn_stress resolve.
- NORMAL S3_vofix carry 3 (results_test/CARRY/c3/<drive>/NORMAL/S3_vofix), new vs old:
  A: spp 16.507409 = old, spp_vo 10.4780 vs 10.4780, solved 93.9 =, pr dw 11.39 vs 11.43, dop dw 0.41 =, VO dw 3.45 vs 3.85,
     median 2.44 vs 2.43, p90 15.32 =, turn gain 1.26 (190) =.
  B 1.21 (50) vs 1.24; C 1.25 (818) =; D 1.12 (1310) =. Runtime A/B 22 s, C 143 s, D 164 s.
- PPK blocked (2026-12-16): RTKLIB demo5 v2.5.1 built (rnx2rtkp linked without -lgfortran as in the old session) ->
  tools/rtklib_v2.5.1/{rnx2rtkp,convbin}. convbin -r javad on JNAV2609{03,10}a.jps writes NAV only, no OBS: the
  JAVAD TRE_3S fw 4.5 logs satellite indices as [SX] (1240 per 30 MB), never [SI], and javad.c v2.5.1 decodes only [SI],
  so no observation maps to a satellite. The old RINEX 3.05 (made by the owner on 2026-09-15, tool not recorded; header
  has JAVAD-style SYS / PHASE SHIFT L1W -0.25 / L2X +0.25) was not made with this convbin. Needs a decision: JAVAD's own
  converter (e.g. Justin / jps2rin on the Windows box) vs a local [SX] patch to javad.c.
- Batch runs (step 5) not started: waiting on PPK for C/D and on the owner's view of B turn gain 1.21 vs 1.24.

## 2026-12-16: PPK inputs, javad.c patch, ubx_raw fix, A/B batch
- scripts/ubx_raw.py (recovered 11-02) lacked obs["lock"], used by spp_vo_window.py --sat-select ...l (all S4_full / FILTER
  configs failed with KeyError). Minimal fix, 3 lines: new column lock = RAWX locktime (u2 ms at offset 24) / 1000 s.
  Drive A SPP fingerprint unchanged (16.507409 km). Carry S4_full runs that failed before the fix are rerun later.
- RTKLIB demo5 v2.5.1 (tools/rtklib_v2.5.1; original javad.c kept as javad.c.orig). Patch to convbin's javad.c
  (tools/rtklib_v2.5.1/javad_SX_patch.diff): (1) new decode_SX for [SX] {navsys, svn} pairs (JAVAD TRE_3S fw 4.5 logs
  [SX] not [SI]); GLONASS FCN from the decoded ephemeris; (2) [rx] and [DX] (master-signal pseudorange / Doppler) are
  taken as reference for the relative [*r]/[*p]/[*d] messages, as [rc]/[DC] were before. Without (2) every relative obs
  was dropped. Result: G obs C1C L1C C1W L1W C2W L2W C2X L2X C5X, full day at 1 s, ~52 s per file.
- RINEX in .amp/in/data_stage/GNSS_T8_T9_RINEX/JNAV2609{03,10}a/ (.26o + mixed .26N; .26L is a link to .26N because
  run_ppk.sh needs a *.26L and convbin -v 3 writes one mixed nav file). navpvt .pos regenerated (C 15398, D 15053 epochs).
```diff
--- .amp/in/build/rtklib/src/rcv/javad.c.orig	2026-12-16 14:04:00
+++ .amp/in/build/rtklib/src/rcv/javad.c	2026-12-16 14:15:56
@@ -373,6 +373,43 @@
     if (raw->outtype) {
         msg=raw->msgtype+strlen(raw->msgtype);
         sprintf(msg," nsat=%2d",raw->obuf.n);
+    }
+    return 0;
+}
+/* decode [SX] extended satellite indices (OpenVO rerun patch 2026-12-16) -------
+*  pairs {u1 navsys, u1 svn} + u1 cs; navsys 1:GPS 2:GLO 3:SBAS 4:GAL 5:QZSS
+*  6:BDS 7:IRNSS (others ignored). JAVAD TRE_3S fw 4.5 logs [SX] instead of [SI].
+*  GLONASS: svn is the slot; the FCN comes from the decoded ephemeris (sat
+*  dropped until it is known); svn > 32 (slot unknown) is ignored. ----------*/
+static int decode_SX(raw_t *raw)
+{
+    int i,sys,svn,sat;
+    uint8_t *p=raw->buff+5;
+    
+    if (!checksum(raw->buff,raw->len)) {
+        trace(2,"javad SX checksum error: len=%d\n",raw->len);
+        return -1;
+    }
+    raw->obuf.n=(raw->len-6)/2;
+    
+    for (i=0;i<raw->obuf.n&&i<MAXOBS;i++) {
+        sys=U1(p); svn=U1(p+1); p+=2;
+        sat=0;
+        switch (sys) {
+            case 1: sat=satno(SYS_GPS,svn); break;
+            case 2: if (svn>=1&&svn<=32&&raw->nav.geph[svn-1].toe.time) {
+                        sat=satno(SYS_GLO,svn);
+                        raw->freqn[i]=raw->nav.geph[svn-1].frq;
+                    }
+                    break;
+            case 3: sat=satno(SYS_SBS,svn); break;
+            case 4: sat=satno(SYS_GAL,svn); break;
+            case 5: sat=satno(SYS_QZS,svn); break;
+            case 6: sat=satno(SYS_CMP,svn); break;
+            case 7: sat=satno(SYS_IRN,svn); break;
+        }
+        raw->obuf.data[i].time=raw->time;
+        raw->obuf.data[i].sat=sat;
     }
     return 0;
 }
@@ -1236,7 +1273,7 @@
     double prm;
     int i,idx,code,pr,sat,sys;
     
-    if (!is_meas(sig)||raw->tod<0||raw->obuf.n==0) return 0;
+    if ((!is_meas(sig)&&sig!='x')||raw->tod<0||raw->obuf.n==0) return 0;
     
     if (!checksum(raw->buff,raw->len)) {
         trace(2,"javad r%c checksum error: len=%d\n",sig,raw->len);
@@ -1263,7 +1300,7 @@
         else if (sys==SYS_IRN) prm=(pr*2E-11+0.105)*CLIGHT; /* [6] */
         else                   prm=(pr*1E-11+0.075)*CLIGHT;
         
-        if (sig=='c') raw->prCA[sat-1]=prm;
+        if (sig=='c'||sig=='x') raw->prCA[sat-1]=prm; /* 'x': master signal, reference of [*r]/[*p] (rerun patch) */
         
         if ((idx=sig2idx(sys,sig,&code))<0) continue;
         
@@ -1489,7 +1526,7 @@
     double dop;
     int i,idx,code,dp,sat,sys;
     
-    if (!is_meas(sig)||raw->tod<0||raw->obuf.n==0) return 0;
+    if ((!is_meas(sig)&&sig!='X')||raw->tod<0||raw->obuf.n==0) return 0;
     
     if (!checksum(raw->buff,raw->len)) {
         trace(2,"javad D%c checksum error: len=%d\n",sig,raw->len);
@@ -1507,7 +1544,7 @@
         
         dop=-dp*1E-4;
         
-        if (sig=='C') raw->dpCA[sat-1]=dop;
+        if (sig=='C'||sig=='X') raw->dpCA[sat-1]=dop; /* 'X': master signal, reference of [*d] (rerun patch) */
         
         if ((idx=sig2idx(sys,sig,&code))<0) continue;
         
@@ -1711,6 +1748,7 @@
     }
     if (!strncmp(p,"RD",2)) return decode_RD(raw); /* receiver date */
     if (!strncmp(p,"SI",2)) return decode_SI(raw); /* satellite indices */
+    if (!strncmp(p,"SX",2)) return decode_SX(raw); /* extended satellite indices */
     if (!strncmp(p,"NN",2)) return decode_NN(raw); /* GLONASS slot numbers */
     if (!strncmp(p,"GA",2)) return decode_GA(raw); /* GPS almanac */
     if (!strncmp(p,"NA",2)) return decode_NA(raw); /* GLONASS almanac */
```

## 2026-12-16 ~14:30: PPK C/D reproduced, events placed
- First PPK try was off (C n=7449, good 4.7%): solutions stopped at 02:45 (C) / 08:45 (D). Cause: the base nav file.
  JAVAD fw 4.5 sends two [GE] GPS ephemeris records per satellite: 123-byte LNAV (svh 0) and a 168-byte extended record
  (cNavType 2/4/6 = CNAV, svh byte = 1). javad.c decode_GE read both as LNAV, so CNAV copies with svh=1 replaced good
  ephemerides and rnx2rtkp dropped those satellites. Second javad.c patch (in javad_SX_patch.diff): decode_GE skips
  records with len > 128. Only the .26N was regenerated (convbin -r javad -v 3.05 -n); old nav kept in .amp/in/nav_before_GEfix/.
- PPK new vs old: C fix 11.4 (10.6) float 77.4 (78.2) n 17542 (17542); checked fix 2.4 (2.5), fwd/bwd<0.5 m 16.4 (16.0),
  good 18.7 (18.5). D fix 11.5 (11.5) float 75.0 (74.9) n 19816 (19816); checked fix 0.0 (0.0), good 20.3 (20.0).
  Base PPP C -1626587.7320 5730529.1399 2271872.0507 (old ...7.2377 ...532.4519 ...874.1207, ~3.8 m), D -1626587.5425
  5730528.7535 2271872.0169 (old ...6.6341 ...529.8867 ...872.5218, ~1.5 m). Within the 2-point stop rule.
- Events: C 7/8/10 turn events (L=10/30/60 s), D 10/12/12 -> equal to the old counts.
- Chain .amp/in/scratch/chain_rest.sh (log logs/chain_rest.log): waits for the AB batch, reruns AB carry (failed S4_full),
  then batch.sh CD.

## 2026-12-16 ~15:00: PPK C/D rerun with the OLD base coordinates (owner request)
- Why the previous run had new base coordinates: run_ppk.sh step 3 computed them itself, a static PPP (rnx2rtkp
  ppp-static, 00-06 GPST at 30 s, base .26o + .26N + .26L) on OUR convbin RINEX. They did not come from the RINEX header
  (that APPROX XYZ, -1626786.29 5731392.30 2272640.71, is ~950 m off). Our RINEX differs from the old JAVAD-tool file:
  different obs set/phase-shift handling, mixed nav also passed as .26L, no GLONASS/Galileo nav split. So the PPP landed
  3.8 m (C) and 1.5 m (D) from the old one.
- Rerun: .amp/in/scratch/ppk_oldbase.sh puts the old PPP coordinates in ant2-pos1..3 of ppk_{combined,forward,backward}.conf
  in the run_ppk.sh work dirs and reruns rnx2rtkp the way run_ppk.sh does it (same rover/base obs, fixed nav, javad patches).
  run_ppk.sh itself is unchanged. Then ppk_validate.py as before.
  C (10/09) base -1626587.2377 5730532.4519 2271874.1207: fix 10.6 float 78.2 n 17542; checked fix 2.5, fwd/bwd<0.5 m 16.0,
    good 18.6 -> old 10.6 / 78.2 / 17542; 2.5 / 16.0 / 18.5.
  D (03/09) base -1626586.6341 5730529.8867 2271872.5218: fix 11.5 float 74.9 n 19816; checked 0.0, good 20.3
    -> old 11.5 / 74.9 / 19816; 0.0 / 20.0.
- Track shift, old-base PPK minus new-base PPK (all common epochs): C dE -1.37 dN +0.84 dU +3.59 m, horizontal 1.61 m
  (p90 1.62); D dE -1.17 dN +0.15 dU +0.99 m, horizontal 1.20 m. Close to a constant offset, as expected from a base shift.
- Events placed again: C 7/8/10, D 10/12/12, events.json byte-identical to the new-base ones.
- New-base PPK outputs + events kept in .amp/in/ppk_newbase_backup/. No C/D batch had run on the new-base reference
  (chain_rest.sh was still waiting for the A/B batch), so nothing was discarded. The C/D NORMAL S3_vofix runs (14:03)
  do not read the reference (only the scoring does), so they stay.

## PAUSED 2026-12-16 (owner out of credit; resume when the subscription resets, schedule "Resume After Usage Limit" 18:51)
- Running in background, not killed: .amp/in/scratch/batch.sh AB (log .amp/in/logs/batch_AB.log, run_*_AB.log), then
  .amp/in/scratch/chain_rest.sh (log .amp/in/logs/chain_rest.log): AB carry rerun (run_carry_AB2.log), then batch CD
  (batch_CD.log, run_*_CD.log). Check: pgrep -fl "batch.sh|chain_rest"; grep -c FAILED .amp/in/logs/run_*.log.
- Known: 3 B ablation runs fail with Singular matrix (T60_g1/M_no_holds, S60_g0/M_no_holds, S60_g0/M_rawvo); not fixed.
- Next on resume: turn_stress.py score on CARRY/c3 and STRESS_V3C (plain + --variant K1/K2/K3), paper_tables.py,
  paper_tex_tables.py into a scratch dir, compare cell by cell with paper/tables/*.tex, report to T-01a272c1.
- 18:51 resume check: AB batch done (carry 410 s, ablate 926, k_nocarry 1033, v3c 2321 s cumulative); AB carry rerun
  done (28 S4_full, 0 FAILED, 158 s). CD batch: carry done (157 runs, 0 FAILED, 13435 s = 3.7 h); ablate started 18:38.
  Tables wait for the CD batch (est. several more hours: ablate ~3-4 h, then k_nocarry, then v3c).
  Schedule e9f52630 checks every 4 h from 02:00 17/12 and builds/compares tables once "CD batch ended" appears.

## 2026-12-17 ~06:20: all batches done, tables rebuilt and compared
- CD batch ended 02:47 (carry 3.7 h, ablate 4.2 h, k_nocarry 0.4 h, v3c 3.5 h; 157/147/27/447 runs).
- 13 ablation runs (B 3, C 4, D 6; all M_no_holds / M_rawvo, T/S60 mostly) died with numpy LinAlgError
  "Singular matrix". Same runs in the old logs say "N window(s) failed to converge and were restarted from SPP / Doppler":
  old WSL numpy returned NaN on a non-finite normal matrix, Mac numpy 1.26.4/OpenBLAS raises. Env shim, no script change:
  .amp/in/scratch/nanshim/sitecustomize.py (np.linalg.solve -> NaN only for non-finite input), used via
  PY=.amp/in/scratch/py_nanshim.sh for run_main_ablate.sh on those 13 only (failed dirs moved to .amp/in/failed_linalg/).
  All 13 now finish with one restart each (old set: 10 runs with 1-4 restarts; sets overlap, not identical). 350 s.
- Scored (turn_stress.py score plain + K1/K2/K3 on CARRY/c3 and STRESS_V3C), paper_tables.py, paper_tex_tables.py ->
  .amp/in/scratch/tables_rerun/. Cell comparison: .amp/in/artifacts/table_compare.md (compare_tables.py).
  - normal.tex: every cell within 1% except EKF+OpenVO+turn gain B p95 143.5 vs 136.2 (5.4%) and raw OpenVO 4.8%.
  - turn_summary / turn_ablation: Proposed 8.8/23.8, 31.3/196, 90.4/268 vs 8.9/23.5, 32.2/204, 89.5/277 (<4%);
    EKF+SPP, Window-VO within 1%. Ablations within ~5% except "- all holds" 30 s median 87.7 vs 97.6.
  - turn_paired: event n identical (27/33), ratios Proposed vs EKF+SPP 0.50 (10 s) and 0.70 (60 s) same as paper;
    CI ends and p-values shift a little.
  - Larger gaps (>5%) are tails: p95 of EKF+SPP+raw OpenVO / +turn gain (e.g. turn 30 s p95 311 vs 225, straight
    60 s p95 1458 vs 1085), EKF-same-models (straight 60 s median 161 vs 230), Proposed straight 60 s 125 vs 109, and
    the K tables (k_paired EKF-same-models / no-carry ratios and p; k_summary row "+ turn gain"-ish 17.0 vs 20.6).
  - normal_n A row 3240/4019 vs 3227/3967.

## 2026-12-17 ~12:30: comparison fixed, figures redrawn (no fusion rerun)
- compare_tables.py rewritten (multirow labels, a×10^b, meta columns excluded). 517 cells: 281 ≤1 % (54 %), 136 1-5 %,
  100 >5 % (7 last-digit, 10 p-values). Per table and conclusion-relevant cells: .amp/in/artifacts/table_compare.md.
- turn_paired 60 s 0.70 / CI 1.06 = Proposed vs EKF-same-models (drive CI now [0.55, 1.06], 3/4 drives).
- plot_paper.py -> .amp/in/artifacts/figs_rerun/ (+ side/). fig3 picks D #11 instead of C #4; others same events.

## 2026-12-17 ~16:20: SPP leak in fresh() measured (MC2)
- Leak: run_windows.fresh(g) (spp_vo_window.py L868-871) starts epoch g from rx_enu[g] / clk_i[keep[g]], i.e. per-epoch
  SPP from G.solve_spp on ALL epochs (L585-588, L828) before outages are applied (off, L720). vel_init/drift_init are
  already held causally with ~off (L829-833), so only position + clock leak. fresh() is used only on restarts (L1043)
  and for epochs not yet estimated (L1027).
- Patch (separate copy, original untouched): .amp/in/scratch/sppleak/spp_vo_window_noleak.py, diff
  .amp/in/artifacts/spp_leak_patch.diff: inside an outage fresh() takes rx_enu/clk_i of the last epoch before it.
- Runs: union of old-log restart runs (10) and rerun restart runs (13) = 14 (runs.txt). Same data/poses/config/nanshim.
  Output mirror results_test/SPPLEAK_FIX/c3 (symlinks + 14 real dirs), scored with the same PPK reference.
- Result: 54 scored events, 53 identical to the cm; one changes: D S60_g0 M_no_holds straight 60 s #4 444 -> 6458 m.
  All 13 .tex tables byte-identical to the unpatched rerun. Only paper_tables.json straight-60 s "- scale/bias holds"
  moves (median 325 -> 355, ratio 0.24 -> 0.20), which is in no table; text l.390 range "0.15-0.25" still holds.
  Per event: .amp/in/artifacts/sppleak_per_event.md.
