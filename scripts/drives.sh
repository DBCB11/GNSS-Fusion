#!/usr/bin/env bash
# Per-drive inputs shared by run_fusion.sh and run_spp_doppler.sh. Source it after setting DRIVE.
# To add a drive: copy a block, read SYNC pairs (video frame f : iTOW ms) from the video overlay.
case "$DRIVE" in
  03092026)
    UBX="dataGPS/gps1_COM23.ubx"                       # SPP-only receiver of that day
    VIDEO="data/MyData/cam2.mp4"                       # original (not stabilized) video
    FRAMES="ytb"; START_FRAME=0                        # images made by data/process_ytb.py
    SYNC="0:374115400,10000:375115400,20000:376115400,30000:377115400,40500:378165600"
    IMG_MOTION="data/MyData/cam2_stab_motion.npy"
    POSES="results_test/MYVIDEO_FULL/openvo_kitti_nusc_av2_gt_heavy/model_ep-001/00.txt"
    TAG="" ;;
  03092026_g2)
    UBX="dataGPS/gps2_COM24.ubx"                       # the other receiver of 03/09: RAWX 5 Hz + RTK in its NAV-PVT
    VIDEO="data/MyData/cam2.mp4"                       # same video, frames, sync and poses as 03092026
    FRAMES="ytb"; START_FRAME=0
    SYNC="0:374115400,10000:375115400,20000:376115400,30000:377115400,40500:378165600"
    IMG_MOTION="data/MyData/cam2_stab_motion.npy"
    POSES="results_test/MYVIDEO_FULL/openvo_kitti_nusc_av2_gt_heavy/model_ep-001/00.txt"
    RTK_POS="data/MyData/030926/gps2_COM24_navpvt_rtk.pos"   # made by scripts/navpvt_to_pos.py
    TAG="_03092026_g2" ;;
  10092026)
    UBX="data/MyData/10092026/gps2_COM25.ubx"          # gps2 is the SPP-only one on this day
    VIDEO="data/MyData/10092026/cam2.mp4"
    FRAMES="every"; START_FRAME=0                      # every frame of cam2_stab.mp4 (run_new_drive.sh)
    SYNC="0:353997400,9368:354934400,18737:355871600,28106:356808600,37415:357739400"
    IMG_MOTION="data/MyData/10092026/cam2_stab_motion.npy"
    POSES="results_test/MYVIDEO_10092026/openvo_kitti_nusc_av2_gt_heavy/model_ep-001/00.txt"
    TAG="_10092026" ;;
  10092026_g1)
    UBX="data/MyData/10092026/gps1_COM24.ubx"          # the RTK receiver of 10/09: RAWX 5 Hz + RTK in its NAV-PVT
    VIDEO="data/MyData/10092026/cam2.mp4"              # same video, frames, sync and poses as 10092026
    FRAMES="every"; START_FRAME=0
    SYNC="0:353997400,9368:354934400,18737:355871600,28106:356808600,37415:357739400"
    IMG_MOTION="data/MyData/10092026/cam2_stab_motion.npy"
    POSES="results_test/MYVIDEO_10092026/openvo_kitti_nusc_av2_gt_heavy/model_ep-001/00.txt"
    RTK_POS="data/MyData/10092026/gps1_COM24_navpvt_rtk.pos"   # made by scripts/navpvt_to_pos.py
    TAG="_10092026_g1" ;;
  16102026)
    UBX="data/MyData/161026/gps1_COM24.ubx"            # only gps1 logged RXM-RAWX (~0.7 Hz, gaps up to 6 s)
    VIDEO="data/MyData/161026/cam2.mp4"
    FRAMES="every"; START_FRAME=0                      # every frame of cam2_stab.mp4 (run_new_drive.sh)
    # Line fit of frame -> itow_ms from data/MyData/161026/cam2_frames.csv (100.0005 ms/frame), minus 300 ms:
    # yaw rate of OpenVO vs RTK NAV-PVT peaks at a total offset of -0.1 s, and spp_vo_window adds --lag 0.2.
    SYNC="0:438265464,10000:439265469,20000:440265474,29002:441165679"
    # SYNC_MODE=raw: the frame-table line fit alone (no offset aligned with RTK), +0.3 s
    [ "${SYNC_MODE:-}" = raw ] && SYNC="0:438265764,10000:439265769,20000:440265774,29002:441165979"
    IMG_MOTION="data/MyData/161026/cam2_stab_motion.npy"
    POSES="results_test/MYVIDEO_16102026/openvo_kitti_nusc_av2_gt_heavy/model_ep-001/00.txt"
    RTK_POS="data/MyData/161026/gps1_COM24_navpvt_rtk.pos"
    TAG="_16102026" ;;
  23102026)
    UBX="data/MyData/231026/gps1_COM14.ubx"            # RAWX 1 Hz, GPS+GAL+BDS+QZSS+GLO; NAV-PVT = RTK (gps2_COM21 is SPP-only)
    VIDEO="data/MyData/231026/cam1.mp4"                # camera 1 this time
    FRAMES="every"; START_FRAME=0                      # every frame of cam1_stab.mp4 (run_clip.sh, EVERY_FRAME=1)
    # Line fit of frame -> itow_ms + stamp_age_ms from data/MyData/231026/cam1_frames.csv (100.0014 ms/frame;
    # itow alone is quantised to 1 s that day), minus 550 ms: yaw rate of OpenVO vs RTK NAV-PVT peaks at a
    # total offset of -0.35 s, and spp_vo_window adds --lag 0.2.
    SYNC="0:441251231,7500:442001241,15000:442751251,22885:443539762"
    # SYNC_MODE=raw: the frame-table line fit alone (no offset aligned with RTK), +0.55 s
    [ "${SYNC_MODE:-}" = raw ] && SYNC="0:441251781,7500:442001791,15000:442751801,22885:443540312"
    IMG_MOTION="data/MyData/231026/cam1_stab_motion.npy"
    POSES="results_test/MYVIDEO_23102026_CAM1/openvo_kitti_nusc_av2_gt_heavy/model_ep-001/00.txt"
    RTK_POS="data/MyData/231026/gps1_COM14_navpvt_rtk.pos"
    TAG="_23102026" ;;
  *) echo "Unknown DRIVE=$DRIVE (see scripts/drives.sh)"; exit 1 ;;
esac
DRIVE_ARGS=(--video "$VIDEO" --frames "$FRAMES" --start-frame "$START_FRAME" --sync "$SYNC" --img-motion "$IMG_MOTION")
