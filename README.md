# GNSS + OpenVO fusion code (paper rerun, 2026-12)

This package holds the code that fuses raw u-blox L1 pseudorange and Doppler with OpenVO poses, plus the scoring, table and figure scripts and the rerun results. It does not include OpenVO or its models, data (video, UBX, RINEX, poses) or weights.

**The paper's numbers come from the original, unpatched solver `scripts/spp_vo_window.py`.** `patch_sppleak/` is only a measurement of the SPP leak in `fresh()`. It changes no paper table (see `results/sppleak_per_event.md`).

## Layout
- `scripts/`: solver (`spp_vo_window.py`), GNSS (`gps_spp.py` sha c6ccb9…, `ubx_raw.py` 02/11 plus the `lock` column fix), EKF baselines (`ekf_spp.py`, `ekf_vo.py`), events and scoring (`turn_events.py`, `turn_stress.py`, `stress_events.py`, `score_iono.py`, `compare_rtk.py`), tables (`paper_tables.py`, `paper_tex_tables.py`), figures (`plot_paper.py`), PPK (`run_ppk.sh`, `ppk_validate.py`, `navpvt_to_pos.py`), and the per-drive config `drives.sh` with the batch scripts `run_*.sh`.
- `rerun_scripts/`: `batch.sh`, `chain_rest.sh`, `ppk_cd.sh`, `ppk_oldbase.sh` (PPK with the old base PPP coordinates), `compare_tables.py`, `ppk_shift.py`, and `py_nanshim.sh` with `nanshim/sitecustomize.py`. The shim makes `np.linalg.solve` return NaN on non-finite input, as the old WSL numpy did, and changes nothing else.
- `patch_sppleak/`: `spp_vo_window_noleak.py`, `spp_leak_patch.diff`, `run_fix.sh` for the 14 restart runs (`runs.txt`), and the comparison scripts.
- `rtklib/`: `javad_SX_patch.diff` for RTKLIB demo5 v2.5.1 `src/rcv/javad.c` ([SX] decoding, [rx]/[DX] as reference, extended [GE] skipped), and the PPK `.conf` files for C and D with the old base coordinates.
- `events/<drive>/{turns,events}.json`: turns and simulated outages, protocol v3.
- `results/`: `tables_rerun/*.tex` and `paper_tables.json`, `table_compare.md`, `sppleak_per_event.md`, `RERUN_PROGRESS.md`, and `paper_turn_per_drive_from_pdf.tex`, transcribed from the PDF.
- `requirements_gnss_env.txt`: Python 3.9 environment.

## Pipeline order (from UBX and OpenVO poses to tables)
1. Prepare each drive's inputs at the paths in `scripts/drives.sh`: UBX, video, `*_stab_motion.npy`, `*_frames.csv`, and OpenVO `00.txt` under `results_test/MYVIDEO_*/openvo_kitti_nusc_av2_gt_heavy/model_ep-001/`.
2. References:
   - A and B: `navpvt_to_pos.py` builds the NAV-PVT RTK `.pos`.
   - C and D: build RTKLIB with the javad patch, convert the base `.jps` with `convbin -r javad -v 3.05`, then run `run_ppk.sh <ubx> <RINEX dir> <yyyy/mm/dd> <out.pos>` and `ppk_validate.py`.
   - For C and D, the paper used the old base coordinates. Rerun the PPK step with `rerun_scripts/ppk_oldbase.sh`.
3. Turns and events: `turn_events.py --drive D --ubx U --track <any track.csv> --out .../turns.json`, then `turn_stress.py place --drive D --ubx U --turns ... --out results_test/STRESS_V3/<drive>/events.json`. Copies are in `events/`.
4. Batch for each drive set, run by `rerun_scripts/batch.sh <tag> <drives...>`:
   1. `run_carry.sh "3" "S4_full S3_vofix S1_gnss_only"`
   2. `run_main_ablate.sh`
   3. `run_k_nocarry.sh`
   4. `run_stress_v3c.sh`

   Every script skips outputs that already have `track.csv`. Runs that fail with "Singular matrix" on the Mac must be rerun with `PY=rerun_scripts/py_nanshim.sh`.
5. Scoring: `turn_stress.py score --root results_test/CARRY/c3` and `--root results_test/STRESS_V3C`, each plain and with `--variant K1`, `K2` and `K3`.
6. Tables: `paper_tables.py --out <dir>/paper_tables.json`, then `paper_tex_tables.py --json ... --out <dir>`, then `compare_tables.py paper/tables <dir> --md out.md`.
7. Figures: `plot_paper.py --out <dir>`. Fig. 5 (glare) comes from `glare_metric.py`, which is not included because it does not use the fusion.

Run every script from the repository root (OpenVO clone) with `scripts/` in place.

## Hardcoded Mac paths to change
- Python: `.amp/in/envs/gnss/bin/python`, the default `PY` in `run_*.sh` and the rerun scripts. Override it with `PY=...`.
- Bash 5: `/opt/homebrew/bin/bash` in the shebangs of `rerun_scripts/*.sh` and `patch_sppleak/run_fix.sh`. The `run_*.sh` scripts need bash ≥ 4.3 (`declare -A`, `wait -n`).
- Repository root `/Users/huy/Documents/NCS/OpenVO/OpenVO` in `batch.sh`, `chain_rest.sh`, `ppk_cd.sh`, `ppk_oldbase.sh`, `py_nanshim.sh` and `run_fix.sh`.
- Base RINEX: `.amp/in/data_stage/GNSS_T8_T9_RINEX/JNAV2609{03,10}a/` in `ppk_cd.sh` and `ppk_oldbase.sh`. The old WSL path was `/mnt/k/GNSS_T8_T9_RINEX`.
- RTKLIB binaries: `tools/rtklib_v2.5.1/{convbin,rnx2rtkp}` in `run_ppk.sh`.
- Logs and scratch: `.amp/in/logs`, `.amp/in/scratch/...`.
- Data under `data/MyData/...` and `dataGPS/...`, and the OpenVO poses under `results_test/MYVIDEO_*`, are set in `drives.sh`.
- `JOBS=10` (10 cores) in `batch.sh` and `chain_rest.sh`.
