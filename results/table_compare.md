# Rerun vs paper: table and figure comparison

Rerun tables: .amp/in/scratch/tables_rerun/ (paper_tables.py + paper_tex_tables.py on the rerun scores). Paper side: paper/tables/*.tex; turn_per_drive has no .tex in paper/, so its numbers were transcribed from paper/draft_OVO.pdf (.amp/in/scratch/paper_tables_ref/turn_per_drive.tex). Script: .amp/in/scratch/compare_tables.py (continuation rows take the \multirow label plus L; a×10^b is one number; L, n, header and bracketed event counts are not counted).

## Match per table
| Table | Cells compared | ≤1 % | 1–5 % | >5 % | of >5 %: one last-digit step | of >5 %: p-values | L/n/header cells that differ |
|---|---|---|---|---|---|---|---|
| k_paired.tex | 24 | 10 (42 %) | 3 | 11 | 0 | 3 | 0 |
| k_summary.tex | 72 | 43 (60 %) | 15 | 14 | 0 | 0 | 0 |
| normal.tex | 88 | 81 (92 %) | 6 | 1 | 0 | 0 | 0 |
| normal_n.tex | 0 | 0 (0 %) | 0 | 0 | 0 | 0 | 2 |
| straight_summary.tex | 36 | 15 (42 %) | 9 | 12 | 0 | 0 | 0 |
| turn_ablation.tex | 36 | 15 (42 %) | 19 | 2 | 0 | 0 | 0 |
| turn_paired.tex | 135 | 50 (37 %) | 44 | 41 | 7 | 7 | 0 |
| turn_per_drive.tex | 90 | 52 (58 %) | 25 | 13 | 0 | 0 | 0 |
| turn_summary.tex | 36 | 15 (42 %) | 15 | 6 | 0 | 0 | 0 |
| **Total** | 517 | 281 (54 %) | 136 | 100 | 7 | 10 | 2 |

≤5 % overall: 417 of 517 cells (81 %). Of the 100 cells >5 %, 7 are one step in the last printed digit and 10 are Wilcoxon p-values.

Not rebuilt / not compared: Table "Constants of the Estimator" (fixed settings), Table "Drives and References" (only its good-reference epochs are checkable: C 3240 vs 3227, D 4019 vs 3967, via normal_n), Fig. 5 glare (glare_metric.py, video only, not fusion). straight_paired.tex and turn_ablation_paired.tex are rebuilt but the paper has no such table; their numbers appear only in the text (see below).

## Turn_paired 60 s row with ratio 0.70, CI upper 1.06
It is **Proposed / EKF-same-models, L = 60 s** (last continuation row of the EKF-same-models \multirow block). Paper: 0.70, event CI [0.59, 0.86], drive CI [0.53, 0.87], p 1.2e-3, 4/4 drives. Rerun: 0.70, [0.55, 0.86], **[0.55, 1.06]**, p 1.1e-3, **3/4 drives**.

## Cells >5 % that change a sentence in the paper
- EKF-same-models, turns (Sec. V-A, l. 295): "At 60 s the window is better (0.70, drive-bootstrap interval [0.53, 0.87] ... on every drive)" → drive interval now [0.55, 1.06], includes 1; 3 of 4 drives. "Borderline at 30 s (0.84, p = 0.05, 3 of 4 drives)" → 0.85, p = 0.04, 4 of 4.
- Abstract / l. 275: ratio vs EKF + SPP at 60 s 0.29 → 0.31; vs EKF + raw OpenVO 0.59 / 0.55 (30 / 60 s) → 0.56 / 0.57.
- k = 1 (l. 350, Fig. k1 caption): ratio vs Window − VO 0.39 → 0.45 (p 2e-4 unchanged); proposed 7.7 → 7.2 m at turns, 19.7 → 18.4 m straight; carry-over ratio 0.26 (p 1e-4) → 0.27 (p 2.6e-4). Abstract "8 m" still holds.
- Straight (l. 313): 30 s ratio 0.80 → 0.73 (p 0.03), 60 s 0.49 → 0.45 (p 0.56); "EKFs with OpenVO 0.47–0.66 at 10–30 s" → 0.47–0.54; "p95 of 295–406 m at 30 s" → 291–418 m. Straight 60 s medians: EKF-same-models 230 → 161, Proposed 109 → 125 (proposed still lower, gap smaller).
- Ablation (l. 390): "- all holds" 30 s median 98 → 88 m; "- turn gain" 30 s 53 → 56 m. Ratios unchanged at 2 decimals within 0.01.
- Normal (l. 410): "up to 135 m on drive B" → 143.5 m (EKF + OpenVO + turn gain, B p95).
- EKF + SPP/Doppler + OpenVO + turn gain vs Proposed at 10 s: ratio 0.93 → 1.02, 3/4 → 2/4 drives; the text ("difference disappears at 10–30 s") still holds.
- Tails only, not cited in text: p95 of both loosely coupled EKFs + OpenVO (e.g. turn 30 s 225 → 311, straight 60 s 1085 → 1458); per-drive B values of these EKFs (10 s 81.5 → 57.4, 60 s 491 → 420, 464 → 533); Proposed B 60 s 115 → 101.

Headline claims unchanged: turns 32 / 90 m vs 138 / 416 m (now 31.3 / 90.4 vs 137 / 414), below 1 on every drive vs EKF + SPP; normal accuracy unchanged vs EKF; holds matter most in ablation.

## Figures (new: .amp/in/artifacts/figs_rerun/, side by side: figs_rerun/side/)
- fig3_turn_example: **different event**. Median-ratio rule now picks D #11 (ratio 0.262) over C #4 (0.265; its errors 94 / 44 / 25 m ≈ paper 94 / 43 / 24). Caption would change.
- fig6_driveA_event7: same event; EKF+VO 49 → 58 m, proposed 123 → 133 m, same shape.
- fig_k1_example: same event A #2; proposed 11 → 12 m; video time label 02:27.8 vs 02:32 (rewritten plot_paper formatting).
- fig4_paired_scatter: near identical; straight "proposed lower" 67 → 70 % and 77 → 80 %, turns 91 → 91 %, 73 → 74 %.
- fig2_drives: same tracks and turn markers; axis extent of drive C differs slightly.
- Reference dots are lighter in the rewritten plot_paper.py (style of the rewrite, not data).

## Cell detail

### k_paired.tex

| Row | Paper | Rerun | Max rel. diff | Cells >5 % |
|---|---|---|---|---|
| EKF + SPP/Doppler | 0.03, 1.9e-09, 0.03, 5.6e-09, 0.06, 2.6e-08 | 0.03, 1.9e-09, 0.03, 5.6e-09, 0.06, 1.9e-08 | 26.9 % | col 6 (p): 2.6e-08->1.9e-08 |
| Window - VO | 1, 0.33, 1, 0.49, 0.39, 0.00021 | 1, 0.27, 1, 0.34, 0.45, 0.00019 | 30.6 % | col 2: 0.33->0.27; col 4: 0.49->0.34; col 5: 0.39->0.45; col 6 (p): 0.00021->0.00019 |
| EKF-same-models | 0.99, 0.96, 0.99, 0.97, 0.97, 0.64 | 0.98, 0.84, 0.99, 0.92, 0.98, 0.87 | 35.9 % | col 2: 0.96->0.84; col 4: 0.97->0.92; col 6: 0.64->0.87 |
| Proposed - carry-over prior | 1, 0.85, 1, 0.93, 0.26, 9.9e-05 | 1, 0.72, 1, 0.88, 0.27, 0.00026 | 162.6 % | col 2: 0.85->0.72; col 4: 0.93->0.88; col 6 (p): 9.9e-05->0.00026 |

### k_summary.tex

| Row | Paper | Rerun | Max rel. diff | Cells >5 % |
|---|---|---|---|---|
| Turn | EKF + SPP/Doppler | 138, 334, 138, 334, 138, 334 | 137, 333, 137, 333, 137, 333 | 0.7 % |  |
| Turn | EKF + SPP/Doppler + raw OpenVO | 49.1, 225, 49.1, 225, 49.1, 225 | 49.4, 311, 49.4, 311, 49.4, 311 | 38.2 % | col 2: 225->311; col 4: 225->311; col 6: 225->311 |
| Turn | Window - VO | 4.2, 12.6, 5, 17.2, 47.9, 2018 | 4.2, 12.5, 5, 17.1, 47.7, 2016 | 0.8 % |  |
| Turn | EKF-same-models | 4, 11.3, 5.3, 25.1, 7.6, 107 | 4, 11.1, 5.1, 22.8, 7.6, 102 | 9.2 % | col 4: 25.1->22.8 |
| Turn | Proposed - carry-over prior | 4, 13.3, 4.9, 103, 59, 482 | 4, 12.9, 4.9, 104, 57.7, 479 | 3.0 % |  |
| Turn | Proposed | 4, 13.4, 5, 31.8, 7.7, 96 | 4, 13.3, 5, 28.8, 7.2, 93.8 | 9.4 % | col 4: 31.8->28.8; col 5: 7.7->7.2 |
| Straight | EKF + SPP/Doppler | 67.5, 187, 67.5, 187, 67.5, 187 | 67.2, 187, 67.2, 187, 67.2, 187 | 0.4 % |  |
| Straight | EKF + SPP/Doppler + raw OpenVO | 62.1, 406, 62.1, 406, 62.1, 406 | 65, 291, 65, 291, 65, 291 | 28.3 % | col 2: 406->291; col 4: 406->291; col 6: 406->291 |
| Straight | Window - VO | 4.5, 6.1, 5, 46.8, 42.3, 1002 | 4.4, 6, 5, 46.6, 42.3, 996 | 2.2 % |  |
| Straight | EKF-same-models | 4.5, 6, 5.1, 47.8, 18.5, 77.6 | 4.5, 5.8, 5.1, 45.4, 17.9, 70.8 | 8.8 % | col 4: 47.8->45.4; col 6: 77.6->70.8 |
| Straight | Proposed - carry-over prior | 4.5, 16, 6.7, 124, 47.2, 295 | 4.5, 15.9, 8.2, 120, 46.8, 294 | 22.4 % | col 3: 6.7->8.2 |
| Straight | Proposed | 3.8, 6.1, 5.2, 20.6, 19.7, 108 | 3.8, 6, 5.2, 17, 18.4, 107 | 17.5 % | col 4: 20.6->17; col 5: 19.7->18.4 |

### normal.tex

| Row | Paper | Rerun | Max rel. diff | Cells >5 % |
|---|---|---|---|---|
| EKF + SPP/Doppler | 4.51, 25.4, 2.19, 38.8, 3.45, 4.8, 4.61, 5.3 | 4.49, 25.3, 2.18, 38.7, 3.44, 4.8, 4.58, 5.3 | 0.7 % |  |
| EKF + SPP/Doppler + raw OpenVO | 5.99, 26, 13.27, 134.5, 3.44, 8.4, 4.64, 9.6 | 6, 25.8, 13.24, 131.3, 3.41, 8, 4.62, 9.6 | 4.8 % |  |
| EKF + SPP/Doppler + OpenVO + turn gain | 5.89, 26.2, 13.78, 136.2, 3.42, 8.1, 4.62, 9.5 | 5.85, 25.9, 13.12, 143.5, 3.4, 7.7, 4.59, 9.6 | 5.4 % | col 4: 136.2->143.5 |
| Window - VO | 4.41, 23.7, 2.18, 34.8, 3.4, 4.9, 4.62, 5.5 | 4.39, 23.6, 2.17, 34.7, 3.38, 4.9, 4.6, 5.5 | 0.6 % |  |
| EKF-same-models | 4.34, 21.9, 2.2, 20.2, 3.34, 5, 4.62, 5.4 | 4.33, 21.7, 2.18, 20, 3.32, 5, 4.6, 5.4 | 1.0 % |  |
| Proposed | 4.49, 23.5, 2.17, 31.5, 3.39, 4.9, 4.62, 5.5 | 4.49, 23.4, 2.16, 31.3, 3.38, 4.9, 4.6, 5.5 | 0.6 % |  |
| Proposed - turn gain | 4.49, 23.5, 2.16, 31.6, 3.39, 4.9, 4.62, 5.5 | 4.5, 23.3, 2.15, 31.5, 3.38, 4.9, 4.6, 5.5 | 0.9 % |  |
| Proposed - heading hold | 4.65, 24.3, 2.18, 30.7, 3.4, 4.9, 4.62, 5.5 | 4.64, 24.2, 2.16, 30.6, 3.38, 4.9, 4.6, 5.5 | 0.9 % |  |
| Proposed - all holds (scale, bias, heading) | 4.48, 23.8, 2.17, 29.1, 3.39, 4.9, 4.62, 5.5 | 4.48, 23.6, 2.16, 29.1, 3.37, 4.9, 4.6, 5.5 | 0.8 % |  |
| Proposed, raw OpenVO (no corrections) | 4.47, 23.8, 2.17, 29.1, 3.39, 4.9, 4.62, 5.5 | 4.46, 23.7, 2.15, 29, 3.37, 4.9, 4.6, 5.5 | 0.9 % |  |
| Proposed - carry-over prior | 4.51, 23.5, 2.17, 31.9, 3.39, 4.9, 4.62, 5.5 | 4.5, 23.3, 2.16, 31.9, 3.38, 4.9, 4.6, 5.5 | 0.9 % |  |

### normal_n.tex

| Row | Paper | Rerun | Max rel. diff | Cells >5 % |
|---|---|---|---|---|
| [header] A (n = 1870) | 2008, 3227, 3967 | 2008, 3240, 4019 | - | meta col 2: 3227->3240; meta col 3: 3967->4019 |

### straight_summary.tex

| Row | Paper | Rerun | Max rel. diff | Cells >5 % |
|---|---|---|---|---|
| [header] Method (median / p95, m) | 10, 27, 30, 23, 60, 10 | 10, 27, 30, 23, 60, 10 | - |  |
| EKF + SPP/Doppler | 14.5, 33.9, 67.5, 187, 182, 335 | 14.5, 33.8, 67.2, 187, 182, 334 | 0.4 % |  |
| EKF + SPP/Doppler + raw OpenVO | 8.3, 197, 62.1, 406, 291, 1036 | 9, 116, 65, 291, 294, 1013 | 41.1 % | col 1: 8.3->9; col 2: 197->116; col 4: 406->291 |
| EKF + SPP/Doppler + OpenVO + turn gain | 7.8, 177, 53.1, 295, 279, 1085 | 7.2, 199, 52.6, 418, 278, 1458 | 41.7 % | col 1: 7.8->7.2; col 2: 177->199; col 4: 295->418; col 6: 1085->1458 |
| Window - VO | 13.8, 32.8, 67.2, 181, 218, 388 | 13.8, 32.7, 67, 181, 217, 388 | 0.5 % |  |
| EKF-same-models | 5.5, 18.2, 39.9, 144, 230, 555 | 5.6, 17.7, 39.6, 140, 161, 528 | 30.0 % | col 5: 230->161 |
| Proposed | 5.4, 19.4, 32.3, 108, 109, 468 | 5.1, 18.2, 29.6, 105, 125, 447 | 14.7 % | col 1: 5.4->5.1; col 2: 19.4->18.2; col 3: 32.3->29.6; col 5: 109->125 |

### turn_ablation.tex

| Row | Paper | Rerun | Max rel. diff | Cells >5 % |
|---|---|---|---|---|
| [header] Method (median / p95, m) | 10, 27, 30, 30, 60, 33 | 10, 27, 30, 30, 60, 33 | - |  |
| Proposed | 8.9, 23.5, 32.2, 204, 89.5, 277 | 8.8, 23.8, 31.3, 196, 90.4, 268 | 3.9 % |  |
| Proposed - turn gain | 8.8, 32.2, 52.8, 177, 159, 435 | 9.1, 32.4, 56.2, 175, 159, 432 | 6.4 % | col 3: 52.8->56.2 |
| Proposed - heading hold | 9.5, 25.2, 35, 201, 107, 318 | 9.5, 25.4, 33.9, 195, 102, 312 | 4.7 % |  |
| Proposed - all holds (scale, bias, heading) | 19.7, 67.6, 97.6, 206, 270, 472 | 19.7, 67.7, 87.7, 208, 269, 475 | 10.1 % | col 3: 97.6->87.7 |
| Proposed, raw OpenVO (no corrections) | 20, 68.9, 104, 196, 301, 503 | 19.9, 69.5, 99.7, 198, 292, 503 | 4.1 % |  |
| Proposed - carry-over prior | 8.9, 23.5, 31.2, 202, 88.1, 277 | 8.8, 23.7, 30, 195, 88.8, 268 | 3.8 % |  |

### turn_paired.tex

| Row | Paper | Rerun | Max rel. diff | Cells >5 % |
|---|---|---|---|---|
| EKF + SPP/Doppler | 10~s | 27, 0.5, 0.35, 0.76, 0.36, 0.71, 35, 6.3e-05, 4, 4, 0.48 | 27, 0.5, 0.34, 0.76, 0.37, 0.71, 36, 7.3e-05, 4, 4, 0.5 | 15.9 % | col 8 (p): 6.3e-05->7.3e-05 |
| EKF + SPP/Doppler | 30~s | 30, 0.26, 0.15, 0.42, 0.17, 0.35, 13, 1.6e-07, 4, 4, 0.26 | 30, 0.26, 0.15, 0.42, 0.16, 0.36, 13, 1.6e-07, 4, 4, 0.26 | 5.9 % | col 5: 0.17->0.16 |
| EKF + SPP/Doppler | 60~s | 33, 0.29, 0.19, 0.38, 0.18, 0.38, 16, 3.9e-08, 4, 4, 0.31 | 33, 0.31, 0.19, 0.38, 0.18, 0.38, 14, 2.6e-08, 4, 4, 0.31 | 33.3 % | col 2: 0.29->0.31; col 7: 16->14; col 8 (p): 3.9e-08->2.6e-08 |
| EKF + SPP/Doppler + raw OpenVO | 10~s | 27, 0.88, 0.74, 1.26, 0.41, 1.25, 147, 0.32, 3, 4, 0.95 | 27, 0.89, 0.75, 1.26, 0.47, 1.25, 149, 0.35, 3, 4, 0.95 | 14.6 % | col 5: 0.41->0.47; col 8: 0.32->0.35 |
| EKF + SPP/Doppler + raw OpenVO | 30~s | 30, 0.59, 0.5, 0.9, 0.57, 0.79, 114, 0.01, 4, 4, 0.59 | 30, 0.56, 0.46, 0.91, 0.43, 0.79, 107, 0.0087, 4, 4, 0.57 | 24.6 % | col 2: 0.59->0.56; col 3: 0.5->0.46; col 5: 0.57->0.43; col 7: 114->107; col 8: 0.01->0.0087 |
| EKF + SPP/Doppler + raw OpenVO | 60~s | 33, 0.55, 0.37, 0.68, 0.36, 0.69, 37, 1.3e-06, 4, 4, 0.52 | 33, 0.57, 0.38, 0.69, 0.32, 0.68, 34, 8.7e-07, 4, 4, 0.51 | 33.1 % | col 5: 0.36->0.32; col 7: 37->34; col 8 (p): 1.3e-06->8.7e-07 |
| EKF + SPP/Doppler + OpenVO + turn gain | 10~s | 27, 0.93, 0.83, 1.35, 0.44, 1.25, 189, 1, 3, 4, 0.92 | 27, 1.02, 0.82, 1.37, 0.76, 1.26, 178, 0.8, 2, 4, 1 | 72.7 % | col 2: 0.93->1.02; col 5: 0.44->0.76; col 7: 189->178; col 8: 1->0.8; col 9: 3->2; col 11: 0.92->1 |
| EKF + SPP/Doppler + OpenVO + turn gain | 30~s | 30, 0.93, 0.71, 1.07, 0.74, 1.02, 163, 0.16, 3, 4, 0.94 | 30, 0.92, 0.68, 1.08, 0.69, 1, 157, 0.12, 3, 4, 0.93 | 25.0 % | col 5: 0.74->0.69; col 8: 0.16->0.12 |
| EKF + SPP/Doppler + OpenVO + turn gain | 60~s | 33, 0.63, 0.57, 0.86, 0.33, 0.93, 104, 0.0011, 3, 4, 0.59 | 33, 0.64, 0.52, 0.83, 0.43, 0.91, 76, 0.00011, 3, 4, 0.59 | 90.0 % | col 3: 0.57->0.52; col 5: 0.33->0.43; col 7: 104->76; col 8 (p): 0.0011->0.00011 |
| Window - VO | 10~s | 27, 0.5, 0.35, 0.75, 0.35, 0.79, 35, 6.3e-05, 4, 4, 0.44 | 27, 0.5, 0.33, 0.78, 0.37, 0.84, 36, 7.3e-05, 4, 4, 0.46 | 15.9 % | col 3: 0.35->0.33; col 5: 0.35->0.37; col 6: 0.79->0.84; col 8 (p): 6.3e-05->7.3e-05 |
| Window - VO | 30~s | 30, 0.26, 0.19, 0.42, 0.21, 0.37, 16, 3.1e-07, 4, 4, 0.3 | 30, 0.26, 0.19, 0.42, 0.22, 0.37, 16, 3.1e-07, 4, 4, 0.31 | 4.8 % |  |
| Window - VO | 60~s | 33, 0.29, 0.22, 0.43, 0.2, 0.41, 18, 5.9e-08, 4, 4, 0.31 | 33, 0.28, 0.22, 0.41, 0.22, 0.41, 17, 4.8e-08, 4, 4, 0.31 | 18.6 % | col 5: 0.2->0.22; col 7: 18->17; col 8 (p): 5.9e-08->4.8e-08 |
| EKF-same-models | 10~s | 27, 1.02, 0.94, 1.15, 0.94, 1.13, 169, 0.64, 2, 4, 1.03 | 27, 1.01, 0.95, 1.14, 0.94, 1.13, 156, 0.62, 2, 4, 1.01 | 7.7 % | col 7: 169->156 |
| EKF-same-models | 30~s | 30, 0.84, 0.73, 1.01, 0.79, 1, 137, 0.05, 3, 4, 0.83 | 30, 0.85, 0.72, 0.99, 0.78, 0.97, 135, 0.04, 4, 4, 0.84 | 33.3 % | col 8: 0.05->0.04; col 9: 3->4 |
| EKF-same-models | 60~s | 33, 0.7, 0.59, 0.86, 0.53, 0.87, 105, 0.0012, 4, 4, 0.69 | 33, 0.7, 0.55, 0.86, 0.55, 1.06, 104, 0.0011, 3, 4, 0.7 | 25.0 % | col 3: 0.59->0.55; col 6: 0.87->1.06; col 8 (p): 0.0012->0.0011; col 9: 4->3 |

### turn_per_drive.tex

| Row | Paper | Rerun | Max rel. diff | Cells >5 % |
|---|---|---|---|---|
| 10~s | EKF + SPP/Doppler | 27.6, 5, 19.2, 5, 17, 7, 15, 10, 17.4, 22 | 27.6, 5, 19.1, 5, 16.9, 7, 15, 10, 17.3, 22 | 0.6 % |  |
| 10~s | EKF + SPP/Doppler + raw OpenVO | 10.8, 63.3, 5, 6.1, 8 | 10.9, 64.3, 5.2, 6.1, 7.8 | 4.0 % |  |
| 10~s | EKF + SPP/Doppler + OpenVO + turn gain | 9.8, 81.5, 4.1, 6.3, 7.1 | 10.1, 57.4, 3.9, 6.3, 6.9 | 29.6 % | col 2: 81.5->57.4 |
| 10~s | Window - VO | 20.5, 19.2, 28, 15.2, 18.5 | 20.5, 19.2, 27.9, 15.2, 18.5 | 0.4 % |  |
| 10~s | EKF-same-models | 10, 12.5, 6.4, 8.1, 8.2 | 10.2, 9.9, 6.5, 8.1, 8.1 | 20.8 % | col 2: 12.5->9.9 |
| 10~s | Proposed | 12.7, 13, 6.7, 7.6, 8.5 | 12.3, 13.6, 7.5, 7.5, 8.5 | 11.9 % | col 3: 6.7->7.5 |
| 30~s | EKF + SPP/Doppler | 186, 5, 192, 5, 168, 8, 127, 12, 135, 25 | 185, 5, 192, 5, 167, 8, 127, 12, 135, 25 | 0.6 % |  |
| 30~s | EKF + SPP/Doppler + raw OpenVO | 50, 187, 48.1, 40.6, 48.1 | 48.4, 142, 49.4, 40.4, 50.4 | 24.1 % | col 2: 187->142 |
| 30~s | EKF + SPP/Doppler + OpenVO + turn gain | 49.2, 188, 49.5, 40.4, 50 | 51.6, 215, 44.1, 40.5, 49.8 | 14.4 % | col 2: 188->215; col 3: 49.5->44.1 |
| 30~s | Window - VO | 138, 192, 162, 106, 131 | 137, 192, 162, 105, 131 | 0.9 % |  |
| 30~s | EKF-same-models | 31.7, 58.3, 66.5, 48.4, 50.8 | 34, 55.3, 67.1, 48.4, 50.6 | 7.3 % | col 1: 31.7->34; col 2: 58.3->55.3 |
| 30~s | Proposed | 31.7, 46.8, 38.7, 30.3, 32.6 | 30.1, 47.6, 38.4, 30.3, 32.5 | 5.0 % | col 1: 31.7->30.1 |
| 60~s | EKF + SPP/Doppler | 446, 6, 516, 5, 465, 10, 329, 12, 411, 27 | 444, 6, 516, 5, 463, 10, 328, 12, 409, 27 | 0.5 % |  |
| 60~s | EKF + SPP/Doppler + raw OpenVO | 108, 491, 242, 200, 231 | 107, 420, 242, 200, 235 | 14.5 % | col 2: 491->420 |
| 60~s | EKF + SPP/Doppler + OpenVO + turn gain | 92.3, 464, 206, 192, 206 | 90.6, 533, 210, 192, 208 | 14.9 % | col 2: 464->533 |
| 60~s | Window - VO | 400, 517, 453, 306, 379 | 399, 518, 452, 305, 377 | 0.5 % |  |
| 60~s | EKF-same-models | 122, 133, 182, 159, 136 | 124, 117, 184, 158, 136 | 12.0 % | col 2: 133->117 |
| 60~s | Proposed | 106, 115, 61.6, 123, 89.5 | 108, 101, 59.7, 122, 90.4 | 12.2 % | col 2: 115->101 |

### turn_summary.tex

| Row | Paper | Rerun | Max rel. diff | Cells >5 % |
|---|---|---|---|---|
| [header] Method (median / p95, m) | 10, 27, 30, 30, 60, 33 | 10, 27, 30, 30, 60, 33 | - |  |
| EKF + SPP/Doppler | 19.2, 46.6, 138, 334, 416, 856 | 19.1, 46.6, 137, 333, 414, 854 | 0.7 % |  |
| EKF + SPP/Doppler + raw OpenVO | 8.5, 97.1, 49.1, 225, 227, 574 | 8.4, 112, 49.4, 311, 230, 585 | 38.2 % | col 2: 97.1->112; col 4: 225->311 |
| EKF + SPP/Doppler + OpenVO + turn gain | 7.6, 92.5, 49.6, 256, 183, 475 | 7.4, 113, 50.7, 252, 185, 621 | 30.7 % | col 2: 92.5->113; col 6: 475->621 |
| Window - VO | 19.2, 43.4, 132, 322, 379, 899 | 19.2, 43.4, 132, 322, 377, 899 | 0.5 % |  |
| EKF-same-models | 8.3, 22.7, 48.4, 200, 136, 396 | 8.4, 23, 48.4, 186, 136, 371 | 7.0 % | col 4: 200->186; col 6: 396->371 |
| Proposed | 8.9, 23.5, 32.2, 204, 89.5, 277 | 8.8, 23.8, 31.3, 196, 90.4, 268 | 3.9 % |  |
