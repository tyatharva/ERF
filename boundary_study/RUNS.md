# Runs

Made by `tools/index.py` on 2027-01-01 04:33. "dirty" = built before the commit was made; the program is in `bin/`. Runs of August's own code are in `aug/` and use its own option names.

| Run | Made | Program | Source | Cells, step | Scheme | Driving data | Start file | Reached |
|---|---|---|---|---|---|---|---|---|
| 48_davies_aug | 12-29 23:31 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 10 cells 7.5 s | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 48_davies_tuned | 12-29 23:33 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 48_davies_wrf | 12-29 23:37 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 180 s | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 48_nscbc_aug | 12-29 23:35 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | NSCBC August form | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 48_nscbc_char | 12-29 23:39 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | NSCBC sound-wave | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 48_nscbc_hybrid | 12-29 23:56 | erf_SW | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 48_nscbc_modal | 12-30 00:03 | erf_SW | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20) | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 48_nscbc_paper | 12-30 00:09 | erf_SW | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC ghost cells | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 48_open_outflow | 12-29 23:42 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | NSCBC August form, density of the first cell at inflow (open_outflow) | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 48_wall_only | 12-29 23:29 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 96_davies_aug | 12-30 11:56 | erf_SW | f407b71b3c8e-dirty | 96x96, 3.0 s | Davies, zone 10 cells 7.5 s | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 96_davies_fl | 12-30 10:39 | erf_SW | f407b71b3c8e-dirty | 96x96, 3.0 s | Davies, zone 5 cells 90 s, 9.4 s outlet | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 96_hybrid | 12-30 13:09 | erf_SW | f407b71b3c8e-dirty | 96x96, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 96_nscbc_aug | 12-30 11:17 | erf_SW | f407b71b3c8e-dirty | 96x96, 3.0 s | NSCBC August form | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 96_nscbc_char | 12-30 10:45 | erf_SW | f407b71b3c8e-dirty | 96x96, 3.0 s | NSCBC sound-wave | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 96_wall_fl | 12-30 13:32 | erf_SW | f407b71b3c8e-dirty | 96x96, 3.0 s | plain wall, 9.4 s outlet | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| 96_wm | 12-30 13:54 | erf_WM | 12aadc773b14-dirty | 96x96, 3.0 s | NSCBC wind-aware | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| A6_davies_aug | 12-29 19:18 | erf_A45c | 2e44912e5874-dirty | 96x96, 0.75 s | Davies, zone 10 cells 7.5 s | frames11/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| A6_nscbc_aug | 12-29 19:41 | erf_A45c | 2e44912e5874-dirty | 96x96, 0.75 s | NSCBC August form | frames11/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| A6_nscbc_aug_nomass | 12-29 20:03 | erf_A45c | 2e44912e5874-dirty | 96x96, 0.75 s | NSCBC August form | frames11/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| AB_nscbc_aug_stopped | 12-29 22:12 | erf_HY | 9b4cca2b84f6-dirty | 96x96, 0.75 s | NSCBC August form | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 0.00 h |
| AB_wall_only | 12-29 21:49 | erf_HY | 9b4cca2b84f6-dirty | 96x96, 0.75 s | plain wall | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| B1_davies_wrf | 12-29 20:25 | erf_A45c | 2e44912e5874-dirty | 96x96, 0.75 s | Davies, zone 5 cells 180 s | frames11/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| B1_open_outflow | 12-29 21:14 | erf_GC4 | 3cb865dac548-dirty | 96x96, 0.75 s | NSCBC August form, density of the first cell at inflow (open_outflow) | frames11/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| B1_wall_only | 12-29 20:48 | erf_A45c | 2e44912e5874-dirty | 96x96, 0.75 s | plain wall | frames11/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| run_P0_upstream | | | | | no inputs file | | | |
| PG_wall_only | 12-29 22:18 | erf_HY | 9b4cca2b84f6-dirty | 96x96, 0.75 s | plain wall | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| RN_morr | 12-30 00:58 | erf_SW | f407b71b3c8e-dirty | 96x96, 3.0 s | plain wall | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| RN_seed1 | 12-30 01:12 | erf_SW | f407b71b3c8e-dirty | 96x96, 3.0 s | plain wall | frames_dry/3d | ic_seeds_dry/seed1.bin | 3.17 h |
| RN_smag | 12-30 01:20 | erf_SW | f407b71b3c8e-dirty | 96x96, 3.0 s | plain wall | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| RN_wsm6 | 12-30 01:04 | erf_SW | f407b71b3c8e-dirty | 96x96, 3.0 s | plain wall | frames_dry/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 3.17 h |
| b3_big | 12-29 23:44 | erf_SW | f407b71b3c8e-dirty | 128x128, 3.0 s | Davies, zone 10 cells 7.5 s | frames_b3/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 4.83 h |
| b3_davies_aug | 12-30 00:21 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 10 cells 7.5 s | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3_davies_tuned | 12-30 00:23 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3_davies_wrf | 12-30 00:40 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 180 s | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3_nscbc_aug | 12-30 00:38 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | NSCBC August form | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3_nscbc_char | 12-30 00:42 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | NSCBC sound-wave | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3_nscbc_hybrid | 12-30 00:24 | erf_SW | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3_nscbc_modal | 12-30 00:31 | erf_SW | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20) | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3_nscbc_paper | 12-30 00:45 | erf_SW | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC ghost cells | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3_open_outflow | 12-30 00:53 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | NSCBC August form, density of the first cell at inflow (open_outflow) | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3_wall_only | 12-30 00:19 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3c_davies_aug | 12-30 04:07 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 10 cells 7.5 s | b3/frames_co | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3c_davies_tuned | 12-30 04:20 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s | b3/frames_co | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3c_nscbc_hybrid | 12-30 04:36 | erf_SW | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | b3/frames_co | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3c_wall_only | 12-30 03:53 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall | b3/frames_co | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3h_davies_aug | 12-30 01:18 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 10 cells 7.5 s | b3/frames_hr | frames_hr/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3h_davies_tuned | 12-30 01:29 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s | b3/frames_hr | frames_hr/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3h_davies_tuned_s1 | 12-30 05:14 | - | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s | b3/frames_hr | ic_seeds_b3/seed1.bin | 3.17 h |
| b3h_davies_tuned_s2 | 12-30 05:50 | - | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s | b3/frames_hr | ic_seeds_b3/seed2.bin | 3.17 h |
| b3h_davies_tuned_s3 | 12-30 06:15 | - | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s | b3/frames_hr | ic_seeds_b3/seed3.bin | 3.17 h |
| b3h_nscbc_char | 12-30 02:17 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | NSCBC sound-wave | b3/frames_hr | frames_hr/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3h_nscbc_hybrid | 12-30 02:41 | erf_SW | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | b3/frames_hr | frames_hr/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3h_nscbc_hybrid_s1 | 12-30 05:25 | - | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | b3/frames_hr | ic_seeds_b3/seed1.bin | 3.17 h |
| b3h_nscbc_hybrid_s2 | 12-30 05:58 | - | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | b3/frames_hr | ic_seeds_b3/seed2.bin | 3.17 h |
| b3h_nscbc_hybrid_s3 | 12-30 06:23 | - | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | b3/frames_hr | ic_seeds_b3/seed3.bin | 3.17 h |
| b3h_nscbc_modal | 12-30 03:01 | erf_SW | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20) | b3/frames_hr | frames_hr/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3h_wall_only | 12-30 01:10 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall | b3/frames_hr | frames_hr/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3h_wall_only_s1 | 12-30 05:03 | - | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall | b3/frames_hr | ic_seeds_b3/seed1.bin | 3.17 h |
| b3h_wall_only_s2 | 12-30 05:36 | - | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall | b3/frames_hr | ic_seeds_b3/seed2.bin | 3.17 h |
| b3h_wall_only_s3 | 12-30 06:10 | - | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall | b3/frames_hr | ic_seeds_b3/seed3.bin | 3.17 h |
| b3m_davies_aug | 12-30 02:57 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 10 cells 7.5 s | b3/frames_mv | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3m_davies_tuned | 12-30 02:30 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s | b3/frames_mv | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3m_dfl | 12-30 05:32 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s, 9.4 s outlet | b3/frames_mv | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3m_flather | 12-30 05:16 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall, 9.4 s outlet | b3/frames_mv | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3m_nscbc_hybrid | 12-30 03:45 | erf_SW | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | b3/frames_mv | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| b3m_wall_only | 12-30 02:01 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall | b3/frames_mv | frames/ERF_IC_2020_12_28_01_00.bin | 3.17 h |
| c4_d_comb_h1 | 12-30 15:02 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | NSCBC wind-aware, zone 5 cells 90 s | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 3.00 h |
| run_c4_d_comb_h3 | | | | | no inputs file | | | |
| c4_d_davies_f1 | 12-30 18:42 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/f1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_davies_f3 | 12-30 19:16 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/f3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_davies_h1 | 12-30 14:44 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_davies_h1_big | 12-30 16:11 | erf_CB | d1415e31d319-dirty | 96x96, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_davies_h1_s1 | 12-30 17:03 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h1 | seeds/seed1.bin | 12.02 h |
| c4_d_davies_h2 | 12-30 20:12 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h2 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_davies_h3 | 12-30 15:31 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_davies_h6 | 12-30 21:30 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h6 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_davin_h1 | 12-30 16:28 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_davin_h3 | 12-30 17:09 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_dfull_h1 | 12-30 16:57 | erf_FD | 80b57dc16362-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_dfull_h3 | 12-30 17:34 | erf_FD | 80b57dc16362-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s | 2020_12_28/h3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_wall_f1 | 12-30 18:51 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2020_12_28/f1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_wall_f3 | 12-30 19:23 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2020_12_28/f3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_wall_h1 | 12-30 14:50 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_wall_h2 | 12-30 20:24 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2020_12_28/h2 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_wall_h3 | 12-30 15:37 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2020_12_28/h3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_wall_h6 | 12-30 21:36 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2020_12_28/h6 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_wind_h1 | 12-30 14:56 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_wind_h1_s1 | 12-30 17:21 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2020_12_28/h1 | seeds/seed1.bin | 12.02 h |
| c4_d_wind_h2 | 12-30 20:31 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2020_12_28/h2 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_wind_h3 | 12-30 15:43 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2020_12_28/h3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_d_wind_h6 | 12-30 21:41 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2020_12_28/h6 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| c4_e1_davies_f1 | 12-30 22:44 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2004_01_02/f1 | hours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| c4_e1_davies_h1 | 12-30 22:21 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2004_01_02/h1 | hours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| c4_e1_davies_h3 | 12-30 22:38 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2004_01_02/h3 | hours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| c4_e1_strong_h1 | 12-31 07:23 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.7 s outlet | 2004_01_02/h1 | hours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| c4_e1_strong_h3 | 12-31 09:45 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.7 s outlet | 2004_01_02/h3 | hours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| c4_e1_wall_h1 | 12-30 22:27 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.7 s outlet | 2004_01_02/h1 | hours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| c4_e1_wind_h1 | 12-30 22:32 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2004_01_02/h1 | hours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| c4_e2_davies_f1 | 12-30 23:41 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2015_08_27/f1 | hours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| c4_e2_davies_h1 | 12-30 23:18 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2015_08_27/h1 | hours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| c4_e2_davies_h3 | 12-30 23:35 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2015_08_27/h3 | hours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| c4_e2_strong_h1 | 12-31 07:29 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.7 s outlet | 2015_08_27/h1 | hours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| c4_e2_strong_h3 | 12-31 09:51 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.7 s outlet | 2015_08_27/h3 | hours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| c4_e2_wall_h1 | 12-30 23:24 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.7 s outlet | 2015_08_27/h1 | hours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| c4_e2_wind_h1 | 12-30 23:29 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2015_08_27/h1 | hours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| c4_e3_davies_f1 | 12-30 23:13 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2018_01_24/f1 | hours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| c4_e3_davies_h1 | 12-30 22:50 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2018_01_24/h1 | hours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| c4_e3_davies_h3 | 12-30 23:07 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2018_01_24/h3 | hours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| c4_e3_strong_h1 | 12-31 07:35 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.3 s outlet | 2018_01_24/h1 | hours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| c4_e3_strong_h3 | 12-31 09:57 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.3 s outlet | 2018_01_24/h3 | hours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| c4_e3_wall_h1 | 12-30 22:56 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.3 s outlet | 2018_01_24/h1 | hours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| c4_e3_wind_h1 | 12-30 23:01 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2018_01_24/h1 | hours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| c4_e4_davies_f1 | 12-31 00:09 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2003_07_02/f1 | hours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| c4_e4_davies_h1 | 12-30 23:46 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2003_07_02/h1 | hours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| c4_e4_davies_h3 | 12-31 00:04 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2003_07_02/h3 | hours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| c4_e4_strong_h1 | 12-31 07:41 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.3 s outlet | 2003_07_02/h1 | hours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| c4_e4_strong_h3 | 12-31 10:04 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.3 s outlet | 2003_07_02/h3 | hours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| c4_e4_wall_h1 | 12-30 23:52 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.3 s outlet | 2003_07_02/h1 | hours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| c4_e4_wind_h1 | 12-30 23:58 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2003_07_02/h1 | hours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| c4_e5_davies_f1 | 12-31 00:37 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2015_02_05/f1 | hours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| c4_e5_davies_h1 | 12-31 00:15 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2015_02_05/h1 | hours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| c4_e5_davies_h3 | 12-31 00:32 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2015_02_05/h3 | hours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| c4_e5_strong_h1 | 12-31 07:47 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2015_02_05/h1 | hours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| c4_e5_strong_h3 | 12-31 10:10 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2015_02_05/h3 | hours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| c4_e5_wall_h1 | 12-31 00:21 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2015_02_05/h1 | hours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| c4_e5_wind_h1 | 12-31 00:26 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2015_02_05/h1 | hours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| c4_e6_davies_f1 | 12-31 01:04 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2016_07_20/f1 | hours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| c4_e6_davies_h1 | 12-31 00:43 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| c4_e6_davies_h3 | 12-31 00:56 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2016_07_20/h3 | hours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| c4_e6_strong_h1 | 12-31 07:53 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| c4_e6_strong_h3 | 12-31 10:16 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2016_07_20/h3 | hours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| c4_e6_wall_h1 | 12-31 00:49 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| c4_e6_wind_h1 | 12-31 00:54 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 2.00 h |
| c4_e7_davies_f1 | 12-31 01:42 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2009_08_23/f1 | hours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| c4_e7_davies_h1 | 12-31 01:10 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2009_08_23/h1 | hours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| c4_e7_davies_h3 | 12-31 01:36 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2009_08_23/h3 | hours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| c4_e7_strong_h1 | 12-31 07:59 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.7 s outlet | 2009_08_23/h1 | hours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| c4_e7_strong_h3 | 12-31 10:22 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.7 s outlet | 2009_08_23/h3 | hours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| c4_e7_wall_h1 | 12-31 01:20 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.7 s outlet | 2009_08_23/h1 | hours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| c4_e7_wind_h1 | 12-31 01:30 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2009_08_23/h1 | hours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| run_c4_g_comb_h1 | | | | | no inputs file | | | |
| c4_g_davies_f1 | 12-30 20:18 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/f1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_davies_f3 | 12-30 20:37 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/f3 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_davies_h1 | 12-30 17:40 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_davies_h1_big | 12-30 18:15 | erf_CB | d1415e31d319-dirty | 96x96, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 11.00 h |
| c4_g_davies_h1_big2 | 12-30 19:57 | erf_MX | 0d5ac3555b8c-dirty | 96x96, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_davies_h1_s1 | 12-30 18:30 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h1 | seeds/seed1.bin | 12.02 h |
| c4_g_davies_h2 | 12-30 21:13 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h2 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_davies_h3 | 12-30 19:40 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h3 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_davies_h6 | 12-30 22:04 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h6 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_davin_h1 | 12-30 17:46 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_dfull_h1 | 12-30 18:03 | erf_FD | 80b57dc16362-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_wall_f1 | 12-30 20:55 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.4 s outlet | 2021_07_01/f1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_wall_f1_crashed_CB | 12-30 20:30 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | plain wall, 12.4 s outlet | 2021_07_01/f1 | hours/ERF_IC_2021_07_01_00_00.bin | 3.00 h |
| c4_g_wall_f3 | 12-30 20:49 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | plain wall, 12.4 s outlet | 2021_07_01/f3 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_wall_h1 | 12-30 17:58 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | plain wall, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_wall_h2 | 12-30 21:19 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.4 s outlet | 2021_07_01/h2 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_wall_h3 | 12-30 19:45 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | plain wall, 12.4 s outlet | 2021_07_01/h3 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_wall_h6 | 12-30 22:10 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.4 s outlet | 2021_07_01/h6 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_wind_h1 | 12-30 18:09 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_wind_h1_s1 | 12-30 18:36 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_07_01/h1 | seeds/seed1.bin | 12.02 h |
| c4_g_wind_h2 | 12-30 21:24 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_07_01/h2 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_wind_h3 | 12-30 19:51 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_07_01/h3 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_g_wind_h6 | 12-30 22:15 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_07_01/h6 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| c4_j_comb_h1 | 12-30 15:25 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | NSCBC wind-aware, zone 5 cells 90 s | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| run_c4_j_comb_h3 | | | | | no inputs file | | | |
| c4_j_davies_f1 | 12-30 18:58 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/f1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_davies_f3 | 12-30 19:28 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/f3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_davies_h1 | 12-30 15:04 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_davies_h1_big | 12-30 16:35 | erf_CB | d1415e31d319-dirty | 96x96, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_davies_h2 | 12-30 20:43 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/h2 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_davies_h3 | 12-30 15:49 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/h3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_davies_h6 | 12-30 21:47 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/h6 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_davin_h1 | 12-30 16:52 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_davin_h3 | 12-30 17:28 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/h3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_dfull_h1 | 12-30 17:15 | erf_FD | 80b57dc16362-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_dfull_h3 | 12-30 17:52 | erf_FD | 80b57dc16362-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s | 2021_01_28/h3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_wall_f1 | 12-30 19:10 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2021_01_28/f1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_wall_f3 | 12-30 19:34 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2021_01_28/f3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_wall_h1 | 12-30 15:13 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_wall_h2 | 12-30 21:00 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2021_01_28/h2 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_wall_h3 | 12-30 15:55 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2021_01_28/h3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_wall_h6 | 12-30 21:53 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2021_01_28/h6 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_wind_h1 | 12-30 15:19 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_wind_h2 | 12-30 21:06 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_01_28/h2 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_wind_h3 | 12-30 16:00 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_01_28/h3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| c4_j_wind_h6 | 12-30 21:58 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_01_28/h6 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| dg_e6_loc | 12-31 15:58 | erf_SL | 82a7b80da080-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 1.50 h |
| dg_e6_loc_slow_0.5 | 12-31 15:55 | erf_SL | 82a7b80da080-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 3.24 h |
| dg_e6_modal_12h | 12-31 07:03 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| dg_e6_modal_B | 12-31 01:15 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 2.52 h |
| dg_e6_modal_B_dt3 | 12-31 01:09 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 0.00 h |
| dg_e6_slow_0.5 | 12-31 15:50 | erf_SL | 82a7b80da080-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 3.24 h |
| dg_e6_slow_1 | 12-31 15:52 | erf_SL | 82a7b80da080-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 3.24 h |
| dg_e6_slow_2 | 12-31 15:54 | erf_SL | 82a7b80da080-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 3.24 h |
| dg_e6_wind_A | 12-31 01:02 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 2.83 h |
| dg_e6_wind_A075 | 12-31 01:25 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 2.83 h |
| landb3_big | 12-30 02:03 | erf_LD | a4c1c1026f83-dirty | 192x96, 3.0 s | plain wall | frames_b3/3d | 3d/ERF_IC_2020_12_28_00_00.bin | 4.83 h |
| landb3_control | 12-30 02:31 | erf_LD | a4c1c1026f83-dirty | 192x96, 3.0 s | plain wall | b3/drive_big | b3/start_0100.bin | 3.17 h |
| landb3_davies_aug | 12-30 04:06 | erf_LD | a4c1c1026f83-dirty | 48x48, 3.0 s | Davies, zone 10 cells 7.5 s | b3/frames | b3/start_0100.bin | 3.17 h |
| landb3_davies_tuned | 12-30 02:59 | erf_LD | a4c1c1026f83-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s | b3/frames | b3/start_0100.bin | 3.17 h |
| landb3_davies_tuned_s1 | 12-30 05:13 | erf_LD | a4c1c1026f83-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s | b3/frames | seeds/seed1.bin | 3.17 h |
| landb3_davies_tuned_s2 | 12-30 05:34 | erf_LD | a4c1c1026f83-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s | b3/frames | seeds/seed2.bin | 3.17 h |
| landb3_dfl | 12-30 05:18 | erf_LD | a4c1c1026f83-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s, 9.4 s outlet | b3/frames | b3/start_0100.bin | 3.17 h |
| landb3_fl | 12-30 05:11 | erf_LD | a4c1c1026f83-dirty | 48x48, 3.0 s | plain wall, 9.4 s outlet | b3/frames | b3/start_0100.bin | 3.17 h |
| landb3_nscbc_char | 12-30 04:18 | erf_LD | a4c1c1026f83-dirty | 48x48, 3.0 s | NSCBC sound-wave | b3/frames | b3/start_0100.bin | 3.17 h |
| landb3_nscbc_hybrid | 12-30 04:30 | erf_LD | a4c1c1026f83-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | b3/frames | b3/start_0100.bin | 3.17 h |
| landb3_nscbc_hybrid_s1 | 12-30 05:20 | erf_LD | a4c1c1026f83-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | b3/frames | seeds/seed1.bin | 3.17 h |
| landb3_nscbc_hybrid_s2 | 12-30 05:44 | erf_LD | a4c1c1026f83-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | b3/frames | seeds/seed2.bin | 3.17 h |
| landb3_nscbc_modal | 12-30 04:57 | erf_LD | a4c1c1026f83-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20) | b3/frames | b3/start_0100.bin | 3.17 h |
| landb3_wall_only | 12-30 03:51 | erf_LD | a4c1c1026f83-dirty | 48x48, 3.0 s | plain wall | b3/frames | b3/start_0100.bin | 3.17 h |
| landb3_wm | 12-30 13:52 | erf_WM | 12aadc773b14-dirty | 48x48, 3.0 s | NSCBC wind-aware | b3/frames | b3/start_0100.bin | 3.17 h |
| lm_d_wind_1h | 12-31 15:46 | erf_LM | b65ccaedeb82-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 1.02 h |
| m_d_davies_f1 | 12-31 04:49 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/f1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_davies_f3 | 12-31 05:11 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/f3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_davies_h1 | 12-31 01:47 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_davies_h1_big | 12-31 06:13 | erf_MX | 0d5ac3555b8c-dirty | 96x96, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_davies_h1_s1 | 12-31 05:50 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h1 | seeds/seed1.bin | 12.02 h |
| m_d_davies_h2 | 12-31 04:27 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h2 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_davies_h3 | 12-31 03:13 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_davies_v3 | 01-01 02:32 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/v3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_davin_h1 | 12-31 02:11 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_davin_h3 | 12-31 04:10 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_dfull_h1 | 12-31 02:05 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_dfull_h3 | 12-31 04:04 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s | 2020_12_28/h3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_slow2_h1 | 12-31 20:53 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 2 m/s | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_slow_h1 | 12-31 16:29 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_slow_h2 | 12-31 20:04 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2020_12_28/h2 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_slow_h3 | 12-31 19:44 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2020_12_28/h3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_slow_h6 | 12-31 20:23 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2020_12_28/h6 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_strong_h1 | 12-31 06:45 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_strong_h3 | 12-31 08:04 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2020_12_28/h3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_wall_f1 | 12-31 04:55 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2020_12_28/f1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_wall_f3 | 12-31 05:17 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2020_12_28/f3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_wall_h1 | 12-31 01:54 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_wall_h2 | 12-31 04:32 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2020_12_28/h2 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_wall_h3 | 12-31 03:19 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2020_12_28/h3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_wind_h1 | 12-31 02:00 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_wind_h1_s1 | 12-31 05:55 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2020_12_28/h1 | seeds/seed1.bin | 12.02 h |
| m_d_wind_h2 | 12-31 04:38 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2020_12_28/h2 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_d_wind_h3 | 12-31 03:24 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2020_12_28/h3 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| m_e1_davies_v3 | 01-01 02:43 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2004_01_02/v3 | hours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| m_e1_slow_h1 | 12-31 16:56 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2004_01_02/h1 | hours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| m_e2_davies_v3 | 01-01 02:49 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2015_08_27/v3 | hours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| m_e2_slow_h1 | 12-31 17:02 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2015_08_27/h1 | hours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| m_e3_davies_v3 | 01-01 02:55 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2018_01_24/v3 | hours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| m_e3_slow_h1 | 12-31 17:08 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2018_01_24/h1 | hours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| m_e4_davies_v3 | 01-01 03:00 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2003_07_02/v3 | hours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| m_e4_slow_h1 | 12-31 17:14 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2003_07_02/h1 | hours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| m_e5_davies_v3 | 01-01 03:06 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2015_02_05/v3 | hours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| m_e5_slow_h1 | 12-31 17:20 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2015_02_05/h1 | hours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| m_e6_davies_v3 | 01-01 03:12 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2016_07_20/v3 | hours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| m_e6_loc_h1 | 12-31 15:47 | erf_LM | b65ccaedeb82-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 1.00 h |
| m_e6_slow1_h1 | 12-31 20:41 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 1 m/s | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| m_e6_slow2_h1 | 12-31 20:47 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 2 m/s | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| m_e6_slow_h1 | 12-31 16:13 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| m_e7_davies_v3 | 01-01 03:17 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2009_08_23/v3 | hours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| m_e7_slow_h1 | 12-31 17:25 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2009_08_23/h1 | hours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| m_g_davies_f1 | 12-31 05:33 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/f1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_davies_f3 | 12-31 05:39 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/f3 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_davies_h1 | 12-31 02:45 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_davies_h1_big | 12-30 19:57 | erf_MX | 0d5ac3555b8c-dirty | 96x96, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_davies_h1_s1 | 12-31 06:01 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h1 | seeds/seed1.bin | 12.02 h |
| m_g_davies_h3 | 12-31 03:47 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h3 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_davies_v3 | 01-01 02:38 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/v3 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_davin_h1 | 12-31 03:08 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_dfull_h1 | 12-31 03:02 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_slow2_h1 | 12-31 20:59 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 2 m/s | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_slow_h1 | 12-31 16:50 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_slow_h2 | 12-31 20:17 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2021_07_01/h2 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_slow_h3 | 12-31 19:57 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2021_07_01/h3 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_slow_h6 | 12-31 20:35 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2021_07_01/h6 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_strong_h1 | 12-31 06:57 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_strong_h3 | 12-31 08:16 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.4 s outlet | 2021_07_01/h3 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_wall_f3 | 12-31 05:44 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.4 s outlet | 2021_07_01/f3 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_wall_h1 | 12-31 02:51 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_wall_h3 | 12-31 03:53 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.4 s outlet | 2021_07_01/h3 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_wind_h1 | 12-31 02:56 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_g_wind_h1_s1 | 12-31 06:07 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_07_01/h1 | seeds/seed1.bin | 12.02 h |
| m_g_wind_h3 | 12-31 03:58 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_07_01/h3 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| m_j_davies_f1 | 12-31 05:00 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/f1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_davies_f3 | 12-31 05:22 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/f3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_davies_h1 | 12-31 02:17 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_davies_h1_big | 12-31 06:29 | erf_MX | 0d5ac3555b8c-dirty | 96x96, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_davies_h2 | 12-31 04:43 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/h2 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_davies_h3 | 12-31 03:30 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/h3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_davies_v3 | 01-01 02:26 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/v3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_davin_h1 | 12-31 02:39 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_davin_h3 | 12-31 04:21 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/h3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_dfull_h1 | 12-31 02:34 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_dfull_h3 | 12-31 04:15 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s | 2021_01_28/h3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_slow_h1 | 12-31 16:44 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_slow_h2 | 12-31 20:10 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2021_01_28/h2 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_slow_h3 | 12-31 19:51 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2021_01_28/h3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_slow_h6 | 12-31 20:29 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2021_01_28/h6 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_strong_h1 | 12-31 06:51 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_strong_h3 | 12-31 08:10 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2021_01_28/h3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_wall_f1 | 12-31 05:06 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2021_01_28/f1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_wall_f3 | 12-31 05:28 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2021_01_28/f3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_wall_h1 | 12-31 02:22 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_wall_h3 | 12-31 03:36 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2021_01_28/h3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_wind_h1 | 12-31 02:28 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| m_j_wind_h3 | 12-31 03:41 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_01_28/h3 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| rb_d_davies_h1 | 12-31 15:38 | erf_RB | b65ccaedeb82 | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| ring_flather | 12-30 04:09 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall, 9.4 s outlet | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 11.02 h |
| ring_nomass | 12-30 04:22 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 7.02 h |
| ring_nowall | 12-30 04:43 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 7.02 h |
| rp_d_davies_CB | 12-30 18:57 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 1.01 h |
| rp_d_davies_MX | 12-30 18:57 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 1.01 h |
| rp_g_davies_diag | 12-30 19:04 | erf_MXdiag | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| rp_g_wind_CB | 12-30 18:48 | erf_CB | d1415e31d319-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 2.35 h |
| rp_g_wind_MX | 12-30 18:50 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | NSCBC wind-aware | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 2.35 h |
| rp_smset_1e3 | 12-30 19:16 | erf_MXset | c66901fe1403-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 0.57 h |
| rp_smset_1e4 | 12-30 19:22 | erf_MXset | c66901fe1403-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 0.00 h |
| rp_smset_1e5 | 12-30 19:28 | erf_MXset | c66901fe1403-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 0.00 h |
| s2_big | 12-30 01:31 | erf_SW | f407b71b3c8e-dirty | 128x128, 3.0 s | Davies, zone 10 cells 7.5 s | moved/3d | 3d/ERF_IC_2021_01_28_00_00.bin | 12.08 h |
| s2_davies_aug_48 | 12-30 03:59 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 10 cells 7.5 s | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 11.02 h |
| s2_davies_tuned_32 | 12-30 04:15 | erf_SW | f407b71b3c8e-dirty | 32x32, 3.0 s | Davies, zone 5 cells 90 s | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 6.02 h |
| s2_davies_tuned_48 | 12-30 02:23 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 11.02 h |
| s2_davies_tuned_64 | 12-30 04:26 | erf_SW | f407b71b3c8e-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 6.02 h |
| s2_dfl_48 | 12-30 05:37 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s, 9.4 s outlet | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 11.02 h |
| s2_fl_32 | 12-30 06:12 | erf_SW | f407b71b3c8e-dirty | 32x32, 3.0 s | plain wall, 9.4 s outlet | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 6.02 h |
| s2_flnomass_48 | 12-30 06:17 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall, 9.4 s outlet | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 11.02 h |
| s2_nscbc_char_48 | 12-30 05:05 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | NSCBC sound-wave | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 11.02 h |
| s2_nscbc_hybrid_32 | 12-30 04:47 | erf_SW | f407b71b3c8e-dirty | 32x32, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 6.02 h |
| s2_nscbc_hybrid_48 | 12-30 03:22 | erf_SW | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 11.02 h |
| s2_wall_only_48 | 12-30 02:51 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 11.02 h |
| s2_wm_48 | 12-30 14:01 | erf_WM | 12aadc773b14-dirty | 48x48, 3.0 s | NSCBC wind-aware | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 11.02 h |
| s2_zone_48 | 12-30 14:37 | erf_CB | d1415e31d319-dirty | 48x48, 3.0 s | NSCBC wind-aware, zone 5 cells 90 s | storm2/frames_hr | frames_hr/ERF_IC_2021_01_28_01_00.bin | 11.02 h |
| s2mv_dfl_48 | 12-30 05:52 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s, 9.4 s outlet | storm2/frames_mv | frames_hr/ERF_IC_2021_01_28_01_00.bin | 11.02 h |
| s2mv_fl_48 | 12-30 06:04 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall, 9.4 s outlet | storm2/frames_mv | frames_hr/ERF_IC_2021_01_28_01_00.bin | 11.02 h |
| s2real_davies_aug | 12-30 03:55 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 10 cells 7.5 s | moved/3d | 3d/ERF_IC_2021_01_28_00_00.bin | 7.02 h |
| s2real_davies_tuned | 12-30 02:19 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s | moved/3d | 3d/ERF_IC_2021_01_28_00_00.bin | 7.02 h |
| s2real_nscbc_hybrid | 12-30 03:07 | erf_SW | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | moved/3d | 3d/ERF_IC_2021_01_28_00_00.bin | 7.02 h |
| s2real_wall_only | 12-30 02:47 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall | moved/3d | 3d/ERF_IC_2021_01_28_00_00.bin | 7.02 h |
| st_big_plain | 12-30 10:51 | erf_SW | f407b71b3c8e-dirty | 128x128, 3.0 s | Davies, zone 10 cells 7.5 s | frames_b3/3d | storm/plain.bin | 3.02 h |
| st_big_storm | 12-30 11:30 | erf_SW | f407b71b3c8e-dirty | 128x128, 3.0 s | Davies, zone 10 cells 7.5 s | frames_b3/3d | storm/storm.bin | 3.02 h |
| st_char_storm | 12-30 12:56 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | NSCBC sound-wave | b3/frames | storm/storm.bin | 3.17 h |
| st_davies_aug_storm | 12-30 12:52 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 10 cells 7.5 s | b3/frames | storm/storm.bin | 3.17 h |
| st_davies_tuned_storm | 12-30 12:48 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s | b3/frames | storm/storm.bin | 3.17 h |
| st_hybrid_storm | 12-30 13:00 | erf_SW | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20), zone 3 cells 600 s | b3/frames | storm/storm.bin | 3.17 h |
| st_modal_storm | 12-30 13:38 | erf_SW | f407b71b3c8e-dirty | 48x48, 0.75 s | NSCBC gravity-wave (cut 20) | b3/frames | storm/storm.bin | 3.17 h |
| st_wall_fl_plain | 12-30 12:05 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall, 9.4 s outlet | b3/frames | storm/plain.bin | 3.17 h |
| st_wall_fl_storm | 12-30 12:45 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall, 9.4 s outlet | b3/frames | storm/storm.bin | 3.17 h |
| st_wall_plain | 12-30 12:03 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall | b3/frames | storm/plain.bin | 3.17 h |
| st_wall_storm | 12-30 12:26 | erf_SW | f407b71b3c8e-dirty | 48x48, 3.0 s | plain wall | b3/frames | storm/storm.bin | 3.17 h |
| tr_d_davies_h1 | 12-31 17:31 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/Th1 | Thours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| tr_d_davies_h3 | 12-31 18:38 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/Th3 | Thours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| tr_d_davies_v3 | 01-01 03:29 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/Tv3 | Thours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| tr_d_slow_h1 | 12-31 17:48 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2020_12_28/Th1 | Thours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| tr_d_slow_h3 | 12-31 18:55 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2020_12_28/Th3 | Thours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| tr_d_strong_h1 | 12-31 17:37 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2020_12_28/Th1 | Thours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| tr_d_strong_h3 | 12-31 18:44 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2020_12_28/Th3 | Thours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| tr_d_truth | 12-31 16:03 | erf_MX | 0d5ac3555b8c-dirty | 108x108, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2020_12_28/h1 | hours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| tr_d_wall_h1 | 12-31 17:43 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2020_12_28/Th1 | Thours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| tr_d_wall_h3 | 12-31 18:49 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2020_12_28/Th3 | Thours/ERF_IC_2020_12_28_00_00.bin | 12.02 h |
| tr_e1_davies_h1 | 12-31 21:14 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2004_01_02/Th1 | Thours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| tr_e1_davies_h3 | 12-31 21:37 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2004_01_02/Th3 | Thours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| tr_e1_davies_v3 | 01-01 03:40 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2004_01_02/Tv3 | Thours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| tr_e1_slow_h1 | 12-31 21:31 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2004_01_02/Th1 | Thours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| tr_e1_strong_h1 | 12-31 21:20 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.7 s outlet | 2004_01_02/Th1 | Thours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| tr_e1_strong_h3 | 12-31 21:42 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.7 s outlet | 2004_01_02/Th3 | Thours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| tr_e1_truth | 12-31 21:05 | erf_MX | 0d5ac3555b8c-dirty | 108x108, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2004_01_02/h1 | hours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| tr_e1_wall_h1 | 12-31 21:26 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.7 s outlet | 2004_01_02/Th1 | Thours/ERF_IC_2004_01_02_00_00.bin | 12.02 h |
| tr_e2_davies_h1 | 12-31 21:57 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2015_08_27/Th1 | Thours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| tr_e2_davies_h3 | 12-31 22:19 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2015_08_27/Th3 | Thours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| tr_e2_davies_v3 | 01-01 03:46 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2015_08_27/Tv3 | Thours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| tr_e2_slow_h1 | 12-31 22:14 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2015_08_27/Th1 | Thours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| tr_e2_strong_h1 | 12-31 22:03 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.7 s outlet | 2015_08_27/Th1 | Thours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| tr_e2_strong_h3 | 12-31 22:25 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.7 s outlet | 2015_08_27/Th3 | Thours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| tr_e2_truth | 12-31 21:48 | erf_MX | 0d5ac3555b8c-dirty | 108x108, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2015_08_27/h1 | hours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| tr_e2_wall_h1 | 12-31 22:09 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.7 s outlet | 2015_08_27/Th1 | Thours/ERF_IC_2015_08_27_00_00.bin | 12.02 h |
| tr_e3_davies_h1 | 12-31 22:40 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2018_01_24/Th1 | Thours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| tr_e3_davies_h3 | 12-31 23:02 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2018_01_24/Th3 | Thours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| tr_e3_davies_v3 | 01-01 03:51 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2018_01_24/Tv3 | Thours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| tr_e3_slow_h1 | 12-31 22:56 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2018_01_24/Th1 | Thours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| tr_e3_strong_h1 | 12-31 22:46 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.3 s outlet | 2018_01_24/Th1 | Thours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| tr_e3_strong_h3 | 12-31 23:08 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.3 s outlet | 2018_01_24/Th3 | Thours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| tr_e3_truth | 12-31 22:31 | erf_MX | 0d5ac3555b8c-dirty | 108x108, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2018_01_24/h1 | hours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| tr_e3_wall_h1 | 12-31 22:51 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.3 s outlet | 2018_01_24/Th1 | Thours/ERF_IC_2018_01_24_00_00.bin | 12.02 h |
| tr_e4_davies_f3 | 01-01 02:14 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2003_07_02/Tf3 | Thours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| tr_e4_davies_h1 | 12-31 23:23 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2003_07_02/Th1 | Thours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| tr_e4_davies_h3 | 12-31 23:45 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2003_07_02/Th3 | Thours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| tr_e4_davies_v3 | 01-01 03:57 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2003_07_02/Tv3 | Thours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| tr_e4_slow_h1 | 12-31 23:40 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2003_07_02/Th1 | Thours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| tr_e4_strong_h1 | 12-31 23:29 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.3 s outlet | 2003_07_02/Th1 | Thours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| tr_e4_strong_h3 | 12-31 23:51 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.3 s outlet | 2003_07_02/Th3 | Thours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| tr_e4_truth | 12-31 23:14 | erf_MX | 0d5ac3555b8c-dirty | 108x108, 3.0 s | Davies, zone 5 cells 90 s, 12.3 s outlet | 2003_07_02/h1 | hours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| tr_e4_wall_h1 | 12-31 23:34 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.3 s outlet | 2003_07_02/Th1 | Thours/ERF_IC_2003_07_02_00_00.bin | 12.02 h |
| tr_e5_davies_h1 | 01-01 00:06 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2015_02_05/Th1 | Thours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| tr_e5_davies_h3 | 01-01 00:28 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2015_02_05/Th3 | Thours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| tr_e5_davies_v3 | 01-01 04:03 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2015_02_05/Tv3 | Thours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| tr_e5_slow_h1 | 01-01 00:22 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2015_02_05/Th1 | Thours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| tr_e5_strong_h1 | 01-01 00:12 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2015_02_05/Th1 | Thours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| tr_e5_strong_h3 | 01-01 00:33 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2015_02_05/Th3 | Thours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| tr_e5_truth | 12-31 23:57 | erf_MX | 0d5ac3555b8c-dirty | 108x108, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2015_02_05/h1 | hours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| tr_e5_wall_h1 | 01-01 00:17 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2015_02_05/Th1 | Thours/ERF_IC_2015_02_05_00_00.bin | 12.02 h |
| tr_e6_davies_f3 | 01-01 02:20 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2016_07_20/Tf3 | Thours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| tr_e6_davies_h1 | 01-01 00:48 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2016_07_20/Th1 | Thours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| tr_e6_davies_h3 | 01-01 01:10 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2016_07_20/Th3 | Thours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| tr_e6_davies_v3 | 01-01 04:08 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2016_07_20/Tv3 | Thours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| tr_e6_slow_h1 | 01-01 01:04 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2016_07_20/Th1 | Thours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| tr_e6_strong_h1 | 01-01 00:54 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2016_07_20/Th1 | Thours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| tr_e6_strong_h3 | 01-01 01:15 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2016_07_20/Th3 | Thours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| tr_e6_truth | 01-01 00:39 | erf_MX | 0d5ac3555b8c-dirty | 108x108, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2016_07_20/h1 | hours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| tr_e6_wall_h1 | 01-01 00:59 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2016_07_20/Th1 | Thours/ERF_IC_2016_07_20_00_00.bin | 12.02 h |
| tr_e7_davies_h1 | 01-01 01:30 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2009_08_23/Th1 | Thours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| tr_e7_davies_h3 | 01-01 01:52 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2009_08_23/Th3 | Thours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| tr_e7_davies_v3 | 01-01 04:13 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2009_08_23/Tv3 | Thours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| tr_e7_slow_h1 | 01-01 01:47 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2009_08_23/Th1 | Thours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| tr_e7_strong_h1 | 01-01 01:36 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.7 s outlet | 2009_08_23/Th1 | Thours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| tr_e7_strong_h3 | 01-01 01:58 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.7 s outlet | 2009_08_23/Th3 | Thours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| tr_e7_truth | 01-01 01:21 | erf_MX | 0d5ac3555b8c-dirty | 108x108, 3.0 s | Davies, zone 5 cells 90 s, 12.7 s outlet | 2009_08_23/h1 | hours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| tr_e7_wall_h1 | 01-01 01:42 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.7 s outlet | 2009_08_23/Th1 | Thours/ERF_IC_2009_08_23_00_00.bin | 12.02 h |
| tr_g_davies_f3 | 01-01 02:08 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/Tf3 | Thours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| tr_g_davies_h1 | 12-31 18:16 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/Th1 | Thours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| tr_g_davies_h3 | 12-31 19:22 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/Th3 | Thours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| tr_g_davies_v3 | 01-01 03:35 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/Tv3 | Thours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| tr_g_slow_h1 | 12-31 18:32 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2021_07_01/Th1 | Thours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| tr_g_slow_h3 | 12-31 19:39 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2021_07_01/Th3 | Thours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| tr_g_strong_h1 | 12-31 18:21 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.4 s outlet | 2021_07_01/Th1 | Thours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| tr_g_strong_h3 | 12-31 19:28 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.4 s outlet | 2021_07_01/Th3 | Thours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| tr_g_truth | 12-31 16:35 | erf_MX | 0d5ac3555b8c-dirty | 108x108, 3.0 s | Davies, zone 5 cells 90 s, 12.4 s outlet | 2021_07_01/h1 | hours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| tr_g_wall_h1 | 12-31 18:27 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.4 s outlet | 2021_07_01/Th1 | Thours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| tr_g_wall_h3 | 12-31 19:34 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.4 s outlet | 2021_07_01/Th3 | Thours/ERF_IC_2021_07_01_00_00.bin | 12.02 h |
| tr_j_davies_h1 | 12-31 17:54 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/Th1 | Thours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| tr_j_davies_h3 | 12-31 19:00 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/Th3 | Thours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| tr_j_davies_v3 | 01-01 03:24 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/Tv3 | Thours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| tr_j_slow_h1 | 12-31 18:10 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2021_01_28/Th1 | Thours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| tr_j_slow_h3 | 12-31 19:17 | erf_NS | c7742f816e1a | 64x64, 3.0 s | NSCBC wind-aware, limit 0.5 m/s | 2021_01_28/Th3 | Thours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| tr_j_strong_h1 | 12-31 17:59 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2021_01_28/Th1 | Thours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| tr_j_strong_h3 | 12-31 19:06 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | Davies, zone 10 cells 7.5 s, 12.6 s outlet | 2021_01_28/Th3 | Thours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| tr_j_truth | 12-31 16:19 | erf_MX | 0d5ac3555b8c-dirty | 108x108, 3.0 s | Davies, zone 5 cells 90 s, 12.6 s outlet | 2021_01_28/h1 | hours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| tr_j_wall_h1 | 12-31 18:05 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2021_01_28/Th1 | Thours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| tr_j_wall_h3 | 12-31 19:12 | erf_MX | 0d5ac3555b8c-dirty | 64x64, 3.0 s | plain wall, 12.6 s outlet | 2021_01_28/Th3 | Thours/ERF_IC_2021_01_28_00_00.bin | 12.02 h |
| wm_a_hr | 12-30 13:07 | erf_WM | 12aadc773b14-dirty | 48x48, 3.0 s | NSCBC wind-aware | b3/frames_hr | frames_hr/ERF_IC_2020_12_28_01_00.bin | 3.02 h |
| wm_a_mv | 12-30 12:58 | erf_WM | 12aadc773b14-dirty | 48x48, 3.0 s | NSCBC wind-aware | b3/frames_mv | frames/ERF_IC_2020_12_28_01_00.bin | 3.02 h |
| wm_a_perfect | 12-30 12:50 | erf_WM | 12aadc773b14-dirty | 48x48, 3.0 s | NSCBC wind-aware | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.02 h |
| wm_a_storm | 12-30 12:54 | erf_WM | 12aadc773b14-dirty | 48x48, 3.0 s | NSCBC wind-aware | b3/frames | storm/storm.bin | 3.02 h |
| wm_both_mv | 12-30 14:31 | erf_CB | d1415e31d319-dirty | 48x48, 3.0 s | NSCBC wind-aware, zone 5 cells 90 s | b3/frames_mv | frames/ERF_IC_2020_12_28_01_00.bin | 3.02 h |
| wm_both_perfect | 12-30 14:29 | erf_CB | d1415e31d319-dirty | 48x48, 3.0 s | NSCBC wind-aware, zone 5 cells 90 s | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.02 h |
| wm_davin_mv | 12-30 14:35 | erf_CB | d1415e31d319-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s, 9.4 s outlet | b3/frames_mv | frames/ERF_IC_2020_12_28_01_00.bin | 3.02 h |
| wm_davin_perfect | 12-30 14:33 | erf_CB | d1415e31d319-dirty | 48x48, 3.0 s | Davies, zone 5 cells 90 s, 9.4 s outlet | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.02 h |
| wm_slow_mv | 12-30 14:23 | erf_CB | d1415e31d319-dirty | 48x48, 3.0 s | NSCBC wind-aware | b3/frames_mv | frames/ERF_IC_2020_12_28_01_00.bin | 3.02 h |
| wm_slow_perfect | 12-30 14:21 | erf_CB | d1415e31d319-dirty | 48x48, 3.0 s | NSCBC wind-aware | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.02 h |
| wm_zone_mv | 12-30 14:27 | erf_CB | d1415e31d319-dirty | 48x48, 3.0 s | NSCBC wind-aware, zone 5 cells 90 s | b3/frames_mv | frames/ERF_IC_2020_12_28_01_00.bin | 3.02 h |
| wm_zone_perfect | 12-30 14:25 | erf_CB | d1415e31d319-dirty | 48x48, 3.0 s | NSCBC wind-aware, zone 5 cells 90 s | b3/frames | frames/ERF_IC_2020_12_28_01_00.bin | 3.02 h |
