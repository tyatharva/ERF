# Boundary study: runs, scripts and scores

Behind the paper on lateral boundary conditions (LBCs) of very small domains: which costs more, the LBC scheme or the time between states of the driving data? In the names below and in the log, "wall" means the lateral boundary. The log of every experiment is `Exec/CanonicalTests/ChannelIslands/EXPERIMENTS.md` in https://github.com/tyatharva/ERF; start with "Where things stand".

This folder is kept in two places. `boundary_study/` in that repository holds the scripts, input files, scores and small figures. The working folder `~/ERF-port-runs` also holds what is too large or can be made again: model output, driving data, programs. The scripts use the paths of the working folder, with the model in `~/ERF-port`. `tools/publish.sh` copies the one to the other.

## The ten cases of the paper

| Here | What |
|---|---|
| `c404/final.txt` | **all scores against CONUS404**, with the paired tests; made by `c404/final.py` |
| `t/truth_score.txt`, `t/same10.txt`, `t/tests10.txt` | **all scores with ERF as the source of the driving data and as the reference**; made by `c404/truth.py score <cases>`, `theory/same10.py`, `theory/tests10.py` |
| `t/facts_b.txt`, `t/layers10.txt`, `t/rain10.txt`, `t/squares.txt`, `t/holm.txt`, `t/big_ref.txt` | the numbers in the text of the paper; made by `theory/facts.py` and the scripts of the same names |
| `c404/robust.txt`, `paper/rain_tables.md` | the scores by hour and height; rain (CSI, ETS, FSS at several amounts and distances) |
| `paper/tables.py`, `paper/table6.py`, `figs/paper.py`, `figs/paper_maps.py` | the tables and figures of the paper, from `c404/final.npz`, `c404/truth.npz` and the fields `c404/final.py` leaves in `c404/final/` |
| `run_m_<case>_<wall>_<data>/`, `run_c4_e<1-7>_<wall>_<data>/` | the input file of each run (`inputs`) and the checksum of its program (`binary`) |
| `run_tr_<case>_<wall>_<data>/`, `run_tr_<case>_truth/` | the same for the runs driven by ERF and for the larger ERF run (108 x 108 cells) that drives and scores them |
| `RUNS.md`, `SCRIPTS.md` | every run and every script in one line (made by `tools/index.py`) |

- **Case:** `d` December, `j` January, `g` Gulf; `e1` Oregon winter, `e2` Oregon summer, `e3` west Gulf winter, `e4` west Gulf summer, `e5` Carolina winter, `e6` Carolina summer, `e7` New England summer.
- **Wall:** `davies` the gentle zone (5 cells, 90 s), `strong` the strong zone (10 cells, 7.5 s), `wall` the specified scheme, `slow` the characteristic scheme of the paper (`slow1`, `slow2`: limits of 1 and 2 m/s), `wind` the same without the limit on slow waves, `dfull` full Davies (density relaxed too, no outlet), `davin` relaxation at inflow only.
- **Data:** `h1`, `h2`, `h3`, `h6` a file every 1, 2, 3, 6 h with the weather moved along between files; `f1`, `f3` the same blended in time. `v3` 3-hourly states moved with the mean of the three hourly velocities (`c404/hvel.py`, `c404/thvel.py`; scores `theory/hvel.py`, `theory/thvel.py`).
- **Ending:** `_big` 96 x 96 cells, `_s1` a repeat with a changed start.

## To run a case again

1. Build ERF on the GPU in single precision: `tools/build.sh <tag>`. The scored runs used `erf_MX`, built from commit `d709d0ada` on branch `port-2026-12` (on the main branch the same source is `068527c64`), and for the characteristic scheme `erf_NS`, built from commit `c7742f816` of the main branch, which adds the limit on slow waves (`erf.nscbc_modal_wind_slow`).
2. Fetch CONUS404 for the date: `c404/fetch.sh` (NSF NCAR Research Data Archive, dataset d559000, two connections at a time at most). `c404/cases.py` has the dates and places. The reader is `Exec/CanonicalTests/ChannelIslands/conus404_to_bin.py`.
3. Make the driving files: `c404/build.py` (moved) and `c404/blend.py` (blended).
4. Make the input files, `c404/decks.py`, and run them, `tools/c4.sh`.
5. Score: `c404/final.py`.
6. With ERF as the source and the reference: `c404/truth.py deck`, the larger run, `c404/truth.py files`, the runs (`tools/truth7_runs.sh`), `c404/truth.py score`.

## Older tests

They come before the ten cases and are described in the log. `b3/` known-answer tests, `score/` scores against radar, `theory/` stand-alone calculations, `decks/` input files, `figs/` images. Run names: `48_`, `96_` a real December case by domain size; `b3_`, `b3h_`, `b3m_`, `b3c_` known answer with perfect, hourly blended, hourly moved and coarse data; `landb3_` with land; `s2_`, `s2mv_`, `s2real_`, `ring_` January; `st_` hidden storm; `wm_` wind-aware wall; `RN_` rain physics. In these names `davies_aug` is the 10-cell zone, `fl` the plain wall with outlet, `char`, `modal` and `hybrid` earlier characteristic walls.

`A6_`, `B1_`, `AB_`, `PG_`, `P0_` are early runs with faults since fixed: do not cite them. `run_dg_*` are diagnostic and not scored.
