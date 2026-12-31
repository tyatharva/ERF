# Boundary study: runs, scripts and scores

Behind the paper on lateral boundaries of very small domains: which costs more, the wall scheme or the time between driving files? The log of every experiment is `Exec/CanonicalTests/ChannelIslands/EXPERIMENTS.md` in https://github.com/tyatharva/ERF; start with "Where things stand".

This folder is kept in two places. `boundary_study/` in that repository holds the scripts, input files, scores and small figures. The working folder `~/ERF-port-runs` also holds what is too large or can be made again: model output, driving data, programs. The scripts use the paths of the working folder, with the model in `~/ERF-port`. `tools/publish.sh` copies the one to the other.

## The ten cases of the paper

| Here | What |
|---|---|
| `c404/final.txt` | **all scores of the main test**, with the paired tests; made by `c404/final.py` |
| `c404/robust.txt`, `paper/rain_tables.md` | the scores by hour and height; rain (CSI, ETS, FSS at several amounts and distances) |
| `paper/tables.py`, `figs/paper.py` | the tables and figures of the paper, from `c404/final.npz` and the fields `c404/final.py` leaves in `c404/final/` |
| `run_m_<case>_<wall>_<data>/`, `run_c4_e<1-7>_<wall>_<data>/` | the input file of each run (`inputs`) and the checksum of its program (`binary`) |
| `RUNS.md`, `SCRIPTS.md` | every run and every script in one line (made by `tools/index.py`) |

- **Case:** `d` December, `j` January, `g` Gulf; `e1` Oregon winter, `e2` Oregon summer, `e3` west Gulf winter, `e4` west Gulf summer, `e5` Carolina winter, `e6` Carolina summer, `e7` New England summer.
- **Wall:** `davies` tuned Davies (5 cells, 90 s), `strong` strong zone (10 cells, 7.5 s), `wall` plain wall, `wind` characteristic wall, `dfull` Davies with density and no outlet, `davin` Davies at inflow only.
- **Data:** `h1`, `h2`, `h3`, `h6` a file every 1, 2, 3, 6 h with the weather moved along between files; `f1`, `f3` the same blended in time.
- **Ending:** `_big` 96 x 96 cells, `_s1` a repeat with a changed start.

## To run a case again

1. Build ERF on the GPU in single precision: `tools/build.sh <tag>`. All scored runs used one program, `erf_MX`, built from commit `d709d0ada` on branch `port-2026-12`; on the main branch the same source is `068527c64`.
2. Fetch CONUS404 for the date: `c404/fetch.sh` (NSF NCAR Research Data Archive, dataset d559000, two connections at a time at most). `c404/cases.py` has the dates and places. The reader is `Exec/CanonicalTests/ChannelIslands/conus404_to_bin.py`.
3. Make the driving files: `c404/build.py` (moved) and `c404/blend.py` (blended).
4. Make the input files, `c404/decks.py`, and run them, `tools/c4.sh`.
5. Score: `c404/final.py`.

## Older tests

They come before the ten cases and are described in the log. `b3/` known-answer tests, `score/` scores against radar, `theory/` stand-alone calculations, `decks/` input files, `figs/` images. Run names: `48_`, `96_` a real December case by domain size; `b3_`, `b3h_`, `b3m_`, `b3c_` known answer with perfect, hourly blended, hourly moved and coarse data; `landb3_` with land; `s2_`, `s2mv_`, `s2real_`, `ring_` January; `st_` hidden storm; `wm_` wind-aware wall; `RN_` rain physics. In these names `davies_aug` is the 10-cell zone, `fl` the plain wall with outlet, `char`, `modal` and `hybrid` earlier characteristic walls.

`A6_`, `B1_`, `AB_`, `PG_`, `P0_` are early runs with faults since fixed: do not cite them. `run_dg_*` are diagnostic and not scored.
