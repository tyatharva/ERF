# Channel Islands boundary experiments: state and log

## Where things stand (2027-01-01, night)

**Where things are.** Since 2026-12-31 the main branch (`ERF`) holds everything: upstream as of 2026-12-29 (74e0415bb), our 96 commits on it, August's scripts and notes, and the scripts, input files and scores of this study in `boundary_study/` (paths below that start with `~/ERF-port-runs/` are there, except model output, driving data, programs, the draft and the reading notes). Commit numbers in this log are those of branch `port-2026-12`, which stays as it is; on the main branch the same commits have other numbers and the same titles (`d709d0ada` is `068527c64`). August's model source is at `794196b3c`.

**The paper:** newest draft in `~/ERF-port-runs/paper/` (`draft_v7.md`), tables put in by `paper/build.py`, every number of the text printed by `theory/facts.py`, `same10.py`, `tests10.py`, `layers10.py`, `rain10.py`, `holm.py`; `paper/premise.md` (question, design, style), `paper/question.md` (prior work), `paper/finish_line.md` (when to stop).

**Question.** In a domain the weather crosses in a few hours, which costs more: the choice of wall scheme, or the time between driving files? And does a characteristic wall (wind-aware NSCBC) do better than a well-set relaxation zone (tuned Davies)?

**Answer.** The time between files. Over ten cases at sea, 3-hourly instead of hourly data adds .41 m/s to the wind error (33%); from the best to the worst of four walls it is .23 (18%). The strong Davies zone (10 cells, 7.5 s) is lowest in all ten with hourly data and tuned Davies (5 cells, 90 s) second; the plain wall is .12 behind tuned Davies and the wind-aware NSCBC .11.
The strong zone makes less rain, and with 3-hourly data it is level with tuned Davies (.03 ahead, p .22; ahead in seven of ten). Measured with the strong zone the interval costs .48 (41%). NSCBC is level with the plain wall. In one case, with almost no wind through a wall, its run failed; the cause is the undecided direction of slow waves, and with waves slower than .5 m/s counted as coming in (`nscbc_modal_wind_slow`) all ten run and the scores stay the same.
When ERF itself gives the driving data and the reference (all ten cases), the interval costs more than the range of the four walls in every case (.75 against .14 m/s; 2.8 times in squares), at every height, and for temperature and vapor too. The strong zone's lead over tuned Davies is gone there (equivalent within .05 m/s on average), and the plain wall (.08) and NSCBC (.10) stay behind tuned Davies.
A part of the cost of 3-hourly data is the fault of the velocity found for moving the fields (more than 5 m/s off in 13 of 40 gaps, in January in all four). With the mean of the hourly velocities the interval costs .31 (26%) against CONUS404, .09 more than the range and no longer significant (p .08, sections 6 and 7 at the end); with ERF as source and reference it costs .60 and exceeds the range in all ten cases (+.46, p .0003; +.21 after the bound).
Moving the weather between files instead of blending it gains .12 on average, all of it in strong wind. August's lead of NSCBC does not carry over to the port: three quarters of it was a buoyancy fault, the rest is not explained (below).

### The main test: 64 x 64 x 64 at 4 km against CONUS404, 12 h, ten cases

Wind error, m/s, middle 44 x 44 cells, mean of hours 1 to 12. One program for all, `erf_MX` (source d709d0ada), but `erf_NS` (c7742f816, which adds the limit on slow waves) for NSCBC. Scores: `c404/final.txt`, `c404/robust.txt`, `paper/rain_tables.md`; figures: `~/ERF-port-runs/figs/paper_*.png`.

| Case | Davies, tuned | Plain wall, outlet | NSCBC, wind-aware, with the limit | Davies, 3-hourly | Davies, blended |
|---|---|---|---|---|---|
| December | 1.204 | 1.270 | 1.265 | 1.486 | 1.371 |
| January | 1.660 | 1.741 | 1.746 | 2.283 | 1.839 |
| Gulf | .742 | .828 | .785 | .968 | .745 |
| Oregon winter | 1.257 | 1.325 | 1.411 | 1.387 | 1.321 |
| Oregon summer | .821 | .956 | .937 | 1.241 | .921 |
| west Gulf winter | 1.963 | 2.151 | 2.139 | 2.644 | 2.312 |
| west Gulf summer | 1.076 | 1.172 | 1.081 | 1.263 | 1.058 |
| Carolina winter | 1.372 | 1.490 | 1.551 | 1.853 | 1.586 |
| Carolina summer | .729 | .820 | .748 | 1.197 | .687 |
| New England summer | 2.529 | 2.777 | 2.744 | 3.163 | 2.706 |

The strong zone, hourly, in the order of the table: 1.136, 1.537, .688, 1.162, .736, 1.845, 1.017, 1.277, .663, 2.349 (entry of 2026-12-31, 08:25); 3-hourly: 1.436, 2.229, 1.021, 1.345, 1.093, 2.568, 1.332, 1.844, 1.175, 3.175 (entry of 10:35).

Controls, hourly (December, January, Gulf): Davies with density too and no outlet 1.202, 1.662, .747; Davies at inflow only 1.210, 1.658, .772; tuned Davies in a 96 x 96 domain 1.388, 2.024, .826. Data every 2 and 6 h: entry of 2026-12-30, 22:21.

Read it with this in mind: CONUS404 is both the driving data and the answer, so a wall that ties the domain more tightly to it has an advantage, and the larger domain is worse. It says how well a wall carries the data, not how close the forecast is to the weather.

### The walls, and what each is called

| Name | Options (`erf.`) | Step | State |
|---|---|---|---|
| Plain wall | `real_width` 0, `nscbc` false | 3 s | Baseline. Old setting rings and fails after 6 h |
| Plain wall, 9.4 s outlet ("fl", "flather") | the same, `real_bdy_wall_flux_tau` = dx/c = 9.4 | 3 s | Cures that; the plain wall to use |
| Davies, August | 10 cells, 7.5 s | 3 s | Best wind with perfect data (0.32 m/s) and in January at 11 h (0.84), but loses 37% of the rain with hourly blended data |
| Davies, tuned | 5 cells, 90 s ("dfl" with the 9.4 s outlet) | 3 s | Second to the strong zone in wind in all ten cases, with more rain |
| Davies, strong | 10 cells, 7.5 s, with the outlet | 3 s | Lowest wind error in all ten cases with hourly data; less rain; level with tuned Davies with 3-hourly data |
| NSCBC, August form | `nscbc` true; copies the interior at outflow | 3 s | Dropped (needs a moisture zone and a mass controller, which August's had or lacked unseen) |
| NSCBC, sound-wave ("char") | + `nscbc_characteristic_outflow` | 3 s | Behind the others |
| NSCBC, ghost cells ("paper") | + `nscbc_ghost_cell` | 0.75 s | Dropped |
| NSCBC, gravity-wave ("C", "modal"; "hybrid" with 3 cells at 600 s) | + `nscbc_modal` | 0.75 s | Retired 2026-12-30: 4 times the cost, no gain. Code kept: the next one shares its switch |
| NSCBC, wind-aware ("WM") | + `nscbc_modal` and `nscbc_modal_wind` | 3 s | Failed in Carolina summer (weak wind through a wall) |
| NSCBC, wind-aware, with the limit ("slow"; the paper's characteristic scheme) | + `nscbc_modal_wind_slow` 0.5 | 3 s | Runs in all ten cases; level with the plain wall, behind tuned Davies in all ten |

### The earlier tests, 48 and 96 cells

Wind error in m/s against a known answer (lower is better), and correlation with radar (higher is better). Middle of the domain.

| Test | Davies tuned | Plain wall | NSCBC gravity-wave, 3 cells | NSCBC wind-aware |
|---|---|---|---|---|
| December, perfect data, 3 h | 0.38 | 0.47 | 0.45 | 0.53 |
| December, hourly blended, 3 h | 1.58 | 1.64 | 1.63 | 1.69 |
| December, hourly moved, 3 h | 1.13 | 1.08 | 1.08 | 1.14 |
| The same at 1 h | 1.56 | 1.27 | 1.31 | 1.21 |
| Channel Islands, hourly blended, 3 h | 0.54 | 0.62 (outlet) | 0.59 | 0.57 |
| January, hourly blended, 3 h | 1.35 | 1.30 (outlet) | 1.31 | 1.26 |
| The same at 11 h | 0.90 | 1.02 (outlet) | 1.03 | 1.10 |
| Radar, December, 96 cells, 3 h | 0.52 | 0.52 (outlet) | 0.53 | 0.53 |

Repeats differ by 0.01 m/s or less, so the gaps are real for these storms; whether they hold for others is not known.

### Established

1. August's comparison was not fair: a buoyancy fault (type 2), a Davies zone 12 times too stiff, a mass controller on Davies only, a moisture zone left on inside NSCBC.
2. In August's code NSCBC still helps with all of that evened out: +0.04 in correlation with the moisture zone, +0.10 without (one storm).
3. The driving data is the largest error: 1.1 to 1.7 m/s, against 0.1 between the good schemes. Moving the weather between files instead of blending cuts the files' own error at the walls by 39% (December), 7% (January).
4. In August's program too stiff a zone digs a pressure hole at outflow, dp = rho du W / (3 tau). Checked on four runs; it explains the false rain on August Davies' east wall. On the port the same zone digs none (.3 hPa at most). August's zone was about 6 times stronger than the best parabolic zone of Marbaix et al. (2003); the tuned one is a little weaker than it.
5. A storm made inside the domain leaves cleanly past every scheme, plain wall included, in 25 to 45 m/s of wind aloft.
6. The port trails the nested WRF run and HRRR because its rain is its driving data's: CONUS404's own rain scores 0.50 against radar, ours 0.52, and the two agree at 0.90.

7. Relaxing density as well, as WRF does with its column mass, changes nothing (.005 m/s at most in five tests). Only the inflow half of the zone helps the middle of the domain in the two storms; in the Gulf the outflow half adds .03.
8. A small change at the start is swept out of the domain within about 6 h in a storm.
9. The early lead of characteristic walls in McDonald (2003) does not appear in a domain this small: predicted for the Gulf at hours 2 to 5 before its runs, and not seen.
10. Moving the weather between driving files beats blending it in all eight storm pairs (.17 to .45 m/s) and, with hourly data, in all seven cases with a mean wind over 14 m/s (.06 to .35); in the three calm cases it does nothing.
11. The time the weather takes to cross the domain (2.1, 2.4, 15 h) does not decide what sparse data costs (38, 24, 30%).
12. Repeats differ by .003 m/s at most (December, Gulf); the 49 runs made by an older program and repeated with `erf_MX` moved by .0045 at most, on average by .0001.
13. One-step spikes and two crashes in Gulf runs came from MYNN 2.5 in single precision, not from a wall; fixed in d709d0ada.

### Not established

1. Why NSCBC helps in August's code and not on the port. Guess: August's domain drifted from its driving data (4 m/s at the east wall) and gave it something to correct.
2. Why August's NSCBC (0.57 to 0.58) matches this storm's radar better than anything on the port (0.51 to 0.53).
3. Why the wind-aware wall fades. Suspected: it takes a steady pressure departure for a wave (see 2026-12-30, afternoon).
4. Why the plain wall gives about the right amount of rain in the Gulf and in the Oregon winter case (.91 and 1.01) where Davies gives .36 and .54. Over ten cases the two are the closer one in five each.
5. The two ocean known answers used August's Davies on their own outer walls, 120 km from the small domain, and moved driving files. That could favour Davies, and does favour moving. The land one used a plain wall, and Davies led there too.
6. What the wind-aware wall needs: it failed where the wind through a wall was near zero for hours. The direction of its slow waves is the likely cause, but a count of slow waves is no sharp criterion (entry of 2026-12-31, 02:05).

### Said during the work and withdrawn

That the wall matters more, in m/s, where air stays longer (the gap from Davies to the plain wall is .07, .08, .09 in the three hourly cases); NSCBC's August lead was only the buoyancy fault (three quarters of it was); the mass controller made the east-wall hole (it did not); moving makes January's east wall worse (3 hours; not over 12);
the hidden storm bounces off plain walls (a percentage of almost nothing).

### Settings to use, pending a decision

Davies 5 cells at 90 s, or 10 cells at 7.5 s where hourly data are trusted and rain matters less, `real_bdy_wall_flux_tau` = dx/c, driving files moved between the hours, step 3 s, `buoyancy_type` 1, WENO3 for moisture, `real_bdy_hydrometeors` true, `use_pert_pres_gradient` false over sea.

### Known faults, not fixed

The outlet steers toward the files' unbalanced air mass and holds the domain about 0.5 hPa too high. The wind-aware wall with a zone at inflow can fail where two outflow walls meet.

### Proposed, not started

Out of this paper by the finish line: driving with the nested WRF run or HRRR, 1 km over the islands, land, a month of storms, more forms of NSCBC.

Runs, programs and scripts are in `~/ERF-port-runs` (its own local git history for all but output, data and programs): see its `README.md`, `RUNS.md`, `SCRIPTS.md`, and `theory/NOTES.md` for the theory and the literature.

## About this log

Sections 1 to 5: what was tried in August and left behind. Section 6 on: runs on the port, in the order made; an early entry may be corrected by a later one.

Written 2026-12-29, when the Channel Islands work moved from the `ERF` branch
(forked from upstream at `bbd516fa`, 2026-06-09) to `port-2026-12` (upstream
`74e0415bb`, 2026-12-29). This lists what was tried and left behind, what was
measured, and how far each result can be trusted.

The code for every entry is on the `ERF` branch. "Item N" is the numbered entry in
that branch's `Exec/CanonicalTests/ChannelIslands/UPSTREAM_ISSUES.md`, which has the
full method and data.

## Read this before citing a number

Several defects affected all runs made before they were fixed:

| Defect | Item | Effect on earlier runs |
|---|---|---|
| CONUS404 winds not rotated to the run projection | 58, 62 | vectors off by 8.5–22° |
| Surface never ingested; uniform 271 K sea everywhere | 60 | almost no surface moisture flux |
| Wind initialised at rest | 64 | the first 12–16 h of each run is the domain filling |
| Surface-layer `*_star` sign flip, no surface TKE source, TKE floor | 69, 70 | surface cooling, dead boundary layer |
| Frame index ignored `start_datetime` | 83 | some windows ran on the wrong hours |
| Rain loaded into cloud ice (all Morrison runs) | 87 | initial and boundary rain in the wrong species |
| "MYNN-EDMF" had no mass flux: its EDMF routines were compiled out, and upstream describes the driver as a copy of MYNN 2.5 | – | every "MYNNEDMF" run is effectively MYNN 2.5 |

The **evidence** labels below mean:

- **Structural**: rests on algebra or an operator-level measurement, so the defects
  above do not undermine it.
- **Relative**: compares runs that shared the same defects. The direction is probably
  right; the magnitudes are not citable.
- **Retest**: do not cite without repeating it on the port.

## 1. Lateral boundary formulations

The problem: a Davies relaxation band produces spurious vertical motion. Its ramp
`F` adds a term `grad(F).(A-B)` to the momentum divergence that has no physical
counterpart. Peak position scales with band width and peak amplitude with 1/width
(49.9 / 36.1 / 21.6% of cells above 1 m/s at widths 10 / 15 / 20) (item 18).

| Experiment | Setting | Result | Item | Evidence |
|---|---|---|---|---|
| Relax density with the momentum | `hindcast_mass_consistent_bdy` | near-wall w rms 0.71 → 4.33 m/s, growing with height | 18 | Relative |
| Relax density in the band only | `hindcast_relax_rho` | interior bias 17.1x against 4.05x for Davies | 18 | Relative |
| Cancel the ramp term with a momentum increment | `hindcast_ramp_div_correction` | the residual is as large as the artifact; tapering it leaves the peak, sending it out through the wall raises the interior background from 11% to 32–56% | 18 | Structural |
| Helmholtz projection of the relaxation forcing | not built | 86–94% of the forcing is a pure gradient, so projecting it out removes the forcing itself | 18 | Structural |
| Relax tangential wind only | `realbdy_tangential_only` | inflow-wall rain about 20x Davies; land bias 66x | 18 | Relative; agrees with the projection result |
| Apply relaxation once per step, outside the slow RHS | `realbdy_relax_split` | no change: peak 49.85% → 50.17% | 18 | Relative |
| Zero w in the specified zone | `hindcast_bdy_w_zero` | no effect | commit "Step 1: MPAS-A w=0" | Relative |
| Blend band density toward the driver, with or without rescaling momentum | `hindcast_blend_band_density`, `hindcast_blend_momentum` | cuts calm-day mass growth, but injects density in the band; rescaling the momentum changes nothing | 12, 14 | Relative |
| Smooth the band corners | `F = xi^2 + eta^2 - xi^2 eta^2` | same failure at the same corner, 18.001 h against 18.002 h | 27d | Relative |
| Sweep the band width | `real_width` 1–7 | the artifact is monotone in width; placement is a step, then flat | 36b, 36e | Relative |
| Spectral nudging | not built | Davies' placement advantage reverses above 200 km, so the premise fails | 36c | Retest |
| Mesinger/Eta scheme | not built | primary sources unavailable; over-specified at outflow for this moisture set | handoff §4 | Scoping only |

**NSCBC variants.** NSCBC itself is ported, with the regime latch. The form the final
August runs used (`nscbc_outflow = 0`) is the default. Two of the variants below are kept
as options, because the attribution runs need them: the Riemann outflow
(`erf.nscbc_characteristic_outflow`) and its weight (`erf.nscbc_sigma`). The other two are
not ported.

| Experiment | Setting | Result | Item | Evidence |
|---|---|---|---|---|
| Tune the incoming-wave weight | `nscbc_sigma` | on ERA5, 0.1 and 0.3 crash and no value reaches Davies' placement; on the ocean case 0, 0.25 and 2.0 give the same correlation (+0.464 to +0.465) | 34, 53, 86 | Relative |
| Keep a 3-cell band behind the NSCBC wall | `nscbc_keep_ramp` | recovers Davies' placement and 76% of its wall artifact | 36 | Relative |
| Outflow without the regime latch | removed during the campaign | dies at 4.7 h when a face reverses; the latch fixes survival | 19d, 33 | Relative |
| Riemann outflow | `nscbc_outflow = 1` | outflow-wall excess 6.35x against 1.85x for extrapolation; interior 2.63x wet against 0.19x dry | 33 | Relative |

**The Davies/NSCBC ranking changed during the campaign.** Items 33–36 found Davies
better at placement. Item 68, a 72 h pair run after the surface and rotation fixes,
found the opposite: over all land, r = 0.048 for Davies and 0.532 for NSCBC, and about
equal once the boundary bands are excluded (0.541 and 0.572). The final ocean pair,
which has every fix above except EDMF, gives +0.380 and +0.527 over hours 0–3. Cite
the later results, and only after repeating them on the port.

**The August pair did not share a mass controller.** Davies ran with one
(`hindcast_global_mass_tau = 60`). NSCBC ran without, because on that path the setting was
read from `nscbc_mass_tau`, which the deck did not set. So +0.380 against +0.527 compares
more than the boundary scheme. On the port one setting, `erf.real_bdy_mass_tau`, serves
every scheme.

## 2. Initial state and vertical motion

| Experiment | Setting | Result | Item | Evidence |
|---|---|---|---|---|
| Diagnose initial w from continuity | `hindcast_ic_diagnose_w` | gentler start (dt 0.038 → 0.204 s), but the wind profile is unchanged to about three figures; the dynamics regenerate w within 300 s | 76c | Relative |
| Moist hydrostatic base state | `hindcast_moist_base_state` | 26 m wind ratio 3.12 → 3.10; the imbalance is removed acoustically in seconds | 81 | Relative |
| More vertical levels, 48 → 96 | grid | 5% better at 26 m; median w 39% worse | 77 | Relative |
| Numerical diffusion | `num_diff_coeff = 0.2` | slightly worse at 26 m (3.55 → 3.77) | 77 | Relative |
| 48 h spin-up lead | deck | near/far wall ratio 4.49 → 4.53, so the wall excess is not spin-up | 65 | Relative |

`buoyancy_type = 2` helped (26 m ratio 3.12 → 1.76, target 1.24) but nobody
established why. It is a deck setting, so nothing needs porting. Upstream has since
changed the CustomBinary base state, so test it again.

## 3. Physics

| Experiment | Setting | Result | Item | Evidence |
|---|---|---|---|---|
| Remove all turbulence closures | `pbl_type`, `les_type` = None | wind error unchanged | 75 | Relative; never covered real EDMF |
| MYNN 2.5 in place of "MYNN-EDMF" | `pbl_type` | no useful change | 52, 54 | Retest: both were effectively MYNN 2.5 |
| WSM6 in place of Morrison | `moisture_model` | on land, doubles the domain maximum (17.5 → 34.7 in); on the ocean, correlation +0.482 against +0.527 | 49, last commit | Retest: item 87 affected both |
| Horizontal Smagorinsky | `les_type = Smagorinsky2D` | unstable above a viscosity threshold about 600x below the usual Cs = 0.25 | 45, 48 | Retest: upstream rewrote the diffusion |
| Vertical-velocity damping | `w_damping_cfl` | 21 million damping events, little effect; `w_damping_const` alone does nothing | 54 | Relative |
| Moist advection scheme | WENOZ5, Upwind_3rd, Upwind_5th, Blended | correlation +0.458 to +0.465; WENOZ5 crashed on number concentrations in the ERA5 case | 24, 86 | Relative |
| MM5 land model | `soil_theta`, `diag_interval` | exports one flux where the surface layer needs four, so it never couples | runbook | Structural; upstream has removed MM5 |
| Bulk surface flux and drag | `hindcast_bulk_surface_flux`, `hindcast_surface_drag_mom` | counted the surface flux twice on top of the surface layer | 71, last commit | Structural; upstream has removed this code |

## 4. Nesting (3 km parent, 1 km nest)

The fork connected ERF's unused nest relaxation code and tried five interface
configurations (`cf_relax_rho`, `cf_nudge_factor`, `cf_blend_alpha`, `cf_set_width`).

- With a 10-cell relaxation zone, one run of a convective case completed 3,500 steps cleanly.
- Repeats of that exact configuration died at 151, 181 and 211 steps, so the clean run
  was luck.
- A strong winter jet killed every configuration, between about 330 and 1,140 steps.

Conclusion: not usable in single precision on a GPU at the time (item 17). A
double-precision control was never run, so precision and algorithm are not separated.
**Retest** if nesting matters again: upstream has since rewritten much of its
coarse/fine coupling.

## 5. Anelastic solver

The fork fixed two problems of its own: false GMRES convergence and scalars advected
with the wrong vertical flux (items 6d–6g). Upstream has since reworked both areas, so
the fixes and their diagnostics (`poisson_consistency_test`, `debug_cell`) are not
ported. The false-convergence report was closed as completed upstream; that has **not**
been checked here. The active configuration is compressible.

## 6. Runs on the port

**Plain upstream, ocean case, did not complete** (2026-12-29, `74e0415bb`, single
precision). It aborted at step 8674, 1 h 48 min into 3 h 10 min, on a low temperature in
the top layer at the west wall, two cells from the southwest corner. There is no score.

Upstream's lateral forcing for these files is a momentum sponge (here 30 km wide,
strength 0.3) behind zero-gradient outflow walls; no density, temperature or moisture is
imposed. By 1 h the mean density of the top layer was 13% low along the west wall and 16%
high along the south wall, both inflow walls at that height, while the centre of the
domain and the total mass (-0.16%) had barely changed. The missing thermodynamic boundary
data is the likely cause. It was not isolated, and other sponge settings were not tried.

**Mass controller.** Upstream puts each starting column in hydrostatic balance, which
leaves the model 0.41% heavier than the frames. A controller aimed at the frames' own mass
sat at its 2 m/s limit from the first step and emptied the top of the walls within 139 s
(lowest pressure at 18.7 km 34% low under Davies, 53% under NSCBC). It now counts the excess
from the first step, and stays below 0.4 m/s in every scheme over the same 139 s.

**Two defects in the August NSCBC, corrected here.** The port's first two NSCBC runs and the
August ones have both.

1. *Density.* The time integrator fills the density first, by itself, and then the other
   variables. NSCBC acted only on the second fill: it multiplied rho theta and the moisture at
   inflow by its density correction, and left the density alone. Incoming theta was off by
   0.47 K rms (95% within 0.93 K, largest 2.95 K) over the first 4 s of the ocean case, when
   the model still matches the driving data; 0.02 K once corrected. Later in a run it was not
   measured.
2. *Interior.* ERF's fill specifies the ghost cells and leaves the first cell inside to the
   model. The August code took that first cell for a specified one: its outflow copied the
   second cell, and its inflow density used the first cell's theta where it meant the boundary
   data's.

**NSCBC in ghost cells** (`erf.nscbc_ghost_cell`), adapted from Motheau, Almgren and Bell (2017,
doi:10.2514/1.J055885). Not the published method: it acts on the departure from the driving data,
extends the ghost cells linearly with a bound, and does not solve the coupled corners. The
header of `ERF_GhostCellNSCBC.cpp` lists every difference. Scored in the known-answer test below: wind error 14%, against 4% for Davies.

**First 3 h scores on the port** (h0-h3 against MRMS, one run each; outer 10 cells excluded from
the first four columns). Noise not measured, so no ranking is claimed.

| Scheme | Bias | Corr. | Corr. d02 | FSS 10 mm | Rain (mm) 0-1 / 2-4 / 5-9 cells from wall |
|---|---|---|---|---|---|
| Davies, August settings | 0.80 | +0.534 | +0.493 | 20.2 | 0.51 / 0.60 / 0.74 |
| Davies, WRF time scale | 0.91 | +0.480 | +0.444 | 11.2 | 0.91 / 0.92 / 1.03 |
| Wall only, no relaxation | 0.96 | +0.475 | +0.445 | 12.2 | 1.57 / 1.46 / 1.44 |
| Wall only, open outflow | 0.92 | +0.450 | +0.444 | 16.0 | 1.21 / 1.44 / 1.49 |
| NSCBC, August form (both defects) | 0.97 | +0.473 | +0.449 | 14.9 | 1.28 / 1.68 / 1.57 |
| MRMS | | | | | 1.92 / 2.14 / 2.44 |

Both wall-only forms match NSCBC here, so the rain NSCBC recovers near the walls comes with removing the
relaxation zone, not with the characteristic part.

**The driving files hold moist density; ERF takes it as dry** (found 2026-12-29). `conus404_to_bin.py`
writes P / (Rd T (1 + 0.608 qv)). Read as moist, the files' own layers balance to 5.7 Pa rms between
58 m and 3 km; read as dry, to 46 Pa. Every port run above, and the A1 baseline, therefore starts with
pressure too high: by 8.0 hPa at 92 m, 5.8 at 3 km and 3.0 at 9 km. In the frames the misreading is
worth +0.8 K and -3.6 points of relative humidity at 58 m. It is common to all schemes, so it does not
favour one, but the scores above carry it. The August runs used the same files; the error was not
measured in them. Corrected in the files (dry = moist x (1 + 0.608 qv) / (1 + qv Rv/Rd)), not in ERF. A smaller error of
opposite sign hid part of it: at 0 m the files repeat the source's lowest level, 25 m up, so the density
there was 0.3% low and the columns, which the model builds upward from it, started 3 hPa low. Also
corrected in the files. With both, the start is within 0.4 hPa of the source from 92 m to 9 km.

**Condensate at inflow** (`erf.real_bdy_hydrometeors`). Cloud, rain, cloud ice, snow and graupel in the
ghost cells come from the driving files; without it every scheme feeds in air with none. Off, nothing
changes. On, over 20 steps the first cell gains 0.98-1.02 of the rain, snow and graupel the advection
scheme should bring at the west wall, and 0.99 (west) and 0.94 (south) of the total water; part of the
cloud evaporates on entry. On in every run from the rain-physics runs and the known-answer tests on; its own effect on the scores was not separated.

**The large-scale pressure gradient was missing** (found 2026-12-29). `erf.use_pert_pres_gradient`
defaults to true: the lateral pressure force is the gradient of p - p0. ERF means p0 to depend on
height alone. `init_from_custom_binary` balances a base state in each column from that column's own
theta and qv, so at the start p - p0 holds only the weight of the condensate, and the real gradient
goes with p0. Over the first 64 s of the ocean case the mean force the model did not apply matched
the one its own pressure asks for at every height from 1.5 to 18 km (at 8 km: 18.3 against
18.0 m/s per hour northward, 10.6 against 11.1 eastward). With `erf.use_pert_pres_gradient = false`
the unexplained mean is at most 1.3 m/s per hour at any height checked. Scores above this entry, on
the port, were all made without the force.

After 1 h, wall only, rms departure from the driving data 10 or more cells from the walls, without and
with the force: wind 2.2 and 1.1 m/s at 1.5 km, 4.6 and 1.3 at 8 km, 7.7 and 1.7 at 14 km; theta 0.53
and 0.25, 1.2 and 0.4, 6.5 and 1.3 K. Without it the first cell of the west wall sank at a wall-mean
6 m/s at 12 km and that of the south wall rose at 5.6; with it, 0.3 and 0.1.

The August code has it too, by reading: it sets the base state equal to the start state and always
takes the gradient of p - p0. It was not measured there. The August comparison of Davies and NSCBC was
therefore between two ways of supplying a missing force through the walls.

The switch is enough over a flat sea. Over terrain the full pressure carries a large truncation error
on sloping levels; a land run needs a base state that depends on height alone.

With the force, wall only, 96 cells, 3 h: theta error at 14 km 7.1 to 1.7 K and wind 9.6 to 3.4 m/s, but
rain against MRMS did not improve: correlation +0.564 to +0.530, bias 1.17 to 1.21. One run each, noise not measured.

**Gravity-wave NSCBC** (`erf.nscbc_modal`). The normal wind at the wall comes from the vertical modes of the
departure from the driving data: modes faster than `erf.nscbc_modal_cut` leave at their own speed, the
rest follow the wind. The header of `ERF_ModalNSCBC.cpp` has the formula and its limits (dry modes of the
starting column, levels taken as flat, no restarts). It may be combined with a relaxation zone. Its wave
speeds (288, 85, 41, 31, 22 m/s) match an independent calculation, and after 439 s the wall wind in the
output follows the formula worked out separately (correlation 0.93-0.95, slope 0.83-1.07). Scored in the known-answer tests below.

**Observed rain cannot rank schemes on 48 x 48 cells.** Over the middle 28 x 28 cells WRF d02 correlates
+0.36 with MRMS and HRRR +0.10. The comparison there rests on a known-answer test.

**What the WRF reference is.** The d02 file is one day of the UCSB and Lawrence Livermore downscaling run
(Jones, Lucas, Bagley and Thompson 2025, doi:10.1016/j.dib.2025.111562), matched on version, grid, time step
and physics in the file's header. It runs WSM6, MYNN 2.5, the Eta surface layer, Noah-MP, RRTMG and 2-D
Smagorinsky mixing at 1.5 km. Ours runs Morrison, MYNN 2.5, RRTMGP and no horizontal mixing at 3 km.

**Where our rain differs from it** (wall only, full pressure gradient, 76 x 76 cells, 0-3 h): rain 4.39 mm
against 3.95 (MRMS 3.6); column cloud water 0.15 kg/m2 against 0.06, ice and snow 1.09 against 0.55, both at 3 h; area
above 10 mm 8% against 5% (MRMS 1%). Strong updraughts at 3 km are as common (above 1 m/s: 2.4% and 2.2% of the area).

**Hydrometeors without numbers** (found 2026-12-29). The driving files hold the mass of rain, snow, graupel
and ice, not their number. Morrison then takes the largest mean size it allows (2.8 mm for rain), at the
start and in whatever `erf.real_bdy_hydrometeors` brings in. `erf.custom_binary.hydrometeor_numbers` (on by
default) derives the numbers from the mass. 48 cells, first 30 min, without and with it: rain fallen 0.079
and 0.050 mm, 0.64 and 0.43 mm within 5 cells of the west wall; at 30 min, column rain 0.024 and 0.042
kg/m2, cloud water 0.036 and 0.019. No run above this entry had it.

**Moisture advection that makes water.** The decks set `Blended_5th6th`, which goes negative at cloud edges;
the model sets negatives to zero. 48 cells, first 30 min: 0.028 mm made, two thirds of it snow and nine tenths
in the second half. With WENO3, ERF's default, 0.00013 mm. Rain in those 30 min was about the same (0.072 and
0.079 mm). WENOZ5 gives a NaN in the first steps. Decks use WENO3 from here on.

**A sweep for faults (2026-12-29).** Four read-only audits: driving data, start and walls, physics,
numerics and scoring. Every score above this entry carries the first two.

1. *Winds turned the wrong way.* `conus404_to_bin.py` takes our grid's convergence with the wrong sign: the
   winds in the files are 1.6 to 5.0 degrees anticlockwise of true, with the speed right. Tested here two
   ways. Net inflow through the walls of the 96-cell box at 0, 1, 2, 3 h: -1.9, +3.9, +10.3, +14.3 hPa/h as
   filed; -2.1, -0.6, +0.3, -0.7 turned. Against the UCSB WRF run at 8.4 km, 0 h: 3.9 degrees and 3.7 m/s rms as
   filed, 0.6 and 1.8 turned. The rotation was added on 2026-07-31, so frames made after that carry it. A
   boundary that lets air out freely relieves a false inflow; whether that made NSCBC look better in August is
   untested. Corrected in `move_frames.py`, not in the converter.
2. *`erf.buoyancy_type = 2`* leaves -g p'/p0 out of the buoyancy. The base state is the starting state, so p'
   grows with the weather: at 3 h, 0.08 m/s2 out of balance at 9 km. It was kept from August, where type 1
   counted vapor twice; the port's type 1 does not. Decks use 1.
3. *Unequal between schemes.* NSCBC let air in with a turbulent kinetic energy of 0.01 m2/s2 where the others copy
   the first cell; characteristic outflow took the speed of sound dry inside and moist outside (wall wind up to
   1.7 m/s weak); Davies relaxed vapor plus cloud toward the files' vapor alone (`erf.bdy_moist_nudge_type`, now 0).
4. *WSM6* turned temperature to theta at the pressure after heating, which keeps cv/cp of the latent heating.
   A fault in ERF; Morrison, WDM6 and SAM are right.
5. *Smaller.* Cloud-ice numbers 1000 times too high in `hydrometeor_numbers`; levels below ground, and land skin
   temperature, spread over the coast in the driving files.

Checked and right: the radar, WRF and HRRR references sit on our cells (rebuilt from latitude and longitude, best
shift zero); hours; map factors; Coriolis; sun angle; Morrison against its Fortran; the mass controller's sign.
Left as they are: rho interpolated linearly in height (0.15% of mass); MYNN 2.5 takes cloudy air for clear.

**Time step.** 48 cells, wall only, 1 h, inner 28 x 28 cells below 12 km, rms difference from dt = 0.75 s: the same
run again 0.002 m/s and 0.001 K; dt = 1.5 s 0.030 and 0.008; dt = 3 s 0.039 and 0.010, rain 0.002 mm of 0.115. The
departure from the driving data is 1.34 m/s and 0.28 K in each. Runs from here on use 3 s, with
`erf.bdy_nudge_factor`, which counts in steps, scaled to keep each relaxation time. Buoyancy type 2 differs by
0.37 m/s and 0.16 K after that hour.

**Why NSCBC led in August.** The two August runs differ in `erf.nscbc_lateral` alone (their `job_info`). Mean
rain in 3 h within 2 cells of a wall: Davies 15.3 mm, NSCBC 1.5, radar 1.9. With the August settings on the port and
the same files, Davies gives 0.5 mm there, and the order turns over: correlation +0.534 against +0.473. Both August
runs lose their vertical balance in the first hour: surface pressure falls 21 hPa (Davies) and 25 (NSCBC) with
the column's mass within 0.1% and 1.3% of the start, leaving the pressure 37 and 18 hPa short of the air's weight. The port,
which balances each column at the start, stays within 4. Reading: Davies held the driving data against an interior that did
not fit them and air converged and rained at the walls; NSCBC let the misfit out. The cause:
`erf_enforce_hse` builds the base state from the files' density and 1013.25 hPa at the ground, and takes its theta from
the two; the state keeps the files' theta (`hindcast_ic_frame_theta`). Base theta is then 0.6 K too low at the ground, 2 K at
1.5 km, 5 K at 5 km, 25 K at 14 km, and p0 13 to 20 hPa above p. Buoyancy type 2 leaves p' out, which is right only
near the base state. At the start it pushes the columns up with 42 hPa too much; after 1 h p - p0 and this
buoyancy balance to 0.3 hPa in both runs, with the pressure as far short as found. Type 1 would be right about any base state;
the rerun with it is below. The turned winds and the missing
pressure gradient are not the reason: the port's repeat had both, and so is not the mass controller (+0.482 without).

**Known-answer test.** Truth: 128 x 128 cells, 4 h 50 min; each scheme on 48 x 48 of its cells from 01:00, driven by its
output every 5 min. All faults above removed. The truth's own outer walls: Davies, 10 cells, 7.5 s, moved files (also in the January truth; the Channel Islands truth has plain walls). Middle 28 x 28 cells, 3 h, wind and theta error in % of the
truth's change since the start, and correlation of the 3 h rain. One run each, noise not measured.

| Scheme | Wind | Theta | Rain |
|---|---|---|---|
| Davies, 10 cells, 7.5 s | 3 | 4 | +0.991 |
| Davies, 5 cells, 90 s | 4 | 5 | +0.987 |
| Davies, 5 cells, 180 s | 4 | 5 | +0.986 |
| NSCBC by modes, 3 cells at 600 s | 4 | 6 | +0.977 |
| Wall only | 5 | 6 | +0.983 |
| NSCBC by modes | 5 | 7 | +0.976 |
| NSCBC, characteristic outflow | 6 | 7 | +0.971 |
| NSCBC, ghost cells | 14 | 14 | +0.944 |
| Open outflow | 23 | 20 | +0.867 |
| NSCBC, August form | 24 | 23 | +0.869 |

Nearest the wall too: in the outer 5 cells the wind error at 3 h is 0.10 to 0.30 m/s with Davies, 0.45 to 0.52 with the
modes and 3 cells, 0.51 to 0.59 with the wall alone. The 10-cell Davies has 7 to 10% too little rain there, the 5-cell
forms 2 to 5%. The August form is not run further.

**Rain physics.** 96 cells, wall only, dt 3 s, 0 to 3 h, 5776 interior cells, radar mean 3.63 mm. "Before" lacks
the hydrometeor numbers, WENO3 for moisture and the smaller fixes above, and ran at 0.75 s.

| Run | Bias | Correlation | Area above 10 mm |
|---|---|---|---|
| Before | 1.21 | +0.530 | 8.2% |
| Morrison, all fixes | 0.91 | +0.519 | 0.7% |
| The same, theta changed by 0.01 K | 0.91 | +0.519 | 0.7% |
| WSM6 | 1.01 | +0.488 | 2.6% |
| Morrison, Smagorinsky mixing in the horizontal | 0.90 | +0.521 | 0.6% |
| WRF d02 | 1.09 | +0.596 | 4.6% |
| Radar | | | 0.8% |

The fixes bring the amount of heavy rain to the radar's and halve the excess cloud water. Neither the microphysics nor the mixing
moves the rain's place by more than 0.03 in correlation, so the error left in place is not theirs. One pair gives the noise, below 0.001 here.

**Known-answer test with hourly data.** As above, but the driving files are made from the truth's output once an hour and filled to
every 5 min in between. "Blended" is linear in time at each point; "moved" shifts the whole pattern with one velocity
between the hours (`move_frames.py`). Middle 28 x 28 cells, 3 h, one run each.

| Scheme | Wind, blended | Rain, blended | Wind, moved | Rain, moved |
|---|---|---|---|---|
| Wall only | 1.64 m/s | +0.783 | 1.08 m/s | +0.898 |
| Davies, 5 cells, 90 s | 1.58 | +0.806 | 1.13 | +0.871 |
| Davies, 10 cells, 7.5 s | 1.68 | +0.764 | 1.20 | +0.477 |
| NSCBC by modes, 3 cells at 600 s | 1.63 | +0.799 | 1.08 | +0.893 |
| NSCBC by modes | 1.65 | +0.779 | | |
| NSCBC, characteristic outflow | 1.70 | +0.778 | | |

How the hours are filled matters far more than the scheme: moving takes a third off the wind error of every scheme, while the
schemes lie within 0.12 m/s of each other either way. The 10-cell Davies also loses 37% of the rain with blended data.

**Second storm, against radar.** 2021-01-28, 48 cells, chosen from radar alone as the wettest 6 h over the box. CONUS404 driving
data, moved to every 5 min. Middle 28 x 28 cells, 01 to 07 UTC, radar mean 2.76 mm. One run each.

| Scheme | Rain ratio | Correlation | Wind against the driving data, 6 h |
|---|---|---|---|
| Davies, 5 cells, 90 s | 4.61 | +0.755 | 2.51 m/s |
| Wall only | 4.55 | +0.741 | 3.06 |
| NSCBC by modes, 3 cells at 600 s | 4.79 | +0.740 | 2.63 |
| Davies, 10 cells, 7.5 s | 4.86 | +0.735 | 1.90 |

The excess is in the driving data: its rain water over the box is 0.24, 0.30, 0.34, 0.30 mm at 3, 4, 5, 6 h, and the model's 0.23,
0.31, 0.35, 0.30. The radar may also read low this far offshore. No scheme can be ranked on the rain amount here.

**Hourly data as coarse as a global model's.** The hourly files, blended, also averaged over 33 km; the start file stays sharp.
December, 3 h, middle 28 x 28, one run each. Wind error in % of the change / rain ratio / rain correlation: wall only 17 / 0.95 / +0.678; Davies
90 s 17 / 0.83 / +0.764; Davies 7.5 s 16 / 0.56 / +0.720; NSCBC by modes with 3 cells 17 / 0.95 / +0.681.

**Known-answer test over the Channel Islands.** Truth: Domain A (192 x 96) for 4 h 50; its rain in the first 3 h against radar: ratio 0.94,
correlation +0.780 (WRF d02: 1.25, +0.817). Small box: 48 x 48 of its cells with islands and coast, hourly blended data. Control: the whole domain
started from the same converted file, so its error is that of the conversion. No rain fell in the small box, so none is scored. 3 h, middle
28 x 28, one run each.

| Scheme | Wind | Theta | qv |
|---|---|---|---|
| Control | 0.15 m/s | 2% | 2% |
| Davies, 5 cells, 90 s | 0.54 | 8 | 17 |
| Davies, 10 cells, 7.5 s | 0.54 | 9 | 26 |
| NSCBC by modes, 3 cells at 600 s | 0.59 | 10 | 24 |
| Wall only | 0.64 | 9 | 21 |
| NSCBC, characteristic outflow | 1.00 | 18 | 36 |

**Eleven hours.** Second storm, known-answer test on the ocean, hourly blended data, 48 cells, middle 28 x 28, one run each.

| Scheme | Wind, 6 h | Wind, 11 h | Rain, 11 h |
|---|---|---|---|
| Davies, 10 cells, 7.5 s | 1.93 m/s | 0.84 m/s | +0.891 |
| Davies, 5 cells, 90 s | 1.68 | 0.90 | +0.899 |
| NSCBC by modes, 3 cells at 600 s | 1.84 | 1.03 | +0.872 |
| Wall only, wall flux tau 9.4 s | 1.86 | 1.02 | +0.854 |
| NSCBC, characteristic outflow | 1.92 | 1.14 | +0.848 |
| Wall only | 2.19 | 27.96 | +0.838 |

The wall alone fails after 6 h: the external wave is trapped between the walls and grows, 80 hPa across the box at 10 h.
The mass controller (`real_bdy_mass_tau` 60 s, outflow faces only) feeds it: without the controller it is absent at 7 h. The cure
is `real_bdy_wall_flux_tau` = dx/c = 9.4 s in place of 3600: the wall wind then takes c times the relative excess of column
mass, the radiation condition of Flather for that wave. The table's other schemes ran with 3600 s: zones damp the wave and the characteristic outflow lets it out.
Over 3 h in December (moved data) 9.4 s changes nothing: wind 1.09 against 1.08 m/s, rain +0.897 against +0.898.

**Box size.** The same, Davies 5 cells 90 s, middle 16 x 16 cells, wind error at 3 and 6 h: 32 cells 0.67 and 2.15 m/s; 48 cells
0.56 and 1.63; 64 cells 0.53 and 1.81. Rain correlation at 6 h: +0.657, +0.814, +0.805. NSCBC by modes with 3 cells, 32 cells: 0.74, 2.23, +0.694.

**The wall that lets the external wave out, on the other tests.** `real_bdy_wall_flux_tau` = 9.4 s, alone and with Davies 5 cells 90 s. Wind error in m/s
and rain correlation, middle 28 x 28 (32 cells: middle 16 x 16), one run each.

| Test | Wall, 9.4 s | Davies and 9.4 s | Davies, 3600 s |
|---|---|---|---|
| December, moved, 3 h | 1.09, +0.897 | 1.13, +0.877 | 1.13, +0.871 |
| Channel Islands, 3 h, wind only | 0.62 | 0.53 | 0.54 |
| January, blended, 11 h | 1.02, +0.854 | 0.90, +0.898 | 0.90, +0.899 |
| January, moved, 11 h | 0.67, +0.975 | 0.61, +0.985 | |
| January, blended, 32 cells, 6 h | 2.19, +0.679 | | 2.15, +0.657 |

Without the mass controller the wall with 9.4 s does as well (1.01, +0.854 at 11 h): that controller is not needed. With a zone, 9.4 s changes
little. NSCBC by modes without a zone gives 0.64 m/s over the Channel Islands.

Repeats over the Channel Islands, two each with theta changed at random by 0.006 K: Davies 0.54, 0.54; NSCBC by modes with 3 cells 0.59, 0.59.

**Caution on "moved".** The truths were themselves driven at their outer walls by files moved between the hours, which favours it.
The check without that: an hourly CONUS404 file left out and made from the hours before and after (2 h gap), rms error at the four walls of the
48-cell box below 10 km, moved against blended, mean of u, v, theta and qv: December, 8 hours, -39%; January, 12 hours, -7%, every wall better (west -4,
east -13, south -12, north -5). The first three January hours alone gave an east wall 24 to 90% worse; that did not hold over the 12.
So the gain depends on the storm, and the January known-answer test (wind 0.90 to 0.61 m/s) overstates it. Weighting moved and blended place by place by
how well the two files agree after moving gives -39% and -6%: no gain (`theory/trust_b.py`).

**Repeats with hourly data.** December, blended, 3 h, three each with theta changed at random at the start: wall only 1.64 m/s and +0.783 each time,
Davies 90 s 1.58 and +0.806 to +0.807, NSCBC by modes with 3 cells 1.63 and +0.799 to +0.800. Chaos adds nothing at this length;
the uncertainty is in the choice of storm and hours, of which there are two storms.

**August's pair with the buoyancy put right.** August's own program and settings, `erf.buoyancy_type` = 1 in place of 2, nothing
else. 96 cells, 0 to 3 h, against radar, cells 10 or more from a wall.

| Run | Correlation | Bias | Rain 0-1 / 2-4 / 5-9 cells from a wall | Pressure short of the weight |
|---|---|---|---|---|
| August Davies, type 2 | +0.380 | 1.35 | 15.3 / 15.5 / 6.5 mm | 35 hPa |
| August NSCBC, type 2 | +0.527 | 1.24 | 1.5 / 1.6 / 1.8 | |
| August Davies, type 1 | +0.539 | 0.80 | 12.1 / 1.0 / 0.9 | 0.3 |
| August NSCBC, type 1 | +0.579 | 1.04 | 1.3 / 1.6 / 1.7 | 0.2 |
| WRF d02 | +0.596 | 1.09 | 1.6 / 1.7 / 1.9 | |
| Radar | | | 1.9 / 2.1 / 2.4 | |

The false upward push made about three quarters of NSCBC's lead (0.147 to 0.040). NSCBC still leads with it gone, most clearly in amount.
Drawing 36 km blocks of the map again at random gives the lead a 90% range of -0.04 to +0.11 with type 1 (+0.07 to +0.21 with
type 2), so the rest may be chance. The same settings on the port give Davies the lead, 0.062, range 0.03 to 0.17. The order with radar thus
depends on the code, and this storm alone does not settle it.
What Davies lacks is rain 2 to 19 cells from the walls (10 to 19: 1.8 mm, NSCBC 2.9, radar 2.8), next to its 10-cell zone. In the middle 36 cells
Davies is ahead (+0.456 against +0.395). NSCBC let out 1.8% of the air in the first hour (surface pressure 1018 to 994 hPa) and took most of it
back by 3 h; Davies kept its mass. Davies' outermost 2 cells still rain 12 mm, up to 713, in the southeast corner and along the east wall:
another cause: see "The rain at the east wall" below; the port does not do it.
Both runs ended with an abort in a step of zero length at 11392 s, after the hours scored; their output is finite.

**What NSCBC did better in August, taken apart.** The August pair with type 1, and the port with every fix; 96 cells, 0 to 3 h, mm.

| Run | South quarter | East wall, lower half | Northeast streak | Inside 10+ cells: rain / water brought in |
|---|---|---|---|---|
| August Davies, type 1 | 0.45 | 29.0 | 6.3 | 2.89 / 4.93 |
| August NSCBC, type 1 | 1.75 | 0.0 | 9.7 | 3.77 / 4.75 |
| Port, Davies 5 cells 90 s | 2.12 | 0.0 | 5.0 | 3.23 / 5.67 |
| Port, wall only | 2.42 | 0.0 | 4.8 | 3.31 / 5.88 |
| WRF d02 | 1.97 | 0.0 | 7.5 | |
| Radar | 2.68 | 0.0 | 6.1 | |

The two August runs were not under the same controls: `erf.hindcast_global_mass_tau` = 60 acts on Davies only, NSCBC reads `erf.nscbc_mass_tau`, which was
not set. Its box lost 16 hPa in the first hour and cooled 1.8 K at 0.5 to 5 km (Davies 0.6). It rained more on slightly less water
brought in, by giving up 0.8 mm more of its vapour. Cooling by the pressure alone accounts for about 0.2 mm by a static estimate; the
rest is open. The run with that controller on, and the runs without zone or NSCBC, are below.
August's NSCBC with type 1 matches radar better (+0.579) than the port with every fix (Davies +0.520, wall only +0.519; range of the gap +0.01 to +0.21).
Not explained yet.

**The rain at the east wall in August's Davies, type 1.** It falls in one column of cells, the outermost (113 mm; 1.4 in the next). That column loses air: at 1 h it
holds 4.4% less than five cells in, its pressure is 50 hPa lower, and air sinks through it at 6 to 8 m/s and leaves at the bottom. The boundary
data hold its theta and qv, so the lower pressure means air 3 to 4 K colder at the same vapour: saturated (99%, 77% on the port). It rains, the
boundary data put the vapour back, and it rains again, 31 to 46 mm an hour. NSCBC's column there is within 0.6 hPa, the port's Davies with the same settings within 2.2. The mass
controller is not the cause: without it the hole is 48 hPa. It is the stiffness of the zone. The air inside blows out 4 m/s faster than the files say there, with Davies
and NSCBC alike; the zone pulls it back with weight (distance into the zone / width)^2 every 7.5 s, and the same air must still get out, so the pressure falls
toward the wall until its push balances the pull. Pull and push agree cell by cell: the time that fits is 10.6, 13.6, 18.1, 25.2 and 37.5 s in cells 2 to 6 from the wall, the
zone's own 10.4, 13.3, 17.8, 24.8 and 37.0. Summed over a zone of width W: dp = rho du W / (3 tau), 58 hPa for 10 cells at 7.5 s, 2.4 for 5 cells at 90 s and
the same 4 m/s, none without a zone. With the column-mean wind excess of each run, predicted and measured at 1 h: August Davies 61 and 54 hPa; the port
with the same zone 6 and 1; the port with 5 cells at 90 s 0.3 and 0.2. The port has less to push out (0.4 m/s), and its zone also holds the density, which refills
the column; the rule is then an upper bound. Why August's box blows 4 m/s faster than its files is not shown; the pressure force missing there is the likely reason.

**August's NSCBC was not NSCBC alone.** By reading of the August code: `nscbc_lateral` switches off the 10-cell zone for wind and theta
(`ERF_TI_slow_rhs_pre.H`), but the zone for moisture (`moist_set_rhs`) runs whenever `use_real_bcs` is on. The August NSCBC therefore held
qv to the driving data over 10 cells at 7.5 s, with free wind and theta inside, and no mass controller. The port's "NSCBC, August form" has
no zone at all, so it did not repeat that scheme. The 2 x 2 of 2026-12-30, midday, separates the wall from the moisture zone.

**August's NSCBC with the leak plugged.** `erf.nscbc_mass_tau` = 60, as Davies had, type 1, nothing else changed. Pressure at 0.5 to 5 km now falls 1.4 hPa
in the first hour (16 without). Rain 10+ cells in: 3.01 mm against 3.77 without the controller and 2.89 for Davies; bias 0.83 (1.04, 0.80); south quarter
0.93 mm (1.75, 0.45; radar 2.68). Correlation +0.57 (+0.58, +0.54). So most of NSCBC's extra rain came from the air it lost, more than
the static estimate above gave, and not from its wall. The small lead in correlation stays.

**Rain scores from here on** (`~/ERF-port-runs/score/precip.py`): critical success index, equitable threat score and frequency bias at 1, 2.5, 5, 7.5 and 10 mm;
fractions skill score at those thresholds in squares of 3 to 75 km, and with each field cut at its own quantile. Scored 10+ cells from the walls and over all
cells: leaving the outer cells out hides what a scheme does there. 0 to 3 h, December, 96 cells, against radar, 10+ cells in:

| Run | CSI 1 / 5 / 10 mm | ETS 1 / 5 / 10 mm | Area ratio 5 / 10 mm | FSS 27 km, 1 / 5 / 7.5 mm | FSS 27 km, own wettest 10% |
|---|---|---|---|---|---|
| August Davies, type 1 | 0.72 / 0.33 / 0.01 | 0.32 / 0.18 / 0.00 | 0.75 / 4.4 | 0.89 / 0.72 / 0.47 | 0.63 |
| August NSCBC, type 1 | 0.76 / 0.40 / 0.04 | 0.37 / 0.23 / 0.03 | 1.09 / 8.6 | 0.92 / 0.80 / 0.42 | 0.54 |
| The same, leak plugged | 0.73 / 0.33 / 0.07 | 0.34 / 0.18 / 0.07 | 0.81 / 4.3 | 0.90 / 0.74 / 0.46 | 0.60 |
| Port, Davies 5 cells 90 s | 0.85 / 0.31 / 0.00 | 0.49 / 0.15 / 0.00 | 0.87 / 0.65 | 0.95 / 0.70 / 0.53 | 0.64 |
| Port, NSCBC, characteristic outflow | 0.85 / 0.31 / 0.00 | 0.50 / 0.14 / 0.00 | 0.92 / 0.62 | 0.95 / 0.68 / 0.51 | 0.64 |
| Port, wall only | 0.85 / 0.31 / 0.00 | 0.51 / 0.15 / 0.00 | 0.95 / 0.83 | 0.95 / 0.68 / 0.52 | 0.64 |
| WRF d02 | 0.85 / 0.43 / 0.04 | 0.50 / 0.25 / 0.04 | 1.20 / 5.6 | 0.97 / 0.87 / 0.51 | 0.73 |
| HRRR | 0.90 / 0.45 / 0.07 | 0.62 / 0.25 / 0.06 | 1.38 / 5.5 | 0.98 / 0.80 / 0.63 | 0.82 |

**Moisture-only zone** (`erf.real_bdy_relax_dynamics` = false). 48 cells, 9 min: left at its default the forecast is the same (wind within 0.0002 m/s). Set to false, outer 5
cells: qv within 0.008 g/kg of the full zone's and 0.041 of the wall alone; wind within 0.02 m/s of the wall alone and 0.12 to 0.16 of the full zone's. Not yet scored.

**Every scheme on the port against radar**, every fix, 96 cells, 0 to 3 h, December, 10+ cells in, one run each.

| Scheme | Correlation | Bias | CSI 5 mm | ETS 5 mm | FSS 5 mm, 27 km |
|---|---|---|---|---|---|
| Davies, 10 cells, 7.5 s | +0.53 | 0.85 | 0.33 | 0.18 | 0.72 |
| Davies, 5 cells, 90 s | +0.52 | 0.89 | 0.31 | 0.15 | 0.70 |
| Wall only | +0.52 | 0.91 | 0.31 | 0.15 | 0.68 |
| NSCBC, characteristic outflow | +0.51 | 0.90 | 0.31 | 0.14 | 0.68 |
| NSCBC, August form, no zone | +0.43 | 0.81 | 0.22 | 0.06 | 0.58 |
| WRF d02 | +0.60 | 1.09 | 0.43 | 0.25 | 0.87 |

**Why the port trails the nested WRF run against radar.** December, 96 cells, 10+ cells in (`theory/wrfgap.py`, `theory/source.py`).

| | Correlation, hour 1 / 2 / 3 | Amount, hour 1 / 2 / 3 | Bands of 24 to 60 km, 0 to 3 h: share of variance, correlation |
|---|---|---|---|
| WRF d02 | +0.60 / +0.71 / +0.71 | 1.31 / 0.98 / 1.04 | 7%, +0.38 |
| Port, Davies 5 cells 90 s | +0.66 / +0.62 / +0.56 | 0.97 / 0.72 / 1.02 | 14%, +0.13 |
| Port, wall only | +0.66 / +0.58 / +0.56 | 0.98 / 0.74 / 1.05 | 14%, +0.13 |
| Radar | | | 8% |

Above 60 km the port matches as well as WRF (+0.88, +0.90). What is lost is the place of the rain bands, and it comes with the driving data: the CONUS404 files' own rain water near 500 m
(to the power 1.14, a stand-in for rain rate) correlates with the radar's hourly rain at +0.31, +0.38, +0.42, +0.44 at 0, 1, 2, 3 h, the port's at +0.31, +0.38, +0.40, +0.41, and the port's with the
files' at 3 h at +0.75, their bands at +0.89. Over 6 h and Domain A, CONUS404's rain itself correlates +0.67 with radar, WRF d02's +0.77. So radar scores here
measure the driving data more than the model or its walls, and no wall can lift them much: the known-answer test has to do the ranking. The dip in amount in the second hour is not explained.

**Prepared, not run.** January known-answer test with driving data every 3 hours (`b3/fill3.py`, `tools/three.sh`): faded, averaged over 33 km, moved. Error at the walls at the hours left out,
faded against moved: u 1.6 to 2.7 against 0.9 to 2.0 m/s, v 2.1 to 3.0 against 1.0 to 2.0, theta 0.37 to 0.46 against 0.24 to 0.36 K.

## 2026-12-30, midday: August 2 x 2, the hidden storm, and a wind-aware characteristic wall

**August's code, NSCBC wall by 10-cell moisture zone** (buoyancy type 1, mass controller on in all four; 96 cells, 3 h, rain against radar, 10 cells left out):

| | corr / amount / FSS 5 mm 27 km, no zone | with zone |
|---|---|---|
| NSCBC wall | 0.54 / 0.92 / 0.72 | 0.57 / 0.83 / 0.74 |
| plain wall | 0.44 / 0.93 / 0.67 | 0.53 / 0.79 / 0.70 |

NSCBC adds +0.10 without the zone (90% range +0.05 to +0.23) and +0.04 with it (+0.02 to +0.11); the zone adds +0.09 and +0.03; both +0.13. One storm, one run each. ("No zone" is `real_width` 1: August's code refuses 0.)

**`erf.nscbc_modal_wind`** (`ERF_ModalNSCBC.cpp`): gravity-wave NSCBC with the waves of the column in the wind through each wall and its shear, after McDonald (2009). The wall takes wind, theta, pressure and density
from the driving data plus the part of the first cell's departure that leaves, P = (1 + sign A)/2, one 288 x 288 matrix per wall, renewed every 600 s. The pressure is taken from theta by hydrostatic balance and from its
column mean, so sound does not reach the wall's response. Checks: matrix as the stand-alone Python to 1e-14; option off, same forecast to 0.00004 m/s; runs at 3 s, where `nscbc_modal` needed 0.75 s (114 s for 3 h of
48 cells); 3 s against 0.75 s 0.02 m/s at 10 min; with and without the two mass controls 0.01 m/s.

December known-answer test, 48 cells, middle 28 x 28, wind error m/s at 1 h and 3 h, rain correlation at 3 h (repeats differ by 0.01 m/s or less):

| Driving data | wind-aware | plain wall | Davies tuned |
|---|---|---|---|
| perfect | 0.80, 0.53, 0.980 | 0.79, 0.47, 0.983 | 0.75, 0.38, 0.987 |
| hourly, moved | 1.21, 1.14, 0.874 | 1.27, 1.08, 0.898 | 1.56, 1.13, 0.871 |
| hourly, blended | 1.67, 1.69, 0.793 | 1.79, 1.64, 0.783 | 2.13, 1.58, 0.806 |

So it is ahead for the first hour of hourly data and behind the plain wall at 3 h in all three. The linear slice (error 1.8% against 5.1% for Davies) did not carry over.

**The hidden storm says why.** A storm the driving files do not know of (+2 K at 5 km, 0.9 m/s of wind over the middle cells at 0.5 h), run with minus run without, 128 cells against 48. In the middle its trace falls to
0.14 m/s at 1.5 h and 0.02 at 3 h in the known answer AND in every scheme, plain wall included: nothing bounces. The match with the known answer is 0.92 to 0.95 at 1 h for every scheme and then goes to nothing
for all alike, at 0.1 m/s and less. In the outer 10 cells at 1 h the match is 0.96 to 0.97 for the characteristic and wind-aware walls, 0.92 plain wall, 0.86 Davies 90 s, 0.36 Davies 7.5 s.
Letting weather out better is worth a few hundredths of a m/s here; the driving data's error is 1.1 to 1.7. (Percent errors above 100 late in this test are of a trace that is all but gone; they are not reflections.)

**96 cells against radar, every fix, 3 h, 10 cells left out** (corr / amount / CSI 5 mm / ETS 5 mm / FSS 5 mm 27 km): Davies tuned 0.52 / 0.89 / 0.31 / 0.15 / 0.70; plain wall at 9.4 s 0.52 / 0.91 / 0.31 / 0.15 / 0.69;
NSCBC by modes with 3 cells (cut 20) 0.53 / 0.91 / 0.32 / 0.16 / 0.70; WRF 0.60 / 1.09 / 0.43 / 0.25 / 0.87; HRRR 0.68 / 1.18 / 0.45 / 0.25 / 0.80. NSCBC less Davies +0.012 in correlation (90% range -0.01 to +0.04), less plain
wall +0.009 (+0.00 to +0.02). The three maps are alike by eye. The wind-aware wall was not run at 96 cells.

## 2026-12-30, afternoon: the wind-aware wall's other tests, and whose rain ours is

**Wind-aware wall, the three tests it had missed.** Channel Islands 3 h, wind 0.57 m/s (Davies 0.54, plain wall with outlet 0.62, gravity-wave 0.59). January, blended, by hour 1, 3, 6, 9, 11: 0.25, 1.26, 1.83, 1.08, 1.10 (Davies 0.22,
1.35, 1.68, 0.86, 0.90; plain wall with outlet 0.27, 1.30, 1.86, 0.91, 1.02), rain +0.859 (+0.899, +0.854). It ran 11 h at 3 s. Radar, 96 cells: correlation 0.53, amount 0.90, CSI 5 mm 0.32, ETS 0.15, FSS 5 mm 27 km 0.70: as the others.
Figures: `radar96.png`, `scores96.png`, `fade.png`.

**The rain is CONUS404's.** Its own hourly rain (PREC_ACC_NC) over the ocean box, against radar, 10+ cells in (`theory/c404score.py`):

| | Correlation, hour 1 / 2 / 3 / all | Amount | Bands 24 to 60 km, all | Correlation with CONUS404's rain |
|---|---|---|---|---|
| CONUS404 | 0.64 / 0.59 / 0.54 / 0.50 | 0.99 / 0.69 / 0.96 / 0.86 | +0.15 | |
| Port, Davies tuned | 0.66 / 0.62 / 0.56 / 0.52 | 0.97 / 0.72 / 1.02 / 0.89 | +0.13 | 0.90 |
| Port, wind-aware | 0.66 / 0.59 / 0.57 / 0.53 | 0.98 / 0.73 / 1.03 / 0.90 | +0.17 | 0.91 |
| WRF d02 | 0.60 / 0.71 / 0.71 / 0.60 | 1.31 / 0.98 / 1.04 / 1.09 | +0.38 | 0.52 |
| HRRR | all 0.68 | 1.18 | +0.50 | 0.53 |

90% range of the gap to CONUS404: Davies -0.02 to +0.06, WRF +0.07 to +0.24, HRRR +0.14 to +0.30. The dip in our second hour is CONUS404's too. By 3 h, 73, 80 and 92% of the air at 1.5, 3 and 5 km in the scored cells has come in through a
wall (`theory/headstart.py`). WRF d02 had run since 30 November on 1.5 km over some 1,100 km; HRRR (00 UTC forecast) is on 3 km as we are, over the whole country, and starts from radar.
This replaces the evidence above from rain water near 500 m, which cannot be compared between models: by it WRF scores below us (0.25 against 0.41 at 3 h) while its rain scores above.

**What the wind-aware wall sees is mostly not waves.** Perfect data, December: from 1.5 to 3 h, 87% of the variance of p'/rho (departure from the driving data less that at the start) does not change, and 82% of that is one value per level for the whole
box. The wall lets half of such a departure out as wind. Normal wind averaged along the north wall, rms over height at 3 h: wind-aware 0.20 m/s, plain wall 0.10, Davies 0.05; east wall 0.14, 0.10, 0.07. The sideways wind does not balance
the pressure's slope (correlation within 0.3 of zero), so it is not a geostrophic pattern either.

**Two fixes, tried apart** (`tools/trial.sh`; December, 48 cells, 3 h, middle 28 x 28; wind error in m/s, mean of hours 1, 2, 3). `erf.nscbc_slow_tau` 1800 s: theta' less its running mean drives the wall's wind. `erf.real_bdy_relax_inflow_only`
with 5 cells at 90 s: the zone acts only where air blows in. Both off: same forecast to 0.0001 m/s.

| | Perfect data | Hourly moved | Mean |
|---|---|---|---|
| Davies tuned | 0.611 | 1.559 | 1.085 |
| Plain wall (moved: with outlet) | 0.728 | 1.484 | 1.106 |
| Wind-aware | 0.737 | 1.494 | 1.115 |
| + slow part taken out | 0.713 | 1.475 | 1.094 |
| + zone at inflow | 0.608 | 1.540 | 1.074 |
| + both | 0.608 | 1.541 | 1.075 |
| Davies tuned at inflow only, outlet, no NSCBC | 0.605 | 1.543 | 1.074 |

Taking the slow part out helps the wind-aware wall by 0.02 on both, twice the noise, so the fault was real but small. The zone at inflow gives all of Davies' gain, and with it NSCBC adds nothing: 1.074 with and without. With hourly data the
walls without a zone stay ahead of every zone (1.48 to 1.49 against 1.54 to 1.56). By the rule set before the trial (lowest mean) the wind-aware wall with the zone at inflow is the fourth method of the CONUS404 test; with both fixes it ties.

**Fade check** (January, 48 cells, blended, 11 h; wind error at 1, 3, 6, 8, 9, 10, 11 h): wind-aware with the zone at inflow 0.23, 1.35, 1.68, 1.02, 0.96, 0.86, 0.91; wind-aware alone 0.25, 1.26, 1.83, 1.14, 1.08, 1.02, 1.10; Davies tuned, zone on all sides, 0.22, 1.35, 1.68,
0.95, 0.86, 0.80, 0.90. It passes (below the wind-aware wall at 9 and 11 h), but Davies on all sides is ahead of it by 0.06 to 0.10 from 8 to 10 h: the zone at outflow is of some use too. The idea is not new: ocean models relax strongly at inflow and weakly at outflow
(`theory/NOTES.md`, 34).

**The wind-aware wall with a zone at inflow is unstable where two outflow walls meet.** On CONUS404's columns (64 x 64 x 64, December, hourly, no mass controller) it aborts at 13,901 s. From the first hour w grows in the northeast corner at 9 to 10 km:
largest |w| there at 1 h (`theory/corner.py`): 9.9 m/s; with the mass controls of the trial 24.8, so their absence is not the cause; the same wall with the zone on all sides 1.9; Davies at inflow only, without NSCBC, 0.4; the wind-aware wall alone 0.3; Davies 0.4.
It ran 3 and 11 h on the 48-cell tests. Not explained: with a zone the model also sets the tendency of the wall's normal wind from the driving data, which this wall does not follow (by reading; not tested). Davies at inflow only, with the
outlet, which had the same score in the trial (1.074), takes its place in the test; that was decided on stability, before any score of either on these columns beyond the first three hours of the run that failed.
Its runs with 3-hourly data and for the Gulf were cancelled (15:28); January, hourly, was let run and had passed 5 h by then. In the paper: three methods, with Davies at inflow only as a side experiment on which side of the zone matters.

**Prediction for the Gulf case, written 2026-12-30 15:21, before any of its runs.** McDonald (2003) found his characteristic walls "much superior" to relaxation at 6 to 18 h and no better from about 30 h, the time air at 11 m/s needs from the wall to the middle of his 2500 km box: ahead from about
0.2 to 0.6 of that time. If that is general, it is also why our wind-aware wall leads early and fades. The Gulf box is 253 km wide and its weather moves at 3 to 5 m/s: 7 to 12 h from wall to middle. So there the wind-aware wall should be ahead of Davies in the middle at about hours 2 to 5, by more than
0.05 m/s, and not at 10 to 12 h. In the December and January boxes of this test (12 to 15 m/s, 2.3 to 2.9 h) the same window is the first hour or so; December's first hour is a tie (1.07 against 1.08). If the Gulf shows no such lead, the idea is wrong for boxes this small.

**Literature review** (2026-12-30): `~/ERF-port-runs/lit/reports/Small box lateral boundary conditions.md`, notes beside it. Published already: schemes tie and driving data dominates (Leps et al. 2019; Ahrens and Leps 2021), relaxation at inflow only. Each published apart: the two time scales of the rule,
the modal wall in sheared wind (McDonald 2009), the false rain (not our explanation), moving the weather (Tudor and Termonia 2010, one dimension). Not found: the pressure estimate for a relaxation zone, NSCBC-type walls against a tuned zone in 3-D with real weather, filling crossed with wall scheme on the same files.
Read since, 15:45 (theory/NOTES.md 36): T. Davies 2014 compares no wall schemes and calls transparent walls' "extension to multi-level models and real data" problematic; Penven et al. 2006 warns of volume enforcement on 2-way coupled grids only; Leps et al. 2019 asks for this kind of test at finer scales;
Termonia and Voitus 2008 quote McDonald (personal communication, 2007) that his walls in HIRLAM are "of quality comparable to the Davies scheme": an earlier tie, to be cited. Still not to be had: McDonald 2004 (HIRLAM report 62).

**CONUS404 test, hourly data, both storms** (wind error in the middle, mean of hours 1 to 12, m/s; December, January): Davies 1.204, 1.660; plain wall 1.270, 1.741; wind-aware NSCBC 1.267, 1.746. Rain match over 12 h: .802, .919; .793, .908; .779, .908. Noise not yet known. The wall abandoned above, wind-aware with a zone at inflow,
ran all 12 h in January: 1.659, .920, the same as Davies. So it does not fail every time.

**CONUS404 test, December, 3-hourly data** (mean of hours 1 to 12, m/s, middle): Davies 1.487, wind-aware NSCBC 1.520, plain wall 1.548; at the eight hidden hours the files alone 1.74. Rain match .801, .780, .752. All gaps under the 0.05 set beforehand except Davies against the plain wall, .061. The wind-aware wall is not ahead at 6 to 12 h, unlike McDonald (2003). January to come.

**Our Davies zone does not relax density** (2026-12-30, by reading). erf.use_wrf_bdy_density is on by default for WRF boundary files and forced off for init_type CustomBinary, which all our runs use. Wind, theta and moisture are relaxed. H. C. Davies (1983) relaxes every variable. In one dimension (`theory/davies83_u.py`) leaving pressure out turns the zone from an absorber
of the external wave into a reflector: 0.00 to 0.92 for August's setting, 0.56 to 1.00 for the tuned one. It may be part of why August's setting failed and why the tuned one needs an outlet. No run has tested this. Every "Davies" in this log means the zone without density. A reviewer can fairly ask for the full one.

**CONUS404 test, all twelve main runs** (2026-12-30, 16:12). Wind error in the middle, mean of hours 1 to 12, m/s; rain match over 12 h in brackets.
| | December, hourly | January, hourly | December, 3-hourly | January, 3-hourly |
|---|---|---|---|---|
| tuned Davies | 1.204 (.802) | 1.660 (.919) | 1.487 (.801) | 2.283 (.763) |
| plain wall | 1.270 (.793) | 1.741 (.908) | 1.548 (.752) | 2.333 (.819) |
| wind-aware NSCBC | 1.267 (.779) | 1.746 (.908) | 1.520 (.780) | 2.335 (.816) |

By the rule set beforehand, if the repeats confirm the noise is smaller: hourly, Davies (ahead by .06 to .09 in both storms, rain no worse). 3-hourly, a tie: Davies leads the wind-aware wall by .033 and .052, and its rain is worse in January. The wind-aware wall does not win with sparse data, and is level with the plain wall throughout (largest gap .028).
Going from hourly to 3-hourly data costs .25 to .62 m/s; the choice of wall .03 to .09. In January with 3-hourly data the two walls without a zone lead Davies at hours 1 to 3 (.79 and .82 against .85; 1.92 and 1.95 against 2.00; 2.14 and 2.16 against 2.23) and trail from hour 5.

**The outlet holds the box about 0.5 hPa too high** (`theory/fdmass.py`, `fdrim.py`). At 1 h of December the files have 1008.89 hPa at 12 m; tuned Davies with its outlet 1009.40, without it 1008.71, the wind-aware wall 1008.76. The start is put in hydrostatic balance, which takes 6.5 kg/m2 out of each column; the outlet steers toward the files' own mass, which still has it
(+6.7 to 7.7 kg/m2 against the balanced target; without the outlet +0.7 to 1.6). A uniform offset, so little effect on the wind is expected; the 1-h wind errors are 1.077 with it and 1.072 without. Not fixed yet.

**Two controls, December, hourly** (wind error in the middle 44 x 44 cells, mean of hours 1 to 12; rain match). The larger box is scored on the same cells.
| | wind, m/s | rain match |
|---|---|---|
| tuned Davies, 64 x 64 | 1.204 | .802 |
| tuned Davies, 96 x 96 | 1.387 | .702 |
| Davies at inflow only, 64 x 64 | 1.210 | .800 |

The larger box is worse, from hour 3 on. The driving data is also the answer here, so walls close by bring the answer in; away from them our model drifts from CONUS404. The walls are not the main source of error in this test, and a scheme that ties the box more tightly to the data has an advantage in it: part of Davies' lead may be that.
Relaxing at inflow only gives the same middle as relaxing everywhere (.006 apart), so the outflow half of the zone does nothing for it in this storm; near the walls it is worse (1.052 against .909). January to come.

**Sources read** (theory/NOTES.md 38 to 40). H. C. Davies 1976 relaxes surface pressure (appendix), so a zone without density or pressure is not his. His damping exponent is W/(3 tau c); our pressure estimate is rho c du times that; no steady balance in his papers of 1976 and 1983. Marbaix et al. 2003, strength K dx/c with c = 350 m/s, parabolic ramp on 5 points: best about 0.2, noise
at 0.5 or more. August's zone 1.1, the tuned one 0.13 at 4 km (0.2 would be 57 s).

**Full Davies: density relaxed too** (2026-12-30, `erf_FD`, `tools/check_fd.sh`). WRF relaxes the weight of the dry column, COSMO pressure, H. C. Davies (1976) surface pressure; our zone left density out. erf.use_wrf_bdy_density can now be set with init_type CustomBinary, off by default there; the density of each file is put in hydrostatic balance first, as the start is.
Off: the same as before to 0.0001 m/s after 100 steps (Davies and the wind-aware wall). On, 1 h: stable. Pull tested at 20 min (`theory/fdpull.py`), rms density less its target in the outermost cell, 1e-5 kg/m3: 28 without, 25 at 90 s, 2 at 3 s. So it acts, and at 90 s it is weak: the box holds its mass well for the first hour without it (+1.4 kg/m2, +1.2 with it).
Wind error at 1 h, middle: 1.072, as without density or outlet; at 240 s 1.065; tuned Davies with its outlet 1.077.
Setting for the test, fixed before any run of it: 5 cells, 90 s, density relaxed, no outlet (none in WRF's wall code). Not WRF's in full: its ramp is linear, usually weaker, with a smoothing term.

**CONUS404 test, hourly data: complete** (2026-12-30, 17:30). Wind error in the middle, mean of hours 1 to 12, m/s; rain match in brackets.
| | December | January |
|---|---|---|
| tuned Davies | 1.204 (.802) | 1.660 (.919) |
| full Davies (density too, no outlet) | 1.202 (.800) | 1.662 (.918) |
| Davies at inflow only | 1.210 (.800) | 1.658 (.921) |
| plain wall | 1.270 (.793) | 1.741 (.908) |
| wind-aware NSCBC | 1.267 (.779) | 1.746 (.908) |
| tuned Davies, 96 x 96 | 1.387 (.702) | 2.024 (.869) |

Noise: repeats with a slightly changed start give the same score to .001 (Davies and wind-aware, December). The repeats do differ (`theory/repeat.py`): .107 and .271 m/s apart at 3 h, .004 and .017 at 6 h. The box forgets a small change at the start within about 6 h. This is noise within one storm; two storms say little about others.
By the rule set beforehand: **with hourly data a Davies zone wins**, by .06 to .09 m/s in both storms, rain no worse. Which Davies does not matter: the three are within .008. Leaving density out did not hold ours back. The inflow half of the zone gives all of its gain in the middle, in both storms; near the walls inflow-only is worse (1.052 against .909, 1.345 against 1.136).
The larger box is worse in both storms, by .18 and .36: more than the choice of wall. See the caveat above on the driving data being the answer.

**Gulf case, 2021-07-01, hourly data: the prediction above failed** (2026-12-30, 18:15). Wind error in the middle, m/s, hours 2 to 5: wind-aware NSCBC .51 .54 .59 .69, tuned Davies .51 .54 .57 .65. No lead at any of them; from hour 4 it trails. So McDonald's (2003) early lead of characteristic walls, and the idea that it scales with the time air takes from wall to middle, does not hold in a box this small.
Mean of hours 1 to 12, with the 12-h rain amount against CONUS404's 1.41 mm: tuned Davies .742 (.36), full Davies .746 (.41), Davies at inflow only .773 (.52), wind-aware NSCBC .784 (.25), plain wall .828 (.91).
- The order of the walls is that of the winter storms. The gap from Davies to the plain wall is about the same in all three cases (.066, .081, .087), though a larger share of the error here (12% against 5%).
- The wind-aware wall is .044 better than the plain wall, its largest gain in this test, and under the .05 set beforehand. The noise here has not been measured, and may be larger than in the storms: the errors grow for 12 h and are not swept out.
- Rain: scattered showers, match under .12 for every wall. Davies and the wind-aware wall make a quarter to half of the amount, the plain wall nearly all. One night; no claim.
3-hourly data, full Davies: December 1.482, January 2.280 (tuned 1.487, 2.283); at inflow only 1.490, 2.295.

**Next runs, prediction written before any of them (2026-12-30, 18:27).** (1) The Gulf's Davies and wind-aware NSCBC again with theta changed by up to 0.01 K at the start: the noise there. (2) December and January
with the driving files *blended* in time in place of *moved* (`c404/blend.py`, same hours, same code with velocity 0), Davies and plain wall, hourly and 3-hourly. (3) The Gulf with 3-hourly data, three walls. Program as in the main test.
Expected: moved beats blended clearly in December and by little in January (at the walls, earlier: 39% and 7% less error); with 3-hourly data in January it may not help, since one velocity fits that storm badly
(mismatch left 0.37 to 0.69); the order of the walls does not change. Rules: moved better by 0.05 m/s or more in both storms for both walls = a finding; in one storm = depends on the storm; the gap from Davies to
the plain wall changing by 0.05 or more with the filling = the two must be chosen together; Gulf repeats 0.04 or more apart = its order of walls is noise.

**Who supplies the water of the false rain** (2026-12-30, 18:28; `theory/vapour.py`, `vapour.txt`; saved output, no new runs). August's Davies, outermost east column, rows 5 to 40, mm an hour. Zone = rho F (qv of the driving file - qv) summed over
height, F the zone's own rate; wind = - rho (u, v, w) . grad qv, upstream, from the hourly snapshot; rain and change of vapour from the hours on both sides of it (hour 3: the one before). At the start the model's qv equals the file's as read here, to 0.0000 g/kg.

| Hour | Rain | Put in by the zone | Carried sideways | Carried down by sinking air | Change in the column | Left over |
|---|---|---|---|---|---|---|
| 1 | 41.1 | +64.8 | +2.3 | -37.4 | -1.0 | +10.4 |
| 2 | 33.5 | +87.7 | +10.2 | -60.1 | +2.1 | -2.1 |
| 3 | 30.9 | +118.6 | +5.6 | -68.9 | +4.3 | -20.1 |

The zone is the main source: the wind as a whole takes water away, since air sinks there and brings dry air down. On the port (10 cells at 7.5 s; 5 cells at 90 s) no rain falls in that column and the zone's part is within -2.3 to +0.3.
**The rule set beforehand (zone within 25% of the rain, and more than the wind brings) fails in its first half**: 1.6 to 3.8 times the rain, because the rule forgot the drying by the sinking air, which the zone refills too. Its second half holds.
The budget closes to 10 and 2 mm at hours 1 and 2, not at hour 3 (20). So by that rule the paper says "consistent with": the hole cools and dries the column, the zone puts the vapour back, and part of it rains out. Not by itself enough: in August's
2 x 2 the moisture zone without the wind zone makes no such rain, so it takes the hole as well. A run with the wind zone and no moisture zone would show it directly; August's code has no switch for that.

**The Gulf's 96 x 96 box: worse than the small one again, and it stopped at 11.1 h** (2026-12-30, 18:35; `theory/bigcrash.py`, `bigsame.py`). Over the 11 hours both have, wind error in the middle: 64 x 64 0.716, 96 x 96 0.798 m/s (+0.082; December +0.183,
January +0.364). Then, at 40,046 s, turbulence energy was not finite in one cell at the lowest level, second row from the north wall (47, 94, 0), also the last column of one of the four 48 x 48 blocks the box is cut into. Not a slow growth: the step the model
could have taken rose smoothly, 38.7 to 39.2 s, over the 12 steps before and fell to 6.9 s in one. At 11.0 h the weather there was calm: wind 3 m/s, |w| under 0.3 in the columns around it and under 0.6 anywhere in the 8 rows nearest that wall, no rain, pressure
even. So it does not look like the corner failure of the combined wall. Cause not known; the turbulence scheme, the surface fluxes and the edge between blocks are the places to look. The one tuned Davies run of all of ours to stop on CONUS404's columns; its 64 x 64 twin
finished. To find it: run again with output every minute from 11 h (17 min, no restart files were kept).

**Data every 2 and 6 hours: predictions, written before any run** (2026-12-30, 19:18; `c404/interval.py`, `tools/stage5.sh`). Tuned Davies, plain wall, wind-aware NSCBC; December, January, Gulf; files moved as in the main test, program `erf_CB`: 18 runs.
With 1 and 3 h this gives four intervals. Time between files over time to cross the domain (2.4, 2.1, 15 h): storms 0.4, 0.8 to 1.0, 1.3 to 1.4, 2.5 to 2.9; Gulf 0.07, 0.13, 0.2, 0.4.
Expected: (a) error grows with the interval in every case and for every wall; (b) in the storms data every 2 h already costs over 0.1 m/s against hourly, more than the choice of wall (0.06 to 0.09), and 6 h costs more than 3 h; (c) in the Gulf even 6 h costs under 0.1 m/s,
because the ratio stays under 0.5; (d) Davies stays ahead by 0.05 or more at 2 h in both storms, and at 6 h the three walls tie (within 0.05). If (c) fails, the crossing time is not what decides, and the paper must not say so.

**Why the larger Gulf domain stopped, and the fix** (2026-12-30, 19:30). A fault in MYNN 2.5 in single precision, not in a wall. `calc_Rf` puts the floor 1.2e-7 under the shear number GM; the equilibrium q of the next line used the shear without it. In unstable air
with almost no shear the limiter then lets go and SM, normally at most 0.98, runs into a pole. The fix uses one floor in both (`Source/PBL/ERF_ComputeDiffusivityMYNN25.cpp`).

- Formula alone, 2e7 random states (`theory/mynn_sm.py`): single precision up to 9.5e5; double precision 0.97; single precision with the fix 0.97.
- In the model, following the old formula for 12 h of the Gulf (`theory/smdiag.py`, `erf_MXdiag`): 299 runaways, 29 over 10, 2 over 100, largest 218, all with GM under the floor; the fixed formula gives at most 0.82 for the same air. None of these kicked the wind.
- Size that matters (`tools/smset.sh`, `erf_MXset`): at the cells where the old formula ran away by itself, SM set to 1e3 does nothing visible, 1e4 and 1e5 stop the model in that step.
- How often: about 1% of the runaways over 10 pass 1000 in the formula alone, so about 0.3 per Gulf run; seen: 3 one-step spikes in 9 Gulf runs (this one, full Davies at step 13885, wind-aware NSCBC at 2802), none in the winter runs, where almost shearless unstable air is 35 to 100 times rarer (`theory/shearless.py`).
- Ordinary weather is unchanged: after 1 h of December the fixed program differs from the old by 0.0008 m/s, as the old does from itself (`theory/same1h.py`). So earlier results stand. A run does not repeat bit for bit on the GPU, and the spike did not come back when the old program was run again: the crash itself was not reproduced, its cause was.

**Moved against blended driving data, December and January** (2026-12-30, 19:41; `c404/score_{d,j}_fill_h{1,3}.txt`). The same CONUS404 hours, filled to every 5 min by moving the weather or by a straight line in time. Wind error in the middle, mean of hours 1 to 12, m/s; rain match over 12 h.

| Case | Davies, blended | Davies, moved | Plain, blended | Plain, moved | Plain minus Davies: blended, moved |
|---|---|---|---|---|---|
| December, hourly | 1.371 (.710) | 1.204 (.802) | 1.444 (.780) | 1.270 (.793) | .073, .066 |
| January, hourly | 1.839 (.873) | 1.660 (.919) | 1.935 (.881) | 1.741 (.908) | .096, .081 |
| December, 3-hourly | 1.936 (.670) | 1.487 (.801) | 1.991 (.596) | 1.548 (.752) | .055, .061 |
| January, 3-hourly | 2.514 (.513) | 2.283 (.763) | 2.683 (.636) | 2.333 (.819) | .169, .050 |

Moving wins in all eight pairs: .17 to .19 m/s hourly, .23 to .45 3-hourly, 2 to 7 times the choice of wall; rain matches better in all eight too. By the rule set beforehand it is a finding. Going from hourly to 3-hourly costs .57 and .68 blended, .28 and .62 moved (Davies).
In December moving 3-hourly data recovers 79% of what hourly blended data would give; in January 34%. The order of the walls never changes. Their gap changes by .05 or more in one of four (January, 3-hourly: .169 blended, .050 moved), so with sparse blended data the zone is worth more there.
Of the predictions, December and the order held; "little in January" and "may not help there with 3-hourly data" were wrong.

**The Gulf with 3-hourly data; a prediction already fails** (2026-12-30, 19:58; `c404/score_g_h3.txt`). Wind error in the middle, mean of hours 1 to 12: tuned Davies .967, wind-aware NSCBC 1.061, plain wall 1.068 (hourly .742, .784, .828; repeats .002). Davies has the lowest error in all six tests.
3-hourly data costs Davies .225 m/s, 2.6 times the choice of wall (.086 hourly). Prediction (c) of 19:18, that even 6-hourly data costs under 0.1 m/s in the Gulf because the weather takes 15 h to cross, is wrong before the 6-hourly run. In per cent, 3-hourly data costs 23 (December), 38 (January) and 30 (Gulf),
with crossing times of 2.4, 2.1 and 15 h. **So the crossing time does not decide what sparse data costs, and the paper must not say so.** Rain, one night: Davies .53 of the amount, NSCBC 1.02, plain .80; no claim.

**What may decide instead, written before the 2 and 6 hourly runs start** (`theory/filecost.py`): the error of the driving files themselves at the hours they were not given, which needs no model. E^2 = E1^2 + (a F)^2, a per case from the 3-hourly runs:

    December  crossing  2.4 h | 3-hourly costs +0.283 (24%) | a: 0.61 0.68 | expected, moved: every 2 h 1.40, every 6 h 1.90
    January   crossing  2.1 h | 3-hourly costs +0.623 (38%) | a: 0.83 0.81 | expected, moved: every 2 h 1.93, every 6 h 2.87
    Gulf      crossing 15.2 h | 3-hourly costs +0.225 (30%) | a: 0.65 | expected, moved: every 2 h 0.86, every 6 h 1.20

Test: right if at least five of the six come within 0.1 m/s of these numbers. This rule was made after seeing the 3-hourly results; the 2 and 6 hourly runs are its first real test, the new cases its second.

**The larger Gulf domain again, with the MYNN fix: complete** (2026-12-30, 20:14; `run_c4_g_davies_h1_big2`, program `erf_MX`, sha256 d61e6380e3d5fe35, source d709d0ada). 12 h, no spike. Wind error in the middle 0.826 m/s against 0.742 in the 64 x 64 domain (+0.084; December +0.183, January +0.364). So the larger domain is
worse in all three cases: a smaller one is tied more tightly to CONUS404, which is also the answer. One clean run does not prove the fix (the spike is rare); the tests above do. All other runs of the main test used `erf_CB` or `erf_FD`, without the fix; to be said in the paper.

**The Gulf with blended data: prediction, before the runs** (2026-12-30, 20:20; `tools/stage6.sh`). Davies and plain wall, hourly and 3-hourly, to complete the moved against blended test. The files' own error is the same either way there (.95 and .96 every 2 h, 1.16 and 1.14 every 3 h), so a tie is expected: moved and blended within .05 m/s in all four pairs.

**Seven evaluation cases: rule and expectations, before any date is drawn** (2026-12-30, 20:56; `c404/pick7.py`; author: seven, so ten in all). Four new sea areas (off Oregon 44.5 N 128 W, western Gulf 26 N 94 W, off Carolina 32 N 75.5 W, off New England 39.5 N 69 W); winter and summer in the first three, one season by the generator in the
fourth; random dates 2001 to 2020 (seed 2026), 00 to 12 UTC, the first with 1 mm or more of CONUS404 rain over the domain. Settings frozen, program `erf_MX` (MYNN fix). Five runs each: tuned Davies, plain wall, wind-aware NSCBC with hourly moved data; tuned Davies with 3-hourly moved and with hourly blended data.
Expected (wind error, middle, mean of hours 1 to 12; paired t test over the seven, 5%, two-sided):

1. 3-hourly data costs Davies more than the worse of the two other walls does, on average over the seven, significantly.
2. Davies has the lowest error of the three walls in at least six of seven, and beats each of the others on average, significantly.
3. Wind-aware NSCBC beats Davies by 0.05 m/s or more in none.
4. Moved data beats blended on average; it loses by 0.05 or more in none. In slow weather a tie is expected.

All seven are reported whatever they show. Then no more runs for this paper, apart from repeating the main ones with the same program.

**The MYNN fault again, and one program for the paper** (2026-12-30, 20:57). The Gulf's plain wall with hourly blended data, old program, stopped at step 4490: turbulence energy not finite in one cell in the middle of the domain (21, 63, 12), the possible step falling from 100 to 4.4 s in one step. The same signature as the
larger domain's stop, with another wall. In all, 4 sudden drops in 13 Gulf runs with the old programs, two of them fatal. From here on every run uses the fixed program (`erf_MX`): the 2 and 6 hourly runs not yet made (`tools/stage5b.sh`; four were made with `erf_CB`), the evaluation cases (`tools/stage7.sh`),
and then the main runs once more (`tools/stage8.sh`, folders `run_m_*`), so that the paper rests on one program.

**The Gulf with blended data: a tie, as predicted** (2026-12-30, 21:05). Moved, blended, m/s: Davies hourly .742, .745; Davies 3-hourly .967, 1.009; plain wall hourly .828, .828; plain wall 3-hourly 1.068, 1.092. All four within .05. So moving gains .17 to .45 in the storms and costs nothing in slow weather.

**Picking the evaluation cases: a technical fault, no change of the rule** (21:03). Sixteen requests at once were refused by the server, and the picker passed dates over as unreadable. Stopped before any date was taken; now three requests at a time with longer waits, same seed, same dates in the same order. Dates and their rain: `c404/pick7_*.out`.
Scoring for all cases and the tests: `c404/final.py`; it gives the earlier scores again.

**Two changes on the way, before their runs** (2026-12-30, 21:16). (1) Picking the evaluation cases: ERA5's rain is looked at first and dates with under 0.3 mm in the 12 h are passed over as dry (the author's idea; the server allows two connections and is slow). Order of the dates and the 1 mm of CONUS404 unchanged; one case had been
taken by then (Oregon, 2004-01-02). (2) Added at the end of the night: Davies with a zone 6 times too strong (10 cells, 7.5 s) on the three main cases, hourly, fixed program (`tools/extra.sh`), since the claim on zone strength rests on August's program alone. Expected: a fall of pressure toward the outflow walls, smaller than
dp = rho du W / (3 tau), which is an upper bound here, since the zone lets the density follow; if none shows, the claim is dropped from the paper.

**The seven evaluation cases, as drawn** (2026-12-30, 21:57; `c404/e<n>.txt`, `pick7_*.out`). Rain is the mean of CONUS404 over the 64 x 64 domain in 12 h.

| | Case | Date | Rain, mm | Draw |
|---|---|---|---|---|
| e1 | Oregon winter | 2004-01-02 | 1.29 | taken before the ERA5 filter |
| e2 | Oregon summer | 2015-08-27 | 2.79 | 136th, searched last: such rain is rare there in summer |
| e3 | west Gulf winter | 2018-01-24 | 6.33 | 12th |
| e4 | west Gulf summer | 2003-07-02 | 3.28 | 11th |
| e5 | Carolina winter | 2015-02-05 | 9.85 | 3rd |
| e6 | Carolina summer | 2016-07-20 | 1.29 | 1st |
| e7 | New England summer | 2009-08-23 | 28.05 | 1st |

**Written before their runs** (2026-12-30, 22:05). `theory/strong.py`: how the zone 6 times too strong will be judged (a hole shows if its pressure in the outermost cell falls 1 hPa or more below that of tuned Davies, on average over the outflow walls of a case). With tuned Davies the wind blows out only .02 m/s faster than
the files say, so the rule gives a hole of a few tenths of a hPa even for the strong zone: it may well not show. `c404/robust.py`: the paper's comparisons for temperature and vapour, for the outer 10 cells, for both halves of the run, and with a rank test beside the t test. In the first three cases all keep their sign, but for one: the
characteristic wall is ahead of the plain wall in temperature (three of three) and behind it in vapour (three of three).

**Paper:** introduction and method drafted, `~/ERF-port-runs/paper/draft.md`; every quotation checked against the papers' text; `paper/references.md` says what was read of each.

**Data every 2 and 6 hours: complete** (2026-12-30, 22:21; `c404/final.txt`; four of the 2-hourly runs by `erf_CB`, the rest by `erf_MX`). Wind error in the middle, mean of hours 1 to 12, m/s, moved data:

| Case | Wall | 1 h | 2 h | 3 h | 6 h |
|---|---|---|---|---|---|
| December | tuned Davies | 1.204 | 1.349 | 1.487 | 2.310 |
| | plain wall | 1.270 | 1.409 | 1.548 | 2.383 |
| | wind-aware NSCBC | 1.267 | 1.386 | 1.520 | 2.360 |
| January | tuned Davies | 1.660 | 1.967 | 2.283 | 2.811 |
| | plain wall | 1.741 | 2.043 | 2.333 | 2.973 |
| | wind-aware NSCBC | 1.746 | 2.058 | 2.335 | 2.932 |
| Gulf | tuned Davies | .742 | .861 | .967 | 1.253 |
| | plain wall | .828 | .941 | 1.068 | 1.368 |
| | wind-aware NSCBC | .784 | .871 | 1.061 | 1.253 |

Against the predictions of 19:18: (a) error grows with the interval: holds, nine of nine. (b) in the storms every 2 h costs .145 and .307, more than the wall (.066, .086), and 6 h more than 3 h: holds. (c) failed, as noted at 19:58. (d) **failed**: at 2 h Davies leads the plain wall by .060 and .076 but NSCBC by only .037 in December; and at 6 h there is no tie: it leads the plain
wall by .073 and .162 and NSCBC by .050 and .121. So sparse data do not favour the walls without a zone. In 12 pairs, three cases and four intervals, NSCBC is never ahead of Davies (level once, Gulf, 6 h). McDonald (2003) found the opposite in 2500 km.
Against the rule of 19:58 (error of the files alone): 2 h 1.349, 1.967, .861 for 1.40, 1.93, .86; 6 h 2.310, 2.811, 1.253 for 1.90, 2.87, 1.20. Five of six within .1: it passes, by the least it could. The miss is large (.41, December at 6 h): one velocity over 6 h serves that storm worse inside the domain than the files' mean error says. Not looked into yet.

**All seven evaluation cases prepared and checked; the first is run** (2026-12-30, 22:52). Files: 13 hours read, 146 files each of h1, h3, f1; moved files equal CONUS404 on the hour; the blended file halfway is the mean of the two hours; finite; velocities found lie inside the limits of the search (-11 to 35, -19 to 31 m/s). No land in any 64 x 64 domain; the nearest is 7 cells outside the wall (New England).
Second test of the files' rule written before any 3-hourly run of these cases (`theory/filecost7.py`, commit 83dd150 of the runs folder): a = 0.72 for all, right if five of seven come within .1 m/s.
Oregon winter: tuned Davies 1.257, plain wall 1.325, wind-aware NSCBC 1.409; Davies 3-hourly 1.387, hourly blended 1.321. Davies has the lowest error; NSCBC costs .152, more than 3-hourly data (.130): the first case in which a wall costs more than the interval. It keeps level for 6 h, then drifts, most in the outer cells (hour 12: 1.46 against .88), as in January.
The files' rule: expected 1.50, found 1.387: off by .12, a miss.
Why the rule missed December at 6 h (reading of the hourly errors, not a test): it has no memory. With 3-hourly data the error inside is cut back at every true file; with 6 h between them the domain, crossed in 2.4 h, fills with the files' error (added error over file error .85, against .61 at 3 h).

**Carolina summer: the characteristic wall stopped the model at 2.95 h** (2026-12-31, 01:05; `run_c4_e6_wind_h1`, `erf_MX`). Turbulence energy not finite at cell (0, 61, 12), on the west wall. Davies and the plain wall finished the same case.
Not the MYNN fault: no one-step spike, and the trouble is there from the first hour. At 1 h the wind across the west wall runs from -8 to +18 m/s within 5 cells of the outermost column, lowest 100 m; 10 cells in it is smooth. Grid-scale noise in the outermost cells over that 10 cells in: 8.0, against 1 to 7 at all other walls of the characteristic runs (`theory/wallnoise.py`); Davies and plain are smooth there at that hour.
This wall has almost no wind through it (mean 0.2 m/s), and the number of waves its matrix lets out jumps between 36 and 66 of 128 at the 10 min renewals, where the other three walls change by one or two (`theory/swing.py`).

How it counts, written before any repeat: the run is a failure of the characteristic wall in one of ten cases, whatever a repeat does, and the paper says so. Its scores are averaged over the cases it finished, paired with the other walls in those same cases; if a repeat finishes, its score is given beside that, marked as a second attempt. The scheme is not changed for the evaluation cases.
Tests of the cause, not scored: (A) the same run again with output every 10 min; (B) the same wall without the wind in its waves (`nscbc_modal_wind = false`: only waves faster than 20 m/s, whose direction the wind cannot turn). If slow waves whose direction is undecided are the cause, A roughens again at the west wall and B stays smooth there.

**Carolina summer, first tests of the cause** (2026-12-31, 01:15; `tools/diag6.sh`, `t/west6.py`, `theory/slowwaves.py`). (A) The repeat stopped at the same step, 3552: not chance. Noise across the west wall, outermost cell, every 10 min: 0.2 to 0.35 for 50 min, 0.99 at 60 min, back to 0.3, 1.2 at 120 min, 1.45 at 170 min; 10 cells in 0.14 to 0.20 throughout.
The wind in the worst cell of that wall: 5, 18 (60 min), 4, 11, 13, 46, 87 m/s at 170 min. (B) at 3 s stopped after 61 steps and says nothing: that form needs a quarter of the step, known from the calibration and overlooked here. Both are run again at 0.75 s, A too, so that the step itself can be ruled out.
From the driving data alone: in hours 0 to 3, 42 of the 128 waves at this wall are slower than 0.5 m/s; at the 39 other walls of the ten cases at most 15 (`slowwaves.py`, found after the failure, so an explanation and not a prediction). Its counts of leaving waves agree with those the model prints. The wind below 2 km blows against the wall's own mean in 23% of the cells there.

**Carolina summer, the cause** (2026-12-31, 01:35; `diag6b.out`, `run_dg_e6_modal_B`, `run_dg_e6_wind_A075`). As expected beforehand. At a quarter of the step (0.75 s) the characteristic wall fails again at the same time (10,590 s; 10,611 s at 3 s) after the same growth: largest wind across the west wall 18.5 m/s at 60 min, 13 at 150, 47 at 160, 88 at 170. So not the step.
Without the wind in its waves, and so without the waves slower than 20 m/s, the same wall at the same step stays smooth to the end of the test at 2.5 h: never over 5.1 m/s, noise 0.1 to 0.5. So the slow waves do it: at a wall with almost no wind through it their direction is undecided, and what is let out in one place and time comes in at another.
What the paper may say: a characteristic wall that counts the wind and its shear needs a wind through the wall; with 42 of 128 waves almost standing it failed, with up to 15 it did not (one case, no threshold claimed). Leaving the slow waves out cures this wall but costs a quarter of the step and gained nothing over the plain wall in the calibration.

**The seven evaluation cases, complete** (2026-12-31, 02:00; `c404/final.txt`, `c404/robust.py`, `c404/rainall.py`; `erf_MX`, files moved unless said). Wind error, middle, mean of hours 1 to 12, m/s.

| Case | Davies | Plain wall | Wind-aware NSCBC | Davies, 3-hourly | Davies, blended |
|---|---|---|---|---|---|
| Oregon winter | 1.257 | 1.325 | 1.409 | 1.387 | 1.321 |
| Oregon summer | .821 | .956 | .937 | 1.241 | .921 |
| west Gulf winter | 1.963 | 2.151 | 2.136 | 2.644 | 2.312 |
| west Gulf summer | 1.076 | 1.172 | 1.088 | 1.263 | 1.058 |
| Carolina winter | 1.372 | 1.490 | 1.557 | 1.853 | 1.586 |
| Carolina summer | .729 | .820 | stopped at 2.95 h | 1.197 | .687 |
| New England summer | 2.529 | 2.777 | 2.745 | 3.163 | 2.706 |

Differences, mean (95% range), paired t test. Seven new cases: plain - Davies +.135 (.076 to .193), p .0013; NSCBC - Davies +.142 (.066 to .218), p .005, n 6; 3-hourly - hourly +.428 (.237 to .620), p .0016; that less the worse wall +.255 (.056 to .454), p .022, n 6; blended - moved +.120 (-.007 to .248), p .06.
Ten cases: +.118 (.076 to .160); +.116 (.062 to .170), n 9; +.413 (.271 to .555); +.269 (.127 to .411), n 9; +.119 (.032 to .206), p .013. NSCBC - plain -.005 (-.045 to .036), n 9: level.
In parts of Davies' error: walls 9%, 3-hourly data 33%. In the outer 10 cells 33 to 35% and 65%. Temperature, vapour, both halves of the run: same signs; only vapour in the middle, plain - Davies, is not significant (+3%, p .06 in ten).

The four expectations of 2026-12-30, 20:56:
1. 3-hourly data costs Davies more than the worse other wall: **held** (p .022, six cases with all three walls; in five of six, not in Oregon winter). In the seventh the NSCBC run stopped, and there the choice of that wall costs the forecast.
2. Davies lowest in at least six of seven and ahead of each on average, significantly: **held** (six of six, and of the two that finished in the seventh).
3. NSCBC ahead by .05 or more in none: **held** (ahead in none).
4. Moved better on average, never worse by .05, a tie in slow weather: **held** (worse by .019 and .042, both in calm summer cases). Over the seven alone the average gain is just short of the 5% level (p .06). All of the gain is in the seven of ten cases with a mean wind over 14 m/s (.06 to .35, mean .18); in the three under 6 m/s +.004, -.019, -.042.

The files' rule (E3 = hypot(E1, .72 F), `theory/filecost7.py`): **failed**, 2 of 7 within .1 (needed 5); off by -.12 +.12 +.05 -.11 +.02 +.19 -.37. The added error follows the files' error (correlation .92 over 19 points, .90 over the ten 3-hourly ones), but their ratio runs from .51 to .98. A guide to which weather suffers, not a forecast of how much.

Rain, nine cases together (without Carolina summer): the walls differ by .03 or less in equitable threat score at 1 to 25 mm; 3-hourly data costs up to .06 at 1 to 10 mm and .24 at 25 mm (.70 to .46; January and New England), where the fractions skill score at 28 km falls from .96 to .80.
New England, 2009-08-23, is hurricane Bill: centre at 38.1 N 68.4 W at 00 UTC, 40.1 N 67.3 W at 06 UTC, 75 to 80 kt (NHC report AL032009, table 1), so it crossed the east of the domain during the run. Drawn by the generator, noticed only afterwards.

**A second pair of eyes on the draft, and what it changed** (2026-12-31, 02:05; review by an independent agent against the score files, each point recomputed: `t/rev.py`, `t/slowh.py`, `t/shift.py`).
- The walls do not differ mainly at outflow, as the draft's discussion had it: the inflow-only zone recovers nearly all of the zone's gain in the storms (.060 of .066, .083 of .081) and .055 of .086 in the Gulf.
- Slow waves: the 15 of the entry of 01:15 is a mean of hours 0 to 3. Hour by hour other walls reach more: west Gulf summer, east, 40 at hour 9 and 33 at hour 12, and that run finished. Carolina summer, west, has 40 to 44 for five hours on end, east as many later. So "likely cause", and the count is no sharp criterion. The test without slow waves ended at 2.5 h, before the failure; it is run again to 12 h (`tools/last.sh`; expected: it finishes).
- 25 mm of rain with 3-hourly data: the loss is January's (.83 to .13), not New England's (.80, .86).
- NSCBC against Davies by hour: level at hour 1 (ahead in six of nine), behind from hour 2, most at hour 7 (13%), 8% at hours 11 and 12.
- Temperature in the outer 10 cells: plain wall +48%, 3-hourly +50%, the interval worse in only four of ten. The interval beats the worse wall in 9, 9 and 10 of 10 for wind, temperature and vapour in the middle.
- On the nine cases all walls finished the interval costs 29% (33% over ten); on the seven with 2 to 5 h of air crossing time 31%, walls 8.6 and 9.6%. A change of wall equals stretching the interval from 1 h by 16 to 44 min.
- Moving the weather reaches beyond the driving columns only in December with 6-hourly data (a third of the value at a wall in the first gap) and in one 3-hourly gap of the west Gulf winter (16%). It may explain part of the miss of the files' rule in December at 6 h.
- Rain amount: Gulf and Oregon winter .91 and 1.01 of CONUS404's with the plain wall, .36 and .54 with Davies, .25 and .59 with NSCBC; over ten cases plain and Davies are the closer one in five each.

**The main runs repeated with one program** (2026-12-31, 06:46; 47 runs `run_m_*`, `erf_MX`, all finished; `c404/final.txt`, `t/recheck.py`). Against the runs of the older programs (49 scores replaced): mean change -.0001 m/s, largest .0045 (Gulf, repeat of tuned Davies), .0034 (Gulf, plain wall, 3-hourly) and .0022 (Gulf, NSCBC, 3-hourly); all others within .002.
Expected was agreement within .002: it holds in both storms and is missed by three Gulf runs. No test, sign or order changes; rain scores move by .015 at most. Every number in the paper now comes from one program. Three numbers in the draft's text changed in the last digit: full Davies within .005 (was .004), inflow only in the Gulf .06 better than no zone (was .05), repeats within .003 (was .002).

**The strong zone: no pressure hole, and a lower wind error than tuned Davies** (2026-12-31, 07:05; `run_m_<d j g>_strong_h1`, `theory/strong.txt`, `t/strongscore.py`, `t/ring.txt`). 10 cells, 7.5 s, all else as tuned Davies, hourly data.

| Case | Tuned Davies | Strong zone | Change | Rain amount, tuned / strong | Pressure in the outermost cell, tuned / strong, hPa |
|---|---|---|---|---|---|
| December | 1.204 | 1.136 | -5.6% | .85 / .78 | -.03 / -.08 |
| January | 1.660 | 1.537 | -7.4% | .99 / .92 | -.04 / -.34 |
| Gulf | .742 | .688 | -7.4% | .36 / .24 | -.01 / -.01 |

By the rule written before (a hole shows at 1 hPa) none shows; |hole| is within |rule| in 54 of 72. So on the port the claim that too strong a zone digs a hole has no support beyond August's program, and it leaves the paper.
Not expected: the strong zone is better in wind, temperature and vapour in all three. The gain reaches the centre (24 to 31 cells from the wall: -.05, -.15, -.03 m/s), so it is not only the rim. It costs rain: less in the middle in all three, and about half of tuned Davies' in the outermost cells at outflow (east 3.3 for 6.3 mm, 5.6 for 10.8). ETS lower in December, mixed in January, higher in the Gulf.
What this undoes: "tuned Davies is the best" (only of the three walls compared in ten cases), and the draft's advice to relax gently. It also widens the range of wall choice: from the strong zone to the worst wall .134, .209, .140 m/s, against .282, .623, .226 for the interval. Calibration had the two zones nearly level (other data, shorter runs, a smaller domain).
Why it may be so: the driving data are the answer here and exact every hour, so a firmer hold is rewarded; the 96 x 96 domain is worse for the same reason. With files that are wrong between the hours the gain should shrink.

Expectations, written before the runs of `tools/strong7.sh` (strong zone in the seven evaluation cases, hourly; in the three main cases, 3-hourly):
S1. Hourly, the strong zone has the lower wind error in at least six of seven, mean 3 to 8% below tuned Davies.
S2. 3-hourly, its gain is less than half of the hourly one, and within .03 m/s of zero in at least two of three.
S3. So going from hourly to 3-hourly data costs the strong zone more than tuned Davies in all three.
S4. Over ten cases the interval (tuned Davies) still costs more on average than the whole range of the four walls, strong zone to worst; it may not in Oregon winter and west Gulf summer.
S5. Rain in the middle: less than with tuned Davies in at least six of seven.
If S4 fails, the paper's first answer is weakened and will say so.

**Carolina summer without the slow waves, to 12 h** (2026-12-31, 07:24; `run_dg_e6_modal_12h`, 0.75 s step, `nscbc_modal_wind = false`; `t/west6.py`, `t/modal12.py`). As expected: it finishes. Noise across the west wall .09 to .50 at every hour, largest wind there 8.7 m/s; the wind-aware form had 88 m/s before it stopped at 2.95 h.
Wind error .809, between tuned Davies .729 and the plain wall .820; a diagnostic run, not in the scores. This form leaves out the wind and the slow waves together, so the test points at the two as a pair; "likely cause" stays in the paper. It costs a quarter of the step.

**The strong zone in ten more runs: S1, S3, S4, S5 held, S2 failed** (2026-12-31, 08:25; `strong7.out`, `t/s1to5.txt`, `t/range4.txt`, `c404/final.txt`; `erf_MX`, all ten finished). Wind error, middle, mean of hours 1 to 12, m/s, strong zone (10 cells, 7.5 s) and tuned Davies.

| Case | Strong, hourly | Tuned, hourly | Range of the four walls | 3-hourly less hourly (tuned) | Rain amount, strong / tuned |
|---|---|---|---|---|---|
| December | 1.136 | 1.204 | .134 | .283 | .78 / .85 |
| January | 1.537 | 1.660 | .208 | .623 | .92 / .99 |
| Gulf | .688 | .742 | .141 | .225 | .24 / .36 |
| Oregon winter | 1.162 | 1.257 | .247 | .130 | .42 / .54 |
| Oregon summer | .736 | .821 | .220 | .419 | 1.01 / 1.10 |
| west Gulf winter | 1.845 | 1.963 | .305 | .681 | 1.07 / 1.10 |
| west Gulf summer | 1.017 | 1.076 | .154 | .187 | .79 / 1.17 |
| Carolina winter | 1.277 | 1.372 | .280 | .480 | 1.11 / 1.21 |
| Carolina summer | .663 | .729 | .157 (NSCBC stopped) | .468 | .22 / .42 |
| New England summer | 2.349 | 2.529 | .428 | .634 | .92 / .95 |

3-hourly: strong 1.436, 2.229, 1.021; tuned 1.486, 2.283, .968 (December, January, Gulf).
S1 **held**: lower in seven of seven, 7.5% on average; ten cases -.094 (-.122 to -.067), p under .0001.
S2 **failed**: 3-hourly gain .050, .055, -.053 for .068, .123, .055 hourly. December keeps more than half, and none is within .03 of zero; in the Gulf the strong zone is the worse one.
S3 **held**: 3-hourly data cost it .300, .691, .333, tuned Davies .283, .623, .225.
S4 **held**: interval less range +.186 (+.071 to +.300), p .005, ten cases; +.172 (+.018 to +.327), p .034, seven new. The range is the larger one in Oregon winter; west Gulf summer is close (.033).
S5 **held**: less rain in seven of seven, and in all ten (17% less on average, 33 to 47% in the calm cases). Nearer to CONUS404's amount in three of ten, further in seven. ETS within .03 of tuned Davies at every threshold.
What changes in the paper: four walls instead of three. The interval costs 1.8 times the range from the best to the worst wall (.41 against .23 m/s; 33 against 18%), where giving up the gentle zone alone made it 3.5 times. The advice is a relaxation zone, strong if the data are frequent and trusted.

**Strong zone with 3-hourly data in the seven evaluation cases: expectations** (2026-12-31, 09:45, written before the runs of `tools/strong3h.sh`; asked for by the author, closes limit 5 of the draft). Known so far: strong less tuned -.050, -.054, +.053 m/s in December, January and the Gulf.
U1. The strong zone's gain is smaller than with hourly data in at least six of seven (the same as: 3-hourly data cost it more than tuned Davies).
U2. In the five cases with fast flow (Oregon winter, Oregon summer, west Gulf winter, Carolina winter, New England summer) it still has the lower wind error in at least four.
U3. In the two calm ones (west Gulf summer, Carolina summer) it is no better than tuned Davies, as in the Gulf.
U4. Measured with the strong zone instead of tuned Davies, the interval still costs more on average over ten cases than the range of the four walls, p under .05.
If U2 fails, the advice "strong if the data are frequent and trusted" stands and gets firmer; if U4 fails, the first answer holds for tuned Davies only and the paper says so. No further runs follow from this, whatever it shows.

**Strong zone with 3-hourly data in the seven evaluation cases: U1, U2, U4 held, U3 failed** (2026-12-31, 10:35; `strong3h.out`, `t/u1to4.txt`, `t/u_extra.txt`, `c404/final.txt`; `erf_MX`, all seven finished). Wind error, middle, mean of hours 1 to 12, m/s.

| Case | Strong, 3-hourly | Tuned, 3-hourly | Strong less tuned, 3-hourly (hourly) | Interval, strong / tuned |
|---|---|---|---|---|
| Oregon winter | 1.345 | 1.387 | -.041 (-.095) | .184 / .130 |
| Oregon summer | 1.093 | 1.241 | -.147 (-.086) | .358 / .419 |
| west Gulf winter | 2.568 | 2.644 | -.076 (-.118) | .723 / .681 |
| west Gulf summer | 1.332 | 1.263 | +.069 (-.059) | .315 / .187 |
| Carolina winter | 1.844 | 1.853 | -.009 (-.096) | .567 / .480 |
| Carolina summer | 1.175 | 1.197 | -.022 (-.066) | .512 / .468 |
| New England summer | 3.175 | 3.163 | +.012 (-.180) | .826 / .634 |

U1 **held**, at its limit: gain smaller than hourly in six of seven; in Oregon summer it grew.
U2 **held**, at its limit: ahead in four of the five fast cases (New England .012 behind).
U3 **failed**: behind in the west Gulf summer, .022 ahead in the Carolina summer.
U4 **held**: interval (strong) less the range of the four walls +.253 (+.135 to +.372), p .0009, ten cases, more in nine (not Oregon winter); seven new +.242 (+.081 to +.402), p .010.
Over ten cases, 3-hourly, strong less tuned -.027 (-.072 to +.019), p .22; the seven fast -.052, p .035. The interval costs the strong zone .481 (41%), 2.1 times the range, and .068 more than tuned Davies (p .012). Rain, 3-hourly: less than tuned in eight of ten, 10% less on average.
In the paper: the first answer holds with either zone; the advice is a strong zone for frequent and trusted data, else a gentle one. Limit 5 is gone. No further runs planned.

**Literature search closed** (2026-12-31; `theory/NOTES.md` 45 and 46 in the runs folder): three Scopus lists from the author, no work found that answers the question first. New in the draft: Yagi and Okamura 1978, Tian et al. 2004, Skamarock et al. 2018 (hourly and 3-hourly nearly equal in a domain five times wider with a coarser driving run) and others.

### Literature read in full, and a rival cause tested (2026-12-31, 14:30)

All papers in hand were read from first to last page. None answers the question first; the nearest are Ahrens and Leps (2021, idealized weather), T. Davies (2014, one storm in 960 km), Imberger et al. (2020) and Chikhar and Gauthier (2017), and in the last two the interval mattered more than the width of the zone, as here. No model run and no score changes.

**Correction.** Marbaix's measure of zone strength is N* = 2 K dx/c, not K dx/c. Tuned Davies is .25 at the wall and .21 in the first cell, at their best value of about .2; the strong zone is 3.0.

**Complex wave speeds** (`theory/complexwaves.py`). McDonald (2009) warns that strong shear makes the speeds of the modes complex. At the wall that failed (Carolina summer, west) none was complex at any hour; twelve other walls had 2 to 18 of 128 and their runs finished. So this is not the cause, and the undecided direction of the slow waves remains the likely one.

### What the first review round found (2026-12-31, 15:00 to 15:45)

Checked before it was taken over; numbers in `theory/review1.py`, `theory/big_ref.py`, `theory/edge_share.py`.
- **The reference decides the ranking of the schemes, not the first answer.** Scored against our own 96 x 96 run instead of CONUS404 (three cases), the strong zone is last in December and January and third in the Gulf, the characteristic scheme and the gentle zone are within .035 m/s; the interval still costs 1.7 to 4.6 times the range of the schemes.
- **The headline is clear for wind only.** Interval less range, share of the gentle zone's error: wind +15% (p .008), theta +4% (p .22), vapour +6% (p .08). In the outer ten cells the range (98%) exceeds the interval (65%), because of the strong zone: 37% without it.
- With 2-hourly data the interval and the range are about equal in two of three cases.
- 3-hourly data: the strong zone is .10 m/s ahead at the hours when files are given, .04 between, .16 behind in hours 1 and 2.
- The error of the filled files correlates .97 with that of the hourly run: part of figure 4 says only that vigorous weather has larger errors.
- Corrections to the method as written: winds are averaged from faces to centres and back; the share of filled values from beyond the driving columns is 14 and 17% at one boundary in December (6 h, first gap), not a third; the calibration held the domain's mass instead of using the outlet; water uses the classic WENO3, not WENO-Z; the sea temperature changes in the first hour only; the characteristic scheme takes its departures from driving data scaled to the start.
- Words from now on: boundary and LBC scheme for wall, specified for plain wall, gentle zone for tuned Davies.

### Three sets of runs asked for by the first review round (2026-12-31, 15:45; expectations written before any of them)

Eight reviewers read the draft (`paper/reviews/`, not public). Four sets of doubts can be settled by runs; the author chose three.

**1. The program.** The runs' own record says `0d5ac3555-dirty`, built 18:45; d709d0ada, named as the source, was committed at 19:29. `erf_RB` is built from the committed source. December, gentle zone, hourly (`run_rb_d_davies_h1`). Expected: the same scores to the last digit given.

**Outcome of 1** (15:47): as expected. December, gentle zone: 1.2041 m/s with the rebuilt program, 1.2039 with `erf_MX`; two runs of `erf_MX` itself differ as much (.0006 m/s rms at 1 h; the graphics card does not add in a fixed order). `theory/same.py`, `theory/rb_score.py`.

**2. The characteristic scheme with a matrix for every column.** Carolina summer was put down to the undecided direction of slow waves in weak wind. That is not the whole of it: the growth that ended the run is a smooth inward jet, 10 to 14 cells wide, where the driving wind blows inward at 1.0 to 1.3 m/s while the mean column, from which the one matrix of the boundary is made, has almost none (`theory/west_jet.py`); at 2.67 h that matrix gives about ten times the wind at the boundary that the local column's own would (`theory/local_matrix.py`). New option `erf.nscbc_modal_wind_width`: cells along the boundary averaged for the matrix of each column; 0, as before, one matrix for all. Used here: 1, the column's own driving data, so nothing is tuned. Program `erf_LM`; decks `..._loc_h1`.
- L1. Carolina summer runs to 12 h. If not, the explanation is wrong and the other nine are not run before the author has decided.
- L2. Over the cases that both finish, the wind error against CONUS404 changes by less than 0.05 m/s on average.
- L3. It is still not ahead of the gentle zone on average against CONUS404.
- L4. What it gains, it gains where the wind differs most along a boundary: the calm cases.

**L1 failed** (15:49, `run_m_e6_loc_h1`): with a matrix for every column Carolina summer stops at 1.54 h, sooner than with one (2.95 h), again at the western boundary at the lowest level. From column to column the matrix there lets out between 17 and 97 of the 128 waves. So the mean column is not the cause, and the other nine cases are not run with this form.
Test of the first explanation, the undecided direction of slow waves (15:50, written before it is run): `erf.nscbc_modal_wind_slow` = 0.5 m/s counts every wave that leaves more slowly than that as coming in, so that it takes the driving data; .5 is the dead band the scheme already has for its inflow (`nscbc_eps`), not a tuned number. If slow waves are the cause, Carolina summer gets past 3 h with it, with one matrix per boundary; a larger value (1, 2) should then do as well. If it stops all the same, the cause stays open and the paper says so. Tests are not scored.

**The slow waves are the cause** (16:00; `tools/slow_test.sh`, `theory/west_noise.py`, `run_dg_e6_slow_{0.5,1,2}`, `run_dg_e6_loc{,_slow_0.5}`). With waves slower than .5, 1 or 2 m/s counted as coming in, and one matrix per boundary, Carolina summer passes 3.24 h, where the test ends; the largest departure of the outermost column's wind below 2 km stays at 3.4 m/s or less at every output, against 15.6 at 1 h and 86 at 2.83 h without. The three limits give nearly the same numbers. A matrix for every column fails without the limit (1.54 h) and passes with it, but is rougher (up to 16 m/s once). So the scheme needs the limit and not local matrices; the latter are left out of the code (`patches/local_matrices_not_used.patch`). The mean column makes the last jet larger, but it is not what starts it.

**The characteristic scheme from here on: `nscbc_modal_wind_slow` = 0.5, one matrix per boundary** (`erf_NS`, decks `..._slow_...`). The limit came after one evaluation case had failed without it, and the paper must say so; its value was not tuned (.5 is `nscbc_eps`). Ten cases hourly, the main cases also every 2, 3 and 6 h. Expectations, written before these runs (16:05):
- C1. All ten reach 12 h.
- C2. Over the nine cases that finished before, the wind error against CONUS404 changes by less than .03 m/s on average.
- C3. It is not ahead of the gentle zone on average over the ten cases against CONUS404, and in none by .05 m/s or more.
In set 3 the characteristic scheme is this one (T4 stands as written).

**Outcome of the hourly runs** (17:32; `c404/final.py`, `theory/facts.py`): all three as expected.
- C1 holds: ten of ten reach 12 h. In Carolina summer the largest departure of the outermost column's wind below 2 km is 4.1 m/s over the 12 h.
- C2 holds: over the nine cases that finished without the limit, the wind error changes by -.001 m/s on average, at most .007 in one case. So the limit takes the failure away and leaves the rest alone.
- C3 holds: behind the gentle zone in all ten cases, by .105 m/s on average (.053 to .158); level with the specified scheme (-.012, -.051 to +.027, p .50).
With ten complete cases the range of the four schemes is .227 m/s (17.8%), the interval .413 (32.9%), the difference .186 (.071 to .301, p .005); the interval is larger in nine of ten.

**Is .5 a lucky value?** Four more runs with the limit at 1 m/s (Carolina summer) and 2 m/s (Carolina summer, December, Gulf), written at 17:40 before they are run. Expected: all reach 12 h and none changes the wind error by .03 m/s or more against the limit of .5.

**It is not** (21:05; `theory/limit.py`, `theory/west_noise.py`): as expected, all four reach 12 h. Change of the wind error against the limit of .5: Carolina summer -.0001 (1 m/s) and +.006 (2 m/s), December -.0007 and Gulf -.0017 (2 m/s). Largest departure of the outermost column's wind below 2 km in Carolina summer 4.3 m/s.

**The characteristic scheme with the limit at 2, 3 and 6 h** (20:42, main cases): 1.382, 1.516, 2.360 (December), 2.058, 2.335, 2.932 (January), .870, 1.012, 1.259 m/s (Gulf). Behind tuned Davies in all nine, by .006 to .121; the error grows with the interval as for the others.

**What the second review found about the failed run and about reflection** (20:20 to 20:25; `theory/{switch,reflect,tempwind}.py`, outputs in `t/`).
- Many slow waves are not enough to make the scheme fail: the eastern boundary of the west Gulf summer case has up to 42 of them, for 2 h, and ran without the limit. What is special about the failed boundary is a switch: the share of a low-level wind departure that the boundary gives back jumps between .01 (driving data) and .99 (copy of the inside) at 7 of the 17 renewals before the failure, at most 4 at any other boundary, never there with the limit.
- The scheme does let waves out. Linear test, 40 boundaries, share of the amplitude of the fastest internal wave that stays: plain wall .82, NSCBC .08, tuned Davies .09, strong zone .11; external wave .07, .12, .08, .07. So reflection of internal waves is not what limits these forecasts, and the zones absorb them as well.
- What a lasting departure does: 35 to 67% of a wind departure below 2 km stays at the boundary, and +1 K between 1 and 3 km drives .4 to 2.0 m/s of wind through it.
- Other corrections of that round: the result against CONUS404 is clear only between 3 and 10 km (`theory/layers10.py`); in squares the interval is 1.4 times the range over ten cases (`theory/squares.py`); for the amount of rain the scheme matters more than the interval, in nine of ten cases, and the strong zone's departure from CONUS404's rain is not significantly larger than tuned Davies' (`theory/rain10.py`); against our own 96 x 96 run NSCBC is .004 to .04 m/s ahead of tuned Davies in all three cases.

**3. The same model drives and scores** (`c404/truth.py`). CONUS404 (WRF) drives and scores the main test, which rewards a scheme that holds ERF close to it. Here ERF on 108 x 108 columns (gentle zone, hourly moved CONUS404 data) gives the driving data and the reference of the 64 x 64 runs; December, January, Gulf; gentle, strong, specified, characteristic; every 1 and 3 h, moved fields; same score, same cells.
- T1. 3-hourly instead of hourly data cost the gentle zone more wind error than the range of the four schemes with hourly data, in all three cases.
- T2. The specified scheme has a larger error than the gentle zone with hourly data in at least two of three.
- T3. The strong zone's lead over the gentle one is smaller than against CONUS404 in all three, and gone in at least one.
- T4. The characteristic scheme is not ahead of the gentle zone by 0.05 m/s or more in any.
All errors will be smaller than against CONUS404, since no difference between two models is in them.

**Outcome of set 3** (19:50; `c404/truth.py score d j g`, `t/truth_score.txt`, `theory/truth_hours.py`): all four as expected. Wind error, m/s:

| Case | Tuned Davies | Strong zone | Plain wall | NSCBC with the limit | The same four, 3-hourly | Range, hourly | Interval, tuned Davies |
|---|---|---|---|---|---|---|---|
| December | .727 | .731 | .759 | .785 | 1.197, 1.203, 1.222, 1.215 | .058 | .470 |
| January | .770 | .787 | .847 | .808 | 1.974, 1.914, 2.007, 1.998 | .077 | 1.203 |
| Gulf | .358 | .348 | .450 | .459 | .763, .854, .852, .809 | .112 | .405 |

- T1 holds: the interval costs tuned Davies 3.6 to 16 times the range of the four schemes, and the other three schemes 3.1 to 16 times. The same is found for temperature and vapour (2.5 times or more in every case with every scheme), where the score against CONUS404 gave no clear answer.
- T2 holds in all three. T3 holds: the strong zone is +.004, +.016, -.011 m/s from tuned Davies, against -.068, -.123, -.055 with CONUS404; gone in December and January. T4 holds: NSCBC is behind in all three, by .037 to .101.
- Why it is clearer: in squares, 3-hourly data add .95, 1.82 and .67 m/s here and .87, 1.57 and .62 against CONUS404, so the interval costs about the same; the difference between the two models hides part of it, and taking the zone away adds less here (.22 to .35) than against CONUS404 (.37 to .53).
- Limits of the test: three cases, and the larger run has tuned Davies at its own boundaries, 22 cells outside those of the small domain. Of the moved 3-hourly fields, 4% at the western and eastern boundary in December comes from beyond its columns in the first two gaps, nothing elsewhere (`theory/edge_share_tr.py`).

**4. The same-model test in all ten cases** (written 2026-12-31, 20:10, before any of these runs). The editor's review of draft 6 asks for it: the clearest result of the paper rests on three cases, two of them used for calibration. The seven evaluation cases get the same test (`tools/truth7_runs.sh`): a larger ERF run on 108 x 108 columns, then four schemes hourly and both zones 3-hourly, 49 runs, about 5 h. Nothing is changed in the settings. Two measures, both decided now: the plain difference of the 12-h mean errors, and the square root of the difference of their squares (range: of the largest and the smallest of the four).
- X1. 3-hourly instead of hourly data cost the gentle zone more than the range of the four schemes in at least six of the seven new cases, and on average over the ten (p < .05), in both measures.
- X2. Over the ten cases, the strong zone's error is within .03 m/s of the gentle zone's on average with hourly data.
- X3. The characteristic scheme is not ahead of the gentle zone on average over the ten, and in none by .05 m/s or more.
- X4. The specified scheme has a larger error than the gentle zone in at least six of the seven.
- X5. The strong zone makes less rain than the gentle zone in at least five of the seven; whether it is further from the reference's amount is open.
Known weakness: the larger run is itself driven by hourly moved fields, 22 cells outside the small domain, so in strong wind the reference between the hours resembles what the hourly runs are given, and their error is understated. The calm cases, where that air needs hours to arrive, are the check.

How the ten-case result will be worded, fixed at the advice of the statistics review before any of these runs was started (20:17): by the 95% interval of interval less range over the **seven new cases** (plain difference; squares reported beside it).
- Above zero: "the interval also had the larger effect without a difference between two models", with the mean, its interval and the ratio in both measures.
- Includes zero: "larger on average, but not significantly in the new cases", and no factor in the abstract.
- Mean zero or negative: "not confirmed without a difference between two models".
- Tests, corrected together (Holm): (a) interval less range in the seven new cases, (b) strong less gentle zone, hourly, ten cases, (c) the change of that lead from CONUS404 to ERF as the reference, (d) specified and characteristic less gentle zone. All else (3-hourly zones, layers, temperature, vapour, rain) is descriptive.
- The two zones with hourly data, ten cases: "equivalent within .05 m/s" only if the 90% interval of their difference lies inside +-.05; if one is ahead with a 95% interval off zero, that one is named; else "could not be determined".

**Outcome of the ten-case test** (2027-01-01, 02:06; all 49 runs reached 12 h; `c404/truth.py score`, `theory/{same10,tests10,layers10,rain10}.py`, outputs in `t/`). All five expectations hold.
- X1 holds: larger in seven of seven, in both measures. Ten cases: interval +.754 m/s (.508 to 1.000), range .140 (.068 to .213), difference +.614 (.385 to .842), p .0002; in squares 1.33 against .47, difference +.86 (.55 to 1.18). Ratio of the means 5.4 plain (1.9 to 15.7 by case), 2.8 in squares (1.5 to 5.2).
- Wording, by the rule: seven new cases +.615 (.344 to .886), p .0014, with Holm .006: above zero, so "the interval also had the larger effect without a difference between two models".
- X2 holds: strong less gentle -.011 (-.057 to +.034), p .59. 90% interval -.048 to +.026, inside +-.05, so by the rule "equivalent within .05 m/s" (narrowly; single cases -.155 to +.090). The lead against CONUS404 (.094) is .083 smaller here (.025 to .141), Holm .021.
- X3 holds: characteristic less gentle +.102 (.042 to .162), Holm .012; ahead in one case (west Gulf summer, .012).
- X4 holds: specified behind gentle in seven of seven; ten cases +.079 (.047 to .111), Holm .002.
- X5 holds: less rain with the strong zone in seven of seven (ten of ten; -14% of the gentle zone's, p .016). Further from the reference's amount in eight of ten, but on average 11 against 7%, p .38: not settled.
- Descriptive: larger in every case below .5 km, from .5 to 3 km and from 3 to 10 km (difference .58, .62, .61), for temperature (.145 against .026 K) and vapor (.164 against .024 g/kg). Rain amount: range .19, interval .16, no difference (p .29), unlike against CONUS404; correlation .84 to .66 with 3-hourly data, range of the schemes .07.
- Values from beyond the driving columns: on average over a gap up to 10.5% at a boundary (west Gulf, both seasons), all with 3-hourly data.

**5. Blended 3-hourly fields in the calm cases** (written 2027-01-01, 02:07, before these runs). In west Gulf summer the search finds 15 and 11 m/s for the first three hours, where the hourly data give 1 to 3 and 5: a false motion, which could make 3-hourly data look worse in calm weather than they are. Same-model test, gentle zone, 3-hourly data, blended, in the three calm cases (Gulf, west Gulf summer, Carolina summer; `run_tr_<case>_davies_f3`).
- Y1. With blended fields the interval still costs more than the range of the four schemes in all three cases.
- Y2. In west Gulf summer, blended 3-hourly fields are better than moved ones.
Outcome (02:27, `theory/calm.py`): both hold. Interval with blended fields .487, .302, .708 m/s (Gulf, west Gulf summer, Carolina summer; moved .405, .378, .609) against ranges of .112, .060, .048. West Gulf summer 1.192 blended, 1.267 moved.

**6. 3-hourly fields moved with the velocities of the hourly data** (written 2027-01-01, 02:21, before these runs). The statistics review of draft 7 found that the search often fails over 3 h: in 13 of 40 gaps against CONUS404 (17 of 40 with ERF) the velocity is more than 5 m/s from the mean of the three hourly ones, in January in all four gaps (e.g. 1 and -4 instead of 10 and 3 m/s). Part of the cost of the interval is then the fault of the filling. Ten runs, gentle zone, CONUS404 as source and reference, 3-hourly states, moved with the mean of the three hourly velocities of `c404/build_*.out` and `prep_*.out` (`c404/hvel.py`, folder `v3`, `run_m_<case>_davies_v3`). A user of 3-hourly data does not have these velocities, so this is a lower bound of what the interval costs with one velocity per gap.
- Z1. The interval still exceeds the range of the four schemes on average over the ten cases (p < .05); the review's estimate from the errors of the files is +.13 to +.14 m/s (.19 with the velocities found).
- Z2. The interval costs less than with the velocities found, on average and in January.
Outcome (03:24, `theory/hvel.py`): **Z1 fails**, Z2 holds. Interval with the hourly velocities .314 m/s (.192 to .437; 26%), .099 less than with the velocities found (p .016; January .29 less, west Gulf winter .23, Oregon summer .19). Less the range +.087 (-.012 to +.187), p .078, larger in 8 of 10; seven new +.084, p .24; above 3 km +.137, p .049, below it none. In squares +.16, p .066. So against CONUS404 about a quarter of the cost of 3-hourly data is the fault of the search for the velocity, and without it the interval is larger on average but not significantly. The review's estimate from the errors of the files (+.13 to +.14) was too high.

**7. The same with ERF as the source and the reference** (written 2027-01-01, 03:24, the first run just started, none scored). Ten runs, gentle zone, 3-hourly states of the larger run, moved with the mean of its three hourly velocities (folder `Tv3`, `run_tr_<case>_davies_v3`). The bound of the same-model test (hidden error of hourly filling: at most half of the growth of the squared error from 1 to 3 h against CONUS404) is taken here from the runs with the hourly velocities (`v3`), since the growth has to be that of one way of filling.
- Z3. The interval exceeds the range in at least eight of ten cases and on average (p < .05).
- Z4. It still does on average (p < .05) after the largest possible error of hourly filling is added to the runs with hourly data.
Outcome (2027-01-01, 04:20, `theory/thvel.py`): both hold. Interval with the hourly velocities .601 m/s (.395 to .806; 81%), .153 less than with the velocities found (p .008, all ten; January .51 less). Less the range +.460 (.275 to .646), p .0003, 10 of 10; seven new +.482, p .005; 4.3 times the range. With the bound the interval is still .346 (.204 to .487), less the range +.206 (.096 to .315), p .002, 10 of 10 (with the larger growth of the fields moved with the velocities found: +.128, p .023, 8 of 10). So part of the cost of 3-hourly data is the fault of the filling (about a fifth with ERF, a quarter against CONUS404); the rest exceeds the choice of scheme clearly when the reference is free of the difference between the two models, and not significantly against CONUS404 (section 6).
Checks asked for by the last review (04:40, `theory/hvel.py`, `thvel.py`). The bound rests on linear growth of the hidden squared error; with the hourly velocities this could not be tested (no 2-hourly runs with them; 1.1 to 1.9 times the growth of the existing 2-hourly runs, where linear would be 2). The excess stays significant up to a hidden share of .80 of the growth (.5 assumed), and positive in all ten up to .60. Against CONUS404 with the hourly velocities, calculated afterward: without the strong zone +.18 (.08 to .29), p .004; temperature and vapor no excess (-1 and +2% of the gentle zone's error).

## For the paper

**Draft, HIRLAM report 62** (for related work, at the claim it touches; decided 2026-12-30: no copy can be had): "McDonald (2004) reported a first multi-level implementation of transparent lateral boundaries in HIRLAM. Printed copies of this technical report are catalogued in Swedish libraries, but we could not obtain one. Its author later noted that those tests used the full primitive equations with a
constant advecting velocity, and showed in a linear model that neglecting vertical shear in this way makes the boundaries lose their transparency (McDonald 2009). The HIRLAM formulation has been described as 'of quality comparable to the Davies scheme' (Termonia and Voitus 2008, citing a personal communication from McDonald), without published scores. We therefore cannot
exclude that the report contains an earlier comparison with Davies relaxation." Sources: theory/NOTES.md 41, 42.

**Premise, draft 1** (2026-12-30, 19:06): `~/ERF-port-runs/paper/premise.md`. Walls or data, in a domain the weather crosses in 2 to 2.5 h in the storms and 15 h in the Gulf (`theory/crossing.py`)? August is how the question came up, not evidence for it. The question was settled after most answers were seen, so the first three cases are exploratory; predictions P1 to P5 are to be confirmed on new cases chosen by a rule. Awaits the author.

**Question, settled with the author on 2026-12-30, 19:16:** in a domain the weather crosses in a few hours, which costs more, the choice of wall scheme or the time between driving files; and does a characteristic wall do better than a well-set relaxation zone? "Data" means how often it arrives and how the gaps are filled; its accuracy is out of scope and held fixed (the same CONUS404 fields in every run).

**Scope, decided by the author on 2026-12-30:** the paper is about walls (lateral boundary conditions) for very small domains. Whether a small domain beats its driving data is a separate, larger question and is left out.

What can be claimed, as of 2026-12-30, 18:20, after the literature review (`lit/reports/`, "not found" is not "new"):

1. **A fair test of side walls in very small domains with real weather**: Davies in three forms, a plain wall with an outlet, a characteristic wall by modes; two data intervals, noise measured. That good schemes nearly tie and driving data dominates is known (Leps et al. 2019; Ahrens and Leps 2021), in idealized or larger domains; Leps et al. ask for tests at finer scales.
2. **What matters, in one unit**: data interval (hourly to 3-hourly) .23 to .62 m/s, choice of wall .04 to .10, form of Davies under .035: 2.6 to 7.7 times. Not explained by the crossing time.
3. **How too strong a zone fails**: dp = rho du W / (3 tau) at outflow, and the false rain it makes. The rain is known, this cause was not found. The water budget of the column is consistent with it (zone +65, sinking air -37, rain 41 mm in the first hour); write "consistent with", not "caused by". The factor W / (3 tau) is in Davies (1976). Do not write "cannot be repaired locally": Lanzilao and Meyers (2022) repair it in LES.
4. **Relaxation at inflow only against everywhere, all else equal**: the controlled test was not found; the idea is old.
5. **A characteristic wall from the vertical modes in the actual wind, in a 3-D nonhydrostatic moist model with real data**: the combination was not found. Credit Davies (1983) and Pearson (1974) for modes at the wall, McDonald (2009) for sheared wind. It runs and does not win.
6. **Moving the weather between driving files in three dimensions**, after Tudor and Termonia (2010). Better in all eight pairs on this test (two storms, two walls, two intervals), by .17 to .45 m/s, mostly 2 to 7 times the choice of wall (1.4 in January with 3-hourly blended data, where the wall matters most), with no extra data; nothing to gain in the driving files of the Gulf night (`c404/fileerr.txt`).

Not to be claimed: that NSCBC beats Davies, or is what makes a small domain without nesting work. Davies does that as well.

Still missing: more storms and regions, an answer independent of the driving data, filling crossed with wall on this test's columns (running), rain over land in the small domain, any run with real EDMF.

**Methods of the main test, for the paper** (from `c404/build.py`, `decks.py`, `score.py` and the input files).

- Data: CONUS404 (WRF, 4 km), 00 to 12 UTC on 2020-12-28, 2021-01-28 (ocean off Santa Barbara, centre row 438, column 118) and 2021-07-01 (Gulf, row 181, column 880; day picked by a rule, `c404/scan.py`, `pick.py`). The model's columns are CONUS404's own, so nothing is interpolated sideways and no wind is turned.
- Grid: 64 x 64 cells of 4037 m (Gulf 3960 m: 4 km over the map factor there), 64 levels, first layer 25 m, each 1.0625 times the last, top 18,969 m; flat sea. Step 3 s, implicit acoustic substeps, 12 h.
- Driving data: every hour, or hours 0 3 6 9 12 only, filled to a file every 5 min by moving the weather with one velocity per interval (`tools/move_frames.py`), linear in time between those. Hydrometeors enter with the air. The density in the files is that of dry air.
- Physics, the same in all runs: Morrison microphysics, RRTMGP radiation every 300 s, MYNN 2.5 boundary layer, Moeng surface fluxes, Coriolis; no cumulus scheme, no land model. WENOZ5 for wind and theta, WENO3 for moisture. Mass controller off.
- Walls: tuned Davies 5 cells, 90 s at the wall, weight (distance / width) squared, on wind, theta and vapour; outlet with time dx / c = 12.6 s (Gulf 12.4). Full Davies: density too, no outlet. Plain wall: driving data at the wall, same outlet. Wind-aware NSCBC: no zone, no outlet.
- Score: root mean square of the vector wind error below 10 km, weighted by layer depth, 10 or more cells from the walls, against CONUS404 each hour, mean of hours 1 to 12. Rain against CONUS404's own 12-h total: correlation, amount, CSI, ETS, FSS.
- Programs: `erf_CB` (sha256 795ec11a73f35e32), `erf_FD` for full Davies (ef48e662e55ed858), single precision, one 16 GB GPU, about 6 min a run.

**Where each number comes from** (all in `~/ERF-port-runs`; runs listed in `RUNS.md`).

| Claim | Runs | Script | Result file |
|---|---|---|---|
| 1, 2, 4, 5: the main table, data interval, inflow only, NSCBC | `run_c4_{d,j,g}_*` | `c404/score.py` | `c404/score_{d,j}_all_h{1,3}.txt`, `score_g_h1.txt`; `figs/c404_*.png` |
| 2: noise | `run_c4_d_{davies,wind}_h1_s1` | `c404/score.py`, `theory/repeat.py` | `c404/score_d_controls.txt` |
| 3: the pressure hole | `aug/run_davies`, `run_davies_nomass`, `run_96_davies_{aug,fl}` | `theory/east.py` to `east5.py`, `stiff.py`, `stiff2.py`, `zone_strength.py` | this log, "The rain at the east wall" |
| 3: the water budget | the same | `theory/vapour.py` | `theory/vapour.txt` |
| 6: moving the weather | `run_b3h_*`, `run_b3m_*`, `run_s2mv_*`; `run_c4_*_f1`, `_f3` | `b3/score.py`, `tools/move_frames.py`, `c404/blend.py` | this log |
| Related work | | | `lit/reports/Small box lateral boundary conditions.md`, `theory/NOTES.md` 1 to 42 |
