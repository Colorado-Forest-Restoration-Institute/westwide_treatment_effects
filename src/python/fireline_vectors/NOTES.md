# Fireline vectors from nested perimeters: research notes

Started 2026-09-15. Goal: derive a 10 m raster of fireline speed and direction
from nested IR perimeters (Pocket fire, `derived_data/daily_progression.gdb`).
No existing script was modified; everything new lives in this folder.

## TL;DR

- Perimeters observe only the **normal** rate of spread. Which way the fire
  travelled (the component *along* the front) is not in the data; every method
  supplies it through an assumption. This is the aperture problem from computer
  vision, and it's why the flow-direction raster looked wrong.
- Best candidate: **P3, inverse Huygens spread** ("fire-behaviour
  tomography"). Fit a smooth elliptical fire-behaviour field (rate of spread +
  heading) so that simulated spread reproduces each perimeter on time, then
  read arrows off the fitted model. Median direction error: steady wind
  44° → 6°, shifting wind 37° → 16°. Weakness: windless fire 14° against 6°.
- Perimeters alone can't separate anisotropy ("spreads faster toward NE") from
  heterogeneity ("fuel is faster in the NE"). A wind/slope heading prior broke
  the tie on synthetic fires, but on Mangum no prior improved the fit and
  priors would bias the planned analyses, so the product ships prior-free
  (section 10).
- FEM is a solver, not the missing ingredient. The textbook FEM formulation
  (Laplace interpolation) gave smoother arrows and worse arrival times.

## Write-ups

Illustrated pages written from these notes, published as Claude artifacts.
They are private: each link opens only for its owner (Anson) while signed in to
claude.ai. To give someone else access, share the page from claude.ai.

- [Which Way the Fire Went](https://claude.ai/artifact/2jesjxXesqZcTGhapfLQp5)
  (updated 2026-09-15): why the flow-direction raster looked wrong, and P0-P4
  compared on the synthetic fires and the Pocket fire (sections 1-5).
- [The Inverse Huygens Method](https://claude.ai/artifact/3jZSJivnwCNM9fxkadHLaF)
  (updated 2026-10-28): how P3 works, with a worked example and the Mangum
  fit (P3 in section 3, and section 9).
- [Wind, Circularity and the Mangum Fire](https://claude.ai/artifact/KN7Xb7MUwUnAf7m7wahfr4)
  (updated 2026-10-29): which heading priors are admissible, and the five
  matched fits on the Mangum fire (section 10).

## Setup

- Input: `Daily_Progression_countdown` (polygonToRaster.py), 1751 x 1537 cells
  at 10 m, 17 non-empty perimeters 2026-06-23 .. 07-12, 111 km².
- Environment: `arcgispro-py3` (numpy 1.22, scipy 1.7, GDAL 3.7, torch 2.7 CPU).
  `KMP_DUPLICATE_LIB_OK=TRUE` is needed for torch there (duplicate OpenMP).
- `export_inputs.py` pulls the rasters out of the .gdb with GDAL, so no arcpy
  and no schema locks.

## 1. Diagnosis of the flow-direction attempt

Plotted the gradient bearing of `Daily_Progression_momentOfBurn_edt`:
straight-edged wedges of constant bearing, abrupt flips along lines unrelated
to the fire, and a new fan at every stair-step corner of the rasterized
perimeter. Two separate causes:

1. **Seams.** `interpolateMomentOfBurn.py` is signed-distance shape
   interpolation (T = t0 + dt * d_in / (d_in + d_out)). Each Euclidean
   distance field has a gradient discontinuity along its medial axis, and the
   blend inherits both. Euclidean distance also cuts across unburned bays.
2. **Bias.** Even a perfectly smooth arrival-time surface has its gradient
   perpendicular to the front. On the synthetic steady-wind fire, a 50 m
   Gaussian-derivative gradient cut neighbour-to-neighbour turning from 3.3° to
   0.8° but left median direction error at 44°. Smoothing fixes (1), not (2).

Also checked `inverse_Eikonal.py`: despite the name, it's Laplacian-smoothed
surface fitting (data + smoothness terms); there's no eikonal physics, so it
carries the same bias.

## 2. Key ideas (how the search got reframed)

- **Aperture problem.** Write the front velocity as v = F·n + τ·t (normal
  ROS F along the front normal n, slide τ along the tangent t). F is
  observable from perimeter timing; τ is not. Candidates differ only in how
  they choose τ (and how they interpolate T):
  - gradient methods: τ = 0
  - slip closure: τ makes the field smooth
  - inverse Huygens: τ implied by a smooth elliptical fire-behaviour field
  - registration: τ minimizes total motion of a smooth deformation
- **Anisotropy vs heterogeneity is not identifiable** from one interval.
  Evidence: P3 with a 300 m parameter grid gave 30° (40 iterations) → 33°
  (150 iterations) while the perimeter fit *improved* (rms 0.018 → 0.013).
  With a 1 km grid the same fire gave 14°.
- **Scale is a model parameter.** The "fractal fireline" insight works best as
  the resolution of the fitted fields (P3 grid spacing, P4 kernel width), not
  as post-smoothing. Detail below that scale becomes misfit instead of steering
  arrows.

## 3. Candidates

### P0: current method (baseline) - `methods_basic.edt_blend_T`, `gradient_field`
Re-implemented without arcpy. Best arrival timing overall; best direction on
the windless fire; worst direction on both wind-driven fires.

### P1: harmonic interpolation - `methods_basic.harmonic`
*From:* potential flow / heat conduction, the canonical FEM problem.
*Why tried:* most literal "apply FEM": ∇²u = 0 with u = 0 on the earlier and
u = 1 on the later perimeter; no seams. It's the smooth relative of the EDT blend.
*Result:* direction 40° (vs 44°); timing worse on all fires (2.87 h vs 1.33 h
steady wind). Laplace distributes growth by geometry, so a lobe that burned
progressively is squeezed into the end of the interval (Pocket p90 path speed
4,400 m/h vs 97 m/h for EDT). **Drop.**

### P2: slip closure - `methods_basic.slip_closure`
*From:* Horn & Schunck (1981) optical flow.
*Why tried:* classical fix for the aperture problem once it was identified.
Keep F·n from P1, solve one SPD linear system per interval for τ minimizing
Σ|v_i − v_j|² + (h/ℓ)² Σ τ².
*Result:* 44° → 36° (steady), 37° → 31° (shifting), but 6° → 12° (windless):
smoothness invents slide. **Drop.**

### P3: inverse Huygens - `methods_huygens.huygens_inverse`  ← recommended
*From:* seismic travel-time tomography (adjoint-state method; Sei & Symes 1994,
Leung & Qian 2006) + Anderson/Richards fire ellipse.
*Why tried:* smoothness priors can't tell head from flank; a fire ellipse can.
Fit the spread process instead of interpolating isochrones.
*Model:* slowness in travel direction u: `s = exp(-a(x)) * (1 - u·β(x))`
(focal ellipse; a Randers metric). Head ROS `e^a/(1-|β|)` along β, backing
`e^a/(1+|β|)`. a on a grid of spacing `ell`, β on `ell_aniso`, bilinear.
*Fit per interval:* multi-source Dijkstra on a 16-direction grid graph from
the earlier perimeter → arrival times. Loss = Huber(arrival at cells just
outside the later perimeter − t1) + hinge(anything inside arriving after t1)
+ smoothness + anisotropy penalty. Exact gradient: subtree sums of misfit over
the shortest-path tree (discrete adjoint) → chain rule to grid parameters.
L-BFGS, coarse-to-fine (4x, 2x, 1x spacing). Post-fit, times are stretched
along each ray so the later perimeter is honoured exactly.
*Arrows:* ray direction from the metric, `u = β + λ n`,
`λ = -(β·n) + sqrt((β·n)² + 1 - |β|²)`, speed `1/(∇T·u)`.
*Wrong turns:* (1) a 300 m grid overfit (see §2). (2) Tree-edge directions snap
to 22.5° stencil steps; switching to the metric formula improved steady-wind
error from 14° to 10° (1 km grid).
*Prior:* optional per-interval `(β_east, β_north)` rasters; the anisotropy
penalty pulls toward them. Test prior = true heading + 15° bias + 20° smooth
noise, eccentricity x0.8 (32° off on its own on steady wind): 7°/17°
(steady), 16°/50° (shifting). Bad prior (45° bias, 30° noise; 58-65° off
alone): about 20° / 24° (tree-direction version), still better than all
normal-direction methods.
*Cost:* 35-90 s per 360k-cell synthetic fire; Pocket 10-14 min.

### P4: diffeomorphic registration - `methods_registration.registration`
*From:* computational anatomy (LDDMM / varifold curve matching).
*Why tried:* "earlier perimeter deforms smoothly into the next" is exactly what
registration computes; non-crossing flow lines, single scale knob.
*How:* one stationary velocity field per interval (Gaussian-smoothed grid,
σ = 300 m), RK2 flow of boundary points; symmetric signed-distance loss
(forward: earlier → later; backward: later → earlier) + small kinetic penalty;
torch L-BFGS coarse-to-fine. Arrival time = how long the backward flow takes
to enter the earlier burned area.
*Result:* 8.6° median steady wind but 43° p90; 33° on the windless fire
(prefers translating whole regions). More iterations didn't help. **Specialist.**

## 4. Synthetic benchmark (`synth.py`, `bench_final.py`)

Truth simulated at 5 m with a 16-direction anisotropic Huygens graph model,
observed as 10 m rasters labelled by first containing perimeter (4 perimeters,
24 h apart). Truth arrows = the path each point on the front actually took,
vector-averaged to 50 m. All outputs vector-smoothed at 50 m before scoring;
cells inside perimeter 1 excluded.

- `ellipse` (steady wind): focal-ellipse spread, NE heading, LB ≈ 1.7, fine fuel noise.
- `complex` (shifting wind): **egg-shaped** (non-ellipse) spread so P3 isn't
  graded on its own assumptions; heading meanders ±35° and swings 60° → 15° →
  110° by day; patchy ROS; lake; ridge with a gap.
- `isotropic` (no wind): patchy ROS + fast canyon.

Direction error vs truth path, median / p90 (°), and arrival-time RMSE (h):

| Method | Steady | Shifting | No wind | T steady | T shifting | T no wind |
|---|---|---|---|---|---|---|
| P0 current (EDT blend, raw gradient) | 43.9 / 60 | 37.0 / 63 | **6.0** / 20 | **1.33** | **3.41** | **2.02** |
| P0 EDT blend, 50 m gradient | 43.9 / 59 | 36.5 / 61 | 6.5 / 18 | 1.33 | 3.41 | 2.02 |
| P1 harmonic | 40.0 / 57 | 34.9 / 59 | 7.9 / 22 | 2.87 | 4.28 | 3.65 |
| P2 harmonic + slip 400 m | 36.3 / 56 | 30.7 / 56 | 11.6 / 30 | 2.87 | 4.28 | 3.65 |
| P3 inverse Huygens 1 km | 10.1 / 31 | 21.8 / 84 | 15.2 / 38 | 1.49 | 3.63 | 2.21 |
| P3 inverse Huygens 500 m / 1.5 km | **6.2** / 15 | 16.4 / 58 | 14.1 / 36 | 1.82 | 4.03 | 2.84 |
| P3 + imperfect heading prior | 7.1 / 17 | **16.0** / 50 | 13.3 / 35 | 1.96 | 3.94 | 2.85 |
| P4 registration 300 m | 8.6 / 43 | 22.5 / 81 | 33.1 / 67 | 1.53 | 3.89 | 2.41 |

Caveat: synthetic fires have no suppression lines, spotting, mapping error, or
00:00 timestamp assumption.

## 5. Pocket fire (`run_pocket.py`, `plot_pocket.py`)

- No truth; compared methods against each other (median angle between 50 m
  smoothed arrows, cells outside perimeter 1): gradient-family methods agree
  within 2-18°; P3 (500 m/1.5 km) vs them 33-35°; P4 vs them 29-40°; P3 vs P4
  37-42°. The direction answer on a real fire is prior-dominated.
- P3 misfit (cell-weighted RMS, fraction of interval): 1 km 0.26,
  500 m/1.5 km 0.22, 250 m/1 km 0.17, versus 0.01-0.05 on synthetic fires. Likely:
  fronts that stopped (suppression/fuel breaks), spotting, perimeter error,
  00:00 timestamps.
- Scale matters on Pocket: the 250 m/1 km run sits 26° from the current method
  (vs 33° for 500 m/1.5 km) and 16° from the 500 m run.
- P3 500 m/1.5 km: eccentricity median 0.64 (LB ≈ 1.3), never saturated;
  median path speed ≈ 53 m/h (EDT ≈ 45 m/h); p90 head ROS ≈ 1 km/h.
- Runtimes: EDT/harmonic/slip < 1 min; P4 5 min; P3 10-14 min.

## 6. Where FEM fits

FEM solves PDEs on irregular domains; it doesn't supply the missing
tangential information. Useful roles once a model exists:
1. Mesh the vector perimeters (element size = observation scale): no pixel
   stair-steps, one gradient per linear element.
2. Replace Dijkstra in P3's forward solve with an FE / fast-marching
   anisotropic eikonal solver (removes grid-direction bias).
3. PDE-constrained optimization frameworks (FEniCS + dolfin-adjoint, Firedrake)
   automate P3's adjoint gradient.

## 7. Next steps (by expected payoff)

Written 2026-09-15, before sections 9-12. Item 1 is superseded by section 10
(no heading prior). The current open list is in this folder's README.

1. Heading prior for Pocket from WindNinja + slope (Rothermel-style vector
   sum); rerun P3. (`windninja_trend.py` references
   `ArcGIS/Projects/az_map/WindNinja/full_run`, not present on this machine.)
2. Let fronts stop: one-sided misfit on segments flagged as contained/no growth.
3. Hybrid product: EDT blend for arrival time, P3 for direction.
4. Uncertainty maps: ensemble over priors/scales.
5. Hold-out validation on a fire with sub-daily perimeters or VIIRS/GOES detections.
6. Couple consecutive intervals with a heading-continuity penalty.

## 8. Reproduce

```
python export_inputs.py D:\work\fv          # arcgispro-py3
cd D:\work\fv
python run_pocket.py edt
python run_pocket.py huygens ell=500 ell_aniso=1500
set KMP_DUPLICATE_LIB_OK=TRUE && python run_pocket.py registration sigma_v=300
python plot_pocket.py
python synth.py                              # simulate synthetic truths (~1 min each)
python bench_final.py ellipse                # also: complex, isotropic
python bench_prior.py complex 15 20 0.8 ell=500 ell_aniso=1500 lam_aniso=0.0002
```

## 9. Mangum testbed (2026-10-28)

The kaibab project (AZ case study, Mangum fire, N. Kaibab, June 2020) is the
only fire available with BOTH nested IR perimeters and WindNinja wind. Pocket
has perimeters but no wind, and the two fires are ~150 km apart with no
overlap, so Mangum is where any wind work has to happen.

Inputs: `raw/irPerimsTimed.tif` (countdown, same convention as this repo),
`raw/dem_roi.tif` (2 m), `wind_out/interval_<j>/wind_field_<n>.tif`.

- **Band convention, verified against the data:** `u`/`v` is the vector the
  wind blows TOWARD; `dir` is meteorological (the direction it blows FROM),
  median agreement 0.6 deg. Using `dir` would flip every arrow 180 deg.
- **Interval mapping:** kaibab interval j == this repo's annulus 18 - j
  (interval_3 = last perimeter, interval_17 = interior of the first). Verified
  empirically from each folder's `mob` range, not inferred from the R code.
- Wind is attached to each cell at ITS OWN moment of burn (nearest wind field
  in time), using the kaibab EDT moment-of-burn raster - deliberately NOT our
  fitted arrival times, so the covariate does not depend on the model.
- `mangum_prep.py`. Grid 1738 x 1913 at 25 m, 15 perimeters, 289 km2,
  100% wind coverage.

**Gotcha:** gdal.Warp with NaN as nodata treats NaN pixels as VALID, so
bilinear resampling propagates NaN into nearly every output cell. The wind
fields are mostly nodata (each masked to one thin annulus), so this silently
produced 0% coverage. Fixed by dropping the warp and sampling the source grid
by direct nearest-cell indexing.

### Blind test: does the model recover wind it never saw?
Fitted prior-free, then compared the fitted heading against measured wind.
Controls: the current method's front normal, and a permutation null that
re-scores each interval's heading against every OTHER interval's wind.

| | matched | shuffled null | p |
|---|---|---|---|
| P3 fitted heading vs wind | 47.2 deg | 73.9 | 0.017 |
| P0 front normal vs wind | 75.7 deg | 83.3 | 0.108 |
| P3, high-growth intervals only | 46.4 deg | 72.7 | 0.007 |

Per-cell medians: P3 52 deg, P0 78 deg. So the method recovers real,
time-specific wind information from perimeter shape alone. P0 does not clear
the null.

**Open failure mode: thin annuli.** Three thin early annuli (idx 2, 3, 11) put
the fitted heading 135-172 deg from the wind; one is nearly reversed. Not yet
investigated. It matters more after section 11, because more frequent
perimeters make every annulus thinner.

## 10. Causal design: which priors are admissible (2026-10-28)

Driven by a key constraint from AC: the project will eventually estimate
effects (wind speed, and ultimately FUEL TREATMENT) on fireline speed. Any
input consumed by the estimator cannot be cleanly used as the exposure in the
downstream model.

The prior enters only through `beta`, but every reported speed runs through
`beta` (`path = e^a/(1-u.beta)`, `head = e^a/(1-|beta|)`), so a prior whose
MAGNITUDE comes from wind speed makes the speed estimate a function of wind
speed.

Four modes implemented (`mangum_priors.py`, `prior_mode` in
`methods_huygens.py`): `none`, `slope` (terrain only), `winddir` (wind
direction + slope, FIXED wind weight so speed never enters the direction), and
`full` (wind direction + speed-derived eccentricity).

Direction-only priors required a new penalty. Pulling toward a full prior is
per-component; pulling toward a DIRECTION while leaving magnitude free couples
the components:

```
full:       lam * |b - b_prior|^2
direction:  lam * |b - (b.h)h|^2  +  lam * min(0, b.h)^2
```
Only the component across the prior heading is penalised; the hinge stops the
optimiser satisfying it by pointing backwards. A zero-length prior vector
degrades to the isotropy pull, so calm/flat cells need no special casing.
All three modes gradient-checked against finite differences (max rel err 5e-6).

### Results (five matched fits, `mangum_cases.py`, `mangum_circularity.py`)

| mode | misfit | ecc | heading vs wind | speed effect, between-day |
|---|---|---|---|---|
| none_weak | 0.190 | 0.63 | 52.0 | +9.9%/m/s |
| none | **0.188** | 0.59 | 51.5 | +9.3% |
| slope | 0.190 | 0.59 | 53.0 | +10.0% |
| winddir | 0.191 | 0.61 | 48.3 | +8.9% |
| full | 0.190 | **0.74** | **34.7** | +8.0% |

**The circularity lands on direction, not speed.** Speed estimates barely move
(9.3% -> 8.0%): the perimeters pin how far the fire got, so forcing more
anisotropy just makes the fit lower `a`, leaving observable advance unchanged.
Heading moves a lot (51.5 -> 34.7 deg), because heading is exactly what the
perimeters leave under-determined. General rule: **circularity threatens the
outputs the data does not already constrain.**

Caveats: the speed estimate may be stable partly because there is little wind
signal to distort; a stronger true effect could be contaminated more. The
`full` mode's eccentricity comes from Alexander's L/B relation, which assumes
10 m winds, but the WindNinja fields are 20 ft winds (section 12). That only
affects `full`. Wind-derived eccentricity (median 0.86, L/B about 2.0) is far
more anisotropic than the perimeters support (fitted about 0.6, L/B about 1.3).

**No prior improves the fit** (0.188 -> 0.190/0.191). So the practical case for
a prior fails before the causal argument is even needed. Ship prior-free.

**Which prior is dangerous depends on the estimand:**

| prior | for "wind speed -> speed" | for "treatment -> speed" |
|---|---|---|
| slope | safe | safe (treatment doesn't move terrain) |
| wind | problematic | tolerable with flexible adjustment |
| fuels / LANDFIRE | fine | **forbidden** - treatment IS a fuels change |

Both analyses are planned, so the intersection is "no prior", agreeing with
the misfit.

If wind IS in the estimator it MUST be a covariate downstream (the artifact is
a deterministic function of the measured wind, so conditioning on that same
measured wind absorbs it exactly). But that forces adjustment, removing the
freedom to decide on causal grounds - and thinning opens canopy, which raises
midflame wind, making wind a potential MEDIATOR of the treatment effect.
Answered 2026-12-16 (section 12): the runs used one static vegetation class
(`vegetation = trees`), so the modelled wind does not respond to treatment and
adjusting for it cannot block a canopy-opening pathway.

Wind can still be a CONFOUNDER: treatments are placed by access and terrain,
and terrain shapes local wind. That is a reason to adjust for wind whatever
the estimator reads.

**Power warning.** The wind effect is not measurable on one fire: +9.3%/m/s
between days, 95% CI -27% to +32% over 11 intervals; indistinguishable from
zero within days in every mode. Daily averaging smooths away the hours when
fires run.

## 11. Treatment resolvability (in progress)

Scope (AC, 2026-10-29): this work only has to deliver a rate-of-spread
estimate fit to serve as the response in the treatment model; AC builds that
model. "Fit to serve" means four things:
1. Nothing on the model's right-hand side went into the estimate (section 10:
   prior-free).
2. The right response: `exp(a)` or `F`, not path speed.
3. Estimation error not correlated with the regressors. Untested; a hold-out
   check stratified by wind speed and by treatment would show it.
4. Fine enough resolution to see treatment units (this section).

The threat to the treatment estimand is not circularity but ATTENUATION. `a`
lives on a 500 m control grid; treatment units are often a few hundred metres,
so a treated patch is partly smoothed into its surroundings before any
statistics run. The dossier's scale trap cuts both ways: fine grids overfit the
anisotropy/heterogeneity ambiguity, coarse grids erase the treatment signal.

`treat_resolve.py` plants squares of known half-rate fuel (100/200/400/800 m)
in a synthetic fire, observes it as perimeters only, fits at several `ell`, and
measures what fraction of the true slowdown survives.

**First attempt was broken** - recovery >100% and non-monotonic in both patch
size and `ell`. Cause: `F` is fitted per interval, so an unmatched comparison
ring can sit in a different annulus and measure that jump instead of the
treatment. Also far too few patches (n=3-7 per size) against background fuel
noise of comparable size. Note the truth-vs-truth "control" is tautological
(ratio of a quantity to itself) - it validates plumbing and patch location
only, not the comparison design.

Redesign: one simulation per patch size so patches can be packed densely;
treated-vs-ring contrast with ANNULUS FIXED EFFECTS; bootstrap over whole
patches; calibrated by the identical contrast on the known true rate field.
Two responses: `F` (per-cell normal ROS) and `exp(a)` (isotropic baseline).

**Second bug, found after the redesign.** `synth.scenario("ellipse")` builds
its intervals as `[p] * 4` - the SAME dict object four times - so a loop
mutating `p["S"]` applied the treatment multiplier FOUR times (0.5^4 = 1/16)
while the comparison used 1/2. This produced ~200% recoveries. Fixed by
building fresh per-interval dicts. Nothing else mutates those dicts, so no
earlier benchmark is affected, but it is a live trap for anyone extending
`synth.py`.

**Third error, conceptual.** Contrasting fitted `F` against the MATERIAL rate
`trueS` compares different things: `F` is emergent geometry, and a slow patch
also deflects the front around itself. Now `F` is compared against a true `F`
derived from the simulated arrival times the same way the fitted one is
derived; `trueS` is kept as the comparator for `exp(a)`, where it is correct.
Note the truth-vs-truth "control" is tautological - it validates plumbing and
patch location only.

### Results: recovery of a known 2x slowdown (response `exp(a)`)

| unit size | ell 200 m | ell 500 m | ell 1000 m |
|---|---|---|---|
| 100 m | -3% | -1% | 0% |
| 200 m | 2% | 1% | 0% |
| 400 m | 39% | 25% | 14% |
| 800 m | 49% | 48% | 28% |

- Units below ~400 m across are invisible: recovery statistically zero.
- Finer `ell` always recovers more. Even at best, ~50% - so any treatment
  coefficient from this product is attenuated roughly twofold.
- `exp(a)` is the better response than `F`: same point estimates, far tighter
  intervals (400 m: base 39% [18,61] vs F 32% [-37,102]).

**Wrong-sign warning.** Sweeping the distance to the untreated comparison
cells (`treat_ring_sweep.py`): for unresolvable patches (100-200 m) with
controls 600-1500 m away, recovery comes back at -38% with a CI excluding
zero - a confidently WRONG-SIGNED result. Near controls get smoothed together
with the patch and correctly return ~0; distant controls pick up background
spatial variation and report it as treatment effect. Caveat: patch spacing
scales with patch size in this design, so the distance bands are not strictly
comparable across rows - treat as directional.

### Finer grid is not a free win

| scenario | ell 500 / aniso 1500 | ell 200 / aniso 1500 |
|---|---|---|
| ellipse  | dir 6.7 deg, T 1.82 h, ROS 0.39 | dir 11.8, T 2.54, ROS 0.46 |
| complex  | dir 18.1, T 4.03, ROS 0.56 | dir 21.1, T 4.40, ROS 0.66 |
| isotropic| dir 14.7, T 2.84, ROS 0.40 | dir 14.3, T 3.75, ROS 0.52 |

A genuine bias-variance trade: finer `ell` reduces attenuation and degrades
global accuracy. For a RESPONSE variable the trade still leans finer, since
random error in the response inflates standard errors while attenuation biases
the coefficient toward zero - but it only moves recovery from a quarter to
under half.

### Perimeter cadence is the dominant lever (`treat_cadence.py`)

Same fire, same patches, same machinery; only the observation frequency
varies. 400 m units:

| perimeters | ell 200 m | ell 500 m |
|---|---|---|
| 4  (every 24.0 h) | 39% [17,57] | 25% [6,46] |
| 8  (every 10.3 h) | 51% [37,68] | 36% [24,48] |
| 16 (every 4.8 h)  | **72% [66,77]** | 54% [47,60] |

Cadence is worth roughly twice what grid spacing is worth (+33 pts going
24h->4.8h at fixed `ell`, vs +14-18 pts going 500->200 m at fixed cadence),
and it tightens the intervals sharply as well. The two are complementary.

**Implication:** the binding constraint is how often the fire was observed,
not the estimator. A 400 m unit is far smaller than one day's advance - the
fire crosses it between observations, so daily perimeters barely record it.
Fire SELECTION (multiple IR flights per day, or fusing VIIRS/GOES detections)
buys more than any amount of estimator tuning.

**Caveats:** one synthetic fire, one patch size for the cadence test, one true
multiplier, and synthetic perimeters are error-free. Real sub-daily perimeters
are noisier, and denser perimeters mean thinner annuli - the known failure mode
from section 9. The gain is probably optimistic.

### Spec implied for the ROS product
- Prior-free (section 10).
- `exp(a)` as the response, not path speed; `F` if a per-cell value is needed.
- `ell` 200-500 m depending on whether bias or variance matters more; state
  which was used.
- Publish the attenuation factor alongside the raster, from this experiment,
  so downstream coefficients can be corrected or at least bounded.
- Expect ~25-40% recovery at 400 m units on daily perimeters; ~70% at ~5 h.

## 12. WindNinja runs behind `kaibab/wind_out` (recovered 2026-12-16)

Found on the laptop in WSL (Ubuntu-22.04), at
`~/common/Documents/az_case_study/windninja_data/`. The run script and config
are now in `src/windninja/`, whose README has the details.

- WindNinja was built from source (github.com/firelab/windninja) in WSL and
  run with `WindNinja_cli`, one day at a time for 11-30 June 2020.
- Point initialization from one RAWS station, QWSA3 (QBMA3 and QFSA3 were
  downloaded but commented out), with diurnal winds and non-neutral
  stability. 100 m mesh, 30-minute steps.
- **Output height is 20 ft, not 10 m.** Convert before using any 10 m
  relationship, such as Alexander's L/B.
- **Vegetation is one static class (`trees`).** The modelled wind does not
  change with treatment, which answers the mediator question in section 10.
- With one station, the station sets the timing and the overall speed and
  direction; spatial variation comes only from how WindNinja routes that wind
  over the terrain.
- **Speeds are probably mph, not m/s** (found 2026-12-16). The config doesn't
  set `output_speed_units`, and WindNinja's default is mph. Everything here
  that reads the Mangum wind as m/s (`mangum_prep.py`, the per-m/s effects in
  section 10, `MIN_SPEED` in `mangum_blind_check.py`) may be off by a factor
  of 2.24. Directions are unaffected. Not yet confirmed against the QWSA3
  station file on the laptop.
- Pocket now has its own wind, from hourly HRRR, in m/s:
  `derived_data/windninja/pocket/` (see `src/windninja/README.md`).
- Left on the laptop: the input DEM (`dem_windninja.tif`, 163 MB, in WSL), the
  raw shapefile output (`out/`, already converted to `kaibab/wind_out`), and a
  copy of the files, including the three station CSVs, at
  `Desktop\windninja_wsl_scripts`.

## Sources

- Duff, Chong & Tolhurst (2013), fire travel paths between fire shapes:
  https://www.sciencedirect.com/science/article/abs/pii/S1364815213000455
- FCI-FireDyn (2025), ROS from normalized arrival-time gradient: https://arxiv.org/html/2510.26677v1
- Leung & Qian (2006), adjoint-state traveltime tomography:
  https://www.researchgate.net/publication/38327268
- Tong (2021), eikonal adjoint-state tomography: https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2021JB021818
- Charon & Trouvé (2013), varifolds for diffeomorphic registration: https://arxiv.org/pdf/1304.6108
