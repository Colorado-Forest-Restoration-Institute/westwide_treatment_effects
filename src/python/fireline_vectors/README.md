# Fireline vectors: status

Research on how fast and in which direction the fire front moved, read from
daily perimeters (Sept to Nov 2026). This page says where things stand.
`NOTES.md` is the full lab notebook; section numbers below point into it.

## Settled

- **Why the old arrows looked wrong.** Perimeters record how fast the front
  moved outward, but not which way the fire travelled along the front (the
  aperture problem). Arrows taken from the moment-of-burn raster's gradient
  fill that gap with an assumption. Sections 1 and 2.
- **The method: P3, inverse Huygens** (`methods_huygens.py`). It fits a smooth
  field of spread rate and heading so that simulated spread reaches each
  perimeter on time. On the synthetic fires it cut median direction error
  from 44° to 6° under steady wind. Sections 3 and 4.
- **No heading prior.** Fuel-based priors are ruled out because a treatment is
  a fuel change, and wind priors would tangle with the wind effect. The fit
  doesn't improve with any prior anyway. Section 10.
- **Small treatments are hard to see.** On daily perimeters, treated areas
  under about 400 m across are invisible, and a 400 m area shows 25 to 40% of
  its true effect. Perimeters every 4.8 h raised that to 72%, so fires with
  several flights a day matter more than any change to the method. This is
  from one synthetic fire, so the gain is probably optimistic. Section 11.

## Open

- Section 11 is still in progress. It ends with a spec for the rate-of-spread
  product. Its numbers depend on the fitting grid, so a write-up waits until
  the analysis's spatial resolution is set.
- Thin annuli: three narrow intervals on Mangum gave headings nearly opposite
  the wind (section 9). More frequent perimeters make this more likely.
- Hold-out validation, split by wind speed and by treatment, to check that
  estimation error isn't tied to the regressors (section 11, scope item 3).
- A power check across the fire set: on Mangum alone the wind effect isn't
  measurable (section 10).
- WindNinja runs for the other fires, starting from `src/windninja/`
  (section 12).
- Section 7's older next steps were written before sections 9 to 12.
- Outputs go to `derived_data/fireline_vectors/` and aren't in git. The
  laptop's copy (331 MB) wasn't moved to the work PC; rerun the scripts to
  rebuild it (the five Mangum fits take about 25 minutes).

## Scripts

| Role | Scripts |
| --- | --- |
| Shared code and inputs | `fv_common.py`; `export_inputs.py` pulls the rasters out of `daily_progression.gdb` with GDAL |
| Methods | `methods_huygens.py` (P3, the one to use); `methods_basic.py` (P0 to P2) and `methods_registration.py` (P4) are the alternatives it beat |
| Pocket fire | `run_pocket.py`, `plot_pocket.py` |
| Synthetic benchmark | `synth.py`, `bench_one.py`, `bench_final.py`, `bench_prior.py` |
| Mangum fire testbed | `mangum_prep.py`, `mangum_priors.py`, `mangum_cases.py`, `mangum_circularity.py`, `mangum_blind_check.py`; they read the Kaibab data from `~/Documents/kaibab` unless given another folder |
| Treatment resolvability | `treat_resolve.py`, `treat_ring_sweep.py`, `treat_cadence.py` |

Run them with ArcGIS Pro's Python (`arcgispro-py3`), which also needs torch;
set `KMP_DUPLICATE_LIB_OK=TRUE`. Commands are in `NOTES.md` section 8. The
inputs come from `../moment_of_burn/`.

Illustrated write-ups of this work are linked at the top of `NOTES.md`.
