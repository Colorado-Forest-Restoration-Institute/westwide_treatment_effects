# Moment-of-burn pipeline

Turns one fire's daily IR perimeters into a raster of when each cell burned.
So far it has been run on the Pocket fire.

Run the four scripts in this order with ArcGIS Pro's Python (`arcgispro-py3`,
which has arcpy). Every output goes into `derived_data/daily_progression.gdb`.

| Step | Script | Reads | Writes |
| --- | --- | --- | --- |
| 1 | `nestPerimeters.py` | `Daily_Progression` in the raw geodatabase under `raw_data/` | `Daily_Progression_boxed`: the perimeters in a Transverse Mercator centered on the fire, forced to nest, plus a padded bounding box dated one day after the last perimeter |
| 2 | `calculateTimeFields.py` | `Daily_Progression_boxed` | `Daily_Progression_timed`: adds `capture_dt` and `countdown` (seconds from each perimeter until the box's date) |
| 3 | `polygonToRaster.py` | `Daily_Progression_timed` | `Daily_Progression_countdown`: a 10 m raster; each cell gets the countdown of the earliest perimeter that contains it |
| 4 | `interpolateMomentOfBurn.py` | `Daily_Progression_countdown` | `Daily_Progression_momentOfBurn_edt`, plus `_normalizedPosition`, `_eqDist` and `_innermostMask` |

Paths are set near the top of each script and built from your home folder
(`~/Documents/westwide_treatment_effects/...`). To run another fire, change
`SRC_GDB` in `nestPerimeters.py`.

Things to know:

- Perimeters carry only a date, so each is assumed to be captured at 00:00 on
  that day. `calculateTimeFields.py` explains how it handles days with more
  than one flight.
- The innermost perimeter has nothing earlier to interpolate from, so its
  interior rests on a guess about where the fire started. `_innermostMask`
  flags that area so it can be dropped.
- Don't take spread direction from this raster's gradient: perimeters don't
  record it. `../fireline_vectors/` covers why, and the method that replaces it.
