# Raster patch swap: notes

Brought over on 2026-12-16 from a claude.ai chat titled "ArcGIS raster patch swap"
(https://claude.ai/chat/c930d2d0-3115-46c0-a1b7-a6f49b075963, last active 2026-10-30).
The text below summarizes that conversation. The diagram attached to its first
message was not carried over.

## Goal

Swap a circular patch between two GeoTIFFs, A and B, in ArcGIS Pro. The patch cut
from A goes into a hole in B at a *different* location, and the patch cut from B
goes back into the hole in A. A and B share a grid (same CRS, cell size and
alignment) but have different extents.

## Method (what `swap_circle_patches.py` does)

1. **Shift.** Round the offset between the two hole centers to whole cells:
   `dx = round((xB - xA) / cs) * cs` (same for `dy`). Patch A moves by
   `(dx, dy)` and patch B by `(-dx, -dy)`. Rounding means nothing gets resampled.
   The actual hole in B can sit up to half a cell from the center you typed.
2. **Hole in A.** Buffer the A center by the radius, then run Polygon to Raster
   snapped to A (`circA`).
3. **Hole in B.** Shift `circA` by `(dx, dy)` snapped to B (`circB`). B's hole is
   never drawn separately, so both holes cover exactly the same cell pattern.
4. **Cut.** Extract by Mask: A with `circA`, and B with `circB`.
5. **Move.** Shift each patch into the other raster, snapped to that raster.
6. **Paste.** `Con(IsNull(circ), original, moved_patch)`. Each output uses its
   **own** raster's extent and snap raster.

Decisions made along the way:

- **Output extent = that raster's own extent, not the union.** The Extent
  setting only sets the output footprint, not where values can be read from. A
  union extent just pads the output with NoData. The first answer in the chat
  wrongly used `Extent = A` for both outputs; that was corrected.
- **Test the circle raster, not the patch, in `Con`.** That way, NoData inside
  a patch is copied over as NoData instead of falling back to the original
  values.
- **Rejected approach:** a same-location swap using one `circ` raster with ids 1
  and 2. It only works where A and B overlap, and these rasters don't.

The script checks the following before it writes anything: projected CRS,
matching cell sizes, grid origins a whole number of cells apart, and each circle
inside its source raster. CRS names that don't match only trigger a warning,
because LANDFIRE products often give the same CRS different names. At the end it
prints a spot check at each hole center.

Caveats: if the pixel types differ, `Con` promotes the output to the larger type.
For categorical rasters the outputs keep only Value/Count, so re-join the class
attributes and reapply the colormap (Add Colormap).

## History and status

- **v1** worked on the first pair of rasters. On a second pair it failed at
  step 3 (`Shift(circA, circB, ...)`) with `ERROR 160333: The table was not
  found`.
- The cause wasn't confirmed. The most likely one is stale or locked
  intermediates in the shared scratch geodatabase, locked because the first run
  had added them to the map. 160333 is a generic "table not found" geodatabase
  error.
- **v2 (this file)** creates a fresh `swap_<timestamp>.gdb` in the scratch
  folder on every run and sets `arcpy.env.addOutputsToMap = False`. The scratch
  gdb is kept after the run for inspection, so delete it by hand.
- **Not yet confirmed:** v2 had not been run when the chat ended. Next, rerun it
  on the second pair. Before rerunning, remove the leftover `circA`, `circB` and
  `patch*` layers from the map, along with any `OUT_A`/`OUT_B` layers you will
  overwrite. Restart the notebook kernel if the error comes back.

## Usage

Edit the INPUTS block (raster paths, hole centers in the rasters' CRS units,
radius, output paths), then paste the whole file into an ArcGIS Pro Notebook
cell or the Python window. Requires Spatial Analyst. `overwriteOutput = True`,
so a rerun silently replaces `OUT_A` and `OUT_B`.
