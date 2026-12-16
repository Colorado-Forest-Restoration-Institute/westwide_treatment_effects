# Swap circular patches between two rasters that share a grid.
# The patch cut from A at CENTER_A is pasted into B at the hole location,
# and the patch cut from B at that location is pasted into A at CENTER_A.
# Assumes single-band rasters, same CRS, same cell size, aligned grids.
# Edit the INPUTS block, then paste the whole thing into a Pro Notebook cell
# (or the Python window).

import os
import time
import arcpy
from arcpy.sa import Con, IsNull, ExtractByMask, Raster

arcpy.CheckOutExtension("Spatial")
arcpy.env.overwriteOutput = True   # re-runs overwrite OUT_A / OUT_B
arcpy.env.addOutputsToMap = False  # intermediates added to the map get locked

# ---- INPUTS ---------------------------------------------------------------
RASTER_A = r"C:\path\to\A.tif"
RASTER_B = r"C:\path\to\B.tif"
CENTER_A = (500000.0, 3900000.0)  # hole center in A (x, y), rasters' CRS units
CENTER_B = (520000.0, 3880000.0)  # hole center in B (x, y); snapped to whole cells below
RADIUS = 300.0                    # circle radius, rasters' CRS units
OUT_A = r"C:\path\to\A_new.tif"
OUT_B = r"C:\path\to\B_new.tif"
SCRATCH_PARENT = arcpy.env.scratchFolder  # a fresh .gdb is created here each run
# ---------------------------------------------------------------------------

# New, uniquely named scratch gdb per run, so nothing from a previous run is overwritten
run_id = time.strftime("%Y%m%d_%H%M%S")
SCRATCH = arcpy.management.CreateFileGDB(SCRATCH_PARENT, f"swap_{run_id}.gdb").getOutput(0)
print(f"Intermediates: {SCRATCH}")

ra = Raster(RASTER_A)
rb = Raster(RASTER_B)
sr = ra.spatialReference
csx = ra.meanCellWidth
csy = ra.meanCellHeight

# ---- checks ---------------------------------------------------------------
if sr.type != "Projected":
    raise ValueError("A must be in a projected CRS; buffer and shift use linear units.")

if rb.spatialReference.name != sr.name:
    print(f"WARNING: CRS names differ ({sr.name} vs {rb.spatialReference.name}). "
          "Confirm they are the same CRS before trusting the output.")

if abs(rb.meanCellWidth - csx) > 1e-6 or abs(rb.meanCellHeight - csy) > 1e-6:
    raise ValueError("A and B cell sizes differ.")

kx = (rb.extent.XMin - ra.extent.XMin) / csx
ky = (rb.extent.YMin - ra.extent.YMin) / csy
if abs(kx - round(kx)) > 1e-6 or abs(ky - round(ky)) > 1e-6:
    raise ValueError("A and B grids are not aligned (origins differ by a fraction of a cell).")

# Shift A->B, rounded to whole cells so nothing gets resampled
dx = round((CENTER_B[0] - CENTER_A[0]) / csx) * csx
dy = round((CENTER_B[1] - CENTER_A[1]) / csy) * csy
HOLE_B = (CENTER_A[0] + dx, CENTER_A[1] + dy)  # actual hole center in B after rounding
print(f"Shift A->B: dx = {dx}, dy = {dy}; hole in B centered at {HOLE_B}")

for name, r, (x, y) in [("A", ra, CENTER_A), ("B", rb, HOLE_B)]:
    e = r.extent
    if not (e.XMin <= x - RADIUS and x + RADIUS <= e.XMax and
            e.YMin <= y - RADIUS and y + RADIUS <= e.YMax):
        raise ValueError(f"Circle {name} runs past the extent of raster {name}.")

# ---- 1. circle polygon at the hole in A -------------------------------------
circ_fc = os.path.join(SCRATCH, "circA_poly")
circle = arcpy.PointGeometry(arcpy.Point(*CENTER_A), sr).buffer(RADIUS)
arcpy.management.CopyFeatures(circle, circ_fc)
oid_field = arcpy.Describe(circ_fc).OIDFieldName

# ---- 2. rasterize it on A's grid --------------------------------------------
circA = os.path.join(SCRATCH, "circA")
with arcpy.EnvManager(snapRaster=RASTER_A, outputCoordinateSystem=sr):
    arcpy.conversion.PolygonToRaster(circ_fc, oid_field, circA,
                                     cell_assignment="CELL_CENTER", cellsize=csx)

# ---- 3. hole in B = circA shifted (identical cell footprint) ----------------
circB = os.path.join(SCRATCH, "circB")
arcpy.management.Shift(circA, circB, dx, dy, RASTER_B)

# ---- 4. cut the patches -------------------------------------------------------
patchA = os.path.join(SCRATCH, "patchA")
patchB = os.path.join(SCRATCH, "patchB")
with arcpy.EnvManager(snapRaster=RASTER_A, extent=Raster(circA).extent):
    ExtractByMask(RASTER_A, circA).save(patchA)

with arcpy.EnvManager(snapRaster=RASTER_B, extent=Raster(circB).extent):
    ExtractByMask(RASTER_B, circB).save(patchB)

# ---- 5. move the patches ------------------------------------------------------
patchA_toB = os.path.join(SCRATCH, "patchA_toB")
patchB_toA = os.path.join(SCRATCH, "patchB_toA")
arcpy.management.Shift(patchA, patchA_toB, dx, dy, RASTER_B)
arcpy.management.Shift(patchB, patchB_toA, -dx, -dy, RASTER_A)

# ---- 6. paste: inside the circle take the patch (NoData included), else keep original
with arcpy.EnvManager(extent=ra.extent, snapRaster=RASTER_A, cellSize=csx):
    Con(IsNull(Raster(circA)), ra, Raster(patchB_toA)).save(OUT_A)

with arcpy.EnvManager(extent=rb.extent, snapRaster=RASTER_B, cellSize=csx):
    Con(IsNull(Raster(circB)), rb, Raster(patchA_toB)).save(OUT_B)

# ---- 7. spot check at the two hole centers -----------------------------------
def cell(r, xy):
    return arcpy.management.GetCellValue(r, f"{xy[0]} {xy[1]}").getOutput(0)

print(f"A_new @ hole A = {cell(OUT_A, CENTER_A)}  (should equal B @ hole B = {cell(RASTER_B, HOLE_B)})")
print(f"B_new @ hole B = {cell(OUT_B, HOLE_B)}  (should equal A @ hole A = {cell(RASTER_A, CENTER_A)})")

# The scratch gdb is kept for inspection; delete it when you're done
# (arcpy.management.Delete(SCRATCH)).
# Categorical rasters: the outputs keep only Value/Count in the attribute table.
# Re-join class attributes and reapply the colormap (Add Colormap) if needed.
