# === description ====
# EXPERIMENTAL
# Color balances raster mosaics.
from pathlib import Path

import arcpy

# === Set workspace (.gdb) ===
arcpy.env.workspace = str(Path.home() / "Documents/ArcGIS/Projects/FireSpread/FireSpread.gdb")
arcpy.env.overwriteOutput = True

# === Color balance superDove mosaic ====
# must add rasters to mosaic with "Calculate Statistics" and "Build Raster Pyramids" selected, or this will fail!
arcpy.management.ColorBalanceMosaicDataset("superDoveMay2020", "DODGING", "THIRD_ORDER",
                                           stretch_type = "MINIMUM_MAXIMUM")
