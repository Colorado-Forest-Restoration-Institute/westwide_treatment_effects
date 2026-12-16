# === description ====
#
# Input: daily_progression.gdb rasters written by polygonToRaster.py
# (countdown) and interpolateMomentOfBurn.py (moment of burn).
#
# Output: the same rasters as .npy files, which is what the fireline-vector
# prototypes in this folder read. Uses GDAL's OpenFileGDB driver, so no arcpy
# license or schema lock is needed. Run in arcgispro-py3; run the prototypes
# from the output directory.
#
# usage: python export_inputs.py [output_dir]

import os
import sys
from pathlib import Path

import numpy as np
from osgeo import gdal

gdal.UseExceptions()

GDB = str(Path.home() / "Documents/westwide_treatment_effects/derived_data/daily_progression.gdb")
OUT = (sys.argv[1] if len(sys.argv) > 1 else
       str(Path.home() / "Documents/westwide_treatment_effects/derived_data/fireline_vectors"))
RASTERS = ("Daily_Progression_countdown", "Daily_Progression_momentOfBurn_edt")

os.makedirs(OUT, exist_ok=True)
for name in RASTERS:
    ds = gdal.Open(f'OpenFileGDB:"{GDB}":{name}')
    np.save(os.path.join(OUT, f"{name}.npy"), ds.GetRasterBand(1).ReadAsArray())
    print(f"{name}: {ds.RasterXSize} x {ds.RasterYSize} cells, geotransform {ds.GetGeoTransform()}")
print(f"Wrote {OUT}")
