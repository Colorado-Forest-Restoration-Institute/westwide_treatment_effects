# WindNinja runs

WindNinja turns coarse weather into wind fields that follow the terrain. This
folder has two sets of runs: the HRRR-driven runs, used for Pocket (2026) and
meant for every fire from here on, and the station-driven Mangum runs (2020),
recovered from the laptop.

| File | What it does |
| --- | --- |
| `windninja_hrrr.cfg` | Model settings shared by every fire (below). |
| `windninja_hrrr_run.R` | Runs WindNinja for one fire, one day at a time, and saves one wind raster per hour. The fire is set at the top. |
| `az_case_study_windninja.cfg` | Mangum run settings, copied unchanged except for line endings. |
| `windninja_run.sh` | Ran Mangum once per day for 11-30 June 2020, in WSL on the laptop. |

## HRRR-driven runs (Pocket fire)

### Setup, once per PC

Install WindNinja 4.0.0 with the Windows installer inside
`firelab-WindNinja-4.0.0-win64.zip`, from
[the GitHub releases page](https://github.com/firelab/windninja/releases).
The installer needs admin rights. It puts the command-line program at
`C:\WindNinja\WindNinja-4.0.0\bin\WindNinja_cli.exe`. That is the only part
the scripts use, so every run is scripted and repeatable; the desktop app
isn't needed.

### Run

From the project root:

1. `src/data_prep/pull_data.R`, from the "choose one fire" section to the end.
   This saves the DEM and one HRRR file per hour in `raw_data/pocket/`. About
   20 minutes, almost all of it the HRRR download.
2. `src/python/moment_of_burn/nestPerimeters.py`, which gives the fire its own
   map projection. Already done for Pocket.
3. `Rscript src/windninja/windninja_hrrr_run.R`. Days already done are
   skipped, so it can be stopped and restarted.

For another fire, change the five settings in the "choose one fire" section of
`pull_data.R`, and `fire_name` and `fire_tz` at the top of the run script. The
config stays the same.

### Settings

- **Weather: hourly HRRR.** HRRR is NOAA's 3 km weather model. We use its
  hourly analyses (the model state at each hour, not a forecast), from NOAA's
  public archive. WindNinja reads 10 m wind, 2 m temperature and cloud cover.
  The run script bundles each day's hours into a zip whose name includes
  `PASTCAST-GCP-HRRR-CONUS-3-KM`, which is how WindNinja recognizes them. HRRR
  works for any fire in the lower 48, so no stations need picking.
- **Dates:** 20 June (discovery) to 12 July 2026 (growth stopped by 9 July),
  every hour, Arizona time (`America/Phoenix`). 552 wind fields.
- **Kept from Mangum:** one static vegetation class (`trees`), so the modelled
  wind can't carry a treatment effect; 20 ft output height (not 10 m: convert
  before using a 10 m relationship); diurnal slope flows; non-neutral stability.
- **Speed in m/s.** Set explicitly. WindNinja's default is mph (see the Mangum
  note below).
- **100 m mesh**, as on Mangum. One hour on one core took 6 s at 100 m, 23 s at
  50 m and 66 s at 30 m. A 10 m mesh wasn't tried; extrapolating, it would
  take about 10 minutes an hour, or about 5 hours for Pocket on 20 cores.
  Averaged back to 100 m, the 50 m and 30 m runs differ from the 100 m run by a
  median 0.7° in direction (90th percentile 5°) and 0.1 m/s in speed. What a
  finer mesh adds is local extremes inside each 100 m cell, such as ridge-top
  speed-ups (to 17 m/s at 30 m, against 11 m/s at 100 m). Tested on 20 June,
  14:00.
- **Grid:** the fire's own Transverse Mercator from `nestPerimeters.py`, so the
  wind lines up with the moment-of-burn rasters and grid north is true north.
  The DEM is 3DEP 1/3 arc-second, averaged to 30 m, covering the fire plus
  4.5 km so wind can flow in from the edges.

### Output

In `derived_data/windninja/pocket/`:

- `wind/pocket_wind_<YYYY-MM-DD>_<HHMM>.tif`, one per hour, named by Arizona
  time. Four bands, as in the Mangum rasters (`kaibab/raw/windninja_raw`): `u`
  and `v` (m/s; the vector the wind blows TOWARD, east and north), `speed`
  (m/s) and `dir` (degrees; where the wind blows FROM). 225 x 246 cells of
  100 m.
- `wind_index.csv`: each file with its Arizona and UTC time.
- `work/`: the DEM, the daily HRRR zips, WindNinja's raw output and a log and
  run time for each day.

Run time on the work PC (20 cores, 2026-12-16): 18 minutes for all 552 hours,
about 45 seconds a day. A second run reproduced the first byte for byte (12
days compared).

### Still manual or open

- **Perimeter time zone.** Perimeter dates carry no time zone, so check which
  clock the moment-of-burn countdown uses before matching wind to it. The
  index gives both.
- **Per-interval rasters.** `kaibab/wind_out` masks each wind field to one
  perimeter interval and adds moment-of-burn bands. That step needs the
  moment-of-burn raster, so it belongs to the fireline analysis, not here.

## Mangum fire

These produced the Mangum fire wind fields (North Kaibab, June 2020), which
became `kaibab/wind_out/`. They ran in WSL (Ubuntu-22.04) on the laptop, from
`~/common/Documents/az_case_study/windninja_data/`, and were recovered on
2026-12-16.

### Settings that matter downstream

- **Output height is 20 ft, not 10 m.** Convert before using any 10 m
  relationship, such as Alexander's length-to-breadth.
- **Vegetation is one static class (`trees`).** The modelled wind doesn't
  change with fuel treatments, so it can't carry a treatment effect.
- **One weather station.** Only QWSA3 is used; QBMA3 and QFSA3 were downloaded
  but are commented out. Spatial variation in the wind comes only from how
  WindNinja routes that station's wind over the terrain.
- **Speeds are probably in mph.** The config doesn't set
  `output_speed_units`, and WindNinja's default is mph. The fireline scripts
  (`mangum_prep.py` and the scripts that use its output) treat them as m/s.
  Not yet confirmed: comparing a wind field with the QWSA3 station file on the
  laptop would settle it.
- Point initialization, diurnal winds, non-neutral stability, 100 m mesh,
  48 steps a day (every 30 minutes), time zone America/Phoenix.

### Not in the repo

These stay on the laptop:

- The input DEM `dem_windninja.tif` (163 MB), in the WSL folder.
- The station time series, in the `WXSTATIONS-2020-06-05-0000-2020-06-30-0000-dem_windninja/`
  folder. The folder name looks like WindNinja's own station download, so it
  can probably be fetched again.
- The raw shapefile output `out/`, already converted to rasters in
  `kaibab/wind_out/` (by `windninja_shp_to_tif.R` in the kaibab repo).

A copy of the script, config, station CSVs and the WindNinja lines from
`~/.bash_history` is on the laptop at `Desktop\windninja_wsl_scripts`.

### How it was built and run

WindNinja was built from source in WSL: clone github.com/firelab/windninja,
run `scripts/build_deps_ubuntu_2204.sh`, then configure with CMake (the build
needed `-DCMAKE_POLICY_VERSION_MINIMUM=3.5`). To run:

```bash
export WINDNINJA_DATA=~/common/Documents/az_case_study/windninja/data
cd ~/common/Documents/az_case_study/windninja_data
./windninja_run.sh
```
