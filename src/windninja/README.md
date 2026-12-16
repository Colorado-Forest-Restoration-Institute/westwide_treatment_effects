# WindNinja runs

These are the run script and config that produced the Mangum fire wind fields
(North Kaibab, June 2020), which became `kaibab/wind_out/`. They were run in
WSL (Ubuntu-22.04) on the laptop, from
`~/common/Documents/az_case_study/windninja_data/`, and recovered on
2026-12-16. The plan is to run WindNinja for every fire in this project, so
these are the starting template.

| File | What it does |
| --- | --- |
| `windninja_run.sh` | Runs `WindNinja_cli` once per day for 11-30 June 2020, overriding the config's start and stop day each pass. |
| `az_case_study_windninja.cfg` | The run settings (below). Copied unchanged except for line endings. |

## Settings that matter downstream

- **Output height is 20 ft, not 10 m.** Convert before using any 10 m
  relationship, such as Alexander's length-to-breadth.
- **Vegetation is one static class (`trees`).** The modelled wind doesn't
  change with fuel treatments, so it can't carry a treatment effect.
- **One weather station.** Only QWSA3 is used; QBMA3 and QFSA3 were downloaded
  but are commented out. Spatial variation in the wind comes only from how
  WindNinja routes that station's wind over the terrain.
- Point initialization, diurnal winds, non-neutral stability, 100 m mesh,
  48 steps a day (every 30 minutes), time zone America/Phoenix.

## Not in the repo

These stay on the laptop:

- The input DEM `dem_windninja.tif` (163 MB), in the WSL folder.
- The station time series, in the `WXSTATIONS-2020-06-05-0000-2020-06-30-0000-dem_windninja/`
  folder. The folder name looks like WindNinja's own station download, so it
  can probably be fetched again.
- The raw shapefile output `out/`, already converted to rasters in
  `kaibab/wind_out/` (by `windninja_shp_to_tif.R` in the kaibab repo).

A copy of the script, config, station CSVs and the WindNinja lines from
`~/.bash_history` is on the laptop at `Desktop\windninja_wsl_scripts`.

## How it was built and run

WindNinja was built from source in WSL: clone github.com/firelab/windninja,
run `scripts/build_deps_ubuntu_2204.sh`, then configure with CMake (the build
needed `-DCMAKE_POLICY_VERSION_MINIMUM=3.5`). To run:

```bash
export WINDNINJA_DATA=~/common/Documents/az_case_study/windninja/data
cd ~/common/Documents/az_case_study/windninja_data
./windninja_run.sh
```

For another fire, change the DEM, the dates, the station files and the time
zone in the config, and the day range in the script.
