# runs WindNinja for one fire, driven by hourly HRRR weather, and saves one
# wind raster per hour.
#
# before running this (all from the project root):
#   1. WindNinja 4.0.0 is installed (see src/windninja/README.md)
#   2. src/data_prep/pull_data.R, the per-fire sections, has saved the fire's
#      DEM and hourly HRRR files in raw_data/<fire_name>/
#   3. src/python/moment_of_burn/nestPerimeters.py has made the fire's own map
#      projection, in derived_data/daily_progression.gdb
#
# steps:
#   1. put the DEM on the fire's projection
#   2. bundle each day's HRRR hours into one zip, the form WindNinja reads
#   3. run WindNinja, one day (24 hourly wind fields) at a time
#   4. convert WindNinja's output into GeoTIFFs of u, v, speed and dir
#
# outputs, in derived_data/windninja/<fire_name>/:
#   wind/<fire_name>_wind_<YYYY-MM-DD>_<HHMM>.tif  one per hour, named by local
#     time, on a 100 m grid. bands:
#       u, v   (m/s) the vector the wind blows TOWARD: east and north parts
#       speed  (m/s)
#       dir    (degrees) the direction the wind blows FROM, as in a forecast
#   wind_index.csv  every file with its local and UTC time
#   work/           WindNinja's inputs, its raw output, and a log and run time
#                   for each day
#
# rerunning skips any day already done. to redo everything, delete the output
# folder first.

# load packages ----------------------------------------------------------------
library(tidyverse)
library(sf)
library(terra)

# settings ---------------------------------------------------------------------
# the fire: same name and time zone as in pull_data.R
fire_name <- "pocket"
fire_tz <- "America/Phoenix"
# WindNinja's command-line program, and the model settings it runs with
windninja_cli <- "C:/WindNinja/WindNinja-4.0.0/bin/WindNinja_cli.exe"
config <- "src/windninja/windninja_hrrr.cfg"
# DEM cell size (m). WindNinja resamples the DEM to its mesh (100 m, set in the
# config), so the DEM only needs to be as fine as the finest mesh we'd try.
dem_res_m <- 30
# how many hours WindNinja simulates at once (one per CPU core)
threads <- min(20, parallel::detectCores())

# folders ----------------------------------------------------------------------
raw_dir <- file.path("raw_data", fire_name)
out_dir <- file.path("derived_data", "windninja", fire_name)
work_dir <- file.path(out_dir, "work")
wind_dir <- file.path(out_dir, "wind")
dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(wind_dir, recursive = TRUE, showWarnings = FALSE)

# 1. DEM on the fire's projection ----------------------------------------------
# nestPerimeters.py gave each fire its own Transverse Mercator projection,
# centered on the fire. using it here puts the wind on the same projection as
# the moment-of-burn rasters, and makes grid north true north at the fire.
fire_box <- st_read("derived_data/daily_progression.gdb",
                    layer = "Daily_Progression_timed", quiet = TRUE)
fire_crs <- st_crs(fire_box)$wkt

# the DEM's extent: the fire's box (which already reaches 1 km past the fire)
# plus 3.5 km. that stays inside the 5 km pull_data.R downloaded, so the DEM
# has no empty edges. align() snaps the edges to whole cells, so cells come out
# exactly square.
dem_extent <- align(ext(vect(fire_box)) + 3500, dem_res_m)
dem_grid <- rast(dem_extent, resolution = dem_res_m, crs = fire_crs)

# reproject the downloaded 10 m DEM onto that grid, averaging the 10 m cells
# that fall in each 30 m cell
dem <- project(rast(file.path(raw_dir, "dem_3dep_13.tif")), dem_grid,
               method = "average")
stopifnot("DEM has empty cells" = !anyNA(values(dem)))
dem_file <- file.path(work_dir, "dem_windninja.tif")
writeRaster(dem, dem_file, overwrite = TRUE, datatype = "FLT4S")

# 2. one zip of HRRR per day ---------------------------------------------------
# list the HRRR files and the hour each one holds. the names carry the UTC hour
# (hrrr.20260620t07z... is 07:00 UTC on 20 june 2026).
hrrr <- tibble(
  file = list.files(file.path(raw_dir, "hrrr"), "\\.tif$", full.names = TRUE)
) |>
  mutate(
    utc = as.POSIXct(str_extract(basename(file), "\\d{8}t\\d{2}"),
                     format = "%Y%m%dt%H", tz = "UTC"),
    # the fire's local calendar day for each hour
    day = as.Date(utc, tz = fire_tz)
  )
days <- sort(unique(hrrr$day))

# WindNinja reads HRRR from a zip of these files, and runs every hour in it. it
# recognizes the zip as HRRR only if "PASTCAST-GCP-HRRR-CONUS-3-KM" is in the
# zip's name. this makes one zip per day, so each WindNinja run covers one day.
make_day_zip <- \(day) {
  zip_file <- file.path(work_dir, paste0(
    "PASTCAST-GCP-HRRR-CONUS-3-KM-", fire_name, "-", format(day, "%Y%m%d"),
    ".zip"
  ))
  if (file.exists(zip_file)) return(zip_file)
  hour_files <- hrrr$file[hrrr$day == day]
  # Windows' built-in tar can write zips: -a picks the zip format from the file
  # name, and -C puts the files at the top of the zip, where WindNinja looks.
  system2("C:/Windows/System32/tar.exe", c(
    "-a", "-c", "-f", shQuote(normalizePath(zip_file, mustWork = FALSE)),
    "-C", shQuote(normalizePath(dirname(hour_files[1]))),
    shQuote(basename(hour_files))
  ))
  zip_file
}

# 3. run WindNinja, one day at a time ------------------------------------------
# each day gets its own output folder, holding WindNinja's log and, once the
# day finishes, done.txt with its run time. days with done.txt are skipped.
run_day <- \(day) {
  day_dir <- file.path(work_dir, "out", format(day, "%Y%m%d"))
  done_file <- file.path(day_dir, "done.txt")
  if (file.exists(done_file)) return(invisible())
  dir.create(day_dir, recursive = TRUE, showWarnings = FALSE)

  # the config holds the model settings; these add this fire's inputs
  start <- Sys.time()
  status <- system2(
    windninja_cli,
    c(shQuote(normalizePath(config)),
      "--elevation_file", shQuote(normalizePath(dem_file)),
      "--forecast_filename", shQuote(normalizePath(make_day_zip(day))),
      "--time_zone", fire_tz,
      "--output_path", shQuote(normalizePath(day_dir)),
      "--num_threads", threads),
    stdout = file.path(day_dir, "windninja.log"),
    stderr = file.path(day_dir, "windninja.log")
  )
  if (status != 0) stop("WindNinja failed on ", day, "; see ", day_dir)

  minutes <- as.numeric(difftime(Sys.time(), start, units = "mins"))
  writeLines(sprintf("%.1f minutes", minutes), done_file)
  message(sprintf("%s done in %.1f minutes", day, minutes))
}

walk(days, run_day)

# 4. convert to GeoTIFFs of u, v, speed and dir --------------------------------
# for each hour WindNinja writes two grids, named by local time:
#   dem_windninja_06-20-2026_1400_100m_non_neutral_stability_vel.asc (speed)
#   dem_windninja_06-20-2026_1400_100m_non_neutral_stability_ang.asc (dir)
wind <- tibble(
  speed_file = list.files(file.path(work_dir, "out"), "_vel\\.asc$",
                          recursive = TRUE, full.names = TRUE)
) |>
  mutate(
    dir_file = str_replace(speed_file, "_vel\\.asc$", "_ang.asc"),
    local = as.POSIXct(
      str_extract(basename(speed_file), "\\d{2}-\\d{2}-\\d{4}_\\d{4}"),
      format = "%m-%d-%Y_%H%M", tz = fire_tz
    ),
    tif = file.path(wind_dir, paste0(fire_name, "_wind_",
                                     format(local, "%Y-%m-%d_%H%M"), ".tif"))
  ) |>
  arrange(local)

# dir is where the wind comes FROM, in degrees clockwise from north. the wind
# blows the opposite way, so its east and north parts are
#   u = -speed * sin(dir),  v = -speed * cos(dir)
# (the same as the Mangum rasters, kaibab/windninja_shp_to_tif.R)
to_tif <- \(speed_file, dir_file, tif) {
  speed <- rast(speed_file)
  dir <- rast(dir_file)
  u <- -speed * sin(dir * pi / 180)
  v <- -speed * cos(dir * pi / 180)
  wind_bands <- c(u, v, speed, dir)
  names(wind_bands) <- c("u", "v", "speed", "dir")
  crs(wind_bands) <- fire_crs
  writeRaster(wind_bands, tif, overwrite = TRUE, datatype = "FLT4S")
}
pwalk(list(wind$speed_file, wind$dir_file, wind$tif), to_tif, .progress = TRUE)

# the index: each raster with its local and UTC time
wind |>
  transmute(
    file = basename(tif),
    datetime_local = format(local, "%Y-%m-%d %H:%M"),
    datetime_utc = format(local, "%Y-%m-%d %H:%M", tz = "UTC")
  ) |>
  write_csv(file.path(out_dir, "wind_index.csv"))

message(nrow(wind), " hourly wind rasters written to ", wind_dir)
