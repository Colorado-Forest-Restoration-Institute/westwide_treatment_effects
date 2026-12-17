# systematically queries online data sources and compiles raw data
# load packages ----------------------------------------------------------------
library(tidyverse)
library(curl)
library(rlandfire)
library(sf)
library(terra)

# pull Landfire biophysical setting data ---------------------------------------
region <- c("-124.8", "31.3", "-102.0", "49.0")
lf_request <- landfireAPIv2(
  products = "LF2020_BPS",
  aoi = region,
  email = "ntomczyk@nmhu.edu",
  path = "./data/raw/"
)

# pull TWIG treatment data -----------------------------------------------------
# download zip file
twig_url <-
  "https://sweri-treatment-index.s3.us-west-2.amazonaws.com/treatment_index.zip"
curl_download(twig_url, destfile = "data/raw/treatment_index.zip")
# unzip file
unzip("data/raw/treatment_index.zip", exdir = "data/raw/treatment_index")

# pull current wildfire perimeter data -----------------------------------------

# pull recent wildfire perimeter data ------------------------------------------
# TODO stream this instead of manually downloading and unzipping
# unzip
unzip(
  "data/raw/WFIGS_Interagency_Perimeters_2669477625335384459.zip",
  exdir = "data/raw/recent_wildfire_perimeters"
)

# pull historical wildfire perimeter data --------------------------------------
# TODO stream this instead of manually downloading and unzipping
# unzip
unzip(
  "data/raw/InterAgencyFirePerimeterHistory_All_Years_View_4308794252235299382.zip",
  exdir = "data/raw/historical_wildfire_perimeters"
)

# choose one fire --------------------------------------------------------------
# the sections from here down pull data for ONE fire. to pull another fire,
# change these five settings and rerun from here.

# short name, used for folder and file names
fire_name <- "pocket"
# the fire's perimeters (only their outer extent is used here)
fire_perims <- st_read(
  "raw_data/Daily_Progression_08-24-2026_15-14-04/Daily_Progression_08-24-2026_15-14-04.gdb",
  layer = "Daily_Progression",
  quiet = TRUE
)
# the fire's time zone, as a tz database name
fire_tz <- "America/Phoenix"
# first and last hour of weather to pull, in the fire's local time. pocket was
# discovered 20 june 2026 and its perimeters stopped growing by 9 july.
fire_start <- as.POSIXct("2026-06-20 00:00", tz = fire_tz)
fire_end <- as.POSIXct("2026-07-12 23:00", tz = fire_tz)

# everything for this fire is saved in raw_data/<fire_name>/
fire_dir <- file.path("raw_data", fire_name)
dir.create(fire_dir, recursive = TRUE, showWarnings = FALSE)

# a helper: the fire's extent grown by buffer_m meters on every side, returned
# as lon/lat numbers named xmin, ymin, xmax, ymax
fire_box <- \(buffer_m) {
  box <- fire_perims |>
    st_transform(4326) |>   # to lon/lat
    st_bbox() |>            # the fire's extent...
    st_as_sfc() |>          # ...as a rectangle
    st_buffer(buffer_m) |>  # grown by buffer_m (sf works in meters here)
    st_bbox()
  setNames(as.numeric(box), names(box))
}

# pull 3DEP topography ---------------------------------------------------------
# USGS 3DEP 1/3 arc-second DEM (about 10 m cells). WindNinja needs terrain
# around the fire, not just under it, so wind can flow in from the edges: we
# keep the fire plus 5 km. output: raw_data/<fire_name>/dem_3dep_13.tif
dem_box <- fire_box(5000)

# 3DEP comes in 1 x 1 degree tiles, named by the tile's north and west edges
# (n35w112 covers 34-35 N, 111-112 W). list every tile the box touches.
dem_tiles <- expand_grid(
  lat = ceiling(dem_box[["ymin"]]):ceiling(dem_box[["ymax"]]),
  lon = floor(dem_box[["xmin"]]):floor(dem_box[["xmax"]])
) |>
  mutate(
    tile = sprintf("n%02dw%03d", lat, -lon),
    # "/vsicurl/" lets terra read straight from the web, fetching only the
    # part of each tile that we crop to, rather than the whole ~400 MB file
    url = paste0(
      "/vsicurl/https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/",
      "TIFF/current/", tile, "/USGS_13_", tile, ".tif"
    )
  )

# crop each tile to the box, then stitch the pieces into one raster
dem_crop <- ext(dem_box[c("xmin", "xmax", "ymin", "ymax")])
dem <- dem_tiles$url |>
  map(\(url) crop(rast(url), dem_crop)) |>
  sprc() |>
  merge()
names(dem) <- "elevation"
writeRaster(dem, file.path(fire_dir, "dem_3dep_13.tif"), overwrite = TRUE)

# pull weather data ------------------------------------------------------------
# hourly HRRR weather (NOAA's 3 km weather model) from NOAA's public archive on
# AWS. we use the "analysis" for each hour (the model's best estimate of that
# hour, file wrfsfcf00), not a forecast. WindNinja uses it to drive the wind.
# output: raw_data/<fire_name>/hrrr/, one GeoTIFF per hour, named by UTC hour
# (e.g. hrrr.20260620t07z.wrfsfcf00.tif), with 4 bands.

# the 4 variables WindNinja reads, as HRRR labels them
hrrr_vars <- c(
  "UGRD:10 m above ground",  # wind, east component (m/s)
  "VGRD:10 m above ground",  # wind, north component (m/s)
  "TMP:2 m above ground",    # air temperature
  "TCDC:entire atmosphere"   # cloud cover (%)
)
# WindNinja wants weather cells reaching 9 km past the DEM, so keep the fire
# plus 20 km
hrrr_box <- fire_box(20000)
hrrr_dir <- file.path(fire_dir, "hrrr")
dir.create(hrrr_dir, showWarnings = FALSE)

# a helper: downloads bytes `from` to `to` of a file on the web (to = NA means
# "to the end of the file"). tries up to 5 times, waiting longer each time.
fetch_bytes <- \(url, from, to) {
  range <- paste0(format(from, scientific = FALSE), "-",
                  ifelse(is.na(to), "", format(to, scientific = FALSE)))
  for (attempt in 1:5) {
    res <- tryCatch(
      curl_fetch_memory(url, handle = new_handle(range = range)),
      error = \(e) NULL
    )
    # 206 = "here is the part of the file you asked for"
    if (!is.null(res) && res$status_code == 206) return(res$content)
    Sys.sleep(5 * attempt)
  }
  stop("failed to download ", url, " bytes ", range)
}

# downloads one hour of HRRR and saves the 4 variables, cropped to the box.
# skips hours already saved, so an interrupted download can just be rerun.
pull_hrrr_hour <- \(hour) {
  # HRRR files are organized by UTC date and hour
  ymd <- format(hour, "%Y%m%d", tz = "UTC")
  hh <- format(hour, "%H", tz = "UTC")
  out <- file.path(hrrr_dir, paste0("hrrr.", ymd, "t", hh, "z.wrfsfcf00.tif"))
  if (file.exists(out)) return(invisible(out))
  url <- paste0("https://noaa-hrrr-bdp-pds.s3.amazonaws.com/hrrr.", ymd,
                "/conus/hrrr.t", hh, "z.wrfsfcf00.grib2")

  # a full HRRR file is ~150 MB and holds ~170 variables. its index file
  # (.idx) lists where each variable starts, one line per variable, e.g.
  #   77:45213493:d=2026062000:UGRD:10 m above ground:anl:
  # (number : starting byte : date : variable : level : type). each variable
  # ends where the next one starts, so we can download just the 4 we need.
  idx <- read_delim(paste0(url, ".idx"), delim = ":", col_names = FALSE,
                    col_types = "ccccccc") |>
    transmute(
      label = paste(X4, X5, sep = ":"),
      from = as.numeric(X2),
      to = lead(from) - 1
    )

  # GRIB files are just variables one after another, so the 4 downloaded
  # pieces stack into a valid (small) GRIB file
  grib <- tempfile(fileext = ".grib2")
  con <- file(grib, "wb")
  for (v in hrrr_vars) {
    piece <- filter(idx, label == v)
    writeBin(fetch_bytes(url, piece$from, piece$to), con)
  }
  close(con)

  # crop to the box and save as GeoTIFF. gdal translate keeps each band's GRIB
  # labels (variable, height, valid time), which WindNinja uses to find them.
  # -projwin takes the box's corners as west, north, east, south.
  gdal_utils("translate", grib, out, options = c(
    "-projwin", as.character(hrrr_box[c("xmin", "ymax", "xmax", "ymin")]),
    "-projwin_srs", "EPSG:4326",
    "-of", "GTiff"
  ))
  unlink(grib)
  invisible(out)
}

# every hour of the fire, then download them all (~20 minutes for 552 hours)
hrrr_hours <- seq(fire_start, fire_end, by = "hour")
walk(hrrr_hours, pull_hrrr_hour, .progress = TRUE)
