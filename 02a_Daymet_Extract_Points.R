# SCRIPT: 02a_Daymet_Extract_Points.R
#
# PROJECT: Daymet Exposure Toolkit
# AUTHOR: Karl O'Sharkey
# ORGANIZATION: CELT Lab
# AFFILIATION: University of California, Los Angeles (UCLA)
# CREATED: 2026-12-02
# LAST UPDATED: 2026-12-02
# VERSION: 1.0.0
# REPOSITORY: https://github.com/CELT-Lab
#
# Extract daily Daymet V4 R1 exposures at WGS84 coordinates.
# Supports native North American files and state subsets.
# InDate and OutDate are inclusive. Native units are retained.
# Daymet omits December 31 in leap years; these dates remain NA.
# Source: https://doi.org/10.3334/ORNLDAAC/2129

# USER SETTINGS

input_file <- "~/Desktop/test_data/Daymet_Test_Participants.csv"

# Select North_America or a state directory (e.g., CA).
daymet_dir <- "~/Desktop/Daymet/North_America"

# Select one or more meteorological variables.
# Example: c("tmax", "tmin", "vp")
variables <- c("tmax")

output_dir <- "~/Desktop/Daymet/Extracted/Points"

# INTERNAL SETTINGS
# Number of participants' location records expanded per output batch.
record_batch_size <- 2000L
# Spatial tile size in native grid cells; limits memory use.
tile_size <- 32L

packages <- c("data.table", "ncdf4", "sf")
for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
}
library(data.table)

# Validate inputs
input_file <- path.expand(input_file)
daymet_dir <- path.expand(daymet_dir)
output_dir <- path.expand(output_dir)
if (!file.exists(input_file)) stop("Input CSV not found: ", input_file)
if (!dir.exists(daymet_dir)) stop("Daymet directory not found: ", daymet_dir)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output_dir) || file.access(output_dir, 2) != 0) stop("Output directory is not writable.")
allowed <- c("tmax", "tmin", "vp", "prcp", "srad", "swe", "dayl")
if (!length(variables) || anyNA(variables) || !all(variables %in% allowed)) stop("Invalid meteorological variables.")
variables <- unique(variables)
required <- c("ID", "Latitude", "Longitude", "InDate", "OutDate")
p <- fread(input_file, colClasses = "character")
if (!all(required %in% names(p))) stop("Missing columns: ", paste(setdiff(required, names(p)), collapse = ", "))
p <- p[, ..required]
if (!nrow(p)) stop("Input dataset is empty.")
parse_date <- function(x) {
  d <- as.Date(x, format = "%Y-%m-%d")
  if (anyNA(d) || any(format(d, "%Y-%m-%d") != x)) stop("Dates must use YYYY-MM-DD.")
  d
}
p[, `:=`(ID = trimws(ID), Latitude = suppressWarnings(as.numeric(Latitude)), Longitude = suppressWarnings(as.numeric(Longitude)), InDate = parse_date(InDate), OutDate = parse_date(OutDate))]
if (anyNA(p$ID) || any(!nzchar(p$ID))) stop("Missing participant ID.")
if (any(!is.finite(p$Latitude) | abs(p$Latitude) > 90 | !is.finite(p$Longitude) | abs(p$Longitude) > 180)) stop("Invalid latitude or longitude.")
if (any(p$OutDate < p$InDate)) stop("OutDate precedes InDate.")
setorder(p, ID, InDate, OutDate)
p[, previous_end := shift(cummax(as.numeric(OutDate))), by = ID]
if (any(as.numeric(p$InDate) <= p$previous_end, na.rm = TRUE)) stop("Overlapping inclusive exposure periods for the same ID.")
p[, previous_end := NULL]
p[, RecordID := .I]
locations <- unique(p[, .(Latitude, Longitude)])
locations[, LocationID := .I]
p[locations, LocationID := i.LocationID, on = .(Latitude, Longitude)]
years <- seq(as.integer(format(min(p$InDate), "%Y")), as.integer(format(max(p$OutDate), "%Y")))

# Locate files recursively; reject ambiguous matches rather than guess.
files <- list.files(daymet_dir, pattern = "\\.nc4?$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
plan <- CJ(Year = years, Variable = variables)
plan[, File := vapply(seq_len(.N), function(i) {
  hit <- files[grepl(sprintf("_%s_%d\\.nc4?$", Variable[i], Year[i]), basename(files), ignore.case = TRUE)]
  if (length(hit) != 1L) stop("Expected one file for ", Variable[i], " ", Year[i], "; found ", length(hit), ". Select a single domain directory.")
  hit
}, character(1))]

# Read native Lambert conformal conic projection from CF metadata.
get_crs <- function(nc, variable) {
  a <- ncdf4::ncatt_get(nc, variable, "grid_mapping")
  mapping <- if (a$hasatt) as.character(a$value) else "lambert_conformal_conic"
  at <- ncdf4::ncatt_get(nc, mapping)
  if (!identical(at$grid_mapping_name, "lambert_conformal_conic")) stop("Unsupported or missing Daymet projection metadata.")
  keys <- c("standard_parallel", "latitude_of_projection_origin", "longitude_of_central_meridian", "semi_major_axis")
  if (!all(keys %in% names(at))) stop("Incomplete projection metadata.")
  sp <- rep(at$standard_parallel, length.out = 2)
  val <- function(k, default = 0) if (is.null(at[[k]])) default else at[[k]]
  ell <- if (!is.null(at$inverse_flattening) && at$inverse_flattening > 0) paste0("+rf=", at$inverse_flattening) else if (!is.null(at$semi_minor_axis)) paste0("+b=", at$semi_minor_axis) else if (identical(as.numeric(at$inverse_flattening), 0)) paste0("+b=", at$semi_major_axis) else stop("Missing ellipsoid metadata.")
  sf::st_crs(paste("+proj=lcc", paste0("+lat_1=", sp[1]), paste0("+lat_2=", sp[2]), paste0("+lat_0=", at$latitude_of_projection_origin), paste0("+lon_0=", at$longitude_of_central_meridian), paste0("+x_0=", val("false_easting")), paste0("+y_0=", val("false_northing")), paste0("+a=", at$semi_major_axis), ell, "+units=m +no_defs"))
}

# Convert projected coordinates to native grid indices.
cell_index <- function(z, axis) {
  if (length(axis) < 2L) stop("Grid axis has fewer than two cells.")
  step <- axis[2] - axis[1]
  if (abs(abs(step) - 1000) > 0.01 || any(abs(diff(axis) - step) > 0.01)) stop("Expected regular 1 km grid in metres.")
  idx <- floor((z - axis[1]) / step + 0.5) + 1
  idx[!is.finite(idx) | idx < 1 | idx > length(axis)] <- NA_integer_
  as.integer(idx)
}

# Extract unique cells in spatial tiles, without loading the entire domain.
extract_variable <- function(file, variable, year, loc) {
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc))
  if (!variable %in% names(nc$var)) stop("Variable missing: ", variable)
  dims <- vapply(nc$var[[variable]]$dim, function(d) d$name, character(1))
  if (!identical(dims, c("x", "y", "time"))) stop("Unexpected NetCDF dimension order: ", paste(dims, collapse = ", "))
  x <- ncdf4::ncvar_get(nc, "x")
  y <- ncdf4::ncvar_get(nc, "y")
  time <- ncdf4::ncvar_get(nc, "time")
  units <- ncdf4::ncatt_get(nc, "time", "units")$value
  if (!grepl("^days since [0-9]{4}-[0-9]{2}-[0-9]{2}", units)) stop("Unsupported time units: ", units)
  # Daymet time coordinates can represent the midpoint of each day.
  # Convert fractional days to whole calendar dates before validation.
  origin <- as.Date(substr(sub("^days since ", "", units), 1, 10))
  dates <- as.Date(floor(time), origin = origin)
  expected <- seq(as.Date(sprintf("%d-01-01", year)), by = "day", length.out = 365L)
  if (length(dates) != 365L || anyNA(dates) || !all(dates == expected)) {
    stop("Unexpected Daymet dates in ", file,
         "\nObserved: ", length(dates), " days; ",
         paste(format(head(dates, 3)), collapse = ", "), " ... ",
         paste(format(tail(dates, 3)), collapse = ", "),
         "\nExpected: 365 days from ", format(expected[1]),
         " to ", format(expected[365]),
         "\nTime units: ", units,
         "\nRaw time values: ", paste(head(time, 3), collapse = ", "))
  }
  message("Validated dates: ", format(dates[1]), " to ", format(dates[365]), " (365 days)")
  pts <- sf::st_as_sf(as.data.frame(loc), coords = c("Longitude", "Latitude"), crs = 4326)
  xy <- sf::st_coordinates(sf::st_transform(pts, get_crs(nc, variable)))
  ix <- cell_index(xy[,1], x)
  iy <- cell_index(xy[,2], y)
  grid <- data.table(LocationID = loc$LocationID, ix = ix, iy = iy)
  valid <- grid[!is.na(ix) & !is.na(iy)]
  cells <- unique(valid[, .(ix, iy)])
  cells[, CellID := .I]
  grid[cells, CellID := i.CellID, on = .(ix, iy)]
  values <- matrix(NA_real_, nrow = nrow(cells), ncol = length(dates))
  cells[, `:=`(tx = (ix - 1L) %/% tile_size, ty = (iy - 1L) %/% tile_size)]
  tiles <- unique(cells[, .(tx, ty)])
  for (k in seq_len(nrow(tiles))) {
    b <- cells[tx == tiles$tx[k] & ty == tiles$ty[k]]
    x0 <- min(b$ix); y0 <- min(b$iy)
    nx <- max(b$ix) - x0 + 1L; ny <- max(b$iy) - y0 + 1L
    a <- ncdf4::ncvar_get(nc, variable, start = c(x0, y0, 1L), count = c(nx, ny, length(dates)), collapse_degen = FALSE)
    for (j in seq_len(nrow(b))) values[b$CellID[j], ] <- a[b$ix[j] - x0 + 1L, b$iy[j] - y0 + 1L, ]
  }
  list(dates = dates, grid = grid, values = values)
}

# Process one year at a time and write participant records in batches.
summary_rows <- list()
for (year in years) {
  message("Processing ", year)
  first <- as.Date(sprintf("%d-01-01", year))
  last <- as.Date(sprintf("%d-12-31", year))
  records <- p[InDate <= last & OutDate >= first]
  if (!nrow(records)) next
  loc <- locations[LocationID %in% records$LocationID]
  cache <- setNames(vector("list", length(variables)), variables)
  for (v in variables) {
    message("Extracting ", v)
    cache[[v]] <- extract_variable(plan[Year == year & Variable == v, File], v, year, loc)
  }
  final <- file.path(output_dir, sprintf("Daymet_Points_Daily_%d.csv", year))
  tmp <- paste0(final, ".part")
  if (file.exists(tmp)) unlink(tmp)
  n_written <- 0L
  missing_counts <- setNames(numeric(length(variables)), variables)
  outside_counts <- missing_counts
  for (start in seq.int(1L, nrow(records), by = record_batch_size)) {
    batch <- records[start:min(start + record_batch_size - 1L, nrow(records))]
    daily <- batch[, .(Date = seq(max(InDate, first), min(OutDate, last), by = "day")), by = .(RecordID, ID, Latitude, Longitude, LocationID)]
    for (v in variables) {
      obj <- cache[[v]]
      cell <- obj$grid$CellID[match(daily$LocationID, obj$grid$LocationID)]
      day <- match(daily$Date, obj$dates)
      ok <- !is.na(cell) & !is.na(day)
      z <- rep(NA_real_, nrow(daily))
      z[ok] <- obj$values[cbind(cell[ok], day[ok])]
      daily[, (v) := z]
      missing_counts[v] <- missing_counts[v] + sum(is.na(z))
      outside_counts[v] <- outside_counts[v] + sum(is.na(cell))
    }
    daily[, c("RecordID", "LocationID") := NULL]
    setcolorder(daily, c("ID", "Date", "Latitude", "Longitude", variables))
    fwrite(daily, tmp, append = n_written > 0, col.names = n_written == 0, na = "NA")
    n_written <- n_written + nrow(daily)
  }
  if (!file.rename(tmp, final)) stop("Could not finalize output: ", final)
  summary_rows[[as.character(year)]] <- data.table(Year = year, Variable = variables, ParticipantDays = n_written, MissingDays = as.numeric(missing_counts), OutsideGridDays = as.numeric(outside_counts), File = final)
  rm(cache)
  gc()
  message("Saved: ", final)
}
if (length(summary_rows)) {
  report <- rbindlist(summary_rows)
  fwrite(report, file.path(output_dir, "Extraction_Summary.csv"))
  print(report)
  if (any(report$MissingDays > 0)) warning("Some requested exposures are missing; review Extraction_Summary.csv.")
}
message("Extraction complete.")
