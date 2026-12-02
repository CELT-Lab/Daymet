# SCRIPT: 01a_Daymet_Download_North_America.R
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
# Download original annual NetCDF files containing daily Daymet V4 R1
# data at the native 1 km spatial resolution for North America.
# Source: https://doi.org/10.3334/ORNLDAAC/2129
# No cropping, averaging, resampling or participant data required.
# Daymet contains 365 days per year; leap years include February 29
# and omit December 31. Hawaii is a separate Daymet domain.
#
# EARTHDATA AUTHENTICATION
# 1. Register: https://urs.earthdata.nasa.gov/users/new
# 2. Log in: https://urs.earthdata.nasa.gov/
# 3. Select Generate Token and copy your access token.
# 4. Run this script and paste the token when prompted.
# Do not share your token or include it directly in the script.

# USER SETTINGS

# Study years (inclusive).
start_year <- 2020
end_year <- 2021

# Meteorological variables (native units):
# tmax = Daily maximum temperature (degrees C)
# tmin = Daily minimum temperature (degrees C)
# vp   = Daily vapor pressure (Pa)
# prcp = Daily precipitation (mm/day)
# srad = Shortwave radiation (W/m2)
# swe  = Snow water equivalent (kg/m2)
# dayl = Day length (seconds)

# Select one or more meteorological variables.
# Example: c("tmax", "tmin", "vp")
variables <- c("tmax")

# Output directory
output_dir <- "~/Desktop/Daymet"

# INTERNAL SETTINGS
# Users generally do not need to edit below this point.
max_attempts <- 3L
retry_wait_seconds <- 15
download_timeout_seconds <- 7200
pause_between_downloads <- 2
skip_existing <- TRUE
base_url <- paste0("https://data.ornldaac.earthdata.nasa.gov/",
                   "protected/daymet/Daymet_Daily_V4R1/data/")

# INSTALL PACKAGES
packages <- c("httr", "ncdf4", "getPass")
for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (Sys.info()[["sysname"]] %in% c("Darwin", "Windows")) {
      install.packages(pkg, repos = "https://cloud.r-project.org", type = "binary")
    } else {
      install.packages(pkg, repos = "https://cloud.r-project.org")
    }
  }
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Package unavailable: ", pkg)
}

# VALIDATE SETTINGS
valid_year <- function(x) {
  is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x == floor(x) && x >= 1980 && x < as.integer(format(Sys.Date(), "%Y"))
}
if (!valid_year(start_year) || !valid_year(end_year) || start_year > end_year)
  stop("Supply valid completed calendar years from 1980 onward.")
valid_variables <- c("tmax", "tmin", "vp", "prcp", "srad", "swe", "dayl")
if (!length(variables) || anyNA(variables) || !all(variables %in% valid_variables))
  stop("Invalid meteorological variable selection.")
variables <- unique(variables)
root <- file.path(path.expand(output_dir), "North_America")
dir.create(root, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(root)) stop("Cannot create output directory.")

# VALIDATE NATIVE NETCDF
validate_file <- function(path, variable, year) {
  tryCatch({
    if (!file.exists(path) || file.info(path)$size <= 0) stop("File missing or empty")
    nc <- ncdf4::nc_open(path)
    on.exit(ncdf4::nc_close(nc), add = TRUE)
    if (!variable %in% names(nc$var)) stop("Meteorological variable missing")
    dims <- nc$var[[variable]]$dim
    if (!identical(vapply(dims, function(d) d$name, character(1)), c("x", "y", "time")))
      stop("Unexpected variable dimensions")
    if (!all(c(nc$dim$x$len, nc$dim$y$len, nc$dim$time$len) == c(7814, 8075, 365)))
      stop("Unexpected North American grid dimensions")
    x <- ncdf4::ncvar_get(nc, "x")
    y <- ncdf4::ncvar_get(nc, "y")
    if (!all(abs(abs(diff(x)) - 1000) < 0.01) ||
        !all(abs(abs(diff(y)) - 1000) < 0.01)) stop("Unexpected grid spacing")
    time <- ncdf4::ncvar_get(nc, "time")
    units <- ncdf4::ncatt_get(nc, "time", "units")$value
    if (!grepl("^days since ", units)) stop("Unexpected time units")
    origin <- as.Date(substr(sub("^days since ", "", units), 1, 10))
    dates <- as.Date(floor(time), origin = origin)
    expected <- seq(as.Date(sprintf("%d-01-01", year)), by = "day", length.out = 365)
    if (!identical(as.numeric(dates), as.numeric(expected))) stop("Unexpected daily dates")
    if (!all(c("lat", "lon", "lambert_conformal_conic") %in% names(nc$var)))
      stop("Missing spatial metadata")
    # Sample readable data blocks without loading the full annual array.
    for (day in c(1L, 183L, 365L)) {
      ncdf4::ncvar_get(nc, variable, start = c(3900, 4000, day), count = c(10, 10, 1))
    }
    list(ok = TRUE, message = "Validated")
  }, error = function(e) list(ok = FALSE, message = conditionMessage(e)))
}

# MAIN WORKFLOW
main <- function() {
  token <- Sys.getenv("EARTHDATA_TOKEN", unset = "")
  if (!nzchar(trimws(token))) token <- getPass::getPass("Enter your NASA Earthdata access token:")
  if (length(token) != 1L || is.na(token) || !nzchar(trimws(token))) stop("No token provided.")
  token <- trimws(token)
  redact <- function(x) gsub(token, "[REDACTED]", x, fixed = TRUE)
  log_file <- file.path(root, "Download_Log.csv")
  summary_file <- file.path(root, "Download_Summary.csv")
  results <- list()

  # Download original bytes to a partial file, then validate and rename.
  download_file <- function(url, destination, variable, year) {
    part <- paste0(destination, ".part")
    status <- NA_integer_
    detail <- "Unknown error"
    for (attempt in seq_len(max_attempts)) {
      unlink(part)
      message("Attempt ", attempt, " of ", max_attempts)
      response <- tryCatch(httr::GET(url,
        httr::add_headers(Authorization = paste("Bearer", token)),
        httr::write_disk(part, overwrite = TRUE),
        httr::timeout(download_timeout_seconds), httr::progress()),
        error = function(e) e)
      status <- NA_integer_
      if (inherits(response, "error")) {
        detail <- redact(conditionMessage(response))
      } else {
        status <- httr::status_code(response)
        detail <- paste("HTTP status", status)
        if (status == 200L) {
          check <- validate_file(part, variable, year)
          if (check$ok) {
            if (file.rename(part, destination))
              return(list(status = "DOWNLOADED", http = status, message = "Validated"))
            return(list(status = "FAILED", http = status, message = "Cannot rename validated partial file"))
          }
          detail <- paste("Validation failed:", check$message)
        } else if (file.exists(part)) {
          # Limit diagnostic output and never log the access token.
          body <- tryCatch(readChar(part, nchars = min(4096, file.info(part)$size), useBytes = TRUE),
                           error = function(e) "")
          if (nzchar(body)) detail <- paste(detail, redact(body))
        }
      }
      message(detail)
      unlink(part)
      if (!is.na(status) && status %in% c(400L, 401L, 403L, 404L)) break
      if (attempt < max_attempts) Sys.sleep(retry_wait_seconds)
    }
    list(status = "FAILED", http = status, message = detail)
  }

  # Download each requested variable and year.
  for (variable in variables) {
    folder <- file.path(root, variable)
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    for (year in seq.int(start_year, end_year)) {
      filename <- sprintf("daymet_v4_daily_na_%s_%d.nc", variable, year)
      destination <- file.path(folder, filename)
      url <- paste0(base_url, filename)
      message("\n", filename)
      check <- if (skip_existing && file.exists(destination))
        validate_file(destination, variable, year) else list(ok = FALSE)
      if (check$ok) {
        result <- list(status = "SKIPPED_VALID", http = NA_integer_, message = "Existing file validated")
      } else {
        result <- download_file(url, destination, variable, year)
      }
      row <- data.frame(region = "North_America", variable = variable, year = year,
        status = result$status, http_status = result$http, file = destination,
        size_bytes = if (result$status != "FAILED") file.info(destination)$size else NA_real_,
        message = redact(result$message), timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
        stringsAsFactors = FALSE)
      results[[length(results) + 1L]] <- row
      write.table(row, log_file, sep = ",", row.names = FALSE,
                  col.names = !file.exists(log_file), append = file.exists(log_file), qmethod = "double")
      write.csv(do.call(rbind, results), summary_file, row.names = FALSE)
      if (!is.na(result$http) && result$http %in% c(401L, 403L))
        stop("Earthdata authentication failed. Check your token and application authorization.")
      if (result$status != "SKIPPED_VALID") Sys.sleep(pause_between_downloads)
    }
  }
  summary <- do.call(rbind, results)
  print(summary[, c("variable", "year", "status", "http_status")], row.names = FALSE)
  failed <- sum(summary$status == "FAILED")
  message("Output: ", root, "\nSummary: ", summary_file)
  if (failed) warning(failed, " tasks failed. Review Download_Summary.csv and rerun.")
  invisible(summary)
}

main()
