# SCRIPT: 02c_Daymet_Extract_ZCTA.R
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
# Daily coverage-weighted ZCTA means from Daymet V4 R1.
# Native units and grid retained; no population weighting or resampling.
# Source: https://doi.org/10.3334/ORNLDAAC/2129
# Boundaries: US Census TIGER/Line, downloaded automatically.
# December 31 in leap years is retained with NA exposures.

# USER SETTINGS

# Geographic region: "all" (50 states and DC) or "state".
region_type <- "state"
states <- c("CA")

# Census boundary vintage.
boundary_year <- 2024

# Study years (inclusive).
start_year <- 2020
end_year <- 2021

# Select North_America or a state directory (e.g., CA).
daymet_dir <- "~/Desktop/Daymet/CA"

# Select one or more meteorological variables.
# Example: c("tmax", "tmin", "vp")
variables <- c("tmax")

output_dir <- "~/Desktop/Daymet/Extracted/ZCTAs"

# INTERNAL SETTINGS
# Number of daily layers read together for each ZCTA.
day_batch_size <- 16L
# Minimum fraction of ZCTA polygon covered by the rectangular grid.
min_grid_coverage <- 0.999

packages <- c("data.table", "ncdf4", "sf", "terra", "exactextractr", "tigris")
for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) {
    if (Sys.info()[["sysname"]] %in% c("Darwin", "Windows")) {
      install.packages(p, repos = "https://cloud.r-project.org", type = "binary")
    } else install.packages(p, repos = "https://cloud.r-project.org")
  }
}
library(data.table)
options(tigris_use_cache = TRUE)

# Validate settings and locate source files.
if (!region_type %in% c("all", "state")) stop("Invalid region_type.")
if (region_type == "all") states <- c(state.abb, "DC")
if (!length(states) || anyNA(states) || !all(states %in% c(state.abb, "DC"))) stop("Use valid two-letter state codes.")
states <- unique(states)
if (length(start_year) != 1L || length(end_year) != 1L || any(!is.finite(c(start_year, end_year))) || start_year > end_year || any(c(start_year,end_year) %% 1 != 0)) stop("Invalid study years.")
allowed <- c("tmax", "tmin", "vp", "prcp", "srad", "swe", "dayl")
if (!length(variables) || anyNA(variables) || !all(variables %in% allowed)) stop("Invalid variables.")
variables <- unique(variables)
daymet_dir <- path.expand(daymet_dir)
output_dir <- path.expand(output_dir)
if (!dir.exists(daymet_dir)) stop("Daymet directory not found: ", daymet_dir)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output_dir) || file.access(output_dir, 2) != 0) stop("Output directory is not writable.")
years <- seq.int(start_year, end_year)
files <- list.files(daymet_dir, pattern = "\\.nc4?$", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
plan <- CJ(Year = years, Variable = variables)
plan[, File := vapply(seq_len(.N), function(i) {
  hit <- files[grepl(sprintf("_%s_%d\\.nc4?$", Variable[i], Year[i]), basename(files), ignore.case = TRUE)]
  if (length(hit) != 1L) stop("Expected one file for ", Variable[i], " ", Year[i], "; found ", length(hit), ". Select a single domain directory.")
  hit
}, character(1))]

# Retrieve national ZCTA boundaries and select by state intersection.
# ZCTAs can cross state borders; retain entire polygons, not clipped pieces.
# A positive-area intersection is required (boundary touching is insufficient).
message("Downloading ZCTA boundaries...")
zctas <- tigris::zctas(year = boundary_year, cb = FALSE, class = "sf")
key <- intersect(c("GEOID20", "GEOID10", "GEOID", "ZCTA5CE20", "ZCTA5CE10"), names(zctas))
if (!length(key)) stop("Cannot identify ZCTA code column for this boundary vintage.")
zctas$ZIP <- as.character(zctas[[key[1]]])
# Use planar GEOS operations in a global equal-area projection.
# This avoids s2 errors from duplicate vertices in Census polygons.
# Keep full ZCTA polygons; use interior intersection only for selection.
selection_crs <- 6933
repair_polygons <- function(x) {
  x <- sf::st_transform(x, selection_crs)
  x <- sf::st_make_valid(x)
  x <- suppressWarnings(sf::st_collection_extract(x, "POLYGON"))
  x <- x[!sf::st_is_empty(x), , drop = FALSE]
  if (any(!sf::st_is_valid(x))) stop("Invalid polygons remain after geometry repair.")
  x
}
zctas <- repair_polygons(zctas[, "ZIP", drop = FALSE])
message("Selecting ZCTAs intersecting requested states...")
st <- tigris::states(year = boundary_year, cb = FALSE, class = "sf")
st <- st[st$STUSPS %in% states, ]
if (!nrow(st)) stop("No selected state boundaries found.")
st <- repair_polygons(st)
# Interior-interior intersection excludes boundary-only touching.
# Avoid constructing a national union or clipping the ZCTA polygons.
hits <- lengths(sf::st_relate(zctas, st, pattern = "T********")) > 0L
zctas <- zctas[hits, , drop = FALSE]
zctas <- zctas[order(zctas$ZIP), ]
if (!nrow(zctas) || anyDuplicated(zctas$ZIP)) stop("Invalid ZCTA identifiers.")
sf::st_write(zctas, file.path(output_dir, sprintf("ZCTA_Boundaries_%d.gpkg", boundary_year)), layer = "zctas", delete_layer = TRUE, quiet = TRUE)

# Read native projection metadata.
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


# Read a regular 1 km grid and calculate daily ZCTA means.
# Read only the rectangular window around each ZCTA, in time batches.
extract_zctas <- function(file, variable, year, zctas) {
  nc <- ncdf4::nc_open(file)
  on.exit(ncdf4::nc_close(nc))
  if (!variable %in% names(nc$var)) stop("Missing variable: ", variable)
  dims <- vapply(nc$var[[variable]]$dim, function(d) d$name, character(1))
  if (!identical(dims, c("x", "y", "time"))) stop("Unexpected dimension order: ", file)
  x <- ncdf4::ncvar_get(nc, "x")
  y <- ncdf4::ncvar_get(nc, "y")
  for (axis in list(x,y)) {
    if (length(axis) < 2L || any(!is.finite(axis)) || any(abs(diff(axis) - diff(axis)[1]) > 0.01) || abs(abs(diff(axis)[1])-1000) > 0.01) stop("Expected regular 1 km grid.")
  }
  time <- ncdf4::ncvar_get(nc, "time")
  units <- ncdf4::ncatt_get(nc, "time", "units")$value
  if (!grepl("^days since [0-9]{4}-[0-9]{2}-[0-9]{2}", units)) stop("Unsupported time units: ", units)
  dates <- as.Date(floor(time), origin = as.Date(substr(sub("^days since ", "", units),1,10)))
  expected <- seq(as.Date(sprintf("%d-01-01",year)), by="day", length.out=365L)
  if (length(dates)!=365L || anyNA(dates) || !all(dates == expected)) stop("Unexpected Daymet dates in ",file,"; observed ",paste(range(dates),collapse=" to "))
  crs <- get_crs(nc, variable)
  poly <- sf::st_make_valid(sf::st_transform(zctas, crs))
  extent <- sf::st_bbox(c(xmin=min(x)-500,ymin=min(y)-500,xmax=max(x)+500,ymax=max(y)+500), crs=crs)
  domain <- sf::st_as_sfc(extent)
  values <- matrix(NA_real_, nrow(poly), 365L)
  valid_fraction <- values
  coverage <- numeric(nrow(poly))
  for (i in seq_len(nrow(poly))) {
    g <- poly[i, ]
    area <- as.numeric(sf::st_area(g))
    if (!is.finite(area) || area <= 0) next
    overlap <- suppressWarnings(sf::st_intersection(sf::st_geometry(g), domain))
    coverage[i] <- min(1, sum(as.numeric(sf::st_area(overlap)))/area)
    if (coverage[i] < min_grid_coverage) next
    bb <- sf::st_bbox(g)
    ix <- which(x+500 > bb["xmin"] & x-500 < bb["xmax"])
    iy <- which(y+500 > bb["ymin"] & y-500 < bb["ymax"])
    if (!length(ix) || !length(iy)) next
    nx <- length(ix); ny <- length(iy)
    # terra cell order: west to east, north to south.
    xo <- order(x[ix]); yo <- order(y[iy], decreasing=TRUE)
    r <- terra::rast(nrows=ny,ncols=nx,xmin=min(x[ix])-500,xmax=max(x[ix])+500,ymin=min(y[iy])-500,ymax=max(y[iy])+500,crs=crs$wkt)
    terra::values(r) <- 1
    # Calculate polygon overlap fractions once, then reuse for every day.
    w <- exactextractr::exact_extract(r, g, include_cell=TRUE, progress=FALSE)[[1]]
    if (!nrow(w)) next
    cells <- w$cell
    weights <- w$coverage_fraction
    total_weight <- sum(weights)
    if (!is.finite(total_weight) || total_weight <= 0) next
    for (t0 in seq.int(1L,365L,by=day_batch_size)) {
      nt <- min(day_batch_size,366L-t0)
      a <- ncdf4::ncvar_get(nc,variable,start=c(min(ix),min(iy),t0),count=c(nx,ny,nt),collapse_degen=FALSE)
      for (j in seq_len(nt)) {
        z <- as.vector(a[xo,yo,j,drop=FALSE])[cells]
        ok <- is.finite(z)
        valid_fraction[i,t0+j-1L] <- sum(weights[ok])/total_weight
        if (any(ok)) values[i,t0+j-1L] <- sum(z[ok]*weights[ok])/sum(weights[ok])
      }
    }
    if (i %% 25L == 0L || i == nrow(poly)) message("  ZCTAs processed: ",i," / ",nrow(poly))
  }
  list(dates=dates, values=values, coverage=coverage, valid_fraction=valid_fraction)
}

# Process and export one calendar year at a time.
summary_rows <- list()
for (year in years) {
  message("Processing ",year)
  dates <- seq(as.Date(sprintf("%d-01-01",year)),as.Date(sprintf("%d-12-31",year)),by="day")
  n <- nrow(zctas); nd <- length(dates)
  out <- data.table(ZIP=rep(as.character(zctas$ZIP),each=nd),Date=rep(dates,n))
  final <- file.path(output_dir,sprintf("Daymet_ZCTA_Daily_%d.csv",year))
  for (v in variables) {
    message("Extracting ",v)
    source <- plan[Year==year & Variable==v,File]
    result <- extract_zctas(source,v,year,zctas)
    m <- matrix(NA_real_,n,nd)
    m[,match(result$dates,dates)] <- result$values
    out[, (v) := as.vector(t(m))]
    qc <- data.table(ZIP=as.character(zctas$ZIP),GridCoverage=result$coverage,ValidDays=rowSums(is.finite(result$values)),MeanValidCellFraction=rowMeans(result$valid_fraction,na.rm=TRUE))
    qc[!is.finite(MeanValidCellFraction),MeanValidCellFraction:=NA_real_]
    fwrite(qc,file.path(output_dir,sprintf("Coverage_%s_%d.csv",v,year)))
    summary_rows[[length(summary_rows)+1L]] <- data.table(Year=year,Variable=v,ZCTAs=n,ZCTADays=nrow(out),MissingDays=sum(is.na(out[[v]])),ZCTAsInsufficientGrid=sum(result$coverage<min_grid_coverage),Source=source,File=final)
    if (any(result$coverage<min_grid_coverage)) warning("Some zctas lack sufficient grid coverage; see coverage CSV.")
    rm(result,m)
  }
  tmp <- paste0(final,".part")
  fwrite(out,tmp,na="NA")
  if (!file.rename(tmp,final)) stop("Could not finalize output: ",final)
  fwrite(rbindlist(summary_rows),file.path(output_dir,"Extraction_Summary.csv"))
  message("Saved: ",final)
}
message("ZCTA extraction complete.")
