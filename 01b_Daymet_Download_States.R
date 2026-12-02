# SCRIPT: 01b_Daymet_Download_States.R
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
# Download annual NetCDF files of DAILY Daymet V4 R1 data, native 1 km grid.
# Source: https://doi.org/10.3334/ORNLDAAC/2129
# Tutorial: https://ornldaac.github.io/daymet/tutorials/tutorial-daymet-tvasubset/
# No participant data, averaging, resampling or monthly downloads required.
# Geographic subsets are rectangular grid extents, not polygon masks.
# Daymet has 365 days per year: leap years include Feb 29 and omit Dec 31.
#
# EARTHDATA AUTHENTICATION
# 1. Register: https://urs.earthdata.nasa.gov/users/new
# 2. Log in: https://urs.earthdata.nasa.gov/
# 3. Select Generate Token and copy your access token.
# 4. Run this script and paste the token when prompted.

# USER SETTINGS

# Two-letter USPS abbreviations only.
# Examples: c("CA"), c("CA", "NV", "AZ"), c("AK", "HI").
# Selected states are downloaded separately.
states <- c("CA")

# Study years (inclusive).
start_year <- 2020
end_year <- 2020

# Meteorological variables (native units):
# tmax = Daily maximum temperature (degrees C)
# tmin = Daily minimum temperature (degrees C)
# vp   = Daily vapor pressure (Pa)
# prcp = Daily precipitation (mm/day)
# srad = Shortwave radiation (W/m2)
# swe  = Snow water equivalent (kg/m2)
# dayl = Day length (seconds)
# variables <- c("tmax", "tmin")
variables <- c("tmax")

# Output directory
output_dir <- "~/Desktop/Daymet"

# INTERNAL SETTINGS
# Users generally do not need to edit below this point.
buffer_km <- 5
boundary_year <- 2024
max_attempts <- 3L
retry_wait_seconds <- 15
download_timeout_seconds <- 7200
pause_between_downloads <- 2
skip_existing <- TRUE
collection_id <- "C2532426483-ORNL_CLOUD"

# INSTALL PACKAGES
packages <- c("httr", "ncdf4", "getPass", "sf", "tigris")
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
options(tigris_use_cache = TRUE)

# VALIDATE SETTINGS
valid_states <- c(state.abb, "DC")
valid_variables <- c("tmax", "tmin", "vp", "prcp", "srad", "swe", "dayl")
if (!length(states) || anyNA(states) ||
    !all(states %in% valid_states)) stop("Use valid uppercase USPS state abbreviations.")
valid_year <- function(x) is.numeric(x) && length(x) == 1L &&
  is.finite(x) && x == floor(x) && x >= 1980 && x < as.integer(format(Sys.Date(), "%Y"))
if (!valid_year(start_year) || !valid_year(end_year) || start_year > end_year)
  stop("Supply valid completed calendar years, starting in 1980 or later.")
if (!length(variables) || anyNA(variables) || !all(variables %in% valid_variables))
  stop("Invalid meteorological variable selection.")
variables <- unique(variables)
regions <- unique(states)
output_dir <- path.expand(output_dir)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output_dir)) stop("Cannot create output directory.")

# URL HELPERS
make_granule_url <- function(domain, variable, year) {
  paste0("https://opendap.earthdata.nasa.gov/collections/", collection_id,
         "/granules/", sprintf("Daymet_Daily_V4R1.daymet_v4_daily_%s_%s_%d.nc",
         domain, variable, year))
}
make_dap_url <- function(granule_url, constraint) {
  paste0(granule_url, ".dap.nc4?dap4.ce=", URLencode(constraint, reserved = TRUE))
}

# MAIN WORKFLOW
main <- function() {
  token <- trimws(Sys.getenv("EARTHDATA_TOKEN", unset = ""))
  if (!nzchar(token)) token <- getPass::getPass("Enter your NASA Earthdata access token:")
  if (length(token) != 1L || is.na(token) || !nzchar(trimws(token)))
    stop("No Earthdata token provided.")
  token <- trimws(token)

  # Download to a temporary file; do not publish incomplete downloads.
  download_request <- function(url, destination) {
    part <- paste0(destination, ".part")
    status <- NA_integer_
    message_text <- "Unknown error"
    for (attempt in seq_len(max_attempts)) {
      unlink(part)
      message("Download attempt ", attempt, " of ", max_attempts)
      response <- tryCatch(httr::GET(url,
        httr::add_headers(Authorization = paste("Bearer", token)),
        httr::write_disk(part, overwrite = TRUE),
        httr::timeout(download_timeout_seconds), httr::progress()), error = identity)
      if (inherits(response, "error")) {
        status <- NA_integer_
        message_text <- gsub(token, "[REDACTED]", conditionMessage(response), fixed=TRUE)
      } else {
        status <- httr::status_code(response)
        message_text <- paste("HTTP status", status)
        if (status != 200L && file.exists(part)) {
          body <- tryCatch(readChar(part, min(file.info(part)$size, 4096), useBytes=TRUE), error=function(e) "")
          message_text <- paste(message_text, gsub(token,"[REDACTED]",body,fixed=TRUE))
        }
        message(message_text)
        if (status == 200L && file.exists(part) && file.info(part)$size > 0) {
          nc <- tryCatch(ncdf4::nc_open(part), error = function(e) NULL)
          if (!is.null(nc)) {
            ncdf4::nc_close(nc)
            return(list(success = TRUE, file = part, status = status, message = "Downloaded"))
          }
          message_text <- "Response is not a readable NetCDF file"
        }
        if (status %in% c(400L, 401L, 403L, 404L, 413L, 494L)) break
      }
      if (attempt < max_attempts) Sys.sleep(retry_wait_seconds * attempt)
    }
    unlink(part)
    list(success = FALSE, file = part, status = status, message = message_text)
  }

  # Retrieve native coordinate vectors and projection once per domain.
  read_grid <- function(domain) {
    url <- make_granule_url(domain, "tmax", start_year)
    dest <- tempfile(fileext = ".nc")
    on.exit(unlink(c(dest, paste0(dest, ".part"))), add = TRUE)
    constraint <- if (domain == "na")
      "/x[0:1:7813];/y[0:1:8074];/lambert_conformal_conic" else
      "/x;/y;/lambert_conformal_conic"
    result <- download_request(make_dap_url(url, constraint), dest)
    if (!result$success && domain == "na" && !result$status %in% c(401L,403L,404L))
      result <- download_request(make_dap_url(url, "/x;/y;/lambert_conformal_conic"), dest)
    if (!result$success) stop("Unable to retrieve ", domain, " grid: ", result$message)
    nc <- ncdf4::nc_open(result$file)
    on.exit(ncdf4::nc_close(nc), add = TRUE, after = FALSE)
    x <- ncdf4::ncvar_get(nc, "x")
    y <- ncdf4::ncvar_get(nc, "y")
    a <- ncdf4::ncatt_get(nc, "lambert_conformal_conic")
    if (length(x) < 2L || length(y) < 2L ||
        !all(abs(abs(diff(x))-1000) < 0.1) || !all(abs(abs(diff(y))-1000) < 0.1))
      stop("Unexpected native grid resolution.")
    crs <- paste("+proj=lcc", paste0("+lat_1=", a$standard_parallel[1]),
      paste0("+lat_2=", tail(a$standard_parallel, 1)),
      paste0("+lat_0=", a$latitude_of_projection_origin),
      paste0("+lon_0=", a$longitude_of_central_meridian),
      paste0("+x_0=", a$false_easting), paste0("+y_0=", a$false_northing),
      paste0("+a=", a$semi_major_axis), paste0("+rf=", a$inverse_flattening),
      "+units=m +no_defs")
    if (is.na(sf::st_crs(crs))) stop("Invalid Daymet projection metadata.")
    list(x = x, y = y, crs = crs, projection = a)
  }

  # Validate annual file structure, coordinates, calendar and sample data.
  validate_netcdf <- function(file, variable, year, x, y) {
    tryCatch({
      nc <- ncdf4::nc_open(file)
      on.exit(ncdf4::nc_close(nc), add = TRUE)
      ensure <- function(ok, msg) if (!isTRUE(ok)) stop(msg)
      ensure(all(c(variable, "lat", "lon", "yearday", "time_bnds",
        "lambert_conformal_conic") %in% names(nc$var)), "Missing required variables")
      for (d in c("x", "y", "time"))
        ensure(isTRUE(nc$dim[[d]]$create_dimvar), paste("Missing coordinate", d))
      ensure(identical(vapply(nc$var[[variable]]$dim, function(d) d$name, character(1)),
        c("x", "y", "time")), "Unexpected variable dimensions")
      ensure(nc$dim$x$len == length(x) && nc$dim$y$len == length(y) &&
        nc$dim$time$len == 365L && nc$dim$nv$len == 2L, "Incorrect dimensions")
      ensure(isTRUE(all.equal(as.numeric(ncdf4::ncvar_get(nc,"x")), as.numeric(x), tolerance=1e-9)) &&
        isTRUE(all.equal(as.numeric(ncdf4::ncvar_get(nc,"y")), as.numeric(y), tolerance=1e-9)),
        "Grid coordinates differ")
      ensure(identical(as.integer(ncdf4::ncvar_get(nc,"yearday")), 1:365), "Incorrect yearday")
      units <- ncdf4::ncatt_get(nc,"time","units")$value
      ensure(is.character(units) && grepl("^days since ", units), "Unexpected time units")
      origin <- as.Date(substr(sub("^days since ", "", units), 1, 10))
      dates <- as.Date(floor(ncdf4::ncvar_get(nc,"time")), origin=origin)
      expected <- seq(as.Date(sprintf("%d-01-01",year)), by="day", length.out=365L)
      ensure(all(dates == expected), "Invalid annual calendar")
      ensure(ncdf4::ncatt_get(nc,"lambert_conformal_conic","grid_mapping_name")$value ==
        "lambert_conformal_conic", "Incorrect projection")
      for (day in c(1L,183L,365L)) {
        # Sample several locations without allocating the full annual array.
        for (fx in c(0,0.5,1)) for (fy in c(0,0.5,1)) {
          nx <- min(10L,length(x)); ny <- min(10L,length(y))
          block <- ncdf4::ncvar_get(nc,variable,
            start=c(1L+floor(fx*(length(x)-nx)),1L+floor(fy*(length(y)-ny)),day),
            count=c(nx,ny,1L))
          ensure(!any(is.infinite(block)), "Infinite values encountered")
        }
      }
      list(ok=TRUE, message="Validation passed")
    }, error=function(e) list(ok=FALSE,message=conditionMessage(e)))
  }

  # Retrieve fixed Census boundaries.
  us <- tigris::states(year=boundary_year, cb=FALSE, progress_bar=FALSE)
  grids <- list()
  all_logs <- list()
  auth_failed <- FALSE
  for (region in regions) {
    domain <- if (region == "HI") "hi" else "na"
    region_dir <- file.path(output_dir,region)
    boundary_dir <- file.path(region_dir,"Boundaries")
    metadata_dir <- file.path(region_dir,"Metadata")
    log_dir <- file.path(region_dir,"Logs")
    for (d in c(boundary_dir,metadata_dir,log_dir)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
    log_file <- file.path(log_dir,"Download_Log.csv")
    record <- function(variable,year,file,status,http,message_text) {
      row <- data.frame(region=region,variable=variable,year=year,status=status,
        http_status=http,file=file,size_bytes=if(file.exists(file)) file.info(file)$size else NA_real_,
        message=message_text,timestamp=format(Sys.time(),"%Y-%m-%d %H:%M:%S"))
      write.table(row,log_file,sep=",",row.names=FALSE,col.names=!file.exists(log_file),
        append=file.exists(log_file),quote=TRUE)
      all_logs[[length(all_logs)+1L]] <<- row
    }
    # Select state boundaries by native Census USPS field.
    selected <- region
    boundary <- us[us$STUSPS %in% selected,]
    if (!all(selected %in% boundary$STUSPS)) stop("Missing Census boundaries: ",region)
    if (is.null(grids[[domain]])) {
      grid_result <- tryCatch(read_grid(domain),error=identity)
      if (inherits(grid_result,"error")) {
        for (v in variables) for (yr in seq.int(start_year,end_year))
          record(v,yr,file.path(region_dir,"NetCDF",v,sprintf("Daymet_V4R1_%s_%s_%d.nc",region,v,yr)),
            "FAILED",NA_integer_,conditionMessage(grid_result))
        warning(conditionMessage(grid_result)); next
      }
      grids[[domain]] <- grid_result
    }
    grid <- grids[[domain]]
    boundary <- sf::st_make_valid(boundary)
    projected <- sf::st_make_valid(sf::st_transform(boundary,grid$crs))
    projected <- sf::st_sf(region=region,geometry=sf::st_union(sf::st_geometry(projected)))
    buffered <- sf::st_buffer(projected,dist=buffer_km*1000)
    bb <- sf::st_bbox(buffered)
    xi <- which(grid$x >= bb["xmin"]-500 & grid$x <= bb["xmax"]+500)
    yi <- which(grid$y >= bb["ymin"]-500 & grid$y <= bb["ymax"]+500)
    if (!length(xi) || !length(yi)) stop("No Daymet grid overlap: ",region)
    if (bb["xmin"] < min(grid$x)-500 || bb["xmax"] > max(grid$x)+500 ||
        bb["ymin"] < min(grid$y)-500 || bb["ymax"] > max(grid$y)+500)
      warning(region,": boundary extends outside the available grid; only overlap retained.")
    xi <- seq.int(min(xi),max(xi)); yi <- seq.int(min(yi),max(yi))
    x <- grid$x[xi]; y <- grid$y[yi]
    extent <- sf::st_as_sfc(sf::st_bbox(c(xmin=min(x)-500,ymin=min(y)-500,
      xmax=max(x)+500,ymax=max(y)+500),crs=sf::st_crs(grid$crs)))
    boundaries <- list(Study_Boundary=sf::st_transform(boundary,4326),
      Study_Boundary_Daymet_CRS=projected,Study_Boundary_Buffered=buffered,
      Downloaded_Grid_Extent=sf::st_sf(region=region,geometry=extent))
    for (nm in names(boundaries)) sf::st_write(boundaries[[nm]],
      file.path(boundary_dir,paste0(nm,".gpkg")),delete_dsn=TRUE,quiet=TRUE)
    x_range <- sprintf("[%d:1:%d]",min(xi)-1L,max(xi)-1L)
    y_range <- sprintf("[%d:1:%d]",min(yi)-1L,max(yi)-1L)
    time_range <- "[0:1:364]"
    saveRDS(list(region=region,domain=domain,collection_id=collection_id,
      start_year=start_year,end_year=end_year,variables=variables,boundary_year=boundary_year,
      buffer_km=buffer_km,crs=grid$crs,x=x,y=y,x_range=x_range,y_range=y_range,
      projection=grid$projection),file.path(metadata_dir,"Download_Configuration.rds"))
    saveRDS(list(x=x,y=y),file.path(metadata_dir,"Grid_Coordinates.rds"))
    writeLines(capture.output(sessionInfo()),file.path(metadata_dir,"Session_Info.txt"))
    plan <- expand.grid(variable=variables,year=seq.int(start_year,end_year),stringsAsFactors=FALSE)
    plan$region <- region
    plan$n_days <- 365L
    plan$estimated_raw_gb <- as.double(length(x))*length(y)*365*4/1e9
    write.csv(plan,file.path(metadata_dir,"Download_Plan.csv"),row.names=FALSE)
    message(region,": ",length(x)," x ",length(y)," cells; estimated raw GB per annual variable: ",
      round(plan$estimated_raw_gb[1],2))
    for (i in seq_len(nrow(plan))) {
      v <- plan$variable[i]; yr <- plan$year[i]
      dest_dir <- file.path(region_dir,"NetCDF",v)
      dir.create(dest_dir,recursive=TRUE,showWarnings=FALSE)
      dest <- file.path(dest_dir,sprintf("Daymet_V4R1_%s_%s_%d.nc",region,v,yr))
      message("\n",region," | ",v," | ",yr)
      if (skip_existing && file.exists(dest)) {
        check <- validate_netcdf(dest,v,yr,x,y)
        if (check$ok) { record(v,yr,dest,"SKIPPED_VALID",NA_integer_,check$message); next }
        message("Existing file failed validation: ",check$message)
      }
      constraint <- paste(paste0("/x",x_range),paste0("/y",y_range),
        paste0("/time",time_range),paste0("/lat",y_range,x_range),
        paste0("/lon",y_range,x_range),paste0("/yearday",time_range),
        paste0("/time_bnds",time_range,"[0:1:1]"),"/lambert_conformal_conic",
        paste0("/",v,time_range,y_range,x_range),sep=";")
      result <- download_request(make_dap_url(make_granule_url(domain,v,yr),constraint),dest)
      if (!result$success) {
        record(v,yr,dest,"FAILED",result$status,result$message)
        if (result$status %in% c(401L,403L)) { auth_failed <- TRUE; break }
      } else {
        check <- validate_netcdf(result$file,v,yr,x,y)
        if (!check$ok) {
          unlink(result$file); record(v,yr,dest,"FAILED_VALIDATION",result$status,check$message)
        } else {
          # Preserve an existing file until its replacement has been validated.
          if (file.exists(dest)) unlink(dest)
          if (file.rename(result$file,dest)) {
            record(v,yr,dest,"DOWNLOADED",result$status,check$message)
          } else {
            record(v,yr,dest,"FAILED",result$status,paste("Cannot rename temporary file",result$file))
          }
        }
      }
      Sys.sleep(pause_between_downloads)
    }
    if (auth_failed) break
  }
  # Final run summary (historical per-region logs remain intact).
  if (length(all_logs)) {
    summary <- do.call(rbind,all_logs)
    write.csv(summary,file.path(output_dir,"Download_Summary_States.csv"),row.names=FALSE)
    print(table(summary$status))
    failed <- !summary$status %in% c("DOWNLOADED","SKIPPED_VALID")
    if (any(failed)) warning(sum(failed)," tasks failed. Review Download_Summary_States.csv and rerun.")
  }
  if (auth_failed) stop("Earthdata authorization failed. Check your token and application approval.")
  message("Run finished. Output: ",output_dir)
  invisible(NULL)
}

# RUN DOWNLOADS
main()
