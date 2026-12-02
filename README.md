# Daymet Climate Data Tools

**CELT Lab | Center for Environmental Linkage and Translation**

## 1. Overview

This repository provides open-source R scripts for downloading, processing, and extracting Daymet daily climate data for environmental, epidemiological, and population health research.

Developed by the Center for Environmental Linkage and Translation (CELT Lab), these tools aim to improve the accessibility and usability of environmental data by providing standardized, reproducible workflows that require minimal experience with climate data processing, geographic information systems (GIS), or NetCDF files.

The scripts allow users to:

- Download daily Daymet climate data.
- Download data for North America or individual U.S. states.
- Extract daily climate estimates for geographic coordinates.
- Calculate area-weighted daily climate estimates for U.S. counties, ZIP Code Tabulation Areas (ZCTAs), and census tracts.
- Generate research-ready datasets for environmental exposure assessment.

## 2. About Daymet

Daymet provides gridded estimates of daily weather and climatological variables across North America at approximately 1 km spatial resolution.

| Characteristic | Description |
|---|---|
| Data product | Daymet Version 4, Revision 1 |
| Spatial resolution | 1 km |
| Temporal resolution | Daily |
| Geographic coverage | North American domain |
| File format | NetCDF |
| Data provider | NASA ORNL DAAC |
| Authentication | NASA Earthdata |

**Important:** Although the download scripts retrieve annual NetCDF files, each file contains daily climate estimates. These are not annual averages.

Daymet uses a 365-day calendar. During leap years, February 29 is included and December 31 is omitted.

### Available climate variables

| Variable | Description | Units |
|---|---|---|
| `tmax` | Daily maximum air temperature | °C |
| `tmin` | Daily minimum air temperature | °C |
| `prcp` | Daily precipitation | mm/day |
| `vp` | Water vapor pressure | Pa |
| `srad` | Shortwave radiation | W/m² |
| `swe` | Snow water equivalent | kg/m² |
| `dayl` | Day length | seconds |

## 3. Repository structure

The scripts are organized into sequential stages, allowing users to select the workflow most appropriate for their research.

### Stage 01: Data download

| Script | Description |
|---|---|
| `01a_Daymet_Download_North_America.R` | Downloads annual NetCDF files containing daily climate data for the North American domain. |
| `01b_Daymet_Download_States.R` | Downloads daily climate data for selected U.S. states. |

### Stage 02: Data extraction

| Script | Description |
|---|---|
| `02a_Daymet_Extract_Points.R` | Extracts daily climate estimates for latitude and longitude coordinates. |
| `02b_Daymet_Extract_Counties.R` | Calculates daily climate estimates for U.S. counties. |
| `02c_Daymet_Extract_ZCTA.R` | Calculates daily climate estimates for ZIP Code Tabulation Areas. |
| `02d_Daymet_Extract_Census_Tracts.R` | Calculates daily climate estimates for U.S. census tracts. |

Additional tools for temporal aggregation may be added in future releases.

## 4. Getting started

### Software requirements

Users will need:

- R
- RStudio (recommended)
- An internet connection
- Sufficient local storage for downloaded climate data
- A free NASA Earthdata account

R and RStudio can be downloaded from:

- R: https://cran.r-project.org/
- RStudio: https://posit.co/download/rstudio-desktop/

The R package requirements are provided within the individual scripts.

### NASA Earthdata authentication

Downloading Daymet data requires authentication through NASA Earthdata.

1. Create a free NASA Earthdata account at https://urs.earthdata.nasa.gov/.
2. Log in to your Earthdata account.
3. Generate an Earthdata access token.
4. Authorize the relevant ORNL DAAC data access application if required.
5. Configure the access token as instructed in the download script.

Never publicly share your Earthdata access token or include it in publicly accessible code.

Authentication is required for downloading data but is not required for extracting data from locally stored NetCDF files.

## 5. Downloading Daymet data

Two download options are provided.

### Option A: North America

Use `01a_Daymet_Download_North_America.R` to download annual NetCDF files covering the North American Daymet domain.

This option is appropriate for research involving multiple geographic regions or large-scale exposure assessment.

### Option B: U.S. states

Use `01b_Daymet_Download_States.R` to download data for selected U.S. states.

This option reduces storage requirements when research is restricted to specific states.

### User-defined settings

Users should review and modify the user settings section of the relevant download script before running it.

Settings include:

- Start year
- End year
- Climate variables
- Output directory
- State selection, where applicable
- Earthdata authentication

For example, a user may wish to download daily maximum and minimum temperature data for California from 2020 through 2021.

Download times and storage requirements depend on the geographic coverage, number of years, selected variables, and internet connection.

## 6. Extracting daily climate data

Once the required Daymet files have been downloaded, users can extract climate estimates using one of four geographic approaches.

### 6.1. Geographic coordinates

**Script:** `02a_Daymet_Extract_Points.R`

This script extracts daily climate estimates for individual geographic locations defined by latitude and longitude.

Users provide a CSV file containing the following columns:

| Column | Description |
|---|---|
| `ID` | Unique location or participant identifier |
| `Latitude` | Latitude in decimal degrees |
| `Longitude` | Longitude in decimal degrees |
| `InDate` | First date of the extraction period |
| `OutDate` | Last date of the extraction period |

Example input:

| ID | Latitude | Longitude | InDate | OutDate |
|---|---:|---:|---|---|
| 001 | 34.0522 | -118.2437 | 2020-01-01 | 2020-12-31 |
| 002 | 37.7749 | -122.4194 | 2020-03-01 | 2020-09-30 |
| 003 | 32.7157 | -117.1611 | 2020-06-01 | 2020-12-31 |

Dates should be formatted as `YYYY-MM-DD`.

Coordinates should be provided in decimal degrees using the WGS84 coordinate reference system.

This approach is particularly useful for residential exposure assessment, monitoring locations, and individual-level epidemiological studies.

### 6.2. Counties

**Script:** `02b_Daymet_Extract_Counties.R`

This script calculates area-weighted daily climate estimates for counties within selected U.S. states.

County boundaries are obtained from U.S. Census Bureau TIGER/Line geographic boundary files using R.

Users do not need to manually download county shapefiles.

Counties are identified using their county FIPS codes in the `County` column.

### 6.3. ZIP Code Tabulation Areas

**Script:** `02c_Daymet_Extract_ZCTA.R`

This script calculates area-weighted daily climate estimates for ZIP Code Tabulation Areas (ZCTAs).

ZCTA boundaries are obtained from U.S. Census Bureau geographic boundary files using R.

Geographic identifiers are provided in the `ZIP` column.

**Note:** ZCTAs are Census Bureau geographic representations of ZIP Code service areas. They are not identical to USPS ZIP Codes.

### 6.4. Census tracts

**Script:** `02d_Daymet_Extract_Census_Tracts.R`

This script calculates area-weighted daily climate estimates for census tracts within selected U.S. states.

Census tract boundaries are obtained from U.S. Census Bureau TIGER/Line geographic boundary files using R.

Geographic identifiers are provided in the `Tract` column.

## 7. Geographic boundary considerations

The geographic extraction scripts use a user-defined Census boundary year.

Users should select a boundary vintage appropriate for their research and apply it consistently across their study period.

Geographic identifiers should be stored as character variables to preserve leading zeros.

Area-weighted climate estimates represent the geographic area of each boundary rather than the spatial distribution of the population within that boundary. They should not be interpreted as population-weighted exposure estimates.

## 8. Recommended workflow

1. Identify the geographic region, study period, and climate variables required.
2. Download the relevant Daymet daily data using a Stage 01 script.
3. Select the appropriate geographic extraction method from Stage 02.
4. Configure the user-defined settings.
5. Run the extraction script.
6. Review the generated outputs and verify geographic and temporal coverage.
7. Link the extracted climate estimates to the relevant research dataset.

## 9. Data availability

The original Daymet climate data are publicly available through NASA ORNL DAAC.

- Daymet project: https://daymet.ornl.gov/
- NASA Earthdata: https://www.earthdata.nasa.gov/
- ORNL DAAC: https://daac.ornl.gov/
- U.S. Census Bureau TIGER/Line files: https://www.census.gov/geographies/mapping-files/time-series/geo/tiger-line-file.html

Processed environmental datasets may be made available through the CELT Lab Dataverse repository in the future.

## 10. Citation

If you use the Daymet Exposure Toolkit in your research, please cite both the toolkit and the original Daymet dataset.

Daymet Exposure Toolkit

O'Sharkey, K. (2026). Daymet Exposure Toolkit. Center for Environmental Linkage and Translation (CELT Lab), University of California, Los Angeles (UCLA).

https://github.com/CELT-Lab/DayMet

A permanent DOI will be provided following the archival release of the toolkit.

Original Daymet Dataset

Daymet: Daily Surface Weather Data on a 1-km Grid for North America, Version 4 R1. ORNL DAAC.

https://doi.org/10.3334/ORNLDAAC/2129

Users should also acknowledge the original Daymet data providers in accordance with the dataset's citation and acknowledgment guidelines.

## 11. About CELT Lab

The Center for Environmental Linkage and Translation (CELT Lab) develops accessible environmental data resources, reproducible computational tools, and innovative exposure assessment methods to advance environmental epidemiology and population health research.

Our aim is to reduce technical barriers to environmental data access and facilitate the integration of environmental exposures with health research.

**Connecting Environment, Data and Health.**

GitHub: https://github.com/CELT-Lab

## 12. Development status and feedback

These tools are under active development. Users should independently verify that the generated estimates are appropriate for their intended research applications.

Bug reports, suggestions, and methodological feedback are welcome through the GitHub Issues feature.
