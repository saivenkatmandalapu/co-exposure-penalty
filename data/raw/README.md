# Raw data

Place the following public datasets here before running the build.

| Path | Source |
|---|---|
| `cbsa_definitions/cbsa_delineation_2023.xlsx` | OMB Bulletin 23-01 delineation files, US Census Bureau |
| `epa_faqsd/` | EPA Fused Air Quality Surface Downscaler, daily PM2.5 and ozone, 2015-2020 (https://www.epa.gov/hesc/rsig-related-downloadable-data-files) |
| `daymet/tmax/daymet_v4_daily_na_tmax_YYYY.nc` | Daymet V4 daily maximum temperature, ORNL DAAC |
| `prism/prism_{tmax,tdmean}_us_25m_YYYYMM/` | PRISM monthly 4 km maximum temperature and mean dew point |
| `acag_pm25/monthly/`, `acag_pm25/annual/` | ACAG V5.NA.05 PM2.5 |
| `di_pm25/geotiff_extracted/YYYYMM/` | Di et al. daily PM2.5 v1.10, NASA SEDAC (2015-2016) |
| `holc_redlining/_holc_redlining.geojson` | Mapping Inequality, University of Richmond |

Census tracts, ACS estimates and NOAA HMS smoke polygons are downloaded by the scripts.
