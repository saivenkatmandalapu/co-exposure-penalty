# Joint heat and PM2.5 exposure across US metropolitan areas

Code for Mandalapu, Sharma and Pillarisetti, *Joint Heat and PM2.5 Exposure Across US Metropolitan
Areas: Multi-Stressor Disparities, Historical Redlining, and a Multi-Metric Assessment Framework*.

The pipeline builds the analysis data from public sources and writes all numbers, tables and
figures in the paper to `output/`. Reported numbers are collected in `output/numbers.json`.

## Structure

- `pipeline/R/`: configuration and estimators
- `pipeline/A_build/`: data build
- `pipeline/B_analysis/`: analyses
- `pipeline/C_outputs/`: figures and `numbers.json`
- `output/`: results reported in the paper
- `data/raw/`: raw inputs (see `data/raw/README.md`)

## Running

Run from the repository root (R >= 4.5, Python >= 3.10).

```bash
Rscript pipeline/install_packages.R
python3 -m venv .venv
.venv/bin/pip install pandas numpy xarray netCDF4 rasterio pyproj earthengine-api

Rscript pipeline/A_build/A1_cbsa_tracts.R
GEE_PROJECT=<earth-engine-project> .venv/bin/python pipeline/A_build/A2_gee_modis_lst.py
Rscript pipeline/run_all.R build
```

`Rscript pipeline/run_all.R` reruns the analyses once `data/master_v3.csv` exists. Seeds are fixed in
`pipeline/R/00_config.R`. ACS data are retrieved with `tidycensus`, which needs a Census API key.

## License

MIT
