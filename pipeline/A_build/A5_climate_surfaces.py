# Daymet, PRISM, ACAG and Di et al. surfaces at tract internal points.
import os
from pathlib import Path
import time
import numpy as np
import pandas as pd
import xarray as xr
import rasterio
from pyproj import Transformer

ROOT = Path(os.environ.get("COEXP_ROOT", Path(__file__).resolve().parents[2]))
RAW = ROOT / "data/raw"
REV = ROOT / "data"
YEARS = range(2015, 2021)
MONTHS = [6, 7, 8]
MON3 = {6: "JUN", 7: "JUL", 8: "AUG"}

pts = pd.read_csv(REV / "tract_lookup.csv", dtype={"GEOID": str})[["GEOID", "lon", "lat"]]
print(f"{len(pts):,} study tracts")

def log(*a): print(time.strftime("%H:%M:%S"), *a, flush=True)

# ---------------------------------------------------------------- Daymet ----
# Read one day at a time (only the study bounding box), then pick each tract's
# nearest cell by integer index. Pointwise .sel() on the 11 GB files made the
# netCDF backend read huge orthogonal blocks and ran for hours per file.
# JJA is selected by calendar date (Daymet drops Dec 31 in leap years, so a
# fixed day-of-year window would shift by one day in 2016 and 2020).
import netCDF4
DAYMET_CRS = ("+proj=lcc +lon_0=-100 +lat_0=42.5 +lat_1=25 +lat_2=60 "
              "+x_0=0 +y_0=0 +ellps=WGS84 +units=m +no_defs")
tx, ty = Transformer.from_crs("EPSG:4326", DAYMET_CRS, always_xy=True).transform(pts.lon.values, pts.lat.values)
daily, summ = [], []
DAYMET_DONE = (REV / "daymet_summer.csv").exists() and (REV / "daymet_tmax_daily_jja.csv.gz").exists()
if DAYMET_DONE: log("Daymet outputs exist - skipping")
for yr in ([] if DAYMET_DONE else YEARS):
    log("Daymet", yr, "tmax")
    nc = netCDF4.Dataset(RAW / f"daymet/tmax/daymet_v4_daily_na_tmax_{yr}.nc")
    nc.set_auto_mask(False)
    xg = nc.variables["x"][:]; yg = nc.variables["y"][:]
    ix = np.rint((tx - xg[0]) / (xg[1] - xg[0])).astype(int)
    iy = np.rint((ty - yg[0]) / (yg[1] - yg[0])).astype(int)
    assert ix.min() >= 0 and ix.max() < len(xg) and iy.min() >= 0 and iy.max() < len(yg)
    assert np.abs(xg[ix] - tx).max() <= 500.01 and np.abs(yg[iy] - ty).max() <= 500.01   # nearest 1-km cell
    r0, r1, c0, c1 = iy.min(), iy.max() + 1, ix.min(), ix.max() + 1
    tv = nc.variables["time"]
    dts = pd.to_datetime([d.strftime("%Y-%m-%d") for d in
                          netCDF4.num2date(tv[:], tv.units, getattr(tv, "calendar", "standard"))])
    sel = np.where(dts.month.isin(MONTHS))[0]
    var = nc.variables["tmax"]
    fill = getattr(var, "_FillValue", None)
    v = np.empty((len(sel), len(pts)), dtype="float32")
    for k, t in enumerate(sel):
        blk = var[t, r0:r1, c0:c1]
        v[k] = blk[iy - r0, ix - c0]
        if k % 23 == 0: log("   day", k + 1, "of", len(sel))
    if fill is not None: v[v == fill] = np.nan
    v[v < -100] = np.nan
    nc.close()
    dates = dts[sel]
    summ.append(pd.DataFrame({"GEOID": pts.GEOID, "year": yr, "daymet_tmax_summer": np.nanmean(v, axis=0)}))
    daily.append(pd.DataFrame({"GEOID": np.tile(pts.GEOID.values, len(dates)),
                               "date": np.repeat(dates.date, len(pts)),
                               "daymet_tmax": v.reshape(-1)}))
    log("Daymet", yr, "done:", len(sel), "days,", int(np.isnan(v).all(axis=0).sum()), "tracts all-missing")
if not DAYMET_DONE:
    pd.concat(summ).to_csv(REV / "daymet_summer.csv", index=False)
    pd.concat(daily).to_csv(REV / "daymet_tmax_daily_jja.csv.gz", index=False, float_format="%.2f")

# ----------------------------------------------------------------- PRISM ----
def sample_bil(path):
    with rasterio.open(path) as r:
        t = Transformer.from_crs("EPSG:4326", r.crs, always_xy=True)
        x, y = t.transform(pts.lon.values, pts.lat.values)
        v = np.array([s[0] for s in r.sample(zip(x, y))], dtype="float64")
        v[v == r.nodata] = np.nan
        return v

def heat_index_c(t_c, td_c):
    """NWS heat index (Rothfusz with Steadman adjustment) from air temp and dew point (deg C)."""
    rh = 100 * np.exp(17.625 * td_c / (243.04 + td_c)) / np.exp(17.625 * t_c / (243.04 + t_c))
    T = t_c * 9 / 5 + 32
    hi = 0.5 * (T + 61.0 + (T - 68.0) * 1.2 + rh * 0.094)
    full = (-42.379 + 2.04901523 * T + 10.14333127 * rh - 0.22475541 * T * rh - 6.83783e-3 * T**2
            - 5.481717e-2 * rh**2 + 1.22874e-3 * T**2 * rh + 8.5282e-4 * T * rh**2 - 1.99e-6 * T**2 * rh**2)
    use = (hi + T) / 2 >= 80
    hi = np.where(use, full, hi)
    adj1 = (rh < 13) & (T >= 80) & (T <= 112)
    hi = np.where(adj1, hi - ((13 - rh) / 4) * np.sqrt(np.clip((17 - np.abs(T - 95)) / 17, 0, None)), hi)
    adj2 = (rh > 85) & (T >= 80) & (T <= 87)
    hi = np.where(adj2, hi + ((rh - 85) / 10) * ((87 - T) / 5), hi)
    return (hi - 32) * 5 / 9

rows = []
PRISM_DONE = (REV / "prism_summer.csv").exists()
if PRISM_DONE: log("PRISM output exists - skipping")
for yr in ([] if PRISM_DONE else YEARS):
    tm, hi = [], []
    for m in MONTHS:
        tag = f"{yr}{m:02d}"
        t = sample_bil(RAW / f"prism/prism_tmax_us_25m_{tag}/prism_tmax_us_25m_{tag}.bil")
        td = sample_bil(RAW / f"prism/prism_tdmean_us_25m_{tag}/prism_tdmean_us_25m_{tag}.bil")
        tm.append(t); hi.append(heat_index_c(t, td))
    rows.append(pd.DataFrame({"GEOID": pts.GEOID, "year": yr,
                              "prism_tmax_summer": np.nanmean(tm, axis=0),
                              "prism_hi_summer": np.nanmean(hi, axis=0)}))
    log("PRISM", yr)
if not PRISM_DONE: pd.concat(rows).to_csv(REV / "prism_summer.csv", index=False)

# ------------------------------------------------------------------ ACAG ----
def acag_sample(path):
    """Nearest 0.01-deg cell to each tract point. Read with netCDF4 directly:
    xarray fails on some ACAG files (unhashable coordinate name) and its
    pointwise .sel was slow."""
    import netCDF4
    nc = netCDF4.Dataset(path); nc.set_auto_mask(False)
    names = {k.lower(): k for k in nc.variables}
    lat = nc.variables[names.get("lat", names.get("latitude"))][:].astype("float64")
    lon = nc.variables[names.get("lon", names.get("longitude"))][:].astype("float64")
    vname = [k for k in nc.variables if "PM" in k.upper()][0]
    var = nc.variables[vname]
    dims = [d.lower() for d in var.dimensions]
    il = np.rint((pts.lat.values - lat[0]) / (lat[1] - lat[0])).astype(int)
    io = np.rint((pts.lon.values - lon[0]) / (lon[1] - lon[0])).astype(int)
    ok = (il >= 0) & (il < len(lat)) & (io >= 0) & (io < len(lon))
    assert ok.all(), f"{(~ok).sum()} tracts outside ACAG grid"
    assert np.abs(lat[il] - pts.lat.values).max() <= abs(lat[1] - lat[0]) / 2 + 1e-6
    r0, r1, c0, c1 = il.min(), il.max() + 1, io.min(), io.max() + 1
    ilat = [i for i, d in enumerate(dims) if d.startswith("lat")][0]
    sl = [slice(None)] * len(dims)
    sl[ilat] = slice(r0, r1); sl[1 - ilat if len(dims) == 2 else dims.index([d for d in dims if d.startswith("lon")][0])] = slice(c0, c1)
    blk = np.asarray(var[tuple(sl)], dtype="float64")
    if len(dims) == 3:                                        # (time, lat, lon) etc.: average over time
        blk = np.nanmean(blk, axis=[i for i, d in enumerate(dims) if not (d.startswith("lat") or d.startswith("lon"))][0])
        dims2 = [d for d in dims if d.startswith("lat") or d.startswith("lon")]
    else:
        dims2 = dims
    v = blk[il - r0, io - c0] if dims2[0].startswith("lat") else blk[io - c0, il - r0]
    fill = getattr(var, "_FillValue", None)
    if fill is not None: v[v == fill] = np.nan
    v[(v < 0) | ~np.isfinite(v)] = np.nan
    nc.close(); return v

rows = []
for yr in YEARS:
    summer = np.nanmean([acag_sample(RAW / f"acag_pm25/monthly/V5NA05.HybridPM25.NorthAmerica.{yr}-{yr}-{MON3[m]}.nc")
                         for m in MONTHS], axis=0)
    annual = acag_sample(RAW / f"acag_pm25/annual/V5NA05.HybridPM25.NorthAmerica.{yr}001-{yr}364.nc")
    rows.append(pd.DataFrame({"GEOID": pts.GEOID, "year": yr, "acag_pm25_summer": summer, "acag_pm25_annual": annual}))
    log("ACAG", yr)
pd.concat(rows).to_csv(REV / "acag_summer.csv", index=False)

# -------------------------------------------------------------------- Di ----
rows = []
for yr in [2015, 2016]:
    tifs = sorted(p for m in MONTHS for p in (RAW / f"di_pm25/geotiff_extracted/{yr}{m:02d}").glob("*.tif"))
    with rasterio.open(tifs[0]) as r0:
        t = Transformer.from_crs("EPSG:4326", r0.crs, always_xy=True)
        x, y = t.transform(pts.lon.values, pts.lat.values)
        rc = [r0.index(a, b) for a, b in zip(x, y)]
        rr = np.array([p[0] for p in rc]); cc = np.array([p[1] for p in rc])
        ok = (rr >= 0) & (rr < r0.height) & (cc >= 0) & (cc < r0.width)
    acc = np.zeros(len(pts)); n = np.zeros(len(pts))
    for f in tifs:
        with rasterio.open(f) as r:
            a = r.read(1)
            v = np.full(len(pts), np.nan); v[ok] = a[rr[ok], cc[ok]]
            v[(v == r.nodata) | ~np.isfinite(v)] = np.nan
            good = np.isfinite(v); acc[good] += v[good]; n[good] += 1
    rows.append(pd.DataFrame({"GEOID": pts.GEOID, "year": yr, "di_pm25_summer": np.where(n > 0, acc / n, np.nan)}))
    log("Di", yr, len(tifs), "days")
pd.concat(rows).to_csv(REV / "di_summer.csv", index=False)
log("A5 done")
