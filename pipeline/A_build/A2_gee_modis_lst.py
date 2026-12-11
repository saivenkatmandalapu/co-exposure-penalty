# Summer daytime land surface temperature (MODIS MOD11A1 v061) by tract.
# Summer (Jun-Aug) mean of daily LST_Day_1km per pixel, then tract-area mean. Set GEE_PROJECT.
import os
import time
from pathlib import Path

import ee
import pandas as pd

ROOT = Path(os.environ.get("COEXP_ROOT", Path(__file__).resolve().parents[2]))
DATA = ROOT / "data"
YEARS = range(2015, 2021)

ee.Initialize(project=os.environ["GEE_PROJECT"])
geoids = pd.read_csv(DATA / "tract_lookup.csv", dtype={"GEOID": str})["GEOID"].tolist()
tiger = ee.FeatureCollection("TIGER/2020/TRACT")


def lst_image(year):
    col = (ee.ImageCollection("MODIS/061/MOD11A1")
           .filterDate(f"{year}-06-01", f"{year}-09-01")
           .select("LST_Day_1km")
           .map(lambda im: im.multiply(0.02).subtract(273.15).copyProperties(im, ["system:time_start"])))
    return col.mean().rename("lst_mean").addBands(col.reduce(ee.Reducer.percentile([95])).rename("lst_p95"))


rows = []
for year in YEARS:
    img = lst_image(year)
    for i in range(0, len(geoids), 200):
        fc = tiger.filter(ee.Filter.inList("GEOID", geoids[i:i + 200]))
        for attempt in range(3):
            try:
                res = img.reduceRegions(collection=fc, reducer=ee.Reducer.mean(), scale=1000).getInfo()
                break
            except Exception as e:
                print("retry", attempt + 1, e)
                time.sleep(10)
        for f in res["features"]:
            p = f["properties"]
            rows.append({"GEOID": p["GEOID"], "year": year,
                         "lst_mean_summer_c": p.get("lst_mean"), "lst_p95_summer_c": p.get("lst_p95")})
    print(year, "done")

pd.DataFrame(rows).to_csv(DATA / "modis_lst.csv", index=False)
