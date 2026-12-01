"""Wall-to-wall AGBD at 30 m over forest, district stocks, and comparison with GEDI L4B.

The same random forest settings as 03_cv.py are trained in Earth Engine on the GEDI sample points."""
import os, sys, json, time, urllib.request, urllib.error, io
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, __file__.rsplit("scripts", 1)[0] + "src")
from common import *
from predictors import predictor_stack
import numpy as np, pandas as pd
ee = init()
ee.data.setDeadline(600000)
ROOT = __file__.rsplit("scripts", 1)[0]
OUT = os.path.join(ROOT, "outputs")
FEATS = ["B2", "B3", "B4", "B5", "B8", "B11", "B12", "ndvi", "ndmi", "ndre", "VV", "VH",
         "elev", "slope", "northness", "eastness"]
box = ee.Geometry.Rectangle(BOX)
UTM = ee.Projection("EPSG:32643").atScale(30)


def retry(f, tries=4):
    for i in range(tries):
        try:
            return f()
        except Exception as e:
            print("retry", str(e)[:120], flush=True); time.sleep(15 * (i + 1))
    raise RuntimeError("gave up")


df = pd.read_csv(f"{OUT}/gedi_samples.csv").dropna(subset=["agbd"])
pts = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([float(x), float(y)]), {"agbd": float(a)})
                            for x, y, a in zip(df.longitude, df.latitude, df.agbd)])
stack = predictor_stack(ee, box).select(FEATS)
train = stack.sampleRegions(pts, ["agbd"], scale=25, tileScale=8)
clf = ee.Classifier.smileRandomForest(numberOfTrees=100, variablesPerSplit=5, minLeafPopulation=5, seed=0) \
    .setOutputMode("REGRESSION").train(train, "agbd", FEATS)
print("training points used", retry(lambda: train.size().getInfo()), flush=True)

# forest fraction of each 30 m cell from the 10 m WorldCover tree class
frac = ee.ImageCollection("ESA/WorldCover/v200").first().eq(10).reduceResolution(ee.Reducer.mean(), maxPixels=64) \
    .reproject(UTM).rename("frac")
agb = stack.classify(clf).rename("agb").reproject(UTM)
stock = agb.multiply(frac).multiply(ee.Image.pixelArea().divide(1e4)).rename("Mg")  # Mg/ha x forest ha
farea = frac.multiply(ee.Image.pixelArea().divide(1e4)).rename("ha")

# district stocks, one request per district (6 in parallel) so one timeout loses one district;
# finished districts are kept in the csv and skipped on a rerun
gaul = ee.FeatureCollection("FAO/GAUL/2025/level2").filterBounds(box)
names = sorted(set(retry(lambda: gaul.aggregate_array("GAUL2_NAME").getInfo())))
done_csv = f"{OUT}/district_stocks.csv"
done = pd.read_csv(done_csv) if os.path.exists(done_csv) else pd.DataFrame(columns=["district", "forest_ha", "stock_Tg"])


def district(n):
    geom = gaul.filter(ee.Filter.eq("GAUL2_NAME", n)).geometry().intersection(box, 100)
    r = retry(lambda: stock.addBands(farea).reduceRegion(ee.Reducer.sum(), geom, 30, crs="EPSG:32643",
                                                           maxPixels=1e10, tileScale=16).getInfo())
    print(n, r, flush=True)
    return dict(district=n, forest_ha=r["ha"], stock_Tg=r["Mg"] / 1e6)


with ThreadPoolExecutor(6) as ex:
    new_rows = list(ex.map(district, [n for n in names if n not in set(done.district)]))
pd.concat([done, pd.DataFrame(new_rows)]).sort_values("district").to_csv(done_csv, index=False)

# district outlines for the map figure
gj = retry(lambda: gaul.map(lambda f: f.setGeometry(f.geometry().intersection(box, 100).simplify(300))).getInfo())
json.dump(gj, open(f"{OUT}/districts.geojson", "w"))

# 250 m grid and GEDI L4B 1 km comparison. sample() and getDownloadURL on the 30 m map run out of EE
# user memory, reduceRegion with tileScale does not, so the grid is a grouped mean of agb x frac and of
# frac per 250 m cell (their ratio is the forest-weighted mean AGBD). Finished pieces are cached.
RES = 0.0025  # degrees, about 250 m
NX, NY = round((BOX[2] - BOX[0]) / RES), round((BOX[3] - BOX[1]) / RES)
ll = ee.Image.pixelLonLat()
id250 = ll.select("longitude").subtract(BOX[0]).divide(RES).floor()     .add(ll.select("latitude").subtract(BOX[1]).divide(RES).floor().multiply(10000)).int().rename("id")
img = agb.multiply(frac).rename("agbf").addBands(frac.updateMask(agb.mask())).addBands(id250)
CACHE = f"{OUT}/grid_parts"
os.makedirs(CACHE, exist_ok=True)


def piece(t):
    x0, y0 = t
    f = f"{CACHE}/{x0:.2f}_{y0:.2f}.csv"
    if not os.path.exists(f):
        g = ee.Geometry.Rectangle([x0, y0, min(x0 + 0.16, BOX[2]), min(y0 + 0.17, BOX[3])], "EPSG:4326", False)
        r = retry(lambda: img.reduceRegion(ee.Reducer.mean().repeat(2).group(2, "id"), g, 30, crs="EPSG:32643",
                                           maxPixels=1e10, tileScale=16).getInfo(), 8)["groups"]
        pd.DataFrame([dict(id=d["id"], agbf=d["mean"][0], frac=d["mean"][1]) for d in r],
                     columns=["id", "agbf", "frac"]).to_csv(f, index=False)
        print("piece", f"{x0:.2f} {y0:.2f}", len(r), flush=True)
    return pd.read_csv(f)


pieces = [(x, y) for x in np.arange(BOX[0], BOX[2] - 1e-9, 0.16) for y in np.arange(BOX[1], BOX[3] - 1e-9, 0.17)]
with ThreadPoolExecutor(4) as ex:  # the project is in EE restricted mode, with a low concurrency limit
    g = pd.concat(ex.map(piece, pieces)).groupby("id").mean()
col, row = g.index % 10000, g.index // 10000
g["longitude"], g["latitude"] = BOX[0] + (col + 0.5) * RES, BOX[1] + (row + 0.5) * RES
g["cell_ha"] = (RES * 111320) ** 2 * np.cos(np.radians(g.latitude)) / 1e4  # spherical approximation

# L4B value and L4B cell index at every 250 m cell centre (no random forest involved, one request)
l4b = ee.Image("LARSE/GEDI/GEDI04_B_002").select(["MU", "SE"])
xy = ee.Image.pixelCoordinates(l4b.select("MU").projection()).floor()
url = l4b.unmask(-1).addBands(xy).toDouble().getDownloadURL(
    {"crs": "EPSG:4326", "crs_transform": [RES, 0, BOX[0], 0, -RES, BOX[3]], "dimensions": [NX, NY], "format": "NPY"})
a = np.load(io.BytesIO(urllib.request.urlopen(url, timeout=300).read()))
assert a.shape == (NY, NX)
keep = (col >= 0) & (col < NX) & (row >= 0) & (row < NY)
g, col, row = g[keep], col[keep], row[keep]
for b in ["MU", "SE", "x", "y"]:
    g[b] = a[b][NY - 1 - row, col]
g.to_csv(f"{OUT}/grid_250m.csv")
print("done", len(g), "grid stock Tg", (g.agbf * g.cell_ha).sum() / 1e6, flush=True)
