"""GEDI footprints over the Swat-Dir-Kohistan forests, with predictors and two global canopy-height maps.

Each sample is a 25 m GEDI cell over forest (ESA WorldCover tree class) with a quality-filtered L4A
biomass estimate and the L2A canopy height (rh98), plus Sentinel-2, Sentinel-1 and terrain values and
the ETH (Lang et al. 2023) and Meta (Tolan et al. 2024) canopy heights at that spot.

The box is cut into 0.2 degree tiles. In each tile a cheap image (GEDI validity x forest) is sampled
with stratifiedSample, which finds sparse valid pixels exactly, then the full stack is read at those
points with sampleRegions. Up to PER_TILE points per tile keeps the sample spread across the box.

"python 01_sample.py dense" instead takes up to 1500 points in each of six tiles (as 4 x 375 in 0.1 degree quarters), a dense sample in which
neighbouring footprints along a GEDI track sit 60 m apart (used only for the CV experiment in 03_cv.py)."""
import os, sys, time
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, __file__.rsplit("scripts", 1)[0] + "src")
from common import *
from predictors import predictor_stack
import numpy as np, pandas as pd
ee = init()
ee.data.setDeadline(300000)  # a hung request fails after 5 min instead of blocking for hours
OUT = os.path.join(__file__.rsplit("scripts", 1)[0], "outputs")
box = ee.Geometry.Rectangle(BOX)
DENSE = sys.argv[1:] == ["dense"]
PER_TILE, STEP = (1500 if DENSE else 170), 0.2
DENSE_TILES = [0, 11, 20, 41, 50, 61]  # spread across the box, all well forested


def good(c, flag, bands):
    return c.filterBounds(box).map(lambda i: i.updateMask(i.select(flag).eq(1).And(i.select("degrade_flag").eq(0))).select(bands))


l4 = good(ee.ImageCollection("LARSE/GEDI/GEDI04_A_002_MONTHLY"), "l4_quality_flag", ["agbd", "agbd_se"]).median()
l2 = good(ee.ImageCollection("LARSE/GEDI/GEDI02_A_002_MONTHLY"), "quality_flag", ["rh98"]).median()
forest = ee.ImageCollection("ESA/WorldCover/v200").first().eq(10)
cls = l4.select("agbd").mask().gt(0).And(forest).selfMask().int().rename("cls")
eth = ee.Image("users/nlang/ETH_GlobalCanopyHeight_2020_10m_v1").select(0).rename("eth_height")
meta = ee.ImageCollection("projects/meta-forest-monitoring-okw37/assets/CanopyHeight").mosaic().select(0).rename("meta_height")
stack = l2.addBands(predictor_stack(ee, box)).addBands(eth).addBands(meta).addBands(ee.Image.pixelLonLat())


def tile(t):
    k, (x, y) = t
    g = ee.Geometry.Rectangle([x, y, min(x + STEP, BOX[2]), min(y + STEP, BOX[3])])
    for i in range(4):
        try:
            pts = l4.addBands(cls).stratifiedSample(numPoints=PER_TILE, classBand="cls", region=g, scale=25,
                                                    seed=k, geometries=True, tileScale=4)
            fc = stack.sampleRegions(pts, ["agbd", "agbd_se"], scale=25, tileScale=4).getInfo()["features"]
            return [f["properties"] for f in fc]
        except Exception as e:
            print("retry", k, str(e)[:100], flush=True); time.sleep(10 * (i + 1))
    print("tile failed", k, flush=True)
    return []


tiles = list(enumerate((x, y) for x in np.arange(BOX[0], BOX[2] - 1e-9, STEP) for y in np.arange(BOX[1], BOX[3] - 1e-9, STEP)))
if DENSE:  # quarters of the chosen tiles, so each request stays inside the EE memory limit
    STEP, PER_TILE = 0.1, 375
    tiles = list(enumerate((tiles[k][1][0] + dx, tiles[k][1][1] + dy) for k in DENSE_TILES for dx in (0, 0.1) for dy in (0, 0.1)))
rows = []
with ThreadPoolExecutor(6) as ex:
    for k, r in enumerate(ex.map(tile, tiles)):
        rows += r
        print("tile", k, len(r), "total", len(rows), flush=True)
df = pd.DataFrame(rows).dropna(subset=["agbd"])
df.to_csv(f"{OUT}/{'gedi_dense' if DENSE else 'gedi_samples'}.csv", index=False)
print(df.shape, df[["agbd", "rh98", "eth_height", "meta_height", "slope"]].describe().round(1).to_string())
