"""How GEDI L4A shot quality depends on slope over forest in the study box.

For every forest pixel (ESA WorldCover tree class) we count all L4A shots and the shots that pass
l4_quality_flag == 1 and degrade_flag == 0, then sum both by 5 degree slope class."""
import os, sys, json
sys.path.insert(0, __file__.rsplit("scripts", 1)[0] + "src")
from common import *
ee = init()
OUT = os.path.join(__file__.rsplit("scripts", 1)[0], "outputs")
box = ee.Geometry.Rectangle(BOX)
forest = ee.ImageCollection("ESA/WorldCover/v200").first().eq(10)
l4 = ee.ImageCollection("LARSE/GEDI/GEDI04_A_002_MONTHLY").filterBounds(box)
allshots = l4.map(lambda i: i.select("agbd").mask().gt(0).unmask(0).rename("n")).sum()
good = l4.map(lambda i: i.select("l4_quality_flag").eq(1).And(i.select("degrade_flag").eq(0)).unmask(0).rename("n")).sum()
dem = ee.ImageCollection("COPERNICUS/DEM/GLO30").filterBounds(box).select("DEM").mosaic().setDefaultProjection("EPSG:4326", None, 30)
slope_cls = ee.Terrain.slope(dem).divide(5).floor().min(10).int().rename("cls")  # 0-5, 5-10, ... 50+
img = allshots.rename("all").addBands(good.rename("good")).addBands(slope_cls).updateMask(forest)
res = img.reduceRegion(ee.Reducer.sum().repeat(2).group(groupField=2, groupName="cls"), box, 25, maxPixels=1e11, tileScale=8).getInfo()
rows = [{"slope_lo": g["cls"] * 5, "all_shots": g["sum"][0], "good_shots": g["sum"][1]} for g in res["groups"]]
json.dump(rows, open(f"{OUT}/quality_vs_slope.json", "w"), indent=1)
for r in rows:
    print(r, round(r["good_shots"] / max(r["all_shots"], 1), 3))
