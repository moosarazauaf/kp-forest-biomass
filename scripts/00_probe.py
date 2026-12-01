import sys
sys.path.insert(0, __file__.rsplit("scripts", 1)[0] + "src")
from common import *
ee = init()
box = ee.Geometry.Rectangle(BOX)
l4 = ee.ImageCollection("LARSE/GEDI/GEDI04_A_002_MONTHLY").filterBounds(box)
print("L4A monthly images", l4.size().getInfo(), l4.first().bandNames().getInfo()[:12])
q = l4.map(lambda i: i.updateMask(i.select("l4_quality_flag").eq(1)).updateMask(i.select("degrade_flag").eq(0)).select("agbd"))
cnt = q.count().reduceRegion(ee.Reducer.sum(), box, 25, maxPixels=1e10).getInfo()
print("good L4A shots in box", cnt)
h = ee.Image("UMD/hansen/global_forest_change_2025_v1_13").select("treecover2000")
print("forest >=30% ha", ee.Image.pixelArea().divide(1e4).updateMask(h.gte(30)).reduceRegion(ee.Reducer.sum(), box, 30, maxPixels=1e10).getInfo())
for a in ["projects/sat-io/open-datasets/ETH/ETH_GlobalCanopyHeight_10m_2020_mosaic", "users/nlang/ETH_GlobalCanopyHeight_2020_10m_v1", "projects/meta-forest-monitoring-okw37/assets/CanopyHeight"]:
    try: print(a, ee.data.getAsset(a)["type"])
    except Exception as e: print(a, "no", str(e)[:60])
