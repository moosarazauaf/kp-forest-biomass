"""ETH and Meta canopy heights summarised over each GEDI footprint, at the maps' native resolution.

01_sample.py reads both maps at 25 m scale. For Meta (1.2 m pixels) Earth Engine then serves a
pyramid mean that averages crown gaps (height 0) into the value, which is not comparable with rh98,
a top-of-canopy height. Here each map gets the max and the 95th percentile inside a 12.5 m radius
disc (the nominal GEDI footprint) computed at native resolution."""
import os, sys, time
sys.path.insert(0, __file__.rsplit("scripts", 1)[0] + "src")
from common import *
import pandas as pd
ee = init()
ee.data.setDeadline(300000)
OUT = os.path.join(__file__.rsplit("scripts", 1)[0], "outputs")
box = ee.Geometry.Rectangle(BOX)
eth = ee.Image("users/nlang/ETH_GlobalCanopyHeight_2020_10m_v1").select(0)
meta = ee.ImageCollection("projects/meta-forest-monitoring-okw37/assets/CanopyHeight").filterBounds(box).mosaic().select(0)
red = ee.Reducer.max().combine(ee.Reducer.percentile([95]), sharedInputs=True)
df = pd.read_csv(f"{OUT}/gedi_samples.csv")
rows = []
for s in range(0, len(df), 1000):
    part = df.iloc[s:s + 1000]
    fc = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([x, y]).buffer(12.5), {"row": int(i)})
                               for i, x, y in zip(part.index, part.longitude, part.latitude)])
    for i in range(4):
        try:
            m = meta.reduceRegions(fc, red, scale=1.2, tileScale=4).getInfo()["features"]
            e = eth.reduceRegions(fc, red, scale=10, tileScale=4).getInfo()["features"]
            break
        except Exception as ex:
            print("retry", str(ex)[:100], flush=True); time.sleep(10 * (i + 1))
    for a, b in zip(m, e):
        pa, pb = a["properties"], b["properties"]
        rows.append(dict(row=pa["row"], meta_max=pa.get("max"), meta_p95=pa.get("p95"), eth_max=pb.get("max"), eth_p95=pb.get("p95")))
    print(s, len(rows), flush=True)
pd.DataFrame(rows).set_index("row").to_csv(f"{OUT}/footprint_heights.csv")
