"""Predictor stack shared by the GEDI sampler (01) and the wall-to-wall map (05)."""


def predictor_stack(ee, box):
    s2 = ee.ImageCollection("COPERNICUS/S2_SR_HARMONIZED").filterBounds(box).filterDate("2021-01-01", "2023-12-31") \
        .filter(ee.Filter.calendarRange(5, 10, "month")).filter(ee.Filter.lt("CLOUDY_PIXEL_PERCENTAGE", 40))
    s2 = s2.map(lambda i: i.updateMask(i.select("SCL").remap([4, 5, 6, 7], [1, 1, 1, 1], 0))
                .select(["B2", "B3", "B4", "B5", "B8", "B11", "B12"]).divide(1e4)).median()
    s2 = s2.addBands([s2.normalizedDifference(["B8", "B4"]).rename("ndvi"), s2.normalizedDifference(["B8", "B11"]).rename("ndmi"),
                      s2.normalizedDifference(["B8", "B5"]).rename("ndre")])
    s1 = ee.ImageCollection("COPERNICUS/S1_GRD").filterBounds(box).filterDate("2021-01-01", "2023-12-31") \
        .filter(ee.Filter.eq("instrumentMode", "IW")).filter(ee.Filter.eq("orbitProperties_pass", "ASCENDING")).select(["VV", "VH"]).median()
    dem = ee.ImageCollection("COPERNICUS/DEM/GLO30").filterBounds(box).select("DEM").mosaic().setDefaultProjection("EPSG:4326", None, 30)
    terrain = ee.Terrain.products(dem).select(["DEM", "slope", "aspect"]).rename(["elev", "slope", "aspect"])
    asp = terrain.select("aspect").multiply(3.141592653589793 / 180)
    return s2.addBands(s1).addBands(terrain).addBands(asp.cos().rename("northness")).addBands(asp.sin().rename("eastness"))
