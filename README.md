# Forest biomass of northern Khyber Pakhtunkhwa from GEDI, Sentinel-1/2 and terrain

How much above-ground biomass do the Himalayan conifer and broadleaf forests of Swat, Dir, Shangla,
Buner, Kohistan and Mansehra hold, and how far can a satellite estimate of it be trusted? This study
answers three questions over a 1.6 x 1.7 degree box (72.0 to 73.6 E, 34.2 to 35.9 N):

1. **Stock.** What is the above-ground biomass (AGB) of the forest in the box, with an uncertainty range?
2. **Canopy height maps and slope.** Which global canopy height map, ETH 2020 (Lang et al. 2023) or
   Meta (Tolan et al. 2024), agrees better with GEDI rh98 here, and how do the agreement and GEDI's own
   data quality change on steep slopes?
3. **Validation.** How much does random cross-validation flatter a biomass model compared with
   spatially blocked cross-validation?

![Biomass map](figures/fig1_biomass_map.png)

## Data

| Data | Earth Engine asset | Use |
|---|---|---|
| GEDI L4A footprint AGBD, v2.1 (Dubayah et al. 2022a; models: Duncanson et al. 2022) | `LARSE/GEDI/GEDI04_A_002_MONTHLY` | training target (`agbd`, `agbd_se`) |
| GEDI L2A canopy height (Dubayah et al. 2020) | `LARSE/GEDI/GEDI02_A_002_MONTHLY` | rh98 for the height map comparison |
| GEDI L4B 1 km gridded AGBD, v2 (Dubayah et al. 2022b) | `LARSE/GEDI/GEDI04_B_002` | independent comparison |
| Sentinel-2 surface reflectance, May to October 2021 to 2023, SCL-masked median | `COPERNICUS/S2_SR_HARMONIZED` | B2, B3, B4, B5, B8, B11, B12, NDVI, NDMI, NDRE |
| Sentinel-1 GRD, IW, ascending, 2021 to 2023 median | `COPERNICUS/S1_GRD` | VV, VH |
| Copernicus GLO-30 DEM | `COPERNICUS/DEM/GLO30` | elevation, slope, northness, eastness |
| ESA WorldCover 2021 v200 (Zanaga et al. 2022) | `ESA/WorldCover/v200` | forest mask (tree cover class) |
| ETH global canopy height 2020, 10 m (Lang et al. 2023) | `users/nlang/ETH_GlobalCanopyHeight_2020_10m_v1` | height comparison |
| Meta global canopy height, 1.2 m (Tolan et al. 2024) | `projects/meta-forest-monitoring-okw37/assets/CanopyHeight` | height comparison |
| FAO GAUL 2025 level 2 | `FAO/GAUL/2025/level2` | district names and boundaries |

GEDI shots are kept when `l4_quality_flag` (or `quality_flag` for L2A) is 1 and `degrade_flag` is 0.

## Method

**Sampling (`scripts/01_sample.py`).** The box is cut into 72 tiles of 0.2 degrees. In each tile up to
170 25 m cells that hold a quality GEDI L4A shot and fall in WorldCover forest are drawn at random
(`stratifiedSample`, which finds sparse valid pixels exactly), and the full predictor stack is read at
those points. This gave **9,463 samples** (median distance to the nearest other sample 490 m). A second,
dense sample takes up to 1,500 cells in each of six well-forested tiles (7,015 samples in 23 of 24
quarter tiles, one quarter failed on Earth Engine memory; median nearest-neighbour distance 107 m, so
neighbouring footprints along the same GEDI track are often in the sample together).

**Model (`scripts/03_cv.py`).** A random forest (Breiman 2001; scikit-learn, 100 trees, 5 variables per
split, minimum leaf size 5) predicts GEDI L4A AGBD from the 16 Sentinel-2, Sentinel-1 and terrain
predictors. It is scored by out-of-fold R2, RMSE and bias under random 10-fold CV and under GroupKFold on
square blocks of 2, 5, 10, 20 and 50 km (Roberts et al. 2017; Ploton et al. 2020), on both samples.

**Canopy heights (`scripts/01b_footprint_heights.py`, `scripts/04_heights.py`).** For each sample, both
height maps are summarised inside a 12.5 m radius disc (the nominal GEDI footprint) at their native
resolution, and the 95th percentile is compared with GEDI rh98, overall and in slope classes. Reading the
1.2 m Meta map at 25 m instead returns a pyramid mean that averages gaps between crowns into the value;
that read-out is kept in `outputs/height_agreement.csv` as a check. GEDI quality against slope
(`scripts/02_quality_slope.py`) is the share of all L4A monthly cells over forest that pass the quality filters,
in 5 degree slope classes, counting monthly 25 m GEDI cells over the whole box.

**Wall-to-wall map (`scripts/05_map.py`).** The same random forest settings are trained in Earth Engine
(`ee.Classifier.smileRandomForest` in regression mode) on the 9,463 sample points and applied at 30 m
(UTM 43N). Each 30 m cell is weighted by its WorldCover tree fraction (from the 10 m classes), so stock =
predicted AGBD x forest fraction x cell area, summed per district. The map is drawn from forest-weighted
means in 250 m cells. For the L4B comparison the 250 m cells are grouped by cell centre into L4B
1 km cells (forest-weighted), and cells that are at least 70% forest are compared, because L4B averages all land in a cell.

**Uncertainty of the total (`scripts/07_uncertainty.py`).** Pixel-level error (RMSE about 134 Mg/ha)
is assumed to average out over about 10 million pixels, so the range on the total comes from errors that do not: (i) the
mean error under 10 km blocked CV, (ii) the RMSE of 10 km block-mean errors, treated as fully correlated
across the region, and (iii) the mean GEDI L4A standard error (`agbd_se`), also treated as fully
correlated because one allometric model is applied to every shot. Relative to mean AGBD these are 1.2%,
17.3% and 4.3%; combined in quadrature, plus or minus 17.8%. Term (ii) includes the sampling noise of
about 40 footprints per block, so the range is on the wide side.

## Results

### 1. Biomass stock

| District (GAUL 2025) | Forest area in box (ha) | AGB (Tg) | Mean AGBD (Mg/ha) |
|---|---:|---:|---:|
| Swat | 154,042 | 27.8 | 180 |
| Upper Dir | 93,484 | 21.7 | 232 |
| Mansehra | 116,656 | 19.3 | 165 |
| Kohistan Upper | 76,578 | 15.3 | 200 |
| Shangla | 78,625 | 12.8 | 163 |
| Batagram | 58,259 | 10.0 | 172 |
| Kolai Palas Kohistan | 43,204 | 9.3 | 215 |
| Buner | 73,863 | 7.9 | 107 |
| Kohistan Lower | 31,570 | 6.6 | 208 |
| Abbottabad | 22,954 | 3.6 | 157 |
| Tor Ghar | 23,776 | 3.4 | 144 |
| Mardan | 34,710 | 1.7 | 48 |
| Swabi | 13,480 | 1.1 | 79 |
| Lower Dir | 8,555 | 0.9 | 103 |
| Haripur | 7,412 | 0.7 | 88 |
| Malakand | 7,185 | 0.6 | 79 |
| Chitral Lower | 921 | 0.2 | 258 |
| Unnamed unit east of the KP boundary (GAUL leaves it unnamed; parts of Gilgit-Baltistan and Azad Jammu and Kashmir) | 48,564 | 8.1 | 168 |
| **Whole box** | **893,836** | **150.9** | **169** |

The forest in the box holds about **151 Tg of above-ground biomass (range 124 to 178 Tg)**, of which
142.8 Tg lies in Khyber Pakhtunkhwa districts. Upper Dir, Kolai Palas and Kohistan have the densest large
forest areas (200 to 232 Mg/ha). Only the part of each district inside the box is counted. Chitral Upper
touches the box with under one hectare of forest and is left out of the table.

Against the independent GEDI L4B 1 km product, 3,135 cells that are at least 70% forest agree at r = 0.74.
This map averages 205 Mg/ha in them and L4B 185, a difference of +20 Mg/ha (+11%), with an RMSE of 57 Mg/ha;
the mean L4B standard error in the same cells is 28 Mg/ha. Part of the difference is expected, because L4B
averages all land in a cell and this map averages only its forest. L4B is built from the same GEDI L4A
footprints, so this checks the upscaling and not the biomass models.

![L4B comparison](figures/fig4_l4b_comparison.png)

### 2. ETH versus Meta canopy height, and slope

| Map (footprint p95) vs GEDI rh98 | r | RMSE (m) | Bias, map minus rh98 (m) |
|---|---:|---:|---:|
| ETH 2020, all 9,463 | 0.63 | 10.2 | +4.0 |
| Meta, all 9,463 | 0.43 | 17.5 | -13.7 |

| Slope class | n | ETH r | ETH bias (m) | Meta r | Meta bias (m) |
|---|---:|---:|---:|---:|---:|
| 0 to 10 degrees | 724 | 0.65 | +4.7 | 0.51 | -4.9 |
| 10 to 20 | 955 | 0.64 | +5.9 | 0.55 | -9.8 |
| 20 to 30 | 1,953 | 0.64 | +5.0 | 0.49 | -12.3 |
| 30 to 40 | 3,329 | 0.57 | +4.2 | 0.40 | -14.2 |
| 40 and steeper | 2,502 | 0.41 | +2.0 | 0.27 | -18.1 |

ETH agrees better with GEDI here, but the comparison is not neutral. ETH was trained on GEDI heights
(Lang et al. 2023), so GEDI is close to its own training target. Meta uses GEDI only in a correction
step (Tolan et al. 2024). ETH reads about 4 m high and Meta about 14 m low.

Both maps lose correlation as slope increases (ETH r from 0.65 to 0.41, Meta from 0.51 to 0.27). The
growth of the Meta deficit with slope should not be read as a terrain effect. Tall stands sit on steep
ground here (mean rh98 is 9 m below 10 degrees and 27 m above 40 degrees). The Meta minus rh98 difference
changes by -3.0 m per 10 degrees of slope on its own, and by only -0.2 m once rh98 is in the regression.
For ETH the coefficient goes from -0.9 to +1.2 m (`outputs/slope_effect.csv`). rh98 is noisy and may itself
be stretched by slope, so the controlled figures are not clean either. Without airborne lidar or field
heights, terrain error and real height differences cannot be separated here.

GEDI quality, as flagged, did not fall on steep slopes. The share of L4A cell-months over forest that pass
the filters rose from 23% at 0 to 5 degrees to 46% at 40 to 45 degrees, then fell to 43% above 50 degrees
(`outputs/quality_vs_slope.json`). This was the opposite of what I expected, and I did not test the
reason. Passing the flag does not show that the ground return was found correctly on a steep slope, so
this is not evidence that GEDI is accurate there. Relative `agbd_se` falls from 13% to 3% with slope only
because biomass rises while `agbd_se` stays near 7 Mg/ha; it does not capture terrain error.

![Canopy height and slope](figures/fig3_canopy_height_and_slope.png)

### 3. Random versus spatially blocked cross-validation

| Sample | CV | R2 | RMSE (Mg/ha) | Bias (Mg/ha) |
|---|---|---:|---:|---:|
| Spread (9,463) | random 10-fold | 0.329 | 133.0 | +1.4 |
| Spread | 10 km blocks | 0.320 | 133.9 | +2.1 |
| Spread | 50 km blocks | 0.315 | 134.3 | +2.5 |
| Dense (7,015) | random 10-fold | 0.328 | 122.3 | +1.7 |
| Dense | 10 km blocks | 0.303 | 124.6 | +2.2 |
| Dense | 50 km blocks | 0.294 | 125.4 | +3.2 |

Two plain findings. First, **the model is weak**: R2 is about 0.3 under every scheme, RMSE is 75% of the
mean, and predictions are pulled to the middle. Footprints above 400 Mg/ha average 562 and are predicted
at 285; footprints below 50 average 27 and are predicted at 102 (10 km blocked CV). It cannot
support statements about single stands.

Second, **random CV flattered it only slightly**: R2 dropped by 0.009 at 10 km blocks and 0.014 at 50 km
for the spread sample, and by 0.026 and 0.035 for the dense sample. The loss was larger where samples were
denser, which is the direction expected from spatial leakage. A likely reason that it stays small is
that footprint noise and the weak predictors leave little local signal to leak, but that was not tested.
The two samples cover different areas, each scheme was run with one seed, and the 50 km dense folds come
from only 8 blocks, so differences of about 0.01 should not be over-read. The most important predictors
were slope, B11, elevation and B12.

![Cross-validation](figures/fig2_cross_validation.png)

## Limits

- **No field plots.** Every number here is relative to GEDI L4A, not to trees measured on the ground.
  L4A converts waveform heights to biomass with models fitted by plant functional type and world
  region (Duncanson et al. 2022). Whether those models suit Himalayan conifer and oak forest was not
  checked, because I have no local plots. A systematic allometric error would shift the whole stock and is not inside the range above.
- **GEDI coverage.** GEDI samples tracks, not the whole surface; between tracks the map is an
  extrapolation from Sentinel-1/2 and terrain. Only 23 to 46% of forest GEDI cell-months (by slope class) pass the quality
  filters.
- **Slope.** 62% of the samples sit on slopes of 30 degrees or more. Slope is the strongest predictor,
  and mean GEDI biomass rises from 47 Mg/ha below 10 degrees to 240 above 40. Some of that may be slope
  stretching the waveform rather than trees. If so, the stock is too high, and the range above does not cover it.
- **Compression.** The model overpredicts sparse forest and underpredicts dense forest (section 3), so the
  map's contrasts between districts are probably too small.
- **The range is not a confidence interval.** It is an envelope from three error terms I could measure. The
  choice of forest mask alone (next point) can move the total by more than the range.
- **Forest definition.** WorldCover tree cover gives 894,000 ha of forest in the box. Hansen tree cover
  of at least 30% gives about 455,000 ha (probe in `scripts/00_probe.py`). The stock depends on that
  choice; orchards and plantations in the lowland districts (Mardan, Swabi) are counted as forest.
- **Years.** GEDI shots span April 2019 to July 2025 (a per-pixel median of all quality shots), the optical and radar composites 2021 to 2023, WorldCover
  is 2021 and ETH is 2020. The map is a period estimate, not a single year.
- **Display.** The 30 m model is summarised at 250 m for the map and the L4B comparison. The 250 m grid (53 MB) is not stored in the repository; `scripts/05_map.py` rebuilds it.

## Reproduce

```
"<python with earthengine-api>" scripts/01_sample.py            # GEDI sample, about 20 min
"<python with earthengine-api>" scripts/01_sample.py dense      # dense sample for the CV test
"<python with earthengine-api>" scripts/01b_footprint_heights.py
"<python with earthengine-api>" scripts/02_quality_slope.py
uv run --no-project --with scikit-learn --with pandas --with numpy --with matplotlib python scripts/03_cv.py
uv run --no-project --with scikit-learn --with pandas --with numpy --with matplotlib python scripts/04_heights.py
"<python with earthengine-api>" scripts/05_map.py                # district stocks, 250 m grid, L4B cells
uv run --no-project --with scikit-learn --with pandas --with numpy --with matplotlib python scripts/07_uncertainty.py
uv run --no-project --with scikit-learn --with pandas --with numpy --with matplotlib python scripts/06_figures.py
```

`src/common.py` holds the Earth Engine set-up and the study box; `src/predictors.py` builds the
predictor stack used by both the sampler and the map.

## References

- Breiman, L. (2001). Random forests. *Machine Learning* 45, 5 to 32. https://doi.org/10.1023/A:1010933404324
- Dubayah, R. et al. (2020). The Global Ecosystem Dynamics Investigation: high-resolution laser ranging of the Earth's forests and topography. *Science of Remote Sensing* 1, 100002. https://doi.org/10.1016/j.srs.2020.100002
- Dubayah, R. et al. (2022a). GEDI L4A Footprint Level Aboveground Biomass Density, Version 2.1. ORNL DAAC. https://doi.org/10.3334/ORNLDAAC/2056
- Dubayah, R. et al. (2022b). GEDI L4B Gridded Aboveground Biomass Density, Version 2. ORNL DAAC. https://doi.org/10.3334/ORNLDAAC/2017
- Duncanson, L. et al. (2022). Aboveground biomass density models for NASA's Global Ecosystem Dynamics Investigation (GEDI) lidar mission. *Remote Sensing of Environment* 270, 112845. https://doi.org/10.1016/j.rse.2021.112845
- Lang, N., Jetz, W., Schindler, K. and Wegner, J. D. (2023). A high-resolution canopy height model of the Earth. *Nature Ecology and Evolution* 7, 1778 to 1789. https://doi.org/10.1038/s41559-023-02206-6
- Ploton, P. et al. (2020). Spatial validation reveals poor predictive performance of large-scale ecological mapping models. *Nature Communications* 11, 4540. https://doi.org/10.1038/s41467-020-18321-y
- Roberts, D. R. et al. (2017). Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography* 40, 913 to 929. https://doi.org/10.1111/ecog.02881
- Tolan, J. et al. (2024). Very high resolution canopy height maps from RGB imagery using self-supervised vision transformer and convolutional decoder trained on aerial lidar. *Remote Sensing of Environment* 300, 113888. https://doi.org/10.1016/j.rse.2023.113888
- Zanaga, D. et al. (2022). ESA WorldCover 10 m 2021 v200. Zenodo. https://doi.org/10.5281/zenodo.7254221

## License

MIT, see `LICENSE`.
