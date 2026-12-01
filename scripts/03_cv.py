"""Random versus spatially blocked cross-validation of a GEDI L4A biomass model.

Same random forest under random 10-fold CV and under GroupKFold on square blocks of 2 to 50 km, on
two samples: the spread sample (up to 170 cells per 0.2 degree tile over the whole box) and the dense
sample (up to 1500 cells in each of six tiles). Writes outputs/cv_results.csv, out-of-fold
predictions for the spread sample in outputs/cv_predictions.csv, and feature importances."""
import os
import numpy as np, pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.model_selection import KFold, GroupKFold
from sklearn.neighbors import NearestNeighbors

ROOT = __file__.rsplit("scripts", 1)[0]
OUT = os.path.join(ROOT, "outputs")
FEATS = ["B2", "B3", "B4", "B5", "B8", "B11", "B12", "ndvi", "ndmi", "ndre", "VV", "VH",
         "elev", "slope", "northness", "eastness"]
# the Earth Engine model in 05_map.py uses the same features and settings
RF = dict(n_estimators=100, max_features=5, min_samples_leaf=5, n_jobs=-1, random_state=0)


def load(name="gedi_samples"):
    df = pd.read_csv(f"{OUT}/{name}.csv")
    df["northness"] = np.cos(np.radians(df.aspect))
    df["eastness"] = np.sin(np.radians(df.aspect))
    df = df.dropna(subset=FEATS + ["agbd"]).reset_index(drop=True)
    lat0 = np.radians(df.latitude.mean())
    df["x_km"] = df.longitude * 111.32 * np.cos(lat0)
    df["y_km"] = df.latitude * 110.57
    return df


def blocks(df, km):
    return (np.floor(df.x_km / km).astype(int) * 100000 + np.floor(df.y_km / km).astype(int)).to_numpy()


def score(y, p):
    e = p - y
    return dict(r2=1 - (e ** 2).sum() / ((y - y.mean()) ** 2).sum(), rmse=np.sqrt((e ** 2).mean()),
                bias=e.mean(), rel_rmse=np.sqrt((e ** 2).mean()) / y.mean())


def oof(df, splits):
    X, y, p = df[FEATS].to_numpy(), df.agbd.to_numpy(), np.full(len(df), np.nan)
    for tr, te in splits:
        p[te] = RandomForestRegressor(**RF).fit(X[tr], y[tr]).predict(X[te])
    return p


def run(df, sample):
    y = df.agbd.to_numpy()
    nn = NearestNeighbors(n_neighbors=2).fit(df[["x_km", "y_km"]]).kneighbors(df[["x_km", "y_km"]])[0][:, 1]
    print(sample, "samples", len(df), "agbd mean", round(y.mean(), 1), "median nearest-neighbour distance (m)",
          round(np.median(nn) * 1000))
    rows, preds = [], {"agbd": y}
    p = oof(df, KFold(10, shuffle=True, random_state=0).split(df))
    rows.append(dict(sample=sample, scheme="random", block_km=0, **score(y, p))); preds["random"] = p
    for km in [2, 5, 10, 20, 50]:
        g = blocks(df, km)
        if len(set(g)) < 5:
            continue
        p = oof(df, GroupKFold(min(10, len(set(g)))).split(df, groups=g))
        rows.append(dict(sample=sample, scheme="blocked", block_km=km, n_blocks=len(set(g)), **score(y, p)))
        preds[f"blocked_{km}"] = p
    for r in rows:
        r["n"], r["nn_median_m"] = len(df), np.median(nn) * 1000
    return rows, preds


if __name__ == "__main__":
    df = load()
    rows, preds = run(df, "spread")
    pd.DataFrame(preds).to_csv(f"{OUT}/cv_predictions.csv", index=False)
    if os.path.exists(f"{OUT}/gedi_dense.csv"):
        rows += run(load("gedi_dense"), "dense")[0]
    res = pd.DataFrame(rows)
    res.to_csv(f"{OUT}/cv_results.csv", index=False)
    imp = RandomForestRegressor(**RF).fit(df[FEATS], df.agbd).feature_importances_
    pd.Series(imp, FEATS).sort_values(ascending=False).to_csv(f"{OUT}/feature_importance.csv", header=["importance"])
    print(res.round(3).to_string(index=False))
