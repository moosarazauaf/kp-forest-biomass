"""ETH 2020 and Meta canopy heights against GEDI rh98, overall and by slope class.

Primary comparison: the 95th percentile of each map inside the 12.5 m GEDI footprint, at native
resolution (01b_footprint_heights.py). The 25 m point reads from 01_sample.py are kept as a
secondary row to show how much the read-out scale matters. Also how GEDI's own L4A relative
standard error and rh98 change with slope in the sample."""
import os
import numpy as np, pandas as pd

OUT = os.path.join(__file__.rsplit("scripts", 1)[0], "outputs")
BINS = [0, 10, 20, 30, 40, 90]
MAPS = {"eth_p95": "ETH footprint p95", "meta_p95": "Meta footprint p95",
        "eth_height": "ETH 25 m read", "meta_height": "Meta 25 m read"}


def metrics(ref, m):
    e = m - ref
    return dict(n=len(ref), r=np.corrcoef(ref, m)[0, 1], rmse=np.sqrt((e ** 2).mean()), bias=e.mean(), mae=np.abs(e).mean())


def load():
    df = pd.read_csv(f"{OUT}/gedi_samples.csv").join(pd.read_csv(f"{OUT}/footprint_heights.csv", index_col="row"))
    df = df.dropna(subset=["rh98", "slope"] + list(MAPS))
    return df[(df.rh98 >= 0) & (df.rh98 < 80)]  # drop physically impossible rh98


if __name__ == "__main__":
    df = load()
    df["slope_bin"] = pd.cut(df.slope, BINS, right=False)
    rows = []
    for col in MAPS:
        rows.append(dict(map=col, slope="all", **metrics(df.rh98, df[col])))
        for b, g in df.groupby("slope_bin", observed=True):
            rows.append(dict(map=col, slope=str(b), **metrics(g.rh98, g[col])))
    res = pd.DataFrame(rows)
    res.to_csv(f"{OUT}/height_agreement.csv", index=False)
    print("n", len(df)); print(res.round(2).to_string(index=False))
    # slope dependence of map minus rh98, alone and with rh98 as a covariate: the tallest stands sit on
    # the steepest slopes, so the uncontrolled slope coefficient mixes height with terrain
    eff = []
    for col in ["eth_p95", "meta_p95"]:
        y = df[col] - df.rh98
        eff.append(dict(map=col, m_per_10deg=10 * np.polyfit(df.slope, y, 1)[0],
                        m_per_10deg_given_rh98=10 * np.linalg.lstsq(np.c_[np.ones(len(df)), df.slope, df.rh98], y, rcond=None)[0][1]))
    eff = pd.DataFrame(eff)
    eff.to_csv(f"{OUT}/slope_effect.csv", index=False)
    print(eff.round(2).to_string(index=False))

    a = pd.read_csv(f"{OUT}/gedi_samples.csv").dropna(subset=["agbd", "agbd_se", "slope"])
    a["slope_bin"] = pd.cut(a.slope, BINS, right=False)
    d = a.groupby("slope_bin", observed=True).agg(n=("agbd", "size"), agbd_mean=("agbd", "mean"),
                                                   se_mean=("agbd_se", "mean"), rh98_mean=("rh98", "mean"))
    d["rel_se"] = d.se_mean / d.agbd_mean
    d.to_csv(f"{OUT}/gedi_by_slope.csv")
    print(d.round(2).to_string())
