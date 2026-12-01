"""Publication figures from the outputs of scripts 01 to 05."""
import os, sys, json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, __file__.rsplit("scripts", 1)[0] + "src")
from common import BOX

ROOT = __file__.rsplit("scripts", 1)[0]
OUT, FIG = os.path.join(ROOT, "outputs"), os.path.join(ROOT, "figures")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 300, "savefig.bbox": "tight"})


def rings(geom):
    if geom["type"] == "GeometryCollection":
        return [r for g in geom["geometries"] for r in rings(g)]
    polys = [geom["coordinates"]] if geom["type"] == "Polygon" else geom["coordinates"] if geom["type"] == "MultiPolygon" else []
    return [np.array(p[0]) for p in polys]


def fig_map():
    g = pd.read_csv(f"{OUT}/grid_250m.csv")
    res = 0.0025
    a = np.full((round((BOX[3] - BOX[1]) / res), round((BOX[2] - BOX[0]) / res)), np.nan)
    ok = g[g.frac >= 0.2]
    a[((BOX[3] - ok.latitude) / res - 0.5).round().astype(int).clip(0, a.shape[0] - 1),
      ((ok.longitude - BOX[0]) / res - 0.5).round().astype(int).clip(0, a.shape[1] - 1)] = ok.agbf / ok.frac
    fig, ax = plt.subplots(figsize=(6.5, 7))
    ax.set_facecolor("#f2f2f2")
    im = ax.imshow(a, extent=[BOX[0], BOX[2], BOX[1], BOX[3]], cmap="YlGn", vmin=0, vmax=np.nanpercentile(a, 98),
                   interpolation="nearest", aspect=1 / np.cos(np.radians(35)))
    for f in json.load(open(f"{OUT}/districts.geojson"))["features"]:
        rs = rings(f["geometry"])
        for r in rs:
            ax.plot(r[:, 0], r[:, 1], color="#333333", lw=0.5)
        name = f["properties"]["GAUL2_NAME"]
        if rs and name != "Administrative Unit Not Available":
            big = max(rs, key=len)
            ax.text(big[:, 0].mean(), big[:, 1].mean(), name, fontsize=6, ha="center", color="#222222",
                    bbox=dict(fc="white", ec="none", alpha=0.6, pad=0.5))
    ax.set_xlim(BOX[0], BOX[2]); ax.set_ylim(BOX[1], BOX[3])
    ax.set_xticks(np.arange(72, 73.61, 0.4)); ax.set_yticks(np.arange(34.2, 35.91, 0.4))
    ax.xaxis.set_major_formatter(lambda v, _: f"{v:.1f}°E"); ax.yaxis.set_major_formatter(lambda v, _: f"{v:.1f}°N")
    ax.grid(color="#999999", lw=0.3, ls=":")
    for s in ["top", "right"]:
        ax.spines[s].set_visible(True)
    km = 1 / (111.32 * np.cos(np.radians(34.35)))  # degrees of longitude per km at the bar's latitude
    x0, y0 = 72.08, 34.3
    for i, c in enumerate(["k", "w", "k", "w"]):
        ax.add_patch(plt.Rectangle((x0 + i * 5 * km, y0), 5 * km, 0.015, fc=c, ec="k", lw=0.5))
    for d in [0, 10, 20]:
        ax.text(x0 + d * km, y0 + 0.025, str(d) + (" km" if d == 20 else ""), ha="center", fontsize=6)
    ax.annotate("N", xy=(73.5, 35.84), xytext=(73.5, 35.7), ha="center", fontsize=9, weight="bold",
                arrowprops=dict(arrowstyle="-|>", color="k", lw=1.2))
    cb = fig.colorbar(im, ax=ax, shrink=0.6, pad=0.02, extend="max")
    cb.set_label("Above-ground biomass density (Mg ha$^{-1}$)")
    ax.set_title("Forest above-ground biomass, northern Khyber Pakhtunkhwa\n"
                 "30 m random forest on GEDI L4A, drawn at 250 m spacing; grey: under 20% forest", fontsize=8)
    fig.savefig(f"{FIG}/fig1_biomass_map.png"); plt.close(fig)


def fig_cv():
    all_r = pd.read_csv(f"{OUT}/cv_results.csv"); p = pd.read_csv(f"{OUT}/cv_predictions.csv")
    r = all_r[all_r["sample"] == "spread"]
    fig, axs = plt.subplots(1, 3, figsize=(10, 3.2))
    lim = np.percentile(p.agbd, 99)
    for ax, col, lab in [(axs[0], "random", "Random 10-fold CV"), (axs[1], "blocked_10", "10 km blocked CV")]:
        ax.hexbin(p.agbd, p[col], gridsize=45, extent=[0, lim, 0, lim], cmap="Greys", mincnt=1, bins="log")
        ax.plot([0, lim], [0, lim], "r-", lw=0.8)
        s = r[r.scheme == "random"] if col == "random" else r[(r.scheme == "blocked") & (r.block_km == 10)]
        s = s.iloc[0]
        ax.text(0.04, 0.96, f"R² = {s.r2:.2f}\nRMSE = {s.rmse:.0f} Mg/ha\nbias = {s.bias:+.1f} Mg/ha",
                transform=ax.transAxes, va="top", fontsize=8)
        ax.set(xlabel="GEDI L4A AGBD (Mg ha$^{-1}$)", ylabel="Predicted AGBD (Mg ha$^{-1}$)", title=lab, xlim=(0, lim), ylim=(0, lim))
    for smp, c, lab in [("spread", "k", "spread sample"), ("dense", "tab:red", "dense sample")]:
        a = all_r[all_r["sample"] == smp]
        if a.empty:
            continue
        b = a[a.scheme == "blocked"]
        axs[2].plot(b.block_km, b.r2, "o-", color=c, label=f"{lab}, blocked")
        axs[2].axhline(a[a.scheme == "random"].r2.iloc[0], color=c, ls="--", lw=0.8, label=f"{lab}, random")
    axs[2].set(xscale="log", xlabel="Block size (km)", ylabel="Cross-validated R²", title="Skill against block size")
    axs[2].minorticks_off(); axs[2].set_xticks([2, 5, 10, 20, 50]); axs[2].set_xticklabels([2, 5, 10, 20, 50]); axs[2].legend(frameon=False, fontsize=6, loc="lower left")
    fig.tight_layout(); fig.savefig(f"{FIG}/fig2_cross_validation.png"); plt.close(fig)


def fig_heights():
    sys.path.insert(0, os.path.join(ROOT, "scripts"))
    df = __import__("04_heights").load()
    h = pd.read_csv(f"{OUT}/height_agreement.csv"); q = pd.DataFrame(json.load(open(f"{OUT}/quality_vs_slope.json")))
    fig, axs = plt.subplots(1, 4, figsize=(13, 3.2))
    for ax, col, lab in [(axs[0], "eth_p95", "ETH 2020 (10 m), footprint p95"), (axs[1], "meta_p95", "Meta (1.2 m), footprint p95")]:
        ax.hexbin(df.rh98, df[col], gridsize=45, extent=[0, 50, 0, 50], cmap="Greys", mincnt=1, bins="log")
        ax.plot([0, 50], [0, 50], "r-", lw=0.8)
        s = h[(h["map"] == col) & (h.slope == "all")].iloc[0]
        ax.text(0.04, 0.96, f"r = {s.r:.2f}\nRMSE = {s.rmse:.1f} m\nbias = {s.bias:+.1f} m", transform=ax.transAxes, va="top", fontsize=8)
        ax.set(xlabel="GEDI rh98 (m)", ylabel="Map canopy height (m)", title=lab, xlim=(0, 50), ylim=(0, 50))
    sb = h[h.slope != "all"]
    for col, c, lab in [("eth_p95", "tab:blue", "ETH"), ("meta_p95", "tab:orange", "Meta")]:
        s = sb[sb["map"] == col]
        axs[2].plot(range(len(s)), s.rmse, "o-", color=c, label=f"{lab} RMSE")
        axs[2].plot(range(len(s)), s.bias, "s--", color=c, label=f"{lab} bias")
    axs[2].axhline(0, color="grey", lw=0.5)
    axs[2].set_xticks(range(len(s))); axs[2].set_xticklabels([t.strip("[)").replace(", ", "-") for t in s.slope], fontsize=7)
    axs[2].set(xlabel="Slope (degrees)", ylabel="Map against rh98: RMSE, bias (m)", title="Agreement by slope")
    axs[2].legend(frameon=False, fontsize=6, loc="lower left")
    q = q.sort_values("slope_lo")
    axs[3].bar(q.slope_lo + 2.5, q.good_shots / q.all_shots, width=4, color="#666666")
    axs[3].set(xlabel="Slope (degrees, 5 degree classes)", ylabel="Share of L4A shots passing quality",
               title="GEDI L4A quality by slope", ylim=(0, 1))
    fig.tight_layout(); fig.savefig(f"{FIG}/fig3_canopy_height_and_slope.png"); plt.close(fig)


def l4b_cells():
    """250 m cells grouped into GEDI L4B 1 km cells by cell centre: forest-weighted mean AGBD, forest share."""
    g = pd.read_csv(f"{OUT}/grid_250m.csv")
    c = g.groupby(["x", "y"]).agg(agbf=("agbf", "sum"), fsum=("frac", "sum"), frac=("frac", "mean"), n=("frac", "size"),
                                  MU=("MU", "first"), SE=("SE", "first")).reset_index()
    c["ours"] = c.agbf / c.fsum
    return c


def fig_l4b():
    c = l4b_cells()
    c = c[(c.frac >= 0.7) & (c.MU >= 0) & (c.n >= 10)]
    d = c.ours - c.MU
    json.dump(dict(n=len(c), r=np.corrcoef(c.MU, c.ours)[0, 1], ours=c.ours.mean(), l4b=c.MU.mean(), diff=d.mean(), rmse=np.sqrt((d ** 2).mean()),
                   se_l4b=c.SE.mean()), open(f"{OUT}/l4b_stats.json", "w"), indent=1)
    fig, ax = plt.subplots(figsize=(3.6, 3.4))
    lim = np.percentile(np.r_[c.MU, c.ours], 99)
    ax.scatter(c.MU, c.ours, s=4, c="k", alpha=0.4, lw=0)
    ax.plot([0, lim], [0, lim], "r-", lw=0.8)
    e = c.ours - c.MU
    ax.text(0.04, 0.96, f"n = {len(c)} cells\nr = {np.corrcoef(c.MU, c.ours)[0, 1]:.2f}\nmean diff = {e.mean():+.0f} Mg/ha",
            transform=ax.transAxes, va="top", fontsize=8)
    ax.set(xlabel="GEDI L4B 1 km mean AGBD (Mg ha$^{-1}$)", ylabel="This map, forest mean (Mg ha$^{-1}$)",
           title="1 km cells with at least 70% forest", xlim=(0, lim), ylim=(0, lim))
    fig.savefig(f"{FIG}/fig4_l4b_comparison.png"); plt.close(fig)


if __name__ == "__main__":
    for f in [fig_cv, fig_heights, fig_map, fig_l4b]:
        try:
            f(); print("ok", f.__name__)
        except FileNotFoundError as e:
            print("skip", f.__name__, e)
