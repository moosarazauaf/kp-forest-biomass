"""Relative uncertainty of a regional biomass total, from blocked-CV errors and GEDI L4A standard errors.

Three terms, combined in quadrature and applied to the mapped total as a +/- fraction:
  bias  : mean out-of-fold error under 10 km blocked CV, relative to mean GEDI AGBD
  block : RMSE of 10 km block-mean errors, relative to mean AGBD. Treated as fully correlated
          across the region, which is an upper bound for this term.
  l4a   : mean agbd_se / mean agbd of the training shots, treated as fully correlated because the
          same L4A allometric model is applied to every shot.
Pixel-level random error (RMSE about 134 Mg/ha) averages out over millions of pixels and is ignored."""
import os, json, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
cv = __import__("03_cv")

OUT = os.path.join(__file__.rsplit("scripts", 1)[0], "outputs")
df = cv.load()
p = pd.read_csv(f"{OUT}/cv_predictions.csv")
assert len(p) == len(df)
df["err"] = p["blocked_10"] - p["agbd"]
m = df.agbd.mean()
blk = df.groupby(cv.blocks(df, 10)).agg(err=("err", "mean"), n=("err", "size"))
blk = blk[blk.n >= 10]
u = dict(bias=abs(df.err.mean()) / m, block=np.sqrt((blk.err ** 2).mean()) / m, l4a=df.agbd_se.mean() / m,
         n_blocks=len(blk))
u["total"] = float(np.sqrt(u["bias"] ** 2 + u["block"] ** 2 + u["l4a"] ** 2))
json.dump(u, open(f"{OUT}/stock_uncertainty.json", "w"), indent=1)
print({k: round(v, 4) for k, v in u.items()})
