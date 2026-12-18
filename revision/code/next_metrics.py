"""Revision 1, B6: next-seizure prediction in HUP split into three targets (python3 -I). args: XSEIZURE_DIR OUT_DIR
For each patient with two seizures (both directions, averaged), and each predictor (copy the fitted seizure, slow coupling
+ min. EZ, two-speed + min. EZ, and the two full fits):
  which : F1 of the predicted recruited set against the recruited set of the unseen seizure
  order : Spearman rho of onset times over channels recruited in both prediction and unseen seizure (>= 4 channels)
  timing: the paper's error, mean absolute onset error over all channels with 60 s for non-recruitment (s)
Paired Wilcoxon (two-sided) of each model against copy."""
import sys, os, glob, pickle, numpy as np, pandas as pd
from scipy.stats import spearmanr, wilcoxon
XS, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True); WIN = 60.0
def ld(f): return pickle.load(open(f, "rb"), encoding="latin1")
def metrics(pred, test):
    pred = np.asarray(pred, float) if pred is not None else None; test = np.asarray(test, float)
    if pred is None: return np.nan, np.nan, np.nan
    a, b = np.isfinite(pred), np.isfinite(test); tp = (a & b).sum()
    f1 = 2 * tp / (a.sum() + b.sum()) if a.sum() + b.sum() else np.nan
    both = a & b; rho = spearmanr(pred[both], test[both])[0] if both.sum() >= 4 else np.nan
    err = np.mean(np.abs(np.where(a, np.minimum(pred, WIN), WIN) - np.where(b, np.minimum(test, WIN), WIN)))
    return f1, rho, err
rows = []
for f in sorted(glob.glob(os.path.join(XS, "xs_*.pkl"))):
    r = ld(f)
    if not r.get("dirs") or any(d is None for d in r["dirs"]): continue   # the paper's 28: both seizures recruit
    acc = {}
    for d in r["dirs"]:
        if d is None: continue   # direction without recruitment in one of the seizures
        P = dict(copy=d["on_fit"], **{k: v.get("pred") for k, v in d["models"].items()})
        for k, p in P.items(): acc.setdefault(k, []).append(metrics(p, d["on_test"]))
    for k, v in acc.items():
        v = np.array(v, float); rows.append(dict(sub=r["sub"], method=k, which_f1=np.nanmean(v[:, 0]), order_rho=np.nanmean(v[:, 1]), timing_s=np.nanmean(v[:, 2])))
T = pd.DataFrame(rows); T.to_csv(OUT + "/next_seizure_metrics_HUP.csv", index=False)
W = T.pivot(index="sub", columns="method"); out = []
for m in ["copy", "jirsa_same_min", "fast_min", "jirsa_same", "fast"]:
    row = dict(method=m, n=int(W["timing_s"][m].notna().sum()))
    for met in ("which_f1", "order_rho", "timing_s"):
        row[met] = W[met][m].median()
        if m != "copy":
            d = (W[met][m] - W[met]["copy"]).dropna(); row[met + "_p_vs_copy"] = wilcoxon(d).pvalue if (d != 0).any() else np.nan
            row[met + "_better_than_copy"] = int(((d > 0) if met != "timing_s" else (d < 0)).sum())
    out.append(row)
S = pd.DataFrame(out); S.to_csv(OUT + "/next_seizure_metrics_HUP_summary.csv", index=False)
pd.set_option("display.width", 250); print(S.round(3).to_string(index=False))
