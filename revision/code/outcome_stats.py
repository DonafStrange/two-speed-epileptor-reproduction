"""Revision 1, B5/B8: fuller statistics for the nine pooled outcome readouts of Table 5 (python3 -I).
args: POOLED_PATIENTS_CSV OUT_DIR
One row per patient, so the patient is the sampling unit throughout.
Per readout and scope: AUC (checks the paper), one- and two-sided within-dataset permutation p (the paper's size-weighted within-dataset AUC statistic), Holm over the nine
pooled readouts, precision-recall AUC (average precision) against its base rate, sensitivity / specificity / PPV / NPV
at a pre-stated threshold (binary readouts as they are; SOZ fractions at < 0.5; margin at its median), leave-one-out
logistic calibration (slope, intercept-in-large, Brier score against the base-rate Brier), and the number of patients
a confirmatory study would need (Hanley-McNeil, two-sided alpha 0.05, power 0.8, observed failure rate)."""
import sys, os, numpy as np, pandas as pd
from scipy.stats import norm
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.linear_model import LogisticRegression
src, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
D = pd.read_csv(src); D = D[D.outcome.isin(["S", "F"])].copy(); D["y"] = (D.outcome == "F").astype(int)
# readout -> (column, sign: failure predicted by high sign*value, binary?, threshold on sign*value for "positive")
R = [("Two-speed + min. EZ still seizes [primary]", "fast_min_post", 1, True, 0.5),
     ("Two-speed + min. EZ, low seizure margin", "fast_min_margin", -1, False, None),
     ("Two-speed: few generators in SOZ", "fast_gin", -1, False, -0.5),
     ("Two-speed + min. EZ: few generators in SOZ", "fast_min_gin", -1, False, -0.5),
     ("Slow coupling (own) still seizes", "jirsa_post", 1, True, 0.5),
     ("Slow coupling + min. EZ still seizes", "jirsa_same_min_post", 1, True, 0.5),
     ("Slow coupling (own): few generators in SOZ", "jirsa_gin", -1, False, -0.5),
     ("Data: few recruited channels in SOZ", "recruited_in_soz", -1, False, -0.5),
     ("Data: few of earliest three in SOZ", "early3", -1, False, -0.5)]
rng = np.random.default_rng(0); NPERM = 10000; NB = 2000

def auc_(y, x):
    p, n = x[y == 1], x[y == 0]; return ((p[:, None] > n[None]) + 0.5 * (p[:, None] == n[None])).mean()
def strat(x, y, g):   # the paper's statistic: within-dataset AUCs weighted by dataset size (van Elteren-like)
    return sum(auc_(y[g == k], x[g == k]) * (g == k).sum() for k in np.unique(g)) / len(y)

def perm_p(s, y, ds):
    a0 = strat(s, y, ds); A = np.empty(NPERM)
    for k in range(NPERM):
        yp = y.copy()
        for g in np.unique(ds):
            m = np.flatnonzero(ds == g); yp[m] = rng.permutation(y[m])
        A[k] = strat(s, yp, ds)
    return auc_(y, s), (1 + (A >= a0 - 1e-12).sum()) / (NPERM + 1), (1 + (np.abs(A - 0.5) >= abs(a0 - 0.5) - 1e-12).sum()) / (NPERM + 1)

def boot(s, y, ds, f):   # patient-level bootstrap, as in the paper (not stratified by dataset)
    v = []
    for _ in range(NB):
        idx = rng.integers(0, len(y), len(y))
        if y[idx].min() == y[idx].max(): continue
        v.append(f(y[idx], s[idx]))
    return np.percentile(v, [2.5, 97.5])

def loo_calib(s, y):
    p = np.empty(len(y))
    for i in range(len(y)):
        m = np.arange(len(y)) != i; lr = LogisticRegression(C=1e6).fit(s[m, None], y[m]); p[i] = lr.predict_proba(s[[i], None])[0, 1]
    lg = np.log(np.clip(p, 1e-6, 1 - 1e-6) / np.clip(1 - p, 1e-6, 1)); cal = LogisticRegression(C=1e6).fit(lg[:, None], y)
    brier = np.mean((p - y) ** 2); base = np.mean((y.mean() - y) ** 2)
    return float(cal.coef_[0, 0]), float(y.mean() - p.mean()), brier, base

def n_needed(auc, prev, alpha=0.05, power=0.8):
    if auc <= 0.5: return np.nan
    for n in range(20, 100000):
        nf = n * prev; ns = n - nf; q1 = auc / (2 - auc); q2 = 2 * auc ** 2 / (1 + auc)
        se = np.sqrt((auc * (1 - auc) + (nf - 1) * (q1 - auc ** 2) + (ns - 1) * (q2 - auc ** 2)) / (nf * ns))
        se0 = np.sqrt((0.25 + (nf - 1) * (1 / 3 - 0.25) + (ns - 1) * (1 / 3 - 0.25)) / (nf * ns))
        if norm.cdf((auc - 0.5 - norm.ppf(1 - alpha / 2) * se0) / se) >= power: return n
    return np.nan

rows = []
for scope in ("pooled", "HUP", "ds003029"):
    S = D if scope == "pooled" else D[D.ds == scope]
    for lab, col, sg, binr, thr in R:
        T = S[S[col].notna()]; y = T.y.values; ds = T.ds.values; s = sg * T[col].values.astype(float)
        auc, p1, p2 = perm_p(s, y, ds); lo, hi = boot(s, y, ds, roc_auc_score)
        ap = average_precision_score(y, s); aplo, aphi = boot(s, y, ds, average_precision_score)
        t = thr if thr is not None else np.median(s); pos = s > t if binr else s >= t
        tp = (pos & (y == 1)).sum(); fp = (pos & (y == 0)).sum(); fn = (~pos & (y == 1)).sum(); tn = (~pos & (y == 0)).sum()
        cs, ci, br, bb = loo_calib(s, y)
        rows.append(dict(scope=scope, readout=lab, n=len(y), F=int(y.sum()), auc=auc, auc_lo=lo, auc_hi=hi, p_one=p1, p_two=p2,
                         pr_auc=ap, pr_lo=aplo, pr_hi=aphi, base_rate=y.mean(),
                         threshold="binary" if binr else ("median" if thr is None else "SOZ fraction < 0.5"),
                         sens=tp / max(tp + fn, 1), spec=tn / max(tn + fp, 1), ppv=tp / (tp + fp) if tp + fp else np.nan,
                         npv=tn / (tn + fn) if tn + fn else np.nan, calib_slope=cs, calib_in_large=ci, brier=br, brier_base=bb,
                         n_confirm=n_needed(auc, y.mean())))
O = pd.DataFrame(rows)
for sc in O.scope.unique():   # Holm over the nine readouts, separately for one- and two-sided p
    for pc in ("p_one", "p_two"):
        m = O.scope == sc; p = O.loc[m, pc].values; o = np.argsort(p); h = np.empty(len(p)); run = 0
        for r, i in enumerate(o): run = max(run, min(1, (len(p) - r) * p[i])); h[i] = run
        O.loc[m, pc + "_holm"] = h
O.to_csv(OUT + "/outcome_stats.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(O[O.scope == "pooled"][["readout", "auc", "auc_lo", "auc_hi", "p_one", "p_two", "p_one_holm", "p_two_holm", "pr_auc", "base_rate",
                              "sens", "spec", "ppv", "npv", "calib_slope", "brier", "brier_base", "n_confirm"]].round(3).to_string(index=False))
print(O[O.scope != "pooled"][["scope", "readout", "auc", "p_one", "p_two", "p_two_holm", "pr_auc", "base_rate"]].round(3).to_string(index=False))
