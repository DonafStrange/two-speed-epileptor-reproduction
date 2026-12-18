"""Score the model checks (python3 -I). args: VEP_OUTPUTS OUT_DIR
Variants (model_checks.py): coupling form (M-lin*, M-umax*), activation (A-*), node-label-permuted networks (N-perm*),
and the exhaustive minimal-set search (E-exhaust). Reference = the paper's own fits (fast / fast_min).
Writes checks_patients.csv, checks_summary.csv, checks_outcome.csv, checks_exhaust.csv, checks_exhaust_summary.csv."""
import sys, os, glob, json, pickle, numpy as np, pandas as pd
from scipy.stats import wilcoxon
V, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True); THR = -2.05; R = V + "/model_checks/runs"
def ld(f): return pickle.load(open(f, "rb"), encoding="latin1")
def jac(a, b):
    a, b = set(a), set(b); return len(a & b) / len(a | b) if (a or b) else 1.0
def gens(x): return [int(i) for i in np.flatnonzero(np.asarray(x, float) > THR)]
def earliest(s, on, k):
    order = np.asarray(s)[np.argsort(np.where(np.isfinite(on), on, np.inf), kind="stable")]; return [int(i) for i in order[:k]]
REG = [("HUP", "hup_contact/contacts", "hup_contact/fits"), ("HUP", "hup_contact_extra/contacts", "hup_contact_extra/fits"),
       ("ds003029", "ds003029_contact/contacts_soz", "ds003029_contact/fits_soz")]
VARS = ["paper", "M-lin0.3", "M-lin1", "M-lin3", "M-umax0.5", "M-umax2", "A-theta-1", "A-theta0", "A-step", "A-soft",
        "N-perm1", "N-perm2", "N-perm3"]
rows, erows = [], []
for ds, cd, fd in REG:
    for jf in sorted(glob.glob(os.path.join(V, cd, "sub-*.json"))):
        P = json.load(open(jf)); sub = P["sub"]; fitf = os.path.join(V, fd, "fit_%s.pkl" % sub)
        if not os.path.exists(fitf): continue
        Fi = ld(fitf)
        if Fi.get("skip"): continue
        soz = np.array(P["soz"], bool); base_min = gens(Fi["models"]["fast_min"]["x0"])
        for v in VARS:
            if v == "paper":
                r = dict(sampled=Fi["sampled"], rec_on=Fi["rec_on"], x0_full=Fi["models"]["fast"]["x0"], loss_full=Fi["models"]["fast"]["loss"],
                         x0_min=Fi["models"]["fast_min"]["x0"], loss_min=Fi["models"]["fast_min"]["loss"])
            else:
                f = os.path.join(R, v, sub + ".pkl")
                if not os.path.exists(f): continue
                r = ld(f)
            if r.get("skip"):
                rows.append(dict(ds=ds, sub=sub, var=v, outcome=P["outcome"], N=len(soz), skip=r["skip"])); continue
            gm, gf = gens(r["x0_min"]), gens(r["x0_full"]); ek = earliest(r["sampled"], np.array(r["rec_on"], float), len(gm))
            rows.append(dict(ds=ds, sub=sub, var=v, outcome=P["outcome"], N=len(soz), skip="", n_soz=int(soz.sum()),
                             gens_min=len(gm), gens_full=len(gf), frac_min=len(gm) / len(soz), err_min=60 * r["loss_min"], err_full=60 * r["loss_full"],
                             jac_paper=jac(gm, base_min), soz_min=soz[gm].mean() if soz.any() and gm else np.nan,
                             soz_early=soz[ek].mean() if soz.any() and gm else np.nan, gin_full=soz[gf].mean() if soz.any() and gf else np.nan,
                             chance=soz.mean() if soz.any() else np.nan, gm=" ".join(map(str, gm))))
        # exhaustive search over subsets of the paper's full-fit generators
        f = os.path.join(R, "E-exhaust", sub + ".pkl")
        if not os.path.exists(f): continue
        E = ld(f)
        if E.get("skip"): continue
        g, G, lim = E["greedy"], E["full_gens"], E["loss_full"] + E["tol"]
        by = {}
        for S, L in E["evals"]: by.setdefault(len(S), []).append((tuple(S), L))
        from math import comb
        complete = [k for k in by if len(by[k]) == comb(len(G), k)]
        feas = {k: [S for S, L in by[k] if np.isfinite(L) and L <= lim + 1e-12] for k in by}
        kmin = min([k for k in sorted(by) if feas[k]], default=None)
        smaller_all_done = all(k in complete for k in range(1, len(g)))
        smaller_feasible = any(feas.get(k) for k in range(1, len(g)))
        status = "smaller set exists" if smaller_feasible else ("greedy minimal" if smaller_all_done else "undetermined")
        ks = len(g) if len(g) in complete else None                      # size at which all alternatives are known
        alt = feas.get(len(g), []) if ks else []
        if smaller_feasible: alt = feas[kmin]; ks = kmin if kmin in complete else None
        memb = {}
        for S in alt:
            for i in S: memb[i] = memb.get(i, 0) + 1
        freq = np.array([memb[i] / len(alt) for i in memb]) if alt else np.array([])
        sozf = [soz[list(S)].mean() for S in alt] if soz.any() else []
        greedy_ok = [L for S, L in by.get(len(g), []) if sorted(S) == sorted(g)]
        erows.append(dict(ds=ds, sub=sub, N=len(soz), full=len(G), greedy=len(g), truncated=E["truncated"], n_evals=len(E["evals"]),
                          sizes_complete=max(complete, default=0), kmin_found=kmin, status=status,
                          n_alt=len(alt) if ks else np.nan, alt_size=ks, alt_unique=(len(alt) == 1) if ks else np.nan,
                          core=int((freq == 1).sum()) if ks else np.nan, core_frac=(freq == 1).mean() if ks and len(freq) else np.nan,
                          contacts_in_any=len(memb) if ks else np.nan, soz_range=(max(sozf) - min(sozf)) if ks and sozf else np.nan,
                          greedy_feasible_recheck=(greedy_ok[0] <= lim + 1e-12) if greedy_ok else np.nan))
T = pd.DataFrame(rows); T.to_csv(OUT + "/checks_patients.csv", index=False)
X = pd.DataFrame(erows); X.to_csv(OUT + "/checks_exhaust.csv", index=False)

paper = T[T["var"] == "paper"].set_index(["ds", "sub"])
summ = []
for ds in ["HUP", "ds003029", "all"]:
    for v in VARS:
        A = T[(T["var"] == v) & ((T.ds == ds) if ds != "all" else True)]
        if not len(A): continue
        Q = A[A.skip == ""]; L = Q.dropna(subset=["soz_min", "soz_early"]); d = L.soz_min - L.soz_early
        try: p = wilcoxon(L.soz_min, L.soz_early, alternative="greater").pvalue if (d != 0).any() else np.nan
        except ValueError: p = np.nan
        pp = paper.loc[[(a, s) for a, s in zip(Q.ds, Q["sub"])]]
        dg = Q.gens_min.values - pp.gens_min.values
        summ.append(dict(ds=ds, var=v, n=len(A), failed=int((A.skip != "").sum()), gens_min_med=Q.gens_min.median(),
                         gens_min_q1=Q.gens_min.quantile(.25), gens_min_q3=Q.gens_min.quantile(.75), frac_min_med=Q.frac_min.median(),
                         gens_full_med=Q.gens_full.median(), err_min_med=Q.err_min.median(), err_paper_med=pp.err_min.median(),
                         more_gens=int((dg > 0).sum()), fewer_gens=int((dg < 0).sum()), jac_med=Q.jac_paper.median(), jac_mean=Q.jac_paper.mean(),
                         soz_min=L.soz_min.mean(), soz_early=L.soz_early.mean(), chance=L.chance.mean(), better=int((d > 0).sum()),
                         worse=int((d < 0).sum()), p_model_gt_early=p))
S = pd.DataFrame(summ); S.to_csv(OUT + "/checks_summary.csv", index=False)

# outcome: 'few full-fit generators in SOZ' -> failure (the paper's best readout), pooled within-dataset permutation
rng = np.random.default_rng(0)
def auc(x, y):
    p, n = x[y == 1], x[y == 0]; return ((p[:, None] > n[None]) + 0.5 * (p[:, None] == n[None])).mean()
def strat(x, y, g): return sum(auc(x[g == k], y[g == k]) * (g == k).sum() for k in np.unique(g) if 0 < y[g == k].sum() < (g == k).sum())
oc = []
for v in VARS:
    Q = T[(T["var"] == v) & (T.skip == "") & T.outcome.isin(["S", "F"]) & T.gin_full.notna()]
    if len(Q) < 20: continue
    x = -Q.gin_full.values; y = (Q.outcome == "F").values.astype(int); g = Q.ds.values; a = auc(x, y); s0 = strat(x, y, g); c = 0
    for _ in range(10000):
        yp = y.copy()
        for k in np.unique(g): i = np.flatnonzero(g == k); yp[i] = rng.permutation(yp[i])
        c += strat(x, yp, g) >= s0 - 1e-12
    bs = []
    for _ in range(2000):
        i = rng.integers(0, len(y), len(y))
        if 0 < y[i].sum() < len(i): bs.append(auc(x[i], y[i]))
    oc.append(dict(var=v, n=len(y), F=int(y.sum()), auc=a, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), p=(c + 1) / 10001))
O = pd.DataFrame(oc); O.to_csv(OUT + "/checks_outcome.csv", index=False)

# exhaustive-search summary
es = []
for ds in ["HUP", "ds003029", "all"]:
    Q = X[(X.ds == ds) if ds != "all" else X.ds.notna()]
    K = Q[Q.alt_size.notna()]
    es.append(dict(ds=ds, n=len(Q), greedy_minimal=int((Q.status == "greedy minimal").sum()), smaller_exists=int((Q.status == "smaller set exists").sum()),
                   undetermined=int((Q.status == "undetermined").sum()), truncated=int(Q.truncated.sum()), with_alt=len(K),
                   alt_unique=int((K.n_alt == 1).sum()), n_alt_med=K.n_alt.median(), n_alt_max=K.n_alt.max(), core_frac_med=K.core_frac.median(),
                   soz_range_med=K.soz_range.median(), greedy_recheck_ok=int((Q.greedy_feasible_recheck == True).sum()),
                   greedy_recheck_n=int(Q.greedy_feasible_recheck.notna().sum())))
ES = pd.DataFrame(es); ES.to_csv(OUT + "/checks_exhaust_summary.csv", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(S.round(3).to_string()); print(O.round(3).to_string()); print(ES.round(3).to_string())
print(T[T.skip != ""].groupby(["var", "skip"]).size())
