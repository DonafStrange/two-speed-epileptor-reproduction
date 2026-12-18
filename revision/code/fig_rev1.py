"""Figure for the revision-1 model checks (python3 -I). args: STATS_DIR FIG_DIR"""
import sys, os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
S, OUT = sys.argv[1], sys.argv[2]; os.makedirs(OUT, exist_ok=True)
T = pd.read_csv(S + "/rev1_patients.csv"); X = pd.read_csv(S + "/rev1_exhaust.csv")
P = T[T["var"] == "paper"].set_index(["ds", "sub"])
GROUP = {"paper": ("Paper model", "#1f1f1f"), "M": ("Coupling form", "#2a6fdb"), "A": ("Activation", "#e08a00"), "N": ("Permuted network", "#8c8c8c")}
LAB = {"paper": "paper (tanh, Kf 11.8)", "M-lin0.3": "linear, Kf 0.3", "M-lin1": "linear, Kf 1", "M-lin3": "linear, Kf 3",
       "M-umax0.5": "tanh, ceiling 0.5", "M-umax2": "tanh, ceiling 2", "A-theta-1": "threshold -1", "A-theta0": "threshold 0",
       "A-step": "step-like (slope 0.02)", "A-soft": "soft (slope 0.3)", "N-perm1": "permuted network 1", "N-perm2": "permuted network 2", "N-perm3": "permuted network 3"}
fig, ax = plt.subplots(1, 3, figsize=(13, 4.8), gridspec_kw=dict(width_ratios=[1, 1, 1.15]))
order = list(LAB); y = np.arange(len(order))[::-1]
for yi, v in zip(y, order):
    Q = T[T["var"] == v].set_index(["ds", "sub"]); d = Q.err_min - P.err_min.loc[Q.index]; g = Q.gens_min
    c = GROUP["paper" if v == "paper" else v[0]][1]
    for a_, q in ((ax[0], g), (ax[1], d)):
        a_.plot([q.quantile(.25), q.quantile(.75)], [yi, yi], color=c, lw=2, solid_capstyle="round", alpha=0.45)
        a_.plot(q.median(), yi, "o", ms=8, color=c, mec="white", mew=1.5, zorder=3)
    ax[0].text(45, yi, "%g" % g.median(), va="center", ha="right", fontsize=8, color="#333333")
for a_ in ax[:2]:
    a_.set_yticks(y); a_.set_ylim(-0.7, len(order) - 0.3)
    for s_ in ("top", "right"): a_.spines[s_].set_visible(False)
    a_.grid(axis="x", color="#eeeeee", lw=0.8); a_.set_axisbelow(True)
ax[0].set_yticklabels([LAB[v] for v in order], fontsize=8.5); ax[1].set_yticklabels([])
ax[0].set_xscale("symlog", linthresh=2); ax[0].set_xticks([1, 2, 5, 10, 20, 40]); ax[0].set_xticklabels(["1", "2", "5", "10", "20", "40"]); ax[0].set_xlim(0.8, 48)
ax[0].set_xlabel("Minimal generators per patient\n(median and interquartile range; median at right)")
ax[1].axvline(0, color="#999999", lw=1); ax[1].set_xlim(-4, 12)
ax[1].set_xlabel("Onset-time error minus paper model's (s)\n(paired; below 0 = fits better)")
ax[0].set_title("a  Generators needed", loc="left", fontsize=10, fontweight="bold")
ax[1].set_title("b  Fit to observed onsets", loc="left", fontsize=10, fontweight="bold")
b = ax[2]
st = X.status.value_counts(); K = X[X.alt_size.notna()]
cats = [("Greedy set is the smallest", int(st.get("greedy minimal", 0))), ("A smaller set fits as well", int(st.get("smaller set exists", 0))),
        ("Several sets of minimal size fit", int((K.n_alt > 1).sum())), ("...and share no contact", int(((K.n_alt > 1) & (K.core == 0)).sum())),
        ("...and disagree on SOZ", int((K.soz_range > 0).sum()))]
cols = ["#1f1f1f", "#2a6fdb", "#e08a00", "#e08a00", "#e08a00"]
y = np.arange(len(cats))[::-1]
b.barh(y, [c[1] for c in cats], color=cols, height=0.6)
for yi, (l, n) in zip(y, cats): b.text(n + 1, yi, "%d / %d" % (n, len(X) if yi >= 3 else len(K)), va="center", fontsize=8.5, color="#333333")
b.set_yticks(y); b.set_yticklabels([c[0] for c in cats], fontsize=8.5); b.set_xlim(0, 100); b.set_xlabel("Patients")
b.set_title("c  Exhaustive search, 82 patients", loc="left", fontsize=10, fontweight="bold")
for s in ("top", "right"): b.spines[s].set_visible(False)
plt.tight_layout(); plt.savefig(OUT + "/figR1_model_checks.png", dpi=200); print("saved")
