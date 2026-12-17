"""Paper figures (python3, gnn_env). Reads tables.pkl (collect.py) and ex_HUP094.pkl (sim_example.py)."""
import pickle, numpy as np, pandas as pd, warnings, os, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from scipy.stats import mannwhitneyu
warnings.filterwarnings("ignore")
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True)
S = pickle.load(open("tables.pkl", "rb")); EX = pickle.load(open("ex_HUP094.pkl", "rb"), encoding="latin1")
NEW, JIR, DATA, INK, MUT, SOZC = "#d93025", "#5f6368", "#202124", "#202124", "#9aa0a6", "#1a73e8"
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold",
                     "axes.titlelocation": "left", "savefig.dpi": 200, "font.family": "DejaVu Sans"})
def save(fig, name): fig.savefig(os.path.join(OUT, name), bbox_inches="tight"); plt.close(fig); print("saved", name)
rng = np.random.default_rng(0)
def auc(x, y):
    p, n = x[y == 1], x[y == 0]; return ((p[:, None] > n[None]) + 0.5 * (p[:, None] == n[None])).mean()
def boot(x, y, B=2000):
    b = []
    for _ in range(B):
        i = rng.integers(0, len(y), len(y))
        if 0 < y[i].sum() < len(i): b.append(auc(x[i], y[i]))
    return np.percentile(b, [2.5, 97.5])

# ===== Figure 1: model and example patient =====
fig = plt.figure(figsize=(12, 8.2)); gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.25], hspace=0.42, wspace=0.32)
ax = fig.add_subplot(gs[0, 0]); ax.set_axis_off(); ax.set_xlim(0, 10); ax.set_ylim(0, 10)
ax.set_title("a  Two-speed Epileptor network", loc="left")
for x, lab in ((0.2, "node j\n(ictal)"), (6.9, "node i")):
    ax.add_patch(FancyBboxPatch((x, 2.9), 2.9, 3.7, boxstyle="round,pad=0.15", fc="#f1f3f4", ec=INK, lw=1))
    ax.text(x + 1.45, 5.75, lab, ha="center", va="center", fontsize=8, weight="bold")
    ax.text(x + 1.45, 4.55, "$x_1, y_1$\n$x_2, y_2$", ha="center", va="center", fontsize=7.5); ax.text(x + 1.45, 3.35, "$z$", ha="center", va="center", fontsize=8)
ax.annotate("", xy=(6.85, 4.55), xytext=(3.15, 4.55), arrowprops=dict(arrowstyle="-|>", color=NEW, lw=2))
ax.text(5.0, 8.2, "fast synaptic coupling (new)", ha="center", fontsize=8, color=NEW, weight="bold")
ax.text(5.0, 7.2, "$U_{max}\\tanh(K_{fast}\\sum_j W^f_{ij} a_j / U_{max})$ on $\\dot x_1$", ha="center", fontsize=8, color=NEW)
ax.annotate("", xy=(6.85, 3.35), xytext=(3.15, 3.35), arrowprops=dict(arrowstyle="-|>", color=JIR, lw=2))
ax.text(5.0, 2.0, "slow permittivity coupling (Jirsa 2016)", ha="center", fontsize=8, color=JIR, weight="bold")
ax.text(5.0, 1.1, "$-K\\sum_j W_{ij}(x_{1,j}-x_{1,i})/\\tau_0$ on $\\dot z$", ha="center", fontsize=8, color=JIR)
ax.text(5.0, -0.2, "generator: excitability $x_0 > -2.05$", ha="center", fontsize=8, color=INK)
# order channels by recorded onset
rec = np.array(EX["rec_on"], float); s = np.array(EX["sampled"]); N = len(EX["names"])
on = np.full(N, np.nan); on[s] = rec; order = np.argsort(np.where(np.isfinite(on), on, 1e9), kind="stable")
recruited = order[np.isfinite(on[order])]; show = list(recruited) + [i for i in order if not np.isfinite(on[i])][:6]
soz = np.array(EX["soz"], bool); res = np.array(EX["resect"], bool)
ax = fig.add_subplot(gs[0, 1]); y = np.arange(len(show))
ax.scatter(on[show], y, s=14, c=[SOZC if soz[i] else DATA for i in show], zorder=3)
for k, i in enumerate(show):
    if res[i]: ax.plot(-6, k, marker="s", ms=4, color="#188038")
ax.set_ylim(len(show) - 0.5, -0.5); ax.set_xlim(-8, 62); ax.set_yticks([]); ax.set_ylabel("channels (by recorded onset)")
ax.set_xlabel("recorded onset after first channel (s)"); ax.set_title("b  Recorded spread (sub-HUP094, S)", loc="left")
ax.text(61, len(show) - 2, "blue = clinical SOZ\ngreen square = resected\n%d of %d channels recruited" % (len(recruited), N), ha="right", va="bottom", fontsize=7.5, color=INK)
ax = fig.add_subplot(gs[0, 2])
for key, col, lab in (("jirsa_same_min", JIR, "Jirsa coupling"), ("fast_min", NEW, "two-speed")):
    mo = np.array(EX[key]["model_on"], float); ng = int((EX[key]["x0"] > -2.05).sum())
    a = np.where(np.isfinite(mo[s]), mo[s], 60); b = np.where(np.isfinite(rec), rec, 60)
    ax.scatter(b + (0.4 if key == "fast_min" else -0.4), a, s=12, color=col, alpha=0.75, label="%s: %d generator%s, error %.1f s" % (lab, ng, "" if ng == 1 else "s", 60 * EX[key]["loss"]))
ax.plot([0, 60], [0, 60], color=MUT, lw=1, ls="--"); ax.set_xlabel("recorded onset (s; 60 = never)"); ax.set_ylabel("model onset (s)")
ax.set_title("c  Model vs recorded onset", loc="left"); ax.legend(frameon=False, fontsize=7.5, loc="upper left")
def raster(axx, key, title, t_lo=-10, t_hi=60, removed=False):
    d = EX[key]; t = d["t"]; x1 = d["x1"]
    if removed: t0 = 0.0
    else:
        first = np.flatnonzero((x1 > -0.5).any(1)); t0 = t[first[0]] if len(first) else 0.0
    w = (t >= t0 + t_lo) & (t <= t0 + t_hi); M = x1[w][:, show].T
    im = axx.imshow(np.clip(M, -2.0, 1.0), aspect="auto", cmap="magma", extent=[t_lo, t_hi, len(show) - 0.5, -0.5], vmin=-2.0, vmax=1.0, interpolation="nearest")
    if not removed:
        g = np.flatnonzero(np.asarray(d["x0"]) > -2.05); pos = [k for k, i in enumerate(show) if i in set(g)]
        axx.scatter(np.full(len(pos), t_lo + 1.2), pos, marker=">", s=16, color="#34a853", zorder=4, clip_on=False)
        axx.scatter(np.where(np.isfinite(on[show]), on[show], np.nan), np.arange(len(show)), s=5, color="white", zorder=3)
    axx.set_yticks([]); axx.set_xlabel("time from seizure onset (s)" if not removed else "time (s)"); axx.set_title(title, loc="left")
    return im
ax = fig.add_subplot(gs[1, 0]); raster(ax, "jirsa_same_min", "d  Jirsa coupling: simulated $x_1$")
ax.set_ylabel("channels (same order as b)")
ax = fig.add_subplot(gs[1, 1]); im = raster(ax, "fast_min", "e  Two-speed: simulated $x_1$")
ax = fig.add_subplot(gs[1, 2]); raster(ax, "fast_min_sozout", "f  Two-speed, SOZ removed (400 s)", t_lo=0, t_hi=400, removed=True)
cb = fig.colorbar(im, ax=fig.axes[-3:], fraction=0.015, pad=0.01); cb.set_label("$x_1$ (seizure when > −0.5)")
fig.text(0.37, 0.035, "green ▸ = generator ($x_0$ above threshold); white dots = recorded onset", fontsize=8, color=INK)
save(fig, "fig1_model_example.png")

# ===== Figure 2: study design =====
fig, ax = plt.subplots(figsize=(12.5, 4.6)); ax.set_axis_off(); ax.set_xlim(0, 12.05); ax.set_ylim(0.4, 4.9)
def box(x, y, w, h, txt, fc="#f1f3f4", ec=INK, fs=8, bold_first=True):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.05", fc=fc, ec=ec, lw=1))
    lines = txt.split("\n"); ax.text(x + 0.1, y + h - 0.12, lines[0], fontsize=fs + 0.5, weight="bold" if bold_first else "normal", va="top")
    ax.text(x + 0.1, y + h - 0.42, "\n".join(lines[1:]), fontsize=fs, va="top", linespacing=1.35)
def arrow(x0, y0, x1, y1): ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color=MUT, lw=1.3))
C = S["cohort"]; h17 = C[(C.ds == "HUP") & (C.nb == "17")]; h18 = C[(C.ds == "HUP") & (C.nb == "18")]; dsx = C[C.ds == "ds003029"]
box(0.1, 3.0, 3.05, 1.75, "HUP (OpenNeuro ds004100)\n%d patients (S %d / F %d)\nSOZ + resected channels\nEngel outcome; %d resection, %d ablation\nnb 16-17 (42) + nb 18 (14)" % (
    len(h17) + len(h18), ((h17.outcome == "S").sum() + (h18.outcome == "S").sum()), ((h17.outcome == "F").sum() + (h18.outcome == "F").sum()),
    (C[(C.ds == "HUP")].surgery == "resection").sum(), (C[(C.ds == "HUP")].surgery == "ablation").sum()))
box(0.1, 0.75, 3.05, 1.75, "ds003029 (Li et al. 2021)\n%d patients, NIH / UMMC / JHH / UMF\nS %d / F %d / no surgery %d\nSOZ from Supplementary Table\nseizure windows only (4 of 11 GB)" % (
    len(dsx), (dsx.outcome == "S").sum(), (dsx.outcome == "F").sum(), (dsx.outcome == "NR").sum()))
box(3.6, 1.75, 2.65, 1.85, "Contact-level virtual patient\nnode = bipolar channel\nlinks = pre-ictal |corr| (no MRI)\nonset = line length > 3x baseline\nfit x0 to onset delays (blind\n  to SOZ / resection / outcome)", fc="#fce8e6", ec=NEW)
box(6.7, 3.15, 2.5, 1.35, "Models (same engine)\nJirsa: slow coupling only\nTwo-speed: + fast coupling\nboth: full fit + minimal EZ", fc="#fce8e6", ec=NEW)
box(6.7, 0.75, 2.5, 1.75, "Data-only baselines\nearliest-onset channels\nrecruited channels in SOZ\ncopy of past seizures\nKini 2019 synchronizability")
box(9.65, 3.6, 2.3, 1.15, "1 Localisation\ngenerators in SOZ vs the same\nnumber of earliest channels", fc="#e8f0fe", ec=SOZC)
box(9.65, 2.05, 2.3, 1.35, "2 Surgical outcome\nvirtual SOZ removal / resection;\nAUC for failure; pooled n = 77\n(pre-registered primary)", fc="#e8f0fe", ec=SOZC)
box(9.65, 0.5, 2.3, 1.35, "3 Next seizure\nleave one seizure out;\nHUP 28 + ds003029 22 patients\nincl. personalised coupling", fc="#e8f0fe", ec=SOZC)
arrow(3.2, 3.8, 3.55, 3.0); arrow(3.2, 1.6, 3.55, 2.3)
arrow(6.3, 3.1, 6.65, 3.8); arrow(6.3, 2.2, 6.65, 1.7)
for yy in (4.15, 2.7, 1.15): arrow(9.25, 3.8 if yy > 4 else 2.0, 9.6, yy)
save(fig, "fig2_design.png")

# ===== Figure 3: parsimony and the accuracy trade-off =====
PP = S["perpatient"]; R16 = S["region"]; KF = S["kfast"]
fig, axs = plt.subplots(1, 3, figsize=(12.5, 4.0), gridspec_kw=dict(width_ratios=[1.35, 1, 1.15], wspace=0.38))
ax = axs[0]; R16v = R16.dropna(subset=["jirsa_same_ez_n", "fast_ez_n"]); sets = [("HUP region\n(DK-84, n=%d)" % len(R16v), R16v.jirsa_same_ez_n.values, R16v.fast_ez_n.values),
                     ("HUP contact\n(n=%d)" % (PP.ds == "HUP").sum(), PP[PP.ds == "HUP"].jirsa_same_min_ngen.values, PP[PP.ds == "HUP"].fast_min_ngen.values),
                     ("ds003029 contact\n(n=%d)" % (PP.ds == "ds003029").sum(), PP[PP.ds == "ds003029"].jirsa_same_min_ngen.values, PP[PP.ds == "ds003029"].fast_min_ngen.values)]
for k, (lab, a, b) in enumerate(sets):
    x0, x1 = 3 * k, 3 * k + 1.2; j = rng.uniform(-0.08, 0.08, len(a))
    for u, v, jj in zip(a, b, j): ax.plot([x0 + jj, x1 + jj], [max(u, 0.8), max(v, 0.8)], color=MUT, lw=0.5, alpha=0.5)
    ax.scatter(x0 + j, np.maximum(a, 0.8), s=9, color=JIR, zorder=3); ax.scatter(x1 + j, np.maximum(b, 0.8), s=9, color=NEW, zorder=3)
    ax.plot([x0 - 0.3, x0 + 0.3], [np.median(a)] * 2, color=INK, lw=2.2); ax.plot([x1 - 0.3, x1 + 0.3], [np.median(b)] * 2, color=INK, lw=2.2)
    ax.text(x0, np.median(a) * 1.35, "%g" % np.median(a), ha="center", fontsize=8, weight="bold"); ax.text(x1, np.median(b) * 1.35, "%g" % np.median(b), ha="center", fontsize=8, weight="bold")
    ax.text(x0 + 0.6, 0.42, lab, ha="center", va="top", fontsize=8)
ax.set_yscale("log"); ax.set_xticks([]); ax.set_ylim(0.5, 250); ax.set_ylabel("generators per patient (log)")
ax.set_title("a  Generators needed to reproduce the seizure", loc="left")
ax.text(0.02, 0.97, "grey = Jirsa coupling (min EZ at contact scale)\nred = two-speed (min EZ at contact scale)", transform=ax.transAxes, fontsize=7.5, va="top")
ax = axs[1]
for mn, mk, lab in ((False, "o", "full fit"), (True, "s", "minimal EZ")):
    q = KF[KF.minimal == mn]; ax.plot(q.gens, q.fit_s, mk + "-", color=MUT if not mn else INK, ms=6, lw=1, label=lab)
    for _, r in q.iterrows(): ax.text(r.gens * 1.08, r.fit_s + 0.03, "K$_f$=%g" % r.Kfast, fontsize=7)
ax.set_xscale("log"); ax.set_xticks([1, 2, 5, 10, 20]); ax.set_xticklabels(["1", "2", "5", "10", "20"]); ax.minorticks_off(); ax.set_xlim(1.2, 40)
ax.set_xlabel("generators (median, 28 HUP patients)"); ax.set_ylabel("error on the fitted seizure (s)")
ax.set_title("b  Parsimony costs in-sample accuracy", loc="left"); ax.legend(frameon=False, fontsize=8, loc="upper right")
ax = axs[2]; q = S["pid08"]
labs = ["Jirsa 2016\n(tvb-epilepsy x0)", "Jirsa 2016,\nPZ below thr.", "two-speed,\nPZ below thr.", "two-speed +\nrestraint"]
vals = q["score (mean of 3 seeds)"].values; cols = [JIR, JIR, NEW, NEW]
ax.barh(range(4), vals, color=cols, height=0.6, xerr=q["sd"].values, error_kw=dict(lw=1))
for i, (v, rho) in enumerate(zip(vals, q["order: Spearman recorded vs model"].values)):
    ax.text(v + 0.03, i, "%.3f%s" % (v, "   no spread" if not np.isfinite(rho) else "   ρ=%.2f" % rho), va="center", fontsize=7.5)
ax.set_yticks(range(4)); ax.set_yticklabels(labs, fontsize=7.5); ax.invert_yaxis(); ax.set_xlim(0, 1.45)
ax.set_xlabel("score on Penn sub-PID08 (lower = better)"); ax.set_title("c  Region-scale fit, one patient", loc="left")
save(fig, "fig3_parsimony.png")

# ===== Figure 4: localisation =====
fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.2), gridspec_kw=dict(width_ratios=[1, 1.1, 1.0], wspace=0.85))
ax = axs[0]
for ds, mk in (("HUP", "o"), ("ds003029", "^")):
    q = PP[(PP.ds == ds) & (PP.n_soz > 0)]; ax.scatter(q.fast_min_early + rng.uniform(-0.015, 0.015, len(q)), q.fast_min_gin + rng.uniform(-0.015, 0.015, len(q)),
                                                       s=18, marker=mk, facecolor="none" if ds == "ds003029" else NEW, edgecolor=NEW, label="%s (n=%d)" % (ds, len(q)))
ax.plot([0, 1], [0, 1], color=MUT, ls="--", lw=1); ax.set_xlim(-0.05, 1.05); ax.set_ylim(-0.05, 1.05)
ax.set_xlabel("earliest-onset channels in SOZ (same k)"); ax.set_ylabel("two-speed generators in SOZ")
ax.set_title("a  Per patient: model vs earliest onset", loc="left"); ax.legend(frameon=False, fontsize=7.5, loc="upper left")
ax = axs[1]; models = [("jirsa", "Jirsa (own settings)", JIR), ("jirsa_same_min", "Jirsa coupling, min EZ", JIR), ("fast", "two-speed", NEW), ("fast_min", "two-speed, min EZ", NEW)]
for j, ds in enumerate(["HUP", "ds003029"]):
    q = PP[(PP.ds == ds) & (PP.n_soz > 0)]
    for i, (m, lab, col) in enumerate(models):
        v = q[m + "_gin"].dropna().values; e = q[m + "_early"].dropna().values; y = i + 0.2 * (1 if j else -1)
        bm = [np.mean(rng.choice(v, len(v))) for _ in range(1000)]
        ax.errorbar(v.mean(), y, xerr=[[v.mean() - np.percentile(bm, 2.5)], [np.percentile(bm, 97.5) - v.mean()]], fmt="o" if j == 0 else "^",
                    color=col, mfc=col if j == 0 else "white", ms=6, lw=1.2, capsize=0)
        ax.plot(e.mean(), y, "|", color=DATA, ms=11, mew=2)
    ax.axvline((q.n_soz / q.N).mean(), color=MUT, ls=":", lw=1)
ax.set_yticks(range(4)); ax.set_yticklabels([m[1] for m in models]); ax.invert_yaxis(); ax.set_xlim(0, 1)
ax.set_xlabel("share in clinical SOZ (mean, 95% bootstrap)"); ax.set_title("b  Generators in SOZ (| = earliest-k)", loc="left")
ax.text(0.99, -0.75, "● HUP   △ ds003029   dotted = chance", ha="right", fontsize=7.5)
ax.set_ylim(3.5, -1.0)
ax = axs[2]; D = S["resected_sf"]; SF = D[D.outcome == "S"]
cols = [("soz", "clinical SOZ", SOZC), ("early", "earliest onset", DATA), ("jirsa", "Jirsa (own)", JIR), ("jirsa_same", "Jirsa coupling", JIR),
        ("fast", "two-speed", NEW), ("fast_min", "two-speed, min EZ", NEW), ("dc", "DC shift (data)", MUT), ("hf", "HF ratio (data)", MUT)]
for i, (c, lab, col) in enumerate(cols):
    v = SF[c].values; bm = [np.mean(rng.choice(v, len(v))) for _ in range(1000)]
    ax.errorbar(v.mean(), i, xerr=[[v.mean() - np.percentile(bm, 2.5)], [np.percentile(bm, 97.5) - v.mean()]], fmt="o", color=col, ms=6, capsize=0)
    ax.text(1.0, i, "%.2f" % v.mean(), va="center", ha="right", fontsize=7.5)
ax.axvline(0.5, color=MUT, ls="--", lw=1); ax.set_yticks(range(len(cols))); ax.set_yticklabels([c[1] for c in cols], fontsize=8); ax.invert_yaxis()
ax.set_xlim(0.3, 1.0); ax.set_xlabel("within-patient AUC for resected channels")
ax.set_title("c  Resected channels, HUP S (n=%d)" % len(SF), loc="left")
save(fig, "fig4_localisation.png")

# ===== Figure 5: outcome forest per dataset and pooled =====
PO = S["pooled"]; O = PO[PO.outcome.isin(["S", "F"]) & PO.skip.isna()]; PT = S["pooled_tests"]
rules = [("fast_min_post", 1, "two-speed min EZ: still seizes after SOZ out [primary]", NEW, "fast_min still seizes (PRIMARY)"),
         ("fast_min_margin", -1, "two-speed min EZ: low seizure margin", NEW, "fast_min low margin"),
         ("fast_gin", -1, "two-speed: few generators in SOZ", NEW, "fast low gen-in-SOZ"),
         ("fast_min_gin", -1, "two-speed min EZ: few generators in SOZ", NEW, "fast_min low gen-in-SOZ"),
         ("jirsa_post", 1, "Jirsa (own): still seizes after SOZ out", JIR, "jirsa still seizes"),
         ("jirsa_same_min_post", 1, "Jirsa coupling min EZ: still seizes", JIR, "jirsa_same_min still seizes"),
         ("jirsa_gin", -1, "Jirsa (own): few generators in SOZ", JIR, "jirsa low gen-in-SOZ"),
         ("recruited_in_soz", -1, "data: few recruited channels in SOZ", DATA, "DATA low recruited-in-SOZ"),
         ("early3", -1, "data: few of earliest 3 in SOZ", DATA, "DATA low earliest-3-in-SOZ")]
fig, axs = plt.subplots(1, 3, figsize=(12.5, 4.6), sharey=True, gridspec_kw=dict(wspace=0.12))
rows_out = []
for j, (scope, title) in enumerate([("HUP", "HUP (n=%d, %d not seizure-free)"), ("ds003029", "ds003029 (n=%d, %d)"), ("pooled", "Pooled (n=%d, %d)")]):
    Q = O if scope == "pooled" else O[O.ds == scope]; ax = axs[j]
    for i, (c, sg, lab, col, tname) in enumerate(rules):
        q = Q[np.isfinite(Q[c])]; x = sg * q[c].values.astype(float); y = (q.outcome == "F").values.astype(int)
        a = auc(x, y); lo, hi = boot(x, y)
        p = PT[(PT.test == tname) & (PT.scope == "pooled")].p.values[0] if scope == "pooled" else mannwhitneyu(x[y == 1], x[y == 0], alternative="greater").pvalue
        ax.plot([lo, hi], [i, i], color=col, lw=2, solid_capstyle="round"); ax.plot(a, i, "o", color=col, ms=7, mec="white", mew=1.5)
        ax.text(1.13, i, "%.2f%s" % (a, "*" if p < 0.05 else ""), va="center", ha="right", fontsize=7.5)
        rows_out.append(dict(scope=scope, rule=lab, n=len(y), F=int(y.sum()), auc=a, lo=lo, hi=hi, p=p))
    ax.axvline(0.5, color=MUT, ls="--", lw=1); ax.set_xlim(0.2, 1.15); ax.set_xticks([0.2, 0.4, 0.6, 0.8, 1.0]); ax.set_title(title % (len(Q), (Q.outcome == "F").sum()), loc="left", fontsize=9.5)
    ax.set_xlabel("AUC for surgical failure (95% CI)")
axs[0].set_yticks(range(len(rules))); axs[0].set_yticklabels([r[2] for r in rules], fontsize=8); axs[0].invert_yaxis()
fig.text(0.13, -0.02, "* one-sided p < 0.05 (per dataset: Mann-Whitney; pooled: permutation within dataset). Virtual resection = clinical SOZ in both datasets.", fontsize=7.5)
save(fig, "fig5_outcome.png"); pd.DataFrame(rows_out).to_csv(os.path.join(OUT, "fig5_outcome_values.csv"), index=False)

# ===== Figure 6: next seizure =====
XS = S["xs"]; NX = S["next_ds"]
fig, axs = plt.subplots(1, 2, figsize=(12, 4.3), gridspec_kw=dict(wspace=0.28))
ax = axs[0]; cols = [("copy", "copy of the\nfitted seizure", DATA), ("jirsa_same_min", "Jirsa coupling,\nmin EZ", JIR), ("fast_min", "two-speed,\nmin EZ", NEW)]
V6 = 60 * XS[[c[0] for c in cols]].values
for r in V6: ax.plot(range(3), r, color=MUT, lw=0.5, alpha=0.6)
for k, (c, lab, col) in enumerate(cols):
    ax.scatter(np.full(len(V6), k) + rng.uniform(-0.06, 0.06, len(V6)), V6[:, k], s=12, color=col, zorder=3)
    ax.plot([k - 0.25, k + 0.25], [np.median(V6[:, k])] * 2, color=INK, lw=2.2); ax.text(k + 0.28, np.median(V6[:, k]), "%.2f s" % np.median(V6[:, k]), va="center", fontsize=8)
ax.set_xticks(range(3)); ax.set_xticklabels([c[1] for c in cols]); ax.set_ylabel("error on the unseen seizure (s)")
ax.set_title("a  HUP, fit one seizure, predict another (n=%d)" % len(XS), loc="left")
ax = axs[1]; c = 60 * NX["copy"].values
for col_, lab, colr, mk in (("jirsa_personal", "Jirsa, personalised", JIR, "o"), ("new_personal", "two-speed, personalised", NEW, "o"), ("new_fixed", "two-speed, fixed coupling", NEW, "x")):
    v = 60 * NX[col_].values; ax.scatter(c, v, s=22, marker=mk, color=colr, facecolor=colr if mk != "o" or col_ != "new_personal" else colr, alpha=0.85,
                                         label="%s: worse than copy in %d/%d" % (lab, (v > c + 1e-9).sum(), len(v)))
lim = [0, max(c.max(), 60 * NX[["new_fixed", "new_personal"]].values.max()) * 1.05]; ax.plot(lim, lim, color=MUT, ls="--", lw=1)
ax.set_xlim(lim); ax.set_ylim(lim); ax.set_xlabel("copy of the other two seizures: error (s)"); ax.set_ylabel("model error (s)")
ax.set_title("b  ds003029, leave one seizure out (n=%d)" % len(NX), loc="left"); ax.legend(frameon=False, fontsize=7.5, loc="upper left")
ax.text(lim[1] * 0.97, lim[1] * 0.05, "above the line = worse than copy", ha="right", fontsize=7.5, color=MUT)
save(fig, "fig6_next_seizure.png")
