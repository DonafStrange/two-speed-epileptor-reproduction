"""LaTeX body for Supplementary Table S3 (model form and network checks; python3 -I). args: STATS_DIR OUT_TEX"""
import sys, pandas as pd, numpy as np
from scipy.stats import wilcoxon
S = sys.argv[1]; T = pd.read_csv(S + "/checks_patients.csv"); O = pd.read_csv(S + "/checks_outcome.csv").set_index("var")
P = T[T["var"] == "paper"].set_index(["ds", "sub"])
LAB = {"paper": "Main model (tanh, $\\Kf=11.8$, $U_{\\max}=1$)", "M-lin0.3": "Linear, $\\Kf=0.3$", "M-lin1": "Linear, $\\Kf=1$", "M-lin3": "Linear, $\\Kf=3$",
       "M-umax0.5": "Ceiling $U_{\\max}=0.5$", "M-umax2": "Ceiling $U_{\\max}=2$", "A-theta-1": "Activation threshold $-1$", "A-theta0": "Activation threshold 0",
       "A-step": "Step-like activation (slope 0.02)", "A-soft": "Soft activation (slope 0.3)", "N-perm1": "Shuffled network, seed 1",
       "N-perm2": "Shuffled network, seed 2", "N-perm3": "Shuffled network, seed 3"}
def pf(p): return "$<0.001$" if p < 0.001 else "%.3f" % p
rows = []
for v, lab in LAB.items():
    Q = T[T["var"] == v].set_index(["ds", "sub"]); g = Q.gens_min; d = Q.err_min - P.err_min.loc[Q.index]
    L = Q.dropna(subset=["soz_min", "soz_early"])
    de = "--" if v == "paper" else ("$%+.2f$ (%d/%d)" % (d.median(), (d < 0).sum(), (d > 0).sum()))
    o = O.loc[v]
    rows.append(" & ".join([lab, "%g (%g--%g)" % (g.median(), g.quantile(.25), g.quantile(.75)), de,
                            "%.2f" % Q.jac_paper.median(), "%.2f / %.2f" % (L.soz_min.mean(), L.soz_early.mean()),
                            "%.2f (%s)" % (o.auc, pf(o.p))]) + " \\\\")
body = ("\\begin{tabular}{lccccc}\n\\toprule\nVariant & Gen & $\\Delta$err (better/worse) & Jacc & SOZ model / earliest & AUC ($p$) \\\\\n\\midrule\n"
        + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
open(sys.argv[2], "w").write(body); print(body)
