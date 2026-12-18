"""LaTeX body for Supplementary Table S2 from outcome_stats.csv (python3 -I). args: CSV OUT_TEX"""
import sys, pandas as pd, numpy as np
T = pd.read_csv(sys.argv[1]); T = T[T.scope == "pooled"]
f = lambda v, d=2: "--" if pd.isna(v) else ("%.*f" % (d, v))
def p(v): return "--" if pd.isna(v) else ("$<0.001$" if v < 0.001 else "%.3f" % v)
rows = []
for _, r in T.iterrows():
    name = r.readout.replace("[primary]", "\\textbf{[primary]}").replace("min. EZ", "min.\\ set")
    rows.append(" & ".join([name, f(r.auc), p(r.p_one), p(r.p_two), p(r.p_two_holm), "%s (%s)" % (f(r.pr_auc), f(r.base_rate)),
                            f(r.sens), f(r.spec), f(r.ppv), f(r.npv), f(r.brier, 3), "--" if pd.isna(r.n_confirm) else "%d" % r.n_confirm]) + " \\\\")
body = ("\\begin{tabular}{p{4.6cm}ccccccccccc}\n\\toprule\nReadout & AUC & $p_1$ & $p_2$ & $p_2^{\\mathrm{Holm}}$ & PR-AUC (base) & Sens & Spec & PPV & NPV & Brier & $n$ \\\\\n\\midrule\n"
        + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")
open(sys.argv[2], "w").write(body); print(body)
