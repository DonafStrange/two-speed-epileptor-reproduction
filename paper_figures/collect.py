"""Collect every number the paper uses into tidy tables (python3, gnn_env). Output: tables.pkl + printed summary."""
import json, glob, os, pickle, numpy as np, pandas as pd, warnings
from scipy.stats import wilcoxon, mannwhitneyu
warnings.filterwarnings("ignore")
V = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "Notebooks", "vep_outputs"); THR = -2.05; S = {}
ld = lambda f: pickle.load(open(f, "rb"), encoding="latin1")
# ---------- cohorts ----------
rows = []
for cdir in (V + "/hup_contact/contacts", V + "/hup_contact_extra/contacts"):
    for f in sorted(glob.glob(cdir + "/sub-*.json")):
        P = json.load(open(f)); rows.append(dict(ds="HUP", sub=P["sub"], outcome=P["outcome"], engel=P["engel"], surgery=str(P["therapy"]).lower(),
             channels=len(P["pairs"]), seizures=len(P["onsets"]), soz=sum(P["soz"]), resect=sum(P["resect"]), centre="HUP", nb="17" if "hup_contact/" in f else "18"))
for f in sorted(glob.glob(V + "/ds003029_contact/contacts_soz/sub-*.json")):
    P = json.load(open(f)); rows.append(dict(ds="ds003029", sub=P["sub"], outcome=P["outcome"], engel=P["engel"], surgery="resection" if P["outcome"] in "SF" else "none",
         channels=len(P["pairs"]), seizures=len(P["onsets"]), soz=sum(P["soz"]), resect=np.nan, centre=P["center"].upper(), nb="18"))
COH = pd.DataFrame(rows); S["cohort"] = COH
print(COH.groupby(["ds", "nb"]).agg(n=("sub", "size"), S=("outcome", lambda x: (x == "S").sum()), F=("outcome", lambda x: (x == "F").sum()),
      ch=("channels", "median"), sz=("seizures", "median")).to_string())
print(COH[COH.ds == "ds003029"].groupby("centre").outcome.value_counts().unstack(fill_value=0).to_string())
print(COH[COH.ds == "HUP"].groupby("surgery").outcome.value_counts().unstack(fill_value=0).to_string())
# ---------- per-patient model results (generators, SOZ share, earliest-k, losses) ----------
def per_patient(ds, cfile, ffile):
    P = json.load(open(cfile)); r = ld(ffile)
    if r.get("skip"): return None
    soz = np.array(P["soz"], bool); s = np.array(r["sampled"], int); on = np.array(r["rec_on"], float)
    order = s[np.argsort(np.where(np.isfinite(on), on, np.inf), kind="stable")]; rec = s[np.isfinite(on)]
    row = dict(ds=ds, sub=P["sub"], outcome=P["outcome"], N=len(soz), n_soz=int(soz.sum()), recruited=len(rec))
    for m in ["jirsa", "jirsa_same", "jirsa_same_min", "fast", "fast_min"]:
        if m not in r["models"]: continue
        g = np.flatnonzero(np.array(r["models"][m]["x0"]) > THR); k = max(len(g), 1)
        row.update({m + "_ngen": len(g), m + "_loss": r["models"][m]["loss"], m + "_gin": soz[g].mean() if len(g) and soz.any() else np.nan,
                    m + "_early": soz[order[:k]].mean() if soz.any() else np.nan, m + "_seizes": float(r["models"][m].get("pre", np.nan))})
    return row
rows = []
for f in sorted(glob.glob(V + "/hup_contact/contacts/sub-*.json")):
    x = per_patient("HUP", f, V + "/hup_contact/fits/fit_%s.pkl" % os.path.basename(f)[:-5]); rows.append(x) if x else None
for f in sorted(glob.glob(V + "/hup_contact_extra/contacts/sub-*.json")):
    x = per_patient("HUP", f, V + "/hup_contact_extra/fits/fit_%s.pkl" % os.path.basename(f)[:-5]); rows.append(x) if x else None
for f in sorted(glob.glob(V + "/ds003029_contact/contacts_soz/sub-*.json")):
    x = per_patient("ds003029", f, V + "/ds003029_contact/fits_soz/fit_%s.pkl" % os.path.basename(f)[:-5]); rows.append(x) if x else None
PP = pd.DataFrame(rows); S["perpatient"] = PP
print("\nscored:", PP.groupby("ds").size().to_dict())
for ds in ["HUP", "ds003029"]:
    Q = PP[PP.ds == ds]
    for m in ["jirsa", "jirsa_same", "jirsa_same_min", "fast", "fast_min"]:
        L = Q[Q.n_soz > 0]; d = (L[m + "_gin"] - L[m + "_early"]).dropna()
        print("%-9s %-15s gens med %5.1f  fit err med %.3f (%.2f s)  seizes %.2f  gin %.2f early %.2f  better/worse %d/%d" % (ds, m, Q[m + "_ngen"].median(), Q[m + "_loss"].median(),
              60 * Q[m + "_loss"].median(), Q[m + "_seizes"].mean(), L[m + "_gin"].mean(), L[m + "_early"].mean(), (d > 0).sum(), (d < 0).sum()))
    L = Q[Q.n_soz > 0]; print("   chance (SOZ share of channels) %.2f" % (L.n_soz / L.N).mean())
# region scale (nb16)
R16 = pd.read_csv(V + "/hup_clinical/results_dk84.csv"); S["region"] = R16
print("\nregion DK84: n=%d gens fast %.1f jirsa_same %.1f jirsa %.1f" % (len(R16), R16.fast_ez_n.median(), R16.jirsa_same_ez_n.median(), R16.jirsa_ez_n.median()))
# Kfast trade-off (HUP cross-seizure)
XS = pd.read_csv(V + "/hup_contact/cross_seizure.csv"); rows = []
for s_ in XS.patient:
    a = ld(V + "/hup_contact/kfast/xs_%s.pkl" % s_); b = ld(V + "/hup_contact/xseizure/xs_%s.pkl" % s_)
    for d, e in zip(a["dirs"], b["dirs"]):
        if d is None: continue
        mm = dict(d["models"]); mm.update({k: dict(v, n_gen=int((np.asarray(v["x0"]) > THR).sum())) for k, v in e["models"].items()})
        rows.append(dict(patient=s_, **{"%s|%s" % (m, q): mm[m][q] for m in mm for q in ("fit_loss", "test_loss", "n_gen")}))
KD = pd.DataFrame(rows).groupby("patient").mean(); kf = []
for kfv, m in [(0, "jirsa_same"), (2, "fk2"), (5, "fk5"), (11.8, "fast")]:
    for sfx in ("", "_min"):
        kf.append(dict(Kfast=kfv, minimal=bool(sfx), gens=KD[m + sfx + "|n_gen"].median(), fit_s=60 * KD[m + sfx + "|fit_loss"].median(), test_s=60 * KD[m + sfx + "|test_loss"].median()))
KF = pd.DataFrame(kf); S["kfast"] = KF; S["kfast_pp"] = KD; print("\nKfast trade-off (%d patients)\n" % len(KD), KF.round(2).to_string(index=False))
S["xs"] = XS; print("\nHUP cross-seizure median s:", (60 * XS[["copy", "jirsa_same", "jirsa_same_min", "fast", "fast_min"]].median()).round(2).to_dict())
for a, b in [("fast_min", "jirsa_same_min"), ("fast_min", "copy"), ("jirsa_same_min", "copy")]:
    d = XS[a] - XS[b]; print("  %s vs %s worse %d better %d p=%.4f" % (a, b, (d > 0).sum(), (d < 0).sum(), wilcoxon(d[d != 0])[1]))
# next seizure ds003029
NX = pd.read_csv(V + "/new_data_tests/next_seizure_ds003029.csv"); S["next_ds"] = NX
# outcome
PO = pd.read_csv(V + "/new_data_tests/pooled_outcome_patients.csv"); S["pooled"] = PO
PT = pd.read_csv(V + "/new_data_tests/pooled_outcome_tests.csv"); S["pooled_tests"] = PT
# HUP notebook-17 outcome tests (resection-based) + Kini
OA = pd.read_csv(V + "/hup_contact/outcome_auc_contacts.csv"); S["nb17_outcome"] = OA; print("\nnb17 outcome table:\n", OA.round(3).to_string())
# resected channels in seizure-free (exploratory, n22)
D = pd.read_csv("Dres.csv"); S["resected_sf"] = D
SF = D[D.outcome == "S"]; print("\nresected-in-SF within-patient AUC (n=%d):" % len(SF), SF.drop(columns=["outcome", "patient"]).mean().round(3).to_dict())
# nb15
S["pid08"] = pd.read_csv(V + "/beyond_jirsa2016/patient_best_per_model.csv")
pickle.dump(S, open("tables.pkl", "wb"))
