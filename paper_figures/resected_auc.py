"""Within-patient AUC for resected channels (paper Fig. 4c), python 2 (tvb_legacy).
Reads notebook 17's outputs (hup_contact: contacts, fits, features) and writes Dres.csv to the current folder.
One row per scored HUP patient with both resected and non-resected channels; columns: clinical SOZ, earliest onset,
each model's fitted x0 (higher = more epileptogenic) and three onset features (dc shift, slow drift, hf ratio)."""
from __future__ import print_function, division
import os, json, glob, pickle, numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
P = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "Notebooks", "vep_outputs", "hup_contact")
rows = []
for jf in sorted(glob.glob(os.path.join(P, "contacts", "sub-*.json"))):
    s = os.path.basename(jf)[:-5]; ff = os.path.join(P, "fits", "fit_%s.pkl" % s)
    if not os.path.exists(ff): continue
    r = pickle.load(open(ff, "rb"))
    if r.get("skip"): continue
    J = json.load(open(jf)); Fz = json.load(open(os.path.join(P, "features", s + ".json")))
    on = np.array(r["rec_on"], float); rec = np.isfinite(on); res = np.array(J["resect"], bool); soz = np.array(J["soz"], bool)
    if res.all() or not res.any(): continue
    f = {k: np.nanmedian(np.array([z[k] for z in Fz["seizures"]], float), 0) for k in ("dc", "drift", "hf")}
    row = dict(patient=s, outcome=J["outcome"], early=roc_auc_score(res, np.where(rec, -on, -1e3)), soz=roc_auc_score(res, soz))
    for m in ("fast", "fast_min", "jirsa_same", "jirsa"): row[m] = roc_auc_score(res, r["models"][m]["x0"])
    for k in ("dc", "drift", "hf"): row[k] = roc_auc_score(res, np.nan_to_num(f[k]))
    rows.append(row)
D = pd.DataFrame(rows); D.to_csv("Dres.csv", index=False)
for o in ("S", "F"):
    d = D[D.outcome == o]; print(o, len(d), d.drop(columns=["patient", "outcome"]).mean().round(2).to_dict())
