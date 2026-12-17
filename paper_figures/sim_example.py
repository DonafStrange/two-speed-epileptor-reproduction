"""python2 (tvb_legacy): simulated seizures of one HUP patient with the saved fits (jirsa_same_min, fast_min), plus the
same fast_min map with the SOZ removed (virtual surgery). Saves traces for the paper's Figure 1."""
from __future__ import print_function
import os
import sys, json, pickle, numpy as np
V = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "Notebooks", "vep_outputs")
sys.path.insert(0, V + "/hup_clinical/code"); sys.path.insert(0, V + "/hup_contact/code")
import hupfit as H, contactfit as C, vepx
C.W_REF_STRENGTH = float(np.load(V + "/hup_clinical/atlas_dk84/connectome.npy").sum(1).mean())
sub = sys.argv[1]; out = sys.argv[2]
P = json.load(open(V + "/hup_contact/contacts/%s.json" % sub)); r = pickle.load(open(V + "/hup_contact/fits/fit_%s.pkl" % sub, "rb"))
C.setup_patient(P); res = dict(names=H.G["NAMES"], soz=P["soz"], resect=P["resect"], sampled=r["sampled"], rec_on=r["rec_on"], W=H.G["W"])
def run(m, x0, removed=(), seed=1, length=200.0):
    p = H.MODELS[m]; ic, Gc = H.init(p["K"], -3.0); x0 = np.array(x0, float); W = H.G["W"].copy()
    if len(removed): rm = list(removed); x0[rm] = -5.0; W[rm, :] = 0; W[:, rm] = 0
    t, x1, rr, hits = vepx.simulate(W, x0, length, G=Gc, tau0=p["tau0"], variance=p["variance"], seed=seed, Kfast=p["Kfast"], zfloor=None, state=ic)
    return t, x1
for key, m, base in (("jirsa_same_min", "jirsa_same", "jirsa_same_min"), ("fast_min", "fast", "fast_min")):
    x0 = r["models"][base]["x0"]; t, x1 = run(m, x0)
    res[key] = dict(t=t, x1=x1.astype(np.float32), x0=np.array(x0), model_on=r["models"][base]["model_on"], loss=r["models"][base]["loss"])
    print(key, "generators", int((np.array(x0) > H.THR).sum()), "loss %.3f" % r["models"][base]["loss"])
soz = [i for i, v in enumerate(P["soz"]) if v]
t, x1 = run("fast", r["models"]["fast_min"]["x0"], removed=soz, length=400.0)
res["fast_min_sozout"] = dict(t=t, x1=x1.astype(np.float32)); print("SOZ removed: max x1 %.2f" % x1.max())
pickle.dump(res, open(out, "wb"), 2)
