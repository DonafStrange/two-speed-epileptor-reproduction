"""Revision-1 model checks (python 2.7, tvb_legacy). Same engine, loss, fit and minimal-EZ rule as notebook 19
(robust19.fit_from / min_ez, paper start map); each variant changes one element of the two-speed model.

  M-lin0.3    fast coupling without saturation (u = Kf * sum W a), Kf = 0.3;  M-lin1  the same with Kf = 1
              (at the paper's Kf = 11.8 a linear drive of up to ~50-150 makes the model fail)
  M-umax0.5   saturation level halved;  M-umax2  doubled
  A-theta-1   activation a_j midpoint at x1 = -1.0 (paper -0.5);  A-theta0  at 0.0
  A-step      near-step activation (slope 0.02; paper 0.1);  A-soft  soft activation (slope 0.3)
  N-perm1..3  network with contact labels shuffled (same weights, degree and strength distribution; topology
              no longer tied to the contacts)
  E-exhaust   exhaustive search over subsets of the paper's full-fit generators, sizes 1..greedy size, against the
              greedy (latest-first) minimal set

usage: rev1.py VARIANT OUT_DIR [WORKERS]   (one variant per call: the engine is configured per process)
"""
from __future__ import print_function, division
import os, sys, json, pickle, time, itertools
import numpy as np
V = os.environ.get("VEP_OUTPUTS") or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ["VEP_OUTPUTS"] = V
sys.path.insert(0, V + "/robustness/code")
import robust19 as R19
from robust19 import H, F, C, fit_from, min_ez
import vepx
from numba import njit

M = "fast"; CAP = 1000           # most subsets evaluated per patient in E-exhaust

def configure(var):
    """patch the engine for this process (forked workers inherit it); compiles a fresh, uncached kernel"""
    umax = {"M-lin0.3": 1e3, "M-lin1": 1e3, "M-umax0.5": 0.5, "M-umax2": 2.0}.get(var)
    if var.startswith("M-lin"): H.MODELS[M] = dict(H.MODELS[M], Kfast=float(var[5:]))
    theta = {"A-theta-1": -1.0, "A-theta0": 0.0}.get(var)
    slope = {"A-step": 0.02, "A-soft": 0.3}.get(var)
    if umax is not None:
        vepx.UMAX = umax; vepx._run = njit(vepx._run.py_func)
    if theta is not None or slope is not None:
        base = vepx._run
        def _run(*a):
            a = list(a)
            if theta is not None: a[14] = theta
            if slope is not None: a[15] = slope
            return base(*a)
        vepx._run = _run

def gens(x): return [int(i) for i in np.flatnonzero(np.asarray(x) > H.THR)]

def exhaustive(fit, sampled, on, base_loss, greedy_size):
    """all subsets S of the full-fit generators (size 1..greedy_size) kept as generators, the rest switched off;
    feasible if loss <= base + TOL (the greedy rule's criterion)"""
    x = np.array(fit, float); G = gens(x); ev = []; n = 0; trunc = False
    for k in range(1, greedy_size + 1):
        for S in itertools.combinations(G, k):
            if n >= CAP: trunc = True; break
            y = x.copy()
            for i in G:
                if i not in S: y[i] = min(y[i], C.SUB_X0)
            mo = F.mean_onsets(M, y); n += 1
            L = H.loss(mo, on, sampled) if mo is not None else np.nan
            ev.append((list(S), L))
        if trunc: break
    return ev, trunc

def run(job):
    var, jf, fitf, outd = job; sub = os.path.basename(jf)[:-5]; outf = os.path.join(outd, var, sub + ".pkl")
    if os.path.exists(outf): return var, sub, "cached"
    t = time.time(); P = json.load(open(jf)); Rf = pickle.load(open(fitf, "rb"))
    if var.startswith("N-perm"):
        perm = np.random.RandomState(int(var[-1])).permutation(len(P["pairs"]))
        fc = np.array(P["fc"], float); P["fc"] = fc[perm][:, perm].tolist()
    Q = C.setup_patient(P); sampled, on, _ = F.recorded_onsets(Q); N = len(P["pairs"])
    res = dict(sub=sub, var=var, sampled=sampled, rec_on=on, N=N)
    if not np.isfinite(on).any():
        res["skip"] = "no recruitment"
    elif var == "E-exhaust":
        b = Rf["models"][M]; gm = gens(Rf["models"]["fast_min"]["x0"])
        ev, trunc = exhaustive(b["x0"], sampled, on, b["loss"], max(len(gm), 1))
        res.update(x0_full=b["x0"], loss_full=b["loss"], greedy=gm, loss_greedy=Rf["models"]["fast_min"]["loss"],
                   evals=ev, truncated=trunc, tol=C.TOL, full_gens=gens(b["x0"]))
    else:
        x0 = F.x0_init(sampled, on)
        (L, x, mo), hist = fit_from(M, sampled, on, x0)
        if mo is None or not np.isfinite(L):
            res["skip"] = "no seizure"
        else:
            xm, Lm = min_ez(M, x, sampled, on, L, "late")
            res.update(x0_full=x, loss_full=L, x0_min=xm, loss_min=Lm, hist=hist)
    d = os.path.join(outd, var)
    if not os.path.isdir(d):
        try: os.makedirs(d)
        except OSError: pass
    pickle.dump(res, open(outf, "wb"), 2)
    return var, sub, "%.0f s" % (time.time() - t)

if __name__ == "__main__":
    from multiprocessing import Pool
    var, outd = sys.argv[1], sys.argv[2]; nw = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    configure(var)
    J = [(var, jf, fitf, outd) for v, jf, fitf in R19.jobs(["x"])]
    print(len(J), "jobs", var); sys.stdout.flush()
    pool = Pool(nw)
    for k, r in enumerate(pool.imap_unordered(run, J, 1)): print(k + 1, len(J), *r); sys.stdout.flush()
    pool.close(); pool.join(); print("DONE", var)
