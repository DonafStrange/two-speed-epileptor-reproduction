"""Per-channel onset features from the raw HUP recordings (no 1 Hz high-pass), for the contact-level virtual patient.
Python 3 (gnn_env), run -I.  args: DATA_DIR CONTACT_DIR OUT_DIR sub,sub,...
For each bipolar channel (as in the contact JSON) and seizure, at the channel's own line-length onset t_i
(clinical onset mark if the channel is not recruited):
  dc      : |mean(slow, t_i .. t_i+5 s) - mean(slow, -50 .. -10 s)| / sd(slow, -50 .. -10 s);  slow = < 0.5 Hz
  drift   : |slope of slow over t_i-5 .. t_i| / sd(slow, baseline)  (s^-1)
  hf      : log10 of the (30-150 Hz)/(4-12 Hz) energy ratio in t_i .. t_i+5 s, minus the same in the baseline"""
import sys, os, json, glob
import numpy as np, pandas as pd, mne
from scipy.signal import butter, sosfiltfilt, iirnotch, filtfilt
mne.set_log_level("ERROR")
DATA, CDIR, OUT, SUBS = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split(",")
os.makedirs(OUT, exist_ok=True)
def band(x, fs, lo, hi):
    hi = min(hi, fs / 2 - 5)
    return sosfiltfilt(butter(3, [lo, hi], btype="band", fs=fs, output="sos"), x, axis=1)
for sub in SUBS:
    J = json.load(open(os.path.join(CDIR, sub + ".json"))); pairs = J["pairs"]; d = os.path.join(DATA, sub, "ses-presurgery", "ieeg")
    feats = []; k_sz = 0
    for f in sorted(glob.glob(os.path.join(d, "*task-ictal*_ieeg.edf"))):
        ev = pd.read_csv(f.replace("_ieeg.edf", "_events.tsv"), sep="\t", encoding="utf-8-sig"); on_ = ev[ev.trial_type.str.contains("onset")]
        if not len(on_): continue
        sz_on = float(on_.onset.iloc[0]); raw = mne.io.read_raw_edf(f, preload=False); fs = raw.info["sfreq"]
        t0 = sz_on - 60.0; t1 = min(raw.times[-1], sz_on + 120.0)
        if t0 < 0: continue
        names = sorted(set(a for p in pairs for a in p)); raw.pick(names)
        X = raw.get_data(start=int(t0 * fs), stop=int(t1 * fs)) * 1e6; col = dict((c, i) for i, c in enumerate(raw.ch_names))
        B = np.array([X[col[a]] - X[col[b]] for a, b in pairs]); del X
        B = B - B[:, :int(5 * fs)].mean(1, keepdims=True)
        ts = -60.0 + np.arange(B.shape[1]) / fs; base = (ts > -50) & (ts < -10)
        slow = sosfiltfilt(butter(2, 0.5, btype="low", fs=fs, output="sos"), B, axis=1)
        if fs > 130: b_, a_ = iirnotch(60.0, 30.0, fs); Bn = filtfilt(b_, a_, B, axis=1)
        else: Bn = B
        hfx = band(Bn, fs, 30.0, 150.0) ** 2; lfx = band(Bn, fs, 4.0, 12.0) ** 2
        ons = J["onsets"][k_sz]; k_sz += 1
        dc, dr, hf = [], [], []
        for i in range(len(pairs)):
            ti = ons[i] if ons[i] is not None else 0.0
            w = (ts >= ti) & (ts <= ti + 5.0); wp = (ts >= ti - 5.0) & (ts <= ti)
            sd = slow[i, base].std() + 1e-9
            dc.append(float(abs(slow[i, w].mean() - slow[i, base].mean()) / sd))
            dr.append(float(abs(np.polyfit(ts[wp], slow[i, wp], 1)[0]) / sd) if wp.sum() > 10 else np.nan)
            hf.append(float(np.log10((hfx[i, w].mean() + 1e-12) / (lfx[i, w].mean() + 1e-12)) - np.log10((hfx[i, base].mean() + 1e-12) / (lfx[i, base].mean() + 1e-12))))
        feats.append(dict(dc=dc, drift=dr, hf=hf, fs=fs)); del B, slow, hfx, lfx, Bn
        if k_sz >= len(J["onsets"]): break
    json.dump(dict(sub=sub, seizures=feats), open(os.path.join(OUT, sub + ".json"), "w"))
    print(sub, "seizures", len(feats), "of", len(J["onsets"])); sys.stdout.flush()
print("DONE")
