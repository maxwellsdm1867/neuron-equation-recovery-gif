"""Data exploration & characterization for the blind neuron-model recovery challenge.
Writes artifacts to work/explore-characterize/data/ and figures to figures/.
"""
import json, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.path.join(ROOT, "data")
OUT  = os.path.join(os.path.dirname(__file__), "data"); os.makedirs(OUT, exist_ok=True)
FIG  = os.path.join(ROOT, "figures"); os.makedirs(FIG, exist_ok=True)
DT = 1e-4
CONDS = [25, 100, 200, 400]

def load(cond, kind="train"):
    return pd.read_csv(os.path.join(DATA, f"{kind}_cond{cond}Hz.csv.gz"))

def detect_spikes(v, thr=-20.0):
    """Upward crossing of thr, refined to the local max."""
    above = v > thr
    onsets = np.where((~above[:-1]) & (above[1:]))[0] + 1
    peaks = []
    for o in onsets:
        j = o
        while j + 1 < len(v) and v[j + 1] > v[j]:
            j += 1
        peaks.append(j)
    return np.array(peaks, dtype=int)

# ---------- 1. example traces ----------
fig, axes = plt.subplots(4, 2, figsize=(14, 12), sharex=True)
for r, cond in enumerate(CONDS):
    df = load(cond); tid = df.trial_id.unique()[0]; tr = df[df.trial_id == tid]
    t = tr.t_s.values
    axes[r, 0].plot(t, tr.current_pA.values, lw=0.5, color="tab:orange")
    axes[r, 0].set_ylabel(f"{cond}Hz\nI (pA)")
    axes[r, 1].plot(t, tr.voltage_mV.values, lw=0.5, color="tab:blue")
    axes[r, 1].set_ylabel("V (mV)")
axes[0, 0].set_title("Injected current I(t)"); axes[0, 1].set_title("Membrane potential V(t)")
axes[3, 0].set_xlabel("t (s)"); axes[3, 1].set_xlabel("t (s)")
plt.tight_layout(); plt.savefig(os.path.join(FIG, "example_traces.png"), dpi=110); plt.close()

# ---------- 2,3,5. spikes, ISIs, spike-triggered waveform ----------
pre, post = int(0.003 / DT), int(0.025 / DT)  # -3 ms .. +25 ms
spike_stats = {}
stw_all = {}
for cond in CONDS:
    df = load(cond)
    n_trials = df.trial_id.nunique()
    npk = 0; isis = []; peakV = []; troughV = []; trough_lat = []
    stw = np.zeros(pre + post); nstw = 0
    for tid, tr in df.groupby("trial_id"):
        v = tr.voltage_mV.values
        pk = detect_spikes(v)
        npk += len(pk)
        if len(pk) > 1:
            isis.extend(np.diff(pk) * DT * 1000)
        for p in pk:
            peakV.append(v[p])
            seg = v[p:min(p + int(0.01 / DT), len(v))]
            if len(seg):
                troughV.append(seg.min()); trough_lat.append(np.argmin(seg) * DT * 1000)
            if pre <= p < len(v) - post:
                stw += v[p - pre:p + post]; nstw += 1
    isis = np.array(isis); peakV = np.array(peakV); troughV = np.array(troughV)
    stw = stw / max(nstw, 1); stw_all[str(cond)] = stw
    spike_stats[str(cond)] = dict(
        n_trials=int(n_trials), n_spikes=int(npk),
        rate_Hz=float(npk / (n_trials * 0.5)),
        peakV_mV=[float(np.mean(peakV)), float(np.std(peakV))],
        troughV_mV=[float(np.mean(troughV)), float(np.std(troughV))],
        trough_latency_ms=[float(np.mean(trough_lat)), float(np.std(trough_lat))],
        isi_ms=dict(min=float(isis.min()) if len(isis) else None,
                    p1=float(np.percentile(isis, 1)) if len(isis) else None,
                    median=float(np.median(isis)) if len(isis) else None,
                    mean=float(np.mean(isis)) if len(isis) else None),
    )

tvec = (np.arange(pre + post) - pre) * DT * 1000
np.savez(os.path.join(OUT, "spike_triggered_waveform.npz"),
         t_ms=tvec, **{f"cond{c}": stw_all[str(c)] for c in CONDS})
with open(os.path.join(OUT, "spike_stats.json"), "w") as f:
    json.dump(spike_stats, f, indent=2)

# spike-shape figure
fig, ax = plt.subplots(1, 2, figsize=(13, 4.5))
for c in CONDS:
    ax[0].plot(tvec, stw_all[str(c)], label=f"{c}Hz")
ax[0].set(xlabel="time from spike peak (ms)", ylabel="V (mV)", title="Spike-triggered avg V")
ax[0].axvline(0, color="k", lw=0.5, ls=":"); ax[0].legend()
for c in CONDS:
    ax[1].plot(tvec, stw_all[str(c)], label=f"{c}Hz")
ax[1].set(xlabel="time from spike peak (ms)", ylabel="V (mV)",
          title="AHP tail (zoom)", ylim=(-95, -50), xlim=(-2, 25))
ax[1].axvline(0, color="k", lw=0.5, ls=":")
plt.tight_layout(); plt.savefig(os.path.join(FIG, "spike_shape.png"), dpi=110); plt.close()

# ---------- 4. passive subthreshold fit (first pass, no adaptation kernel) ----------
def build_regression(cond, exclude_ms=(1.0, 4.0)):
    """Return (X, y) for OLS of dV/dt on [V, 1, I], excluding spike windows."""
    df = load(cond)
    pre_ex = int(exclude_ms[0] / 1000 / DT); post_ex = int(exclude_ms[1] / 1000 / DT)
    Xs, ys = [], []
    for tid, tr in df.groupby("trial_id"):
        v = tr.voltage_mV.values.astype(float); I = tr.current_pA.values.astype(float)
        pk = detect_spikes(v)
        mask = np.ones(len(v), dtype=bool)
        for p in pk:
            mask[max(0, p - pre_ex):min(len(v), p + post_ex)] = False
        dv = (v[1:] - v[:-1]) / DT
        m = mask[:-1] & mask[1:]
        Xs.append(np.column_stack([v[:-1][m], np.ones(m.sum()), I[:-1][m]]))
        ys.append(dv[m])
    return np.vstack(Xs), np.concatenate(ys)

passive = {}
X_all, y_all = [], []
for cond in CONDS:
    X, y = build_regression(cond)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    bV, b0, bI = beta
    C = 1.0 / bI                       # pF  (I in pA, V in mV, t in s -> pF = pA*s/mV *1e-? )
    gL = -bV / bI                      # nS
    EL = -b0 / bV                      # mV
    tau = -1.0 / bV * 1000             # ms
    passive[str(cond)] = dict(C_pF=float(C), gL_nS=float(gL), EL_mV=float(EL), tau_ms=float(tau),
                              R_Mohm=float(1000.0 / gL))
    X_all.append(X); y_all.append(y)
X_all = np.vstack(X_all); y_all = np.concatenate(y_all)
beta, *_ = np.linalg.lstsq(X_all, y_all, rcond=None)
bV, b0, bI = beta
passive["pooled"] = dict(C_pF=float(1/bI), gL_nS=float(-bV/bI), EL_mV=float(-b0/bV),
                         tau_ms=float(-1/bV*1000), R_Mohm=float(1000.0/(-bV/bI)))
with open(os.path.join(OUT, "passive_fit.json"), "w") as f:
    json.dump(passive, f, indent=2)

print("=== spike stats ==="); print(json.dumps(spike_stats, indent=2))
print("=== passive fit (first pass) ==="); print(json.dumps(passive, indent=2))
print("saved:", os.listdir(OUT))
