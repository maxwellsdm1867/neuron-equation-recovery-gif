"""Head-to-head evaluation of competing V(t) equations on the SAME held-out split.

Models compared (all fit on the same 75% training trials, scored on the same 25% held out):
  A. GIF (this work)          — C dV/dt = -gL(V-EL) + I - eta ; dynamic threshold + reset + template.
  B. Linear I->V filter       — V(t) = b + sum_k h[k] I[t-k]  (best compact structure-free equation;
                                 the form an LLM-symbolic-regression / linear system-ID search lands on
                                 when given no spiking prior). No spike mechanism.
  C. Leaky-IF ablation        — GIF with eta=0 and gamma=0 (leak + hard threshold + reset + template):
                                 isolates what the adaptation current and dynamic threshold buy.

Metrics per condition, NORMALIZED per second of recording (each trial is 0.5 s):
  - RMSE_full (mV), RMSE_subthreshold (mV)                 [already length-independent]
  - Victor-Purpura distance per second  (VP/s, q=0.5/ms)   [total VP / total seconds]
  - van Rossum distance per second       (vR/s, tau=10 ms)
  - coincidence factor Gamma (Delta=2 ms, 0..1)
  - spike-rate error |rate_model - rate_data| (Hz)
Also: parameter count and runtime (ms of compute per second of simulated data) per model.
Writes data/comparison.json.
"""
import os, sys, json, time
import numpy as np, pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "model")); import gif
DATA = os.path.join(ROOT, "data"); OUT = os.path.join(os.path.dirname(__file__), "data")
MODEL = os.path.join(ROOT, "model"); DT = 1e-4; CONDS = [25, 100, 200, 400]
TRIAL_T = 0.5; RNG = np.random.RandomState(0); VDET = -20.0
Tref_samp = int(0.003 / DT)

def detect(v, thr=VDET):
    above = v > thr; cr = np.where((~above[:-1]) & (above[1:]))[0] + 1
    peaks = []
    for o in cr:
        j = o
        while j + 1 < len(v) and v[j + 1] > v[j]: j += 1
        peaks.append(j)
    return cr.astype(int)

# ---- metrics ----
def victor_purpura(s1, s2, q=0.5):
    n1, n2 = len(s1), len(s2)
    if n1 == 0 or n2 == 0: return float(n1 + n2)
    d = np.zeros((n1 + 1, n2 + 1)); d[:, 0] = np.arange(n1 + 1); d[0, :] = np.arange(n2 + 1)
    for i in range(1, n1 + 1):
        for j in range(1, n2 + 1):
            d[i, j] = min(d[i-1, j] + 1, d[i, j-1] + 1, d[i-1, j-1] + q * abs(s1[i-1] - s2[j-1]))
    return float(d[n1, n2])

def coincidence(s1, s2, dt_ms=2.0, T=TRIAL_T):
    if len(s1) == 0 and len(s2) == 0: return 1.0
    nc = 0
    if len(s1) and len(s2):
        j = 0
        for t in s1:
            while j < len(s2) and s2[j] < t - dt_ms: j += 1
            if j < len(s2) and abs(s2[j] - t) <= dt_ms: nc += 1
    nu = len(s2) / T; exp_c = 2 * (dt_ms/1000.0) * nu * len(s1)
    norm = 1 - 2 * (dt_ms/1000.0) * nu; denom = 0.5 * (len(s1) + len(s2))
    if denom == 0 or norm == 0: return 0.0
    return float((nc - exp_c) / denom / norm)

def van_rossum(s1, s2, tau_ms=10.0, T=TRIAL_T, dt_ms=1.0):
    t = np.arange(0, T*1000, dt_ms)
    def f(s):
        x = np.zeros(len(t))
        for sp in s: x += np.exp(-(t - sp) / tau_ms) * (t >= sp)
        return x
    return float(np.sqrt(np.sum((f(s1)-f(s2))**2) * dt_ms / tau_ms))

def spike_mask(V, onsets, Tref=Tref_samp):
    m = np.zeros(len(V), bool)
    for o in onsets: m[o:min(len(V), o+Tref)] = True
    return m

# ---- load + split (identical to fit.py) ----
trials = {c: [] for c in CONDS}
for c in CONDS:
    df = pd.read_csv(os.path.join(DATA, f"train_cond{c}Hz.csv.gz"))
    for tid, tr in df.groupby("trial_id"):
        trials[c].append((int(tid), tr.current_pA.values.astype(float), tr.voltage_mV.values.astype(float)))
fit_set, val_set = {c: [] for c in CONDS}, {c: [] for c in CONDS}
for c in CONDS:
    idx = np.arange(len(trials[c])); RNG.shuffle(idx); ncut = int(0.75 * len(idx))
    fit_set[c] = [trials[c][k] for k in idx[:ncut]]; val_set[c] = [trials[c][k] for k in idx[ncut:]]

# ---- Model A: GIF (load fitted params) ----
gif_params = json.load(open(os.path.join(MODEL, "params.json")))
n_eta = int(np.sum(np.abs(np.asarray(gif_params["eta_weights"])) > 1e-9))
gif_nparams = 6 + n_eta + 2 + len(gif_params["template"])   # C,gL,EL,VTstar,Vreset,Tref + eta bins + (g0,taug) + template

# ---- Model C: leaky-IF ablation (eta=0, gamma=0), same passive/threshold ----
lif_params = dict(gif_params)
lif_params["eta_kernel"] = [0.0] * len(gif_params["eta_kernel"])
lif_params["gamma_kernel"] = [0.0] * len(gif_params["gamma_kernel"])
lif_nparams = 6 + len(gif_params["template"])

# ---- Model B: linear FIR filter V = Vbar + sum_k h[k] (I[t-k]-Ibar), ridge on h only ----
# Fair baseline: center I and V so the intercept is not penalized; moderate ridge on the taps.
L = 500                                   # 50 ms causal filter
def fir_design(I, L):
    N = len(I); X = np.zeros((N, L))
    for k in range(L):
        X[k:, k] = I[:N - k]
    return X
# pooled means for centering
sI = sV = nI = 0.0
for c in CONDS:
    for tid, I, V in fit_set[c]:
        sI += I.sum(); sV += V.sum(); nI += len(I)
Ibar = sI / nI; Vbar = sV / nI
XtX = np.zeros((L, L)); Xty = np.zeros(L)
for c in CONDS:
    for tid, I, V in fit_set[c]:
        X = fir_design(I - Ibar, L)
        XtX += X.T @ X; Xty += X.T @ (V - Vbar)
ridge = 1e-2 * np.trace(XtX) / L          # moderate ridge on taps only
hk = np.linalg.solve(XtX + ridge * np.eye(L), Xty)
lin_nparams = L + 1                        # taps + intercept
def predict_linear(I):
    return Vbar + fir_design(I - Ibar, L) @ hk

# ---- evaluate ----
def eval_model(kind):
    rep = {}; t_compute = 0.0; t_data = 0.0
    for c in CONDS:
        rf, rs, vp, vr, gm, rate_err = [], [], [], [], [], []
        for tid, I, V in val_set[c]:
            t0 = time.perf_counter()
            if kind == "linear":
                Vhat = predict_linear(I); on_hat = detect(Vhat)
            else:
                p = gif_params if kind == "gif" else lif_params
                Vhat, on_hat = gif.simulate(I, p, V0=V[0])
            t_compute += time.perf_counter() - t0; t_data += TRIAL_T
            on_true = detect(V)
            e = Vhat - V; rf.append(np.sqrt(np.mean(e**2)))
            sm = spike_mask(V, on_true) | spike_mask(Vhat, on_hat)
            rs.append(np.sqrt(np.mean(e[~sm]**2)) if (~sm).any() else np.nan)
            st, sh = on_true*DT*1000, on_hat*DT*1000
            vp.append(victor_purpura(st, sh) / TRIAL_T)      # VP per second
            vr.append(van_rossum(st, sh) / TRIAL_T)          # van Rossum per second
            gm.append(coincidence(st, sh))
            rate_err.append(abs(len(on_hat) - len(on_true)) / TRIAL_T)   # Hz
        rep[str(c)] = dict(rmse_full_mV=float(np.mean(rf)), rmse_sub_mV=float(np.nanmean(rs)),
                           vp_per_s=float(np.mean(vp)), vanrossum_per_s=float(np.mean(vr)),
                           gamma=float(np.mean(gm)), rate_err_Hz=float(np.mean(rate_err)))
    ms_per_s = 1000.0 * t_compute / t_data
    return rep, ms_per_s

results = {}
for kind, name, npar in [("gif", "GIF (this work)", gif_nparams),
                         ("linear", "Linear I->V filter (SR-class)", lin_nparams),
                         ("lif", "Leaky-IF ablation (no eta/gamma)", lif_nparams)]:
    rep, ms = eval_model(kind)
    # pooled (spike-count-weighted-neutral) means across conditions
    keys = ["rmse_full_mV", "rmse_sub_mV", "vp_per_s", "vanrossum_per_s", "gamma", "rate_err_Hz"]
    pooled = {k: float(np.mean([rep[str(c)][k] for c in CONDS])) for k in keys}
    results[kind] = dict(name=name, n_params=int(npar), ms_per_s_data=float(ms),
                         per_condition=rep, mean=pooled)
    print(f"\n=== {name}  (params={npar}, {ms:.1f} ms compute / s data) ===")
    print(f"{'cond':>5} {'RMSEf':>6} {'RMSEsub':>7} {'VP/s':>6} {'vR/s':>6} {'Gamma':>6} {'rateErrHz':>9}")
    for c in CONDS:
        r = rep[str(c)]
        print(f"{c:>5} {r['rmse_full_mV']:>6.2f} {r['rmse_sub_mV']:>7.2f} {r['vp_per_s']:>6.2f} "
              f"{r['vanrossum_per_s']:>6.2f} {r['gamma']:>6.3f} {r['rate_err_Hz']:>9.2f}")
    print(f" mean {pooled['rmse_full_mV']:>6.2f} {pooled['rmse_sub_mV']:>7.2f} {pooled['vp_per_s']:>6.2f} "
          f"{pooled['vanrossum_per_s']:>6.2f} {pooled['gamma']:>6.3f} {pooled['rate_err_Hz']:>9.2f}")

json.dump(results, open(os.path.join(OUT, "comparison.json"), "w"), indent=2)
print("\nsaved data/comparison.json")
