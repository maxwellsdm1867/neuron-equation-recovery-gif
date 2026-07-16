"""Fit the Generalized Integrate-and-Fire (GIF) model for the cell, jointly across the four
conditions, and validate on held-out training trials.

  1. Subthreshold passive params (C, g_L, E_L) come from the data-derived dynamic I-V curve
     (dynamic_iv.py -> data/dynamic_iv.json); the I-V is leak-dominated (linear).
  2. Spike-triggered adaptation current eta: OLS on residual  eta = I - gL(V-EL) - C dV/dt
     (passive fixed; well-conditioned), on post-spike samples.
  3. Dynamic threshold: measure the empirical spike-onset voltage per spike and regress it on
     the spike history to recover baseline VT_star + spike-triggered threshold kernel gamma.
  4. Spike template, V_reset, T_ref, V0 from the spike-triggered average.
  5. Hold out 25% of trials/condition; simulate and score voltage RMSE, spike counts,
     Victor-Purpura distance, coincidence factor Gamma, van Rossum distance. Saves model/params.json.
"""
import os, sys, json
import numpy as np, pandas as pd
from scipy.optimize import nnls
from scipy.linalg import solve_triangular
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "model")); import gif
DATA = os.path.join(ROOT, "data"); OUT = os.path.join(os.path.dirname(__file__), "data")
FIG = os.path.join(ROOT, "figures"); MODEL = os.path.join(ROOT, "model")
DT = 1e-4; CONDS = [25, 100, 200, 400]; RNG = np.random.RandomState(0)
VDET = -20.0; Tref_samp = int(0.003 / DT)

def detect(v, thr=VDET, dvth=0.5, back_ms=3.0):
    """Return (cross, onset, peak): -20mV upward-crossing sample, dV/dt-based onset sample, peak."""
    above = v > thr; cr = np.where((~above[:-1]) & (above[1:]))[0] + 1
    cross, onset, peak = [], [], []
    back = int(back_ms / 1000 / DT)
    for o in cr:
        j = o
        while j + 1 < len(v) and v[j + 1] > v[j]: j += 1
        k = j; lo = max(0, j - back)
        while k > lo and (v[k] - v[k - 1]) > dvth: k -= 1
        cross.append(o); peak.append(j); onset.append(k)
    return np.array(cross, int), np.array(onset, int), np.array(peak, int)

# ---- passive params from dynamic I-V ----
iv = json.load(open(os.path.join(OUT, "dynamic_iv.json")))
C = iv["C_pF"] / 1000.0; gL = iv["gL_nS"]; EL = iv["EL_mV"]
print(f"passive: C={C*1000:.1f}pF gL={gL:.2f}nS EL={EL:.2f}mV tau={iv['tau_ms']:.2f}ms")

# ---- load + split ----
trials = {c: [] for c in CONDS}
for c in CONDS:
    df = pd.read_csv(os.path.join(DATA, f"train_cond{c}Hz.csv.gz"))
    for tid, tr in df.groupby("trial_id"):
        trials[c].append((int(tid), tr.current_pA.values.astype(float), tr.voltage_mV.values.astype(float)))
fit_set, val_set = {c: [] for c in CONDS}, {c: [] for c in CONDS}
for c in CONDS:
    idx = np.arange(len(trials[c])); RNG.shuffle(idx); ncut = int(0.75 * len(idx))
    fit_set[c] = [trials[c][k] for k in idx[:ncut]]; val_set[c] = [trials[c][k] for k in idx[ncut:]]

# ---- eta (adaptation current) residual fit + template + rested threshold ----
eta_edges = gif.rect_basis_edges_ms(3.0, 250.0, 11, DT); kernel_len = int(eta_edges[-1])
ncol = len(eta_edges) - 1
EtE = np.zeros((ncol, ncol)); Ety = np.zeros(ncol)
templ_acc = np.zeros(Tref_samp); templ_n = 0; reset_acc = []; V0_acc = 0.0; V0_n = 0
pre_ex = int(0.001 / DT); RESTED = int(0.05 / DT)   # 50 ms quiescence = "rested"
rested_thr, all_thr = [], []
for c in CONDS:
    for tid, I, V in fit_set[c]:
        cross, onset, peak = detect(V); N = len(V)
        dv = (V[1:] - V[:-1]) / DT
        eta_cur = I[:-1] - gL * (V[:-1] - EL) - C * dv
        S = gif.eta_regressors(cross, N, eta_edges)[:-1]
        mask = np.ones(N - 1, bool)
        for o in cross: mask[max(0, o - pre_ex):min(N - 1, o + Tref_samp)] = False
        EtE += S[mask].T @ S[mask]; Ety += S[mask].T @ eta_cur[mask]
        V0_acc += V[0]; V0_n += 1
        for o in cross:
            if o + Tref_samp < N:
                templ_acc += V[o:o + Tref_samp]; templ_n += 1; reset_acc.append(V[o + Tref_samp])
        for a, o in enumerate(onset):
            all_thr.append(V[o])
            prev = cross[a - 1] if a > 0 else -10**9
            if cross[a] - prev > RESTED:          # rested spike -> baseline threshold
                rested_thr.append(V[o])
ridge = 3e-2 * np.trace(EtE) / ncol
eta_weights = np.linalg.solve(EtE + ridge * np.eye(ncol), Ety)   # ridge-regularized (mostly AHP)
eta_kernel = gif.kernel_from_weights(eta_edges, eta_weights, kernel_len)
template = templ_acc / templ_n
Vreset = float(np.median(reset_acc)); V0 = float(V0_acc / V0_n)
VT_star = float(np.median(rested_thr))
print(f"VT_star(rested)={VT_star:.2f}mV (median all onsets={np.median(all_thr):.2f})  Vreset={Vreset:.2f}  V0={V0:.2f}")
print(f"eta weights(pA) ={np.round(eta_weights,1)}")

# ---- dynamic threshold gamma(t)=gamma0*exp(-t/tau_g): grid-search to best match spike timing ----
def make_params(VTs, g0, taug):
    gk = g0 * np.exp(-(np.arange(kernel_len) * DT) / (taug / 1000.0))
    return dict(dt=DT, C=C, gL=gL, EL=EL, VT_star=VTs, Vreset=Vreset, Tref_samp=Tref_samp, V0=V0,
                eta_kernel=eta_kernel.tolist(), gamma_kernel=gk.tolist(), template=template.tolist())

tune = {c: fit_set[c][:20] for c in CONDS}   # subset for scoring speed
def score(VTs, g0, taug):
    """Mean coincidence across conditions, penalized by spike-count mismatch."""
    coin_tot = 0.0; pen_tot = 0.0
    for c in CONDS:
        gam = []; nd = 0; nm = 0
        for tid, I, V in tune[c]:
            Vhat, on_hat = gif.simulate(I, make_params(VTs, g0, taug), V0=V[0])
            on_true, _, _ = detect(V)
            gam.append(coincidence_pre(on_true*DT*1000, on_hat*DT*1000))
            nd += len(on_true); nm += len(on_hat)
        coin_tot += np.mean(gam)
        pen_tot += abs(nm - nd) / max(nd, 1)
    return coin_tot / len(CONDS) - 0.08 * (pen_tot / len(CONDS))   # coincidence-led, light count regularizer

def coincidence_pre(s1, s2, dt_ms=2.0, T=0.5):   # forward-declared metric (defined again below identically)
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

best = None
for VTs in [VT_star - 4, VT_star - 3, VT_star - 2, VT_star, VT_star + 2]:
    for g0 in [0.0, 2.0, 3.0, 4.0, 6.0, 8.0]:
        for taug in [10.0, 20.0, 40.0, 80.0]:
            s = score(VTs, g0, taug)
            if best is None or s > best[0]:
                best = (s, VTs, g0, taug)
_, VT_star, gamma0, tau_g = best
print(f"grid-search threshold: VT_star={VT_star:.2f} gamma0={gamma0:.1f}mV tau_g={tau_g:.0f}ms  meanCoin={best[0]:.3f}")
gamma_kernel = (gamma0 * np.exp(-(np.arange(kernel_len) * DT) / (tau_g / 1000.0)))

params = dict(dt=DT, C=C, gL=gL, EL=EL, VT_star=VT_star, Vreset=Vreset, Tref_samp=Tref_samp, V0=V0,
              eta_kernel=eta_kernel.tolist(), gamma_kernel=gamma_kernel.tolist(),
              template=template.tolist(), eta_edges=eta_edges.tolist(), eta_weights=eta_weights.tolist(),
              gamma0_mV=float(gamma0), tau_gamma_ms=float(tau_g),
              tau_ms=iv["tau_ms"], R_Mohm=iv["R_Mohm"])

# ---- metrics ----
def victor_purpura(s1, s2, q):
    n1, n2 = len(s1), len(s2)
    if n1 == 0 or n2 == 0: return float(n1 + n2)
    d = np.zeros((n1 + 1, n2 + 1)); d[:, 0] = np.arange(n1 + 1); d[0, :] = np.arange(n2 + 1)
    for i in range(1, n1 + 1):
        for j in range(1, n2 + 1):
            d[i, j] = min(d[i-1, j] + 1, d[i, j-1] + 1, d[i-1, j-1] + q * abs(s1[i-1] - s2[j-1]))
    return float(d[n1, n2])

def coincidence(s1, s2, dt_ms=2.0, T=0.5):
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

def van_rossum(s1, s2, tau_ms=10.0, T=0.5, dt_ms=1.0):
    t = np.arange(0, T*1000, dt_ms)
    def f(s):
        x = np.zeros(len(t))
        for sp in s: x += np.exp(-(t - sp) / tau_ms) * (t >= sp)
        return x
    return float(np.sqrt(np.sum((f(s1)-f(s2))**2) * dt_ms / tau_ms))

def spike_mask(V, onsets, Tref):
    m = np.zeros(len(V), bool)
    for o in onsets: m[o:min(len(V), o+Tref)] = True
    return m

def validate(params):
    rep = {}; ex = {}
    for c in CONDS:
        rf, rs, vps, gam, vr, nd, nm = [], [], [], [], [], [], []
        for k, (tid, I, V) in enumerate(val_set[c]):
            Vhat, on_hat = gif.simulate(I, params, V0=V[0])
            on_true, _, _ = detect(V)
            e = Vhat - V; rf.append(np.sqrt(np.mean(e**2)))
            sm = spike_mask(V, on_true, Tref_samp) | spike_mask(Vhat, on_hat, Tref_samp)
            rs.append(np.sqrt(np.mean(e[~sm]**2)) if (~sm).any() else np.nan)
            st, sh = on_true*DT*1000, on_hat*DT*1000
            vps.append(victor_purpura(st, sh, 0.5)); gam.append(coincidence(st, sh)); vr.append(van_rossum(st, sh))
            nd.append(len(on_true)); nm.append(len(on_hat))
            if k == 0: ex[c] = (V, Vhat)
        rep[c] = dict(n_val=len(val_set[c]), rmse_full_mV=float(np.mean(rf)),
                      rmse_subthresh_mV=float(np.nanmean(rs)), vp_dist=float(np.mean(vps)),
                      coincidence_gamma=float(np.mean(gam)), van_rossum=float(np.mean(vr)),
                      spikes_data=int(np.sum(nd)), spikes_model=int(np.sum(nm)))
    return rep, ex

rep, ex = validate(params)
print("=== validation (GIF: linear + eta + dynamic threshold) ==="); print(json.dumps(rep, indent=2))
json.dump(params, open(os.path.join(MODEL, "params.json"), "w"))
json.dump(rep, open(os.path.join(OUT, "validation_metrics.json"), "w"), indent=2)

# figures
fig, axes = plt.subplots(4, 1, figsize=(13, 11), sharex=True)
for r, c in enumerate(CONDS):
    V, Vhat = ex[c]; t = np.arange(len(V)) * DT
    axes[r].plot(t, V, lw=0.6, color="k", label="recorded")
    axes[r].plot(t, Vhat, lw=0.6, color="tab:red", alpha=0.8, label="GIF prediction")
    axes[r].set_ylabel(f"{c}Hz\nV (mV)")
    if r == 0: axes[r].legend(loc="upper right", fontsize=8)
axes[-1].set_xlabel("t (s)"); axes[0].set_title("Held-out (validation) trial: recorded vs GIF prediction")
plt.tight_layout(); plt.savefig(os.path.join(FIG, "validation_traces.png"), dpi=110); plt.close()

fig, ax = plt.subplots(1, 3, figsize=(16, 4.2))
tk = np.arange(kernel_len) * DT * 1000
ax[0].plot(tk, eta_kernel); ax[0].axhline(0, color="k", lw=0.4)
ax[0].set(xlabel="lag (ms)", ylabel="eta (pA)", title="Adaptation current eta", xlim=(0, 250))
ax[1].plot(tk, gamma_kernel); ax[1].axhline(0, color="k", lw=0.4)
ax[1].set(xlabel="lag (ms)", ylabel="gamma (mV)", title="Dynamic-threshold kernel gamma", xlim=(0, 250))
tt = np.arange(Tref_samp) * DT * 1000
ax[2].plot(tt, template); ax[2].set(xlabel="ms from spike", ylabel="V (mV)", title="Spike template")
plt.tight_layout(); plt.savefig(os.path.join(FIG, "kernels.png"), dpi=110); plt.close()
print("saved params.json + figures")
