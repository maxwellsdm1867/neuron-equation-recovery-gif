"""Dynamic I-V curve analysis (Badel et al. 2008, J Neurophysiol) to discover the membrane
equation directly from the data.

Membrane current balance:  C dV/dt = I_inj - I_ion(V)  =>  I_ion(V) = I_inj - C dV/dt.
For the exponential integrate-and-fire (EIF) neuron,
    I_ion(V) = g_L (V - E_L) - g_L * Delta_T * exp((V - V_T)/Delta_T).
Method: (1) choose C by minimizing the within-V-bin variance of I_ion (the correct C makes
I_ion a single-valued function of V); (2) bin I_ion by V to get the dynamic I-V curve;
(3) fit the EIF form by nonlinear least squares. This recovers C, g_L, E_L, Delta_T, V_T
from the data with no assumption of linearity.
"""
import os, sys, json
import numpy as np, pandas as pd
from scipy.optimize import curve_fit
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "model")); import gif
DATA = os.path.join(ROOT, "data"); OUT = os.path.join(os.path.dirname(__file__), "data")
FIG = os.path.join(ROOT, "figures"); DT = 1e-4; CONDS = [25, 100, 200, 400]

def detect(v, thr=-20.0, dvth=0.5, back_ms=3.0):
    above = v > thr; on = np.where((~above[:-1]) & (above[1:]))[0] + 1
    onsets = []; back = int(back_ms/1000/DT)
    for o in on:
        j = o
        while j+1 < len(v) and v[j+1] > v[j]: j += 1
        k = j; lo = max(0, j-back)
        while k > lo and (v[k]-v[k-1]) > dvth: k -= 1
        onsets.append(k)
    return np.array(onsets, int)

# collect subthreshold samples pooled across all conditions
Vs, dVdt, Iinj = [], [], []
pre = int(0.001/DT); post = int(0.006/DT)
for c in CONDS:
    df = pd.read_csv(os.path.join(DATA, f"train_cond{c}Hz.csv.gz"))
    for tid, tr in df.groupby("trial_id"):
        v = tr.voltage_mV.values.astype(float); I = tr.current_pA.values.astype(float)
        onsets = detect(v); N = len(v)
        mask = np.ones(N, bool)
        for o in onsets: mask[max(0,o-pre):min(N,o+post)] = False
        d = (v[2:]-v[:-2])/(2*DT)          # centered derivative
        m = mask[1:-1] & (v[1:-1] < -35.0) # subthreshold only
        Vs.append(v[1:-1][m]); dVdt.append(d[m]); Iinj.append(I[1:-1][m])
Vs = np.concatenate(Vs); dVdt = np.concatenate(dVdt); Iinj = np.concatenate(Iinj)
print(f"subthreshold samples: {len(Vs):,}")

# ---- choose C by within-bin variance minimization ----
# Units: I_ion[pA] = I_inj[pA] - C[nF]*dVdt[mV/s]  (nF*mV/s == pA). C reported in pF = C_nF*1000.
vbins = np.arange(-80, -34, 2.0); vc = 0.5*(vbins[:-1]+vbins[1:])
digit = np.digitize(Vs, vbins)
def binned_var(C):
    Iion = Iinj - C*dVdt; tot = 0.0
    for b in range(1, len(vbins)):
        sel = digit == b
        if sel.sum() > 20: tot += np.var(Iion[sel])*sel.sum()
    return tot/len(Vs)
Cgrid = np.linspace(0.020, 0.140, 121)     # nF (= 20..140 pF)
vars = np.array([binned_var(C) for C in Cgrid])
C_best = float(Cgrid[np.argmin(vars)])     # nF
print(f"C_best (variance-min) = {C_best*1000:.1f} pF")

# ---- dynamic I-V curve at C_best ----
Iion = Iinj - C_best*dVdt
mean_iv = np.array([Iion[digit==b].mean() if (digit==b).sum()>20 else np.nan for b in range(1,len(vbins))])
sem_iv  = np.array([Iion[digit==b].std()/np.sqrt((digit==b).sum()) if (digit==b).sum()>20 else np.nan for b in range(1,len(vbins))])
good = ~np.isnan(mean_iv)

# ---- fit EIF form ----
def eif_iv(V, gL, EL, DT_, VT):
    return gL*(V-EL) - gL*DT_*np.exp((V-VT)/DT_)
p0 = [11.0, -61.0, 2.0, -48.0]
popt, _ = curve_fit(eif_iv, vc[good], mean_iv[good], p0=p0,
                    sigma=sem_iv[good], absolute_sigma=False, maxfev=20000)
gL, EL, DeltaT, VT = popt
# also a pure-leak (linear) fit for comparison
A = np.column_stack([vc[good], np.ones(good.sum())])
sl, ic = np.linalg.lstsq(A, mean_iv[good], rcond=None)[0]
gL_lin, EL_lin = sl, -ic/sl

res = dict(C_pF=C_best*1000, gL_nS=float(gL), EL_mV=float(EL), DeltaT_mV=float(DeltaT), VT_mV=float(VT),
           tau_ms=float(C_best / gL * 1000), R_Mohm=float(1000/gL),   # C[nF]/gL[nS]=s -> *1000=ms
           gL_lin_nS=float(gL_lin), EL_lin_mV=float(EL_lin))
print(json.dumps(res, indent=2))
with open(os.path.join(OUT, "dynamic_iv.json"), "w") as f: json.dump(res, f, indent=2)
np.savez(os.path.join(OUT, "dynamic_iv_curve.npz"), vc=vc, mean_iv=mean_iv, sem_iv=sem_iv,
         Cgrid=Cgrid, vars=vars, popt=popt)

fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
ax[0].plot(Cgrid*1000, vars); ax[0].axvline(C_best*1000, color="r", ls="--")
ax[0].set(xlabel="C (pF)", ylabel="mean within-bin var of I_ion", title=f"C by variance-min = {C_best*1000:.0f} pF")
ax[1].errorbar(vc[good], mean_iv[good], yerr=sem_iv[good], fmt="o", ms=4, label="data I_ion(V)")
vv = np.linspace(-80, -38, 200)
ax[1].plot(vv, eif_iv(vv, *popt), "r-", label="EIF fit")
ax[1].plot(vv, gL_lin*(vv-EL_lin), "g--", lw=1, label="linear (leak only)")
ax[1].axhline(0, color="k", lw=0.4)
ax[1].set(xlabel="V (mV)", ylabel="I_ion (pA)",
          title=f"Dynamic I-V: gL={gL:.1f}nS EL={EL:.1f} ΔT={DeltaT:.1f} VT={VT:.1f}")
ax[1].legend()
plt.tight_layout(); plt.savefig(os.path.join(FIG, "dynamic_iv.png"), dpi=120); plt.close()
print("saved dynamic_iv.png")
