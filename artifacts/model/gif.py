"""Generalized Integrate-and-Fire (GIF) model for the blind neuron-model recovery challenge.

Subthreshold membrane dynamics (current balance):

    C dV/dt = -g_L (V - E_L) + I(t) - eta_current(t)

where the spike-triggered adaptation current is a sum over past spike-onset times t_hat_j:

    eta_current(t) = sum_j  eta(t - t_hat_j)

A spike is emitted when V(t) reaches a (possibly spike-history-dependent) threshold:

    V_T(t) = VT_star + sum_j gamma(t - t_hat_j)

After each spike onset the fast action-potential waveform is stereotyped, so V is set to a
fixed spike TEMPLATE for an absolute refractory period T_ref, then reset to V_reset and the
subthreshold ODE resumes (eta and gamma continue to act). Units: C [pF], g_L [nS], V [mV],
I [pA], t [s]; with these, pF*mV/s == pA and nS*mV == pA are consistent.

This module contains: kernel/basis construction, the forward simulator, and the linear
design-matrix builder used to fit the subthreshold parameters and the eta kernel by OLS.
"""
import numpy as np

# ---------------------------------------------------------------- kernels / basis

def rect_basis_edges_ms(start_ms, stop_ms, n, dt):
    """Log-spaced rectangular-bin edges (in samples) from start_ms to stop_ms."""
    edges = np.unique(np.round(np.geomspace(start_ms, stop_ms, n + 1) / 1000.0 / dt).astype(int))
    return edges  # sample indices, increasing


def kernel_from_weights(edges, weights, total_len):
    """Build a full lag-indexed kernel array of length total_len from rectangular-bin weights.
    edges[k]..edges[k+1] gets weights[k]; lags below edges[0] are 0."""
    k = np.zeros(total_len)
    for i in range(len(weights)):
        a, b = edges[i], min(edges[i + 1], total_len)
        if a < total_len:
            k[a:b] = weights[i]
    return k


# ---------------------------------------------------------------- design matrix (subthreshold + eta)

def spike_train_from_onsets(onsets, N):
    s = np.zeros(N)
    s[onsets[onsets < N]] = 1.0
    return s


def eta_regressors(onsets, N, edges):
    """For each rectangular bin [edges[k],edges[k+1]) build S_k[n] = # past spikes with lag in bin.
    Returns array (N, n_bins). Uses cumulative-sum trick per bin for speed."""
    s = spike_train_from_onsets(onsets, N)
    cs = np.concatenate([[0.0], np.cumsum(s)])  # cs[n] = spikes in [0,n)
    n_bins = len(edges) - 1
    X = np.zeros((N, n_bins))
    idx = np.arange(N)
    for k in range(n_bins):
        a, b = edges[k], edges[k + 1]
        # count of spikes with onset in (n-b, n-a]  == cs[n-a] - cs[n-b]  (clipped)
        lo = np.clip(idx - b, 0, N)
        hi = np.clip(idx - a, 0, N)
        X[:, k] = cs[hi] - cs[lo]
    return X


def build_subthreshold_design(V, I, onsets, dt, eta_edges, Tref_samp,
                              exclude_pre=10, exclude_post=None):
    """Rows: (V[n+1]-V[n])/dt = a*V[n] + b + c*I[n] + sum_k w_k*S_k[n], on spike-free samples.
    Excludes samples from (onset-exclude_pre) to (onset+exclude_post) so the fast AP waveform is
    not fit; the AHP AFTER exclude_post is kept so eta is constrained. Returns (X, y, mask).
    """
    N = len(V)
    if exclude_post is None:
        exclude_post = Tref_samp
    dV = (V[1:] - V[:-1]) / dt
    Xeta = eta_regressors(onsets, N, eta_edges)
    mask = np.ones(N, dtype=bool)
    for p in onsets:
        mask[max(0, p - exclude_pre):min(N, p + exclude_post)] = False
    m = mask[:-1] & mask[1:]
    X = np.column_stack([V[:-1], np.ones(N - 1), I[:-1], Xeta[:-1]])[m]
    y = dV[m]
    return X, y, m


def unpack_linear(beta, dt, eta_edges, kernel_len):
    """Map OLS coefficients [a,b,c, w_1..w_K] to physical params + eta kernel array."""
    a, b, c = beta[0], beta[1], beta[2]
    w = beta[3:]
    C = 1.0 / c                       # pF
    gL = -a * C                       # nS   (a = -gL/C)
    EL = -b / a                       # mV   (b = gL*EL/C = -a*EL)
    tau = C / gL * 1000.0             # ms
    eta_weights = -w / c              # pA   (w_k = -eta_k / C)
    eta_kernel = kernel_from_weights(eta_edges, eta_weights, kernel_len)
    return dict(C=float(C), gL=float(gL), EL=float(EL), tau_ms=float(tau)), eta_kernel, eta_weights


# ---------------------------------------------------------------- forward simulator (GIF: linear + dynamic threshold + adaptation)

def simulate(I, p, V0=None):
    """Integrate the Generalized Integrate-and-Fire model (Mensi 2012; Pozzorini 2015):

        C dV/dt = -gL(V - EL) + I(t) - i_adapt(t)          (subthreshold, linear)
        i_adapt(t) = sum_j eta(t - t_hat_j)                (spike-triggered adaptation current)
        V_T(t)     = VT_star + sum_j gamma(t - t_hat_j)     (spike-triggered dynamic threshold)

    A spike is emitted when V >= V_T(t). The fast AP waveform is replaced by a fixed template
    for Tref samples, then V resets to Vreset; eta and gamma continue to act. p keys:
    dt,C,gL,EL,VT_star,Vreset,Tref_samp,eta_kernel,gamma_kernel,template. Returns (V, onsets)."""
    dt = p["dt"]; C = p["C"]; gL = p["gL"]; EL = p["EL"]
    VT_star = p["VT_star"]; Vreset = p["Vreset"]; Tref = int(p["Tref_samp"])
    eta = np.asarray(p["eta_kernel"], float); Ke = len(eta)
    gamma = np.asarray(p["gamma_kernel"], float); Kg = len(gamma)
    template = np.asarray(p["template"], float)
    I = np.asarray(I, float); N = len(I)
    V = np.empty(N)
    i_adapt = np.zeros(N + Ke + Tref)
    thr_add = np.zeros(N + Kg + Tref)
    v = EL if V0 is None else V0
    onsets = []
    n = 0
    while n < N:
        v = v + dt / C * (-gL * (v - EL) + I[n] - i_adapt[n])
        if v >= VT_star + thr_add[n]:
            onsets.append(n)
            end = min(n + Tref, N)
            V[n:end] = template[:end - n]
            i_adapt[n:n + Ke] += eta
            thr_add[n:n + Kg] += gamma
            v = Vreset
            n = end
        else:
            V[n] = v
            n += 1
    return V, np.array(onsets, dtype=int)
