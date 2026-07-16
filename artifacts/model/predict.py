"""Runnable predictor for the blind neuron-model recovery challenge.

Maps a trial's injected current I(t) -> predicted membrane potential V(t) by integrating the
fitted Generalized Integrate-and-Fire (GIF) equation (see model/gif.py and model/params.json):

    C dV/dt = -g_L (V - E_L) + I(t) - sum_j eta(t - t_hat_j)
    V_T(t)  = V_T* + sum_j gamma(t - t_hat_j)
    spike when V >= V_T(t); V follows a fixed spike template for T_ref, then resets to V_reset.

Usage
-----
    from model.predict import predict_voltage, load_params
    p = load_params()
    V = predict_voltage(I_pA, dt=1e-4)          # I_pA: 1-D array of current for one trial

Run as a script to regenerate all held-out predictions:
    python model/predict.py
writes predictions/pred_cond{25,100,200,400}Hz.csv.gz with columns trial_id, t_s, voltage_mV.
"""
import os, sys, json
import numpy as np, pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
import gif  # noqa: E402

ROOT = os.path.abspath(os.path.join(_HERE, ".."))
PARAMS_PATH = os.path.join(_HERE, "params.json")
CONDS = [25, 100, 200, 400]


def load_params(path=PARAMS_PATH):
    """Load the fitted GIF parameters (dict ready for gif.simulate)."""
    with open(path) as f:
        return json.load(f)


def predict_voltage(current_pA, dt=1e-4, V0=None, params=None):
    """Predict the membrane potential V(t) [mV] for one trial's injected current I(t) [pA].

    Parameters
    ----------
    current_pA : 1-D array-like, the injected current sampled at `dt`.
    dt         : sample interval in seconds (default 1e-4 = 10 kHz).
    V0         : initial voltage (mV). Defaults to the fitted mean initial voltage.
    params     : optional pre-loaded parameter dict (else loaded from model/params.json).

    Returns
    -------
    V : np.ndarray of predicted voltage (mV), same length as `current_pA`.
    """
    p = params if params is not None else load_params()
    if abs(dt - p["dt"]) > 1e-12:
        raise ValueError(f"predictor was fit at dt={p['dt']}s; got dt={dt}s")
    if V0 is None:
        V0 = p.get("V0", p["EL"])
    V, _ = gif.simulate(np.asarray(current_pA, float), p, V0=V0)
    return V


def predict_dataframe(df, params=None):
    """Given a long-format df with columns trial_id, t_s, current_pA, return a predictions df
    with columns trial_id, t_s, voltage_mV (one predicted voltage per input row)."""
    p = params if params is not None else load_params()
    out = []
    for tid, tr in df.groupby("trial_id", sort=True):
        tr = tr.sort_values("t_s")
        V = predict_voltage(tr["current_pA"].values, dt=p["dt"], params=p)
        out.append(pd.DataFrame({"trial_id": tid, "t_s": tr["t_s"].values, "voltage_mV": V}))
    return pd.concat(out, ignore_index=True)


def main():
    p = load_params()
    outdir = os.path.join(ROOT, "predictions"); os.makedirs(outdir, exist_ok=True)
    for c in CONDS:
        infile = os.path.join(ROOT, "data", f"heldout_inputs_cond{c}Hz.csv.gz")
        df = pd.read_csv(infile)
        pred = predict_dataframe(df, params=p)
        outfile = os.path.join(outdir, f"pred_cond{c}Hz.csv.gz")
        pred.to_csv(outfile, index=False, compression="gzip")
        print(f"cond{c}Hz: {df.trial_id.nunique()} trials, {len(pred)} rows -> {outfile}")


if __name__ == "__main__":
    main()
