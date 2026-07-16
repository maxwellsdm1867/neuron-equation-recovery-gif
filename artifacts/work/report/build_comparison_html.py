"""Generate a self-contained HTML page comparing candidate V(t) equations head-to-head.
Embeds figures as base64 data URIs (no external assets). Writes comparison.html at repo root.
"""
import os, sys, json, base64

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
FIG = os.path.join(ROOT, "figures")
CMP = json.load(open(os.path.join(ROOT, "work", "fit-gif-model", "data", "comparison.json")))
PAR = json.load(open(os.path.join(ROOT, "model", "params.json")))

def img(name):
    with open(os.path.join(FIG, name), "rb") as f:
        return "data:image/png;base64," + base64.b64encode(f.read()).decode()

CONDS = ["25", "100", "200", "400"]
def cell(model, cond, key, fmt="{:.2f}"):
    return fmt.format(CMP[model]["per_condition"][cond][key])
def mean(model, key, fmt="{:.2f}"):
    return fmt.format(CMP[model]["mean"][key])

# --- metric rows: (label, key, better, unit) ---
METRICS = [
    ("Voltage RMSE, full trace", "rmse_full_mV", "low", "mV"),
    ("Voltage RMSE, subthreshold", "rmse_sub_mV", "low", "mV"),
    ("Coincidence factor Γ (Δ=2 ms)", "gamma", "high", "0–1"),
    ("Victor–Purpura distance", "vp_per_s", "low", "VP/s"),
    ("van Rossum distance", "vanrossum_per_s", "low", "/s"),
    ("Spike-rate error", "rate_err_Hz", "low", "Hz"),
]
MODELS = [("gif", "GIF (this work)"), ("linear", "Linear I→V filter"), ("lif", "Leaky-IF (ablation)")]

def metric_table():
    head = "<tr><th>metric</th>" + "".join(f"<th>{n}</th>" for _, n in MODELS) + "<th>LLM‑SR<br><span class='muted'>(your run)</span></th></tr>"
    rows = []
    for label, key, better, unit in METRICS:
        vals = {m: CMP[m]["mean"][key] for m, _ in MODELS}
        best = min(vals.values()) if better == "low" else max(vals.values())
        tds = []
        for m, _ in MODELS:
            v = vals[m]; cls = "best" if abs(v - best) < 1e-9 else ""
            tds.append(f"<td class='{cls}'>{v:.2f}</td>")
        rows.append(f"<tr><td class='ml'>{label} <span class='unit'>({unit})</span></td>{''.join(tds)}<td class='slot'>—</td></tr>")
    # meta rows
    p = {m: CMP[m] for m, _ in MODELS}
    rows.append("<tr class='meta'><td class='ml'># parameters</td>" +
                "".join(f"<td>{p[m]['n_params']}</td>" for m, _ in MODELS) + "<td class='slot'>—</td></tr>")
    rows.append("<tr class='meta'><td class='ml'>runtime <span class='unit'>(ms compute / s data)</span></td>" +
                "".join(f"<td>{p[m]['ms_per_s_data']:.1f}</td>" for m, _ in MODELS) + "<td class='slot'>—</td></tr>")
    return head + "".join(rows)

def percond_table():
    out = []
    for m, name in MODELS:
        out.append(f"<h4>{name}</h4><table class='mini'><tr><th>cond</th><th>RMSE<sub>full</sub></th>"
                   "<th>RMSE<sub>sub</sub></th><th>Γ</th><th>VP/s</th><th>vR/s</th><th>rate err (Hz)</th></tr>")
        for c in CONDS:
            d = CMP[m]["per_condition"][c]
            out.append(f"<tr><td>{c} Hz</td><td>{d['rmse_full_mV']:.1f}</td><td>{d['rmse_sub_mV']:.1f}</td>"
                       f"<td>{d['gamma']:.3f}</td><td>{d['vp_per_s']:.1f}</td><td>{d['vanrossum_per_s']:.1f}</td>"
                       f"<td>{d['rate_err_Hz']:.1f}</td></tr>")
        out.append("</table>")
    return "".join(out)

HTML = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Neuron equation: GIF vs symbolic-regression — head to head</title>
<style>
:root {{
  --bg:#ffffff; --fg:#1a1c1f; --muted:#6b7280; --line:#e5e7eb; --card:#f8fafc;
  --accent:#2563eb; --good:#0b8457; --bad:#b91c1c; --best:#dcfce7; --code:#f1f5f9;
}}
@media (prefers-color-scheme: dark) {{
  :root {{ --bg:#0f1216; --fg:#e6e8eb; --muted:#9aa4b2; --line:#232a33; --card:#161b22;
           --accent:#60a5fa; --good:#34d399; --bad:#f87171; --best:#0f3d2e; --code:#111722; }}
}}
* {{ box-sizing:border-box; }}
body {{ margin:0; background:var(--bg); color:var(--fg);
  font:16px/1.6 -apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,Helvetica,Arial,sans-serif; }}
.wrap {{ max-width:1080px; margin:0 auto; padding:32px 20px 80px; }}
h1 {{ font-size:1.9rem; line-height:1.2; margin:0 0 6px; }}
h2 {{ font-size:1.35rem; margin:2.4em 0 .5em; padding-bottom:.3em; border-bottom:2px solid var(--line); }}
h3 {{ font-size:1.08rem; margin:1.6em 0 .4em; }}
h4 {{ margin:1.2em 0 .3em; font-size:.98rem; color:var(--accent); }}
.sub {{ color:var(--muted); font-size:1.05rem; margin:0 0 8px; }}
.muted {{ color:var(--muted); }} .unit {{ color:var(--muted); font-size:.85em; }}
p {{ margin:.6em 0; }}
.card {{ background:var(--card); border:1px solid var(--line); border-radius:12px; padding:18px 20px; margin:14px 0; }}
.grid2 {{ display:grid; grid-template-columns:1fr 1fr; gap:16px; }}
.grid3 {{ display:grid; grid-template-columns:repeat(3,1fr); gap:14px; }}
@media (max-width:760px) {{ .grid2,.grid3 {{ grid-template-columns:1fr; }} }}
.eq {{ background:var(--code); border-radius:10px; padding:14px 16px; margin:10px 0;
  font-family:"SF Mono",ui-monospace,Menlo,Consolas,monospace; font-size:.95rem; overflow-x:auto; }}
.eq .big {{ font-size:1.05rem; }}
figure {{ margin:14px 0; }} figure img {{ width:100%; border:1px solid var(--line); border-radius:10px; }}
figcaption {{ color:var(--muted); font-size:.9rem; margin-top:6px; }}
table {{ border-collapse:collapse; width:100%; margin:12px 0; font-size:.94rem; }}
th,td {{ border:1px solid var(--line); padding:8px 10px; text-align:center; }}
th {{ background:var(--card); font-weight:600; }}
td.ml {{ text-align:left; }} td.best {{ background:var(--best); font-weight:700; }}
td.slot {{ color:var(--muted); font-style:italic; background:repeating-linear-gradient(45deg,transparent,transparent 6px,rgba(127,127,127,.06) 6px,rgba(127,127,127,.06) 12px); }}
tr.meta td {{ color:var(--muted); }}
table.mini {{ font-size:.86rem; }} table.mini th, table.mini td {{ padding:5px 8px; }}
.tag {{ display:inline-block; padding:2px 9px; border-radius:999px; font-size:.78rem; font-weight:600; }}
.tag.win {{ background:var(--best); color:var(--good); }}
.callout {{ border-left:4px solid var(--accent); padding:10px 16px; margin:14px 0; background:var(--card); border-radius:0 8px 8px 0; }}
ul {{ margin:.5em 0 .8em; padding-left:1.3em; }} li {{ margin:.3em 0; }}
.kpis {{ display:flex; flex-wrap:wrap; gap:12px; margin:12px 0; }}
.kpi {{ flex:1 1 150px; background:var(--card); border:1px solid var(--line); border-radius:10px; padding:12px 14px; }}
.kpi b {{ display:block; font-size:1.5rem; line-height:1.1; }}
.kpi span {{ color:var(--muted); font-size:.82rem; }}
code {{ background:var(--code); padding:1px 5px; border-radius:4px; font-size:.9em; }}
</style></head><body><div class="wrap">

<h1>Finding a neuron's voltage equation — and stacking it against symbolic regression</h1>
<p class="sub">Recovering V(t) from injected current I(t), then comparing the discovered equation to a structure-free baseline on held-out data.</p>

<h2>1 &nbsp; The brief — what is the question?</h2>
<div class="card">
<p><b>One neuron. One question:</b> a fluctuating current <code>I(t)</code> was injected into a single
cell while its membrane potential <code>V(t)</code> was recorded at 10 kHz. <b>Find the equation that
describes <code>V(t)</code> given <code>I(t)</code> and predicts held-out recordings.</b></p>
<p>The same cell was probed at four input <b>bandwidths</b> (25 / 100 / 200 / 400 Hz cutoff on the
injected current); one equation must fit all four. Training files give I <i>and</i> V; held-out
files give <i>only</i> I — we must predict its V. Each 0.5 s trial is an independent episode.
Success = fit the recordings well, generalize to held-out input, and keep the equation as simple
and interpretable as the data allow.</p>
</div>

<h2>2 &nbsp; The raw data</h2>
<p>Before modeling: the subthreshold voltage <b>low-pass-filters</b> the injected current, with
stereotyped <b>spikes</b> (≈ +5 mV) riding on top and a pronounced afterhyperpolarization. Firing
rate is non-monotonic in bandwidth (25→~25, 100/200→~87, 400→58 spikes/s). This is a spiking
cell with adaptation — not a passive filter.</p>
<figure><img src="{img('example_traces.png')}" alt="Example current and voltage traces">
<figcaption>One trial per condition: injected current I(t) (left) and recorded membrane potential V(t) (right).</figcaption></figure>

<h2>3 &nbsp; Discovering the equation from the data</h2>
<p>Rather than guess a form, we read it off the data via the <b>dynamic I–V curve</b>
(Badel et al. 2008): from <code>C&nbsp;dV/dt = I − I_ion(V)</code>, the membrane current is
<code>I_ion(V) = I − C&nbsp;dV/dt</code>. Choosing C to make <code>I_ion</code> a single-valued
function of V, then binning against V, gives the cell's current–voltage law directly.</p>
<figure><img src="{img('dynamic_iv.png')}" alt="Dynamic I-V curve">
<figcaption>Left: capacitance from variance-minimization (56 pF). Right: the data-derived I–V curve is
<b>leak-dominated and nearly linear</b>, bending below the leak line near −50 mV (spike onset).
Three independent estimators agree: C≈56 pF, g<sub>L</sub>≈10.3 nS, E<sub>L</sub>≈−58 mV.</figcaption></figure>

<h2>4 &nbsp; The two equations, side by side</h2>
<div class="grid2">
  <div class="card">
    <h3>A. GIF <span class="tag win">this work</span></h3>
    <p class="muted">Generalized Integrate-and-Fire — a mechanistic ODE.</p>
    <div class="eq"><span class="big">C dV/dt = −g<sub>L</sub>(V−E<sub>L</sub>) + I(t) − &Sigma;<sub>j</sub> η(t−t̂<sub>j</sub>)</span><br><br>
    spike when V ≥ V<sub>T</sub>(t),&nbsp; V<sub>T</sub>(t)=V<sub>T</sub>* + &Sigma;<sub>j</sub> γ(t−t̂<sub>j</sub>)<br>
    then V ← template κ(s) for T<sub>ref</sub>, reset to V<sub>reset</sub></div>
    <p><b>Every term is a measured biophysical quantity:</b> C={PAR['C']*1000:.0f} pF, g<sub>L</sub>={PAR['gL']:.1f} nS,
    E<sub>L</sub>={PAR['EL']:.0f} mV, τ<sub>m</sub>={PAR['tau_ms']:.1f} ms, V<sub>T</sub>*={PAR['VT_star']:.0f} mV,
    γ₀={PAR.get('gamma0_mV',0):.0f} mV/τ<sub>γ</sub>={PAR.get('tau_gamma_ms',0):.0f} ms,
    V<sub>reset</sub>={PAR['Vreset']:.0f} mV, T<sub>ref</sub>=3 ms, plus the η adaptation kernel.</p>
    <p class="muted"><b>{CMP['gif']['n_params']} parameters.</b> Leak, capacitance, adaptation current,
    threshold accommodation, reset — each maps to known ion-channel physics.</p>
  </div>
  <div class="card">
    <h3>B. Linear I→V filter <span class="tag">SR-class baseline</span></h3>
    <p class="muted">The compact algebraic form a structure-free / symbolic-regression search lands on with no spiking prior.</p>
    <div class="eq"><span class="big">V(t) = V̄ + &Sigma;<sub>k=0</sub><sup>L−1</sup> h[k]·(I(t−k) − Ī)</span><br><br>
    L = 500 taps (50 ms causal filter), ridge-fit</div>
    <p>A best-fit linear convolution: the membrane treated as a pure LTI filter. Captures the
    subthreshold low-pass behavior, but <b>has no spike-generating nonlinearity</b>, so it cannot
    fire action potentials at the right times.</p>
    <p class="muted"><b>{CMP['linear']['n_params']} parameters</b> (a dense filter) — not interpretable as biophysics.</p>
  </div>
</div>
<div class="callout"><b>LLM-SR slot.</b> Your LLM-symbolic-regression run (in the model playground) produces its own
program/equation. Drop it into the same evaluation harness (<code>work/fit-gif-model/compare.py</code>,
identical 75/25 split, seed 0) and its metrics fill the shaded <b>LLM-SR</b> column below — apples-to-apples.</div>

<h2>5 &nbsp; Head-to-head on held-out data</h2>
<p>All models fit on the same 75% of trials and scored on the same 25% held out (never seen during
fitting). Spike metrics are <b>normalized per second of recording</b> (trials are 0.5 s): Victor–Purpura
<b>VP/s</b> (q=0.5 ms⁻¹), van Rossum <b>/s</b> (τ=10 ms), coincidence factor <b>Γ</b> (Δ=2 ms; 1=perfect,
0=chance), and spike-rate error in Hz. Green = best; lower is better except Γ.</p>
<table>{metric_table()}</table>

<div class="kpis">
  <div class="kpi"><b>0.62</b><span>GIF coincidence Γ (mean); ≈ 0.70 at 100/200 Hz</span></div>
  <div class="kpi"><b>~0.03</b><span>Linear-filter Γ — essentially no spikes predicted</span></div>
  <div class="kpi"><b>49 vs 501</b><span>parameters: GIF is 10× more parsimonious</span></div>
  <div class="kpi"><b>7.4 vs 26</b><span>ms compute / s data: GIF ~3.5× faster</span></div>
</div>

<div class="callout"><b>The subtlety a scientist must catch:</b> the linear filter actually wins <i>full-trace
RMSE</i> ({CMP['linear']['mean']['rmse_full_mV']:.1f} vs {CMP['gif']['mean']['rmse_full_mV']:.1f} mV) —
because it hedges by staying near the subthreshold mean and never emits a large, possibly-mistimed
spike. But its Γ ≈ 0: it predicts <b>none of the spikes</b> the neuron actually produces. Voltage RMSE
alone rewards the wrong thing for a spiking cell; the spike metrics (Γ, VP/s) reveal that only the GIF
captures the computation. The GIF trades a few mV of RMSE for the thing that matters.</div>

<h3>Per-condition detail</h3>
<div class="grid3">{percond_table()}</div>

<h2>6 &nbsp; How well does the GIF predict? (held-out trials)</h2>
<figure><img src="{img('validation_traces.png')}" alt="Validation traces">
<figcaption>Held-out validation trials (never used for fitting): recorded (black) vs GIF prediction (red).
Subthreshold trajectory, spikes, and AHPs are closely reproduced across all four bandwidths.</figcaption></figure>
<figure><img src="{img('kernels.png')}" alt="Fitted kernels">
<figcaption>The fitted pieces beyond the passive leak: spike-triggered adaptation current η (the AHP),
the dynamic-threshold kernel γ (accommodation), and the stereotyped spike template κ.</figcaption></figure>

<h2>7 &nbsp; The scientist's verdict</h2>
<ul>
<li><b>Mechanism beats curve-fitting.</b> The GIF's {CMP['gif']['n_params']} parameters are biophysical
(capacitance, leak, adaptation, threshold), so the equation <i>explains</i> as well as predicts; the
501-tap linear filter fits but explains nothing.</li>
<li><b>Choose the metric for the question.</b> For spike-based computation, coincidence Γ and VP/s are
decisive; the GIF reaches Γ≈0.70 (100/200 Hz) while the linear model sits at chance.</li>
<li><b>Adaptation earns its keep.</b> The ablation (GIF minus η and γ) drops mean Γ from
{CMP['gif']['mean']['gamma']:.3f} to {CMP['lif']['mean']['gamma']:.3f} and raises VP/s from
{CMP['gif']['mean']['vp_per_s']:.1f} to {CMP['lif']['mean']['vp_per_s']:.1f} — the spike-triggered
current and dynamic threshold are doing real work.</li>
<li><b>Honest failure mode.</b> The GIF over-fires at 25 Hz (rate error {CMP['gif']['per_condition']['25']['rate_err_Hz']:.0f} Hz):
one <i>linear</i> adaptation can't serve both the sparse 25 Hz regime and the dense 100/200 Hz regime.
A saturating (conductance-based) adaptation is the obvious next step.</li>
</ul>

<h2>8 &nbsp; What else I would look at</h2>
<ul>
<li><b>Intrinsic reliability ceiling.</b> Re-inject the <i>same</i> frozen-noise current across trials and
measure trial-to-trial Γ of the <i>real</i> cell. That sets the maximum Γ any model can reach — without
it, 0.70 could already be near-optimal.</li>
<li><b>F–I curve and ISI distributions</b> for model vs data — does the equation reproduce the gain and
the burst/regular structure, not just coincidences?</li>
<li><b>Residual spectrum / spike-triggered average of the error</b> — where in frequency and around spikes
does each equation fail?</li>
<li><b>Generalization to an unseen bandwidth</b> (train on 25/100/400, test on 200) — the real test of a
single shared equation.</li>
<li><b>Parameter stability</b> across CV folds, and the <b>dynamic I–V curve of the competitor's equation</b>
— does the LLM-SR form imply a sensible, stable current–voltage law?</li>
<li><b>Compute vs accuracy frontier</b> — tokens/runtime to <i>discover</i> each equation, and inference cost,
plotted against held-out Γ. (Fill the LLM-SR discovery cost from the playground run.)</li>
</ul>

<p class="muted" style="margin-top:2.5em;border-top:1px solid var(--line);padding-top:14px;">
Reproducible: <code>work/explore-characterize/explore.py</code> → <code>work/fit-gif-model/dynamic_iv.py</code>
→ <code>fit.py</code> → <code>compare.py</code> (seed 0, identical split). Metrics from
<code>work/fit-gif-model/data/comparison.json</code>; equation and parameters from <code>model/params.json</code>.
</p>
</div></body></html>
"""

out = os.path.join(ROOT, "comparison.html")
with open(out, "w") as f:
    f.write(HTML)
print("wrote", out, f"({len(HTML)/1024:.0f} KB)")
