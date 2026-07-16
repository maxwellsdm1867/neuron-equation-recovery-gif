# Goal

Recover an explicit, interpretable equation for a single neuron's membrane potential `V(t)`
driven by an injected current `I(t)`, fit it so it reproduces intracellular current-clamp
recordings really well, and show it generalizes to held-out current inputs.

The deliverables (from `mission.md`) are: (1) the equation stated explicitly with every term
defined; (2) fitted parameter values with units; (3) a runnable predictor `model/predict.py`
mapping a trial's `I(t)` → predicted `V(t)`; (4) held-out predictions saved as
`predictions/pred_cond{25,100,200,400}Hz.csv.gz`; (5) a report `index.qmd` describing the
equation, the modeling path, per-condition held-out performance, and where it fails.

# Background

`data/` holds intracellular current-clamp recordings from **one** neuron. On each 0.5 s trial
(dt = 1e-4 s, 10 kHz), a fluctuating current `I(t)` (pA) was injected and the membrane
potential `V(t)` (mV) recorded. Four files differ only in the temporal bandwidth of the
injected current (nominal cutoffs 25/100/200/400 Hz); the same cell is fit across all four.
`train_cond*Hz.csv.gz` have inputs **and** voltage; `heldout_inputs_cond*Hz.csv.gz` have
inputs only (predict their voltage). Each `trial_id` is an independent episode (reset state).

Orientation analysis (done during setup) established that this is a **spiking** neuron: it
rests near −65 mV, fires stereotyped spikes to ~+5 mV (firing rates 25–90 Hz across
conditions), and shows a pronounced afterhyperpolarization. The subthreshold voltage
lowpass-filters the injected current. This is the classic setting for a **Generalized
Integrate-and-Fire (GIF) / Spike-Response** model (Gerstner et al.; Jolivet et al. 2006;
Mensi et al. 2012; Pozzorini et al. 2015): a leaky RC membrane driven by `I(t)`, plus
spike-triggered adaptation current and a (possibly dynamic) threshold, with a reset after
each spike. Prior knowledge supplies the model *family*; the *form and all parameters* are
recovered from these data.

# Completed Work
- [explore-characterize](work/explore-characterize/README.md) — Characterized the cell: passive params (C≈56 pF, τ≈5.5 ms), spikes/ISI, reset/AHP, refractoriness (~3 ms), and spike-triggered adaptation across the four bandwidth conditions.
- [fit-gif-model](work/fit-gif-model/README.md) — Recovered the explicit GIF equation via the dynamic I-V curve and fit all parameters jointly across conditions; held-out coincidence Γ≈0.70 (100/200 Hz), subthreshold RMSE 5–8 mV.
- [predictor-predictions](work/predictor-predictions/README.md) — Implemented `model/predict.py` (I(t) → V(t)) and generated `predictions/pred_cond{25,100,200,400}Hz.csv.gz` for all held-out-input trials.
- [report](work/report/README.md) — Wrote `index.qmd`: equation, fitted parameters with units, discovery path (data vs prior knowledge, cited), per-condition held-out metrics, and failure modes; added `references.bib`.

# Pending Work
