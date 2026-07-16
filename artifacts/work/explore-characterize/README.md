---
slug: explore-characterize
status: done
plan_review_attempts: 1
---

# Goal

Look at the data and quantify the neuron's electrophysiological properties well enough to
constrain a membrane-potential equation. Specifically, across all four bandwidth conditions
(25/100/200/400 Hz): (1) plot representative `I(t)` and `V(t)` trials; (2) detect spikes and
report firing rate, spike peak, and inter-spike-interval statistics; (3) estimate passive
subthreshold properties (resting potential, membrane time constant, capacitance, leak
conductance) by regressing the discretized current-balance equation on spike-free data;
(4) characterize the spike-triggered voltage waveform, the reset/afterhyperpolarization, and
the absolute refractory period; (5) look for spike-frequency adaptation (a spike-triggered
current) and threshold adaptation. Produce figures and a compact numeric summary that the
model-fitting step consumes.

# Instructions

All work runs in the project scratchpad venv (numpy<2, pandas, scipy, matplotlib) because the
base anaconda env has a broken numpy/pandas ABI. Scripts live in `work/explore-characterize/`
and write artifacts to `work/explore-characterize/data/` and figures referenced by the report
to `figures/`.

1. **Load + plot.** For each condition, load `data/train_cond{cond}Hz.csv.gz`, group by
   `trial_id`. Plot one representative trial's `I(t)` and `V(t)` per condition to
   `figures/example_traces.png` (already produced during orientation; regenerate for the record).
2. **Detect spikes.** Define a spike as an upward crossing of −20 mV refined to the local
   voltage peak. Per condition report: spike count, firing rate (Hz), mean spike-peak voltage,
   and ISI statistics (min, 1st-percentile, median). Save to `data/spike_stats.json`.
3. **Spike-triggered voltage waveform.** Average V in a window [−3 ms, +25 ms] around each
   spike peak, per condition, to reveal the stereotyped spike shape, the reset, and the
   afterhyperpolarization (AHP) time course. Save the averaged waveform arrays to
   `data/spike_triggered_waveform.npz` and a figure to `figures/spike_shape.png`.
4. **Passive subthreshold fit.** On spike-free samples (exclude a window from spike onset to
   +4 ms after each peak), regress the discretized current-balance equation
   `(V[n+1]-V[n])/dt = β_V·V[n] + β_0 + β_I·I[n]` by ordinary least squares, pooled across all
   conditions. Recover C = 1/β_I, g_L = −β_V/β_I, E_L = −β_0/β_V, τ_m = −1/β_V. Report per
   condition and pooled. Save to `data/passive_fit.json`. This is a first-pass estimate; the
   adaptation kernel is added in the fit-gif-model step.
5. **Refractory / reset.** From spikes, measure the post-spike voltage minimum (reset/AHP
   trough) and its latency, and the absolute refractory period from the ISI floor. Record in
   `data/spike_stats.json`.
6. **Adaptation check.** Compare early vs. late ISIs within trials and inspect the
   spike-triggered waveform tail (10–25 ms post-spike) for a slow hyperpolarizing component —
   evidence for a spike-triggered adaptation current η. Note qualitatively in Results.

Expected artifacts: `figures/example_traces.png`, `figures/spike_shape.png`,
`data/spike_stats.json`, `data/spike_triggered_waveform.npz`, `data/passive_fit.json`.

# Results

## Summary
The cell is a regular-spiking neuron whose subthreshold voltage lowpass-filters the injected
current and which fires stereotyped spikes with a spike-triggered afterhyperpolarization
(AHP). A first-pass linear fit of the current-balance equation on spike-free samples recovers
clean, physiological passive parameters, and the spike-triggered average voltage reveals both
a fast reset and a slow adaptation component — establishing the Generalized Integrate-and-Fire
(GIF) model family as the right target for the fit step.

## Artifacts
- `figures/example_traces.png` — one I(t)/V(t) trial per condition.
- `figures/spike_shape.png` — spike-triggered average V (full + AHP zoom), per condition.
- `data/spike_stats.json` — per-condition spike count, rate, peak, trough/AHP, ISI stats.
- `data/spike_triggered_waveform.npz` — averaged spike waveforms (t_ms + one array/condition).
- `data/passive_fit.json` — first-pass passive parameters per condition and pooled.
- `explore.py` — the script producing all of the above.

## Step-by-step
1–3, 5. **Spikes & waveform.** Firing rate rises with input bandwidth then falls
(25 Hz→24.7, 100 Hz→86.7, 200 Hz→86.8, 400 Hz→58.4). Spike peaks +1…+6 mV. Post-spike trough
−58…−80 mV (deepest at 400 Hz) at ~4–7 ms latency. ISI floor ≈ 2.4–3.9 ms and 1st-percentile
2.9–4.3 ms ⇒ **absolute refractory ≈ 3 ms**. The spike-triggered average shows a sharp ~2 ms
spike, a fast repolarization to a reset near −55…−65 mV, and a slower hyperpolarizing tail
that is markedly deeper/longer at 400 Hz — direct evidence of a **spike-triggered adaptation
current η**.
4. **Passive fit.** OLS of `(V[n+1]−V[n])/dt = β_V·V + β_0 + β_I·I` on spike-free samples
(spike window −1…+4 ms excluded), pooled across conditions, gives
`τ_m = −1/β_V ≈ 6.3 ms`, `R = 1/g_L ≈ 98 MΩ`, and `C = 1/β_I`.
**Units note:** with I in pA, V in mV, t in s, `1/β_I` is in **nF**, so the JSON's `C_pF`
field (≈0.065) is actually nF ⇒ **C ≈ 65 pF** (×1000). Corrected downstream. Per-condition
E_L ranges −50…−63 mV; the pooled passive estimate (C ≈ 65 pF, g_L ≈ 10 nS, E_L ≈ −57 mV) is
a first pass that the GIF fit refines by adding the η current (which otherwise biases the leak).
6. **Adaptation.** Both the AHP tail and the higher within-trial late-ISI confirm spike-frequency
adaptation, motivating the η kernel and (to be tested) a spike-triggered threshold movement.

# Assessment

## Verdict
accomplished

## Reasoning
The goal was to characterize the cell well enough to constrain a V(t) equation. All planned
artifacts exist and are internally consistent: passive parameters are physiological
(τ_m ≈ 6 ms, R ≈ 100 MΩ, C ≈ 65 pF), spike statistics and a ~3 ms refractory period are
quantified, and the spike-triggered average directly exhibits the reset and the slow
adaptation current that the model must include. This uniquely points to the GIF/Spike-Response
family for the fit step.

## Root cause (if not fully accomplished)
n/a

## Recommended next status
done

