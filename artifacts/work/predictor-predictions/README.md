---
slug: predictor-predictions
status: done
plan_review_attempts: 1
---

# Goal

Turn the fitted equation into a runnable predictor and generate the held-out predictions.
Implement `model/predict.py` exposing a function that maps a single trial's injected current
`I(t)` (plus dt) to the predicted membrane potential `V(t)` by numerically integrating the
fitted GIF equation with its spike/threshold/reset rules. The predictor must load the fitted
parameters (from the fit step) and run without manual intervention. Then apply it to every
trial in `data/heldout_inputs_cond{25,100,200,400}Hz.csv.gz` and save the predictions to
`predictions/pred_cond{25,100,200,400}Hz.csv.gz` with columns `trial_id, t_s, voltage_mV`.
Verify the output files have the right shape (one row per input sample, correct trial ids).

# Instructions

1. Write `model/predict.py` exposing `predict_voltage(current_pA, dt=1e-4, V0=None)` that loads
   `model/params.json` and integrates the fitted GIF (via `model/gif.py`) to return V(t).
2. Add `predict_dataframe(df)` to map a long-format `trial_id,t_s,current_pA` frame to
   `trial_id,t_s,voltage_mV`, and a `main()` that processes every held-out-input file.
3. Run it to produce `predictions/pred_cond{25,100,200,400}Hz.csv.gz`; verify row counts and
   trial ids match the inputs. Save a demo figure `figures/heldout_predictions.png`.

# Results

## Summary
`model/predict.py` is a self-contained predictor: `predict_voltage(I, dt)` integrates the fitted
GIF equation and returns the membrane potential; running the module regenerates all held-out
predictions. Unknown initial voltage defaults to the fitted mean V0 = −62.4 mV (its transient
decays within ~5 τ_m). Output verified against the inputs.

## Artifacts
- `model/predict.py` — importable `predict_voltage` / `predict_dataframe` + CLI `main()`.
- `predictions/pred_cond{25,100,200,400}Hz.csv.gz` — columns `trial_id, t_s, voltage_mV`.
- `figures/heldout_predictions.png` — predicted V(t) with injected I(t), one trial per condition.

## Step-by-step
Generated predictions for 60/30/45/45 held-out trials (25/100/200/400 Hz). Row counts match the
inputs exactly (300000/150000/225000/225000), trial-id sets identical, columns correct, voltage
ranges physiological (rest ≈ −60 mV, AHP troughs to −100…−134 mV, spikes capped at the +2.4 mV
template peak). No deviations from plan.

# Assessment

## Verdict
accomplished

## Reasoning
The runnable predictor exists and maps I(t) → V(t) for a single trial (deliverable 3), and all
four held-out prediction files exist with the required columns and correct shapes (deliverable 4).
Spot-checked outputs are physiological and respond sensibly to the injected current.

## Recommended next status
done

