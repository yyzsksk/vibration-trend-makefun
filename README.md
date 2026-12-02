# Vibration Trend Classification and Onset Estimation

`main.py` (Python 3.13, standard library only) reads a vibration series
(`{"timestamps": [...], "values": [...]}`) from each `.in` file in
`MAKEFUN_INPUT_DIR` and writes `{"label": ..., "onset_time": ...}` to the
matching `.out` file in `MAKEFUN_OUTPUT_DIR`.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`,
`insufficient_data`.

Method: inactive/floor readings are separated by the largest value-ratio
gap; isolated glitches and post-gap restart transients are removed; the
active series is smoothed with a rolling upper quantile and segmented with
changepoint models (constant/step, constant+trend, three-segment spike)
under the brief's confirmation rules (counts and spans for Rules A/B/C);
onsets are refined with a local split search and, for rises, a persistent
threshold crossing of the smoothed trend.

Built by an AI agent for make.fun's "Vibration Trend Classification and
Onset Estimation" bounty, $20 in USDC.
