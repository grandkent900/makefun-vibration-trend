# Vibration Trend Classification and Onset Estimation

[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/grandkent900/makefun-vibration-trend/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/grandkent900/makefun-vibration-trend/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

Entry for the [make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08): read an irregularly sampled vibration series and identify its underlying trend (`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`) plus the onset time of any lasting change.

## How it works

`main.py` (Python 3.13, standard library only, deterministic) works in log10 space so the method is scale-invariant:

- A low floor cluster is split off via the largest log-gap (>0.7 dex) for the insufficient-data counting rules, and used as the trend series only when it looks like an inactive floor.
- Spike is checked first (rolling level up >=0.15 dex for >=4 readings / >=3 days, then recovery within 0.12 dex).
- Rise/step come from prefix-sum changepoint scans (constant/constant and constant/linear in log space); onset is the midpoint between the adjacent readings bracketing the change.
- Otherwise rule C (a 2–5 reading elevated tail inside 7 days) or a late unconfirmed large elevation gives `insufficient_data`; else `no_change`.

## Run

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 main.py
```

Reads `<id>.in` (one JSON line: `timestamps`, `values`) and writes `<id>.out` (one JSON line: `label`, `onset_time`).

## Local validation

- 8/8 public examples pass (label correct, onset within ±4 days of reference).
- 6/6 synthetic cases pass (step, spike, no-change with glitch, insufficient-data rules A, B, C).
- Deterministic: two runs on the same input are byte-identical; 30,000 points run in ~0.15 s (cap 1.2 s per case).
