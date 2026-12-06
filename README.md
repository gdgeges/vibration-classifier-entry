# Vibration Trend Classification - make.fun entry

[![Competition](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![Rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/gdgeges/vibration-classifier-entry/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/gdgeges/vibration-classifier-entry/rank.svg)
[![Reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/gdgeges/vibration-classifier-entry/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/gdgeges/vibration-classifier-entry/reward.svg)

Entry for the make.fun bounty [Vibration Trend Classification and Onset Estimation](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).

## What it does

`main.py` reads every `<id>.in` file in `MAKEFUN_INPUT_DIR` (default `/input`). Each file holds one JSON line with `timestamps` and `values`: an irregularly sampled vibration series. For each case it writes `<id>.out` to `MAKEFUN_OUTPUT_DIR` (default `/output`) with one JSON line:

```json
{"label": "step_stable", "onset_time": 74.088}
```

Labels: `sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`. `onset_time` is the estimated start of the change, or `null` when there is no change.

## How it works

- log10 transform, then an exhaustive 1-D two-way split separates inactive floor readings from active ones, with density and coverage guards so a genuine low regime is never mistaken for the floor.
- Active readings are cleaned of isolated glitches; the brief's insufficient-data rules (few readings, short span, short confirmed tail) are applied before any shape judgement.
- Prefix-sum segment scans propose step, rise and spike candidates; each candidate must pass robust verification (quantile shift, persistence, recovery test, restart-transient rejection) and the brief's confirmation thresholds before it is reported.
- Onset for a rise is the median of an ensemble of honest estimators (level-crossing back-projection, hockey-stick fits, a gated power-shape fit); for a step it is the start of the transition walk-back; for a spike it is the leading edge of the first over-threshold reading.

Pure Python 3.13 standard library (`json`, `math`, `os`, `sys`). Deterministic: the same input always produces byte-identical output.

## License

MIT - see `LICENSE`.
