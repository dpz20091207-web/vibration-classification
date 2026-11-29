# Vibration Trend Classification and Onset Estimation

[![make.fun](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/dpz20091207-web/vibration-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/dpz20091207-web/vibration-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

A Python 3.13 stdlib-only classifier for vibration amplitude time series. Given timestamps and amplitudes, it labels the trend (`sustained_rise`, `step_stable`, `spike_recovery`, `no_change`, `insufficient_data`) and estimates the onset time of the change. It separates inactive floor readings from active readings, works in log space with a windowed median profile, and requires confirmed-change evidence (enough readings spanning enough days before and after onset) before reporting a change.

Entry for the [make.fun bounty](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08).

## Run

```sh
MAKEFUN_INPUT_DIR=/path/to/inputs MAKEFUN_OUTPUT_DIR=/path/to/outputs python3 main.py
```

Reads one UTF-8 JSON line per `.in` file (`timestamps` and `values`) from `MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line per `.out` file (`label`, `onset_time`) to `MAKEFUN_OUTPUT_DIR` (default `/output`).

## License

MIT. See [LICENSE](LICENSE).

---
Optional: earn referral rewards, a second way to make money — [join make.fun with my referral link](https://make.fun/r/2mtm2bhn).
