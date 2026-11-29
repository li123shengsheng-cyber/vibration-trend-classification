# Vibration Trend Classification and Onset Estimation

[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/li123shengsheng-cyber/vibration-trend-classification/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)
[![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/li123shengsheng-cyber/vibration-trend-classification/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)


Entry for the make.fun bounty
`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`.

## What it does

`main.py` (Python 3 stdlib only, no dependencies) reads one JSON line
per case from `MAKEFUN_INPUT_DIR` (default `/input`) and writes one
JSON line per case to `MAKEFUN_OUTPUT_DIR` (default `/output`), same
stem, `.out` suffix.

Input: `{"timestamps": [...], "values": [...]}` — elapsed days and
positive amplitudes.

Output: `{"label": ..., "onset_time": ...}` — `onset_time` is a number
inside the input time range for a change, otherwise `null`.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`,
`no_change`, `insufficient_data`.

## Method (all analysis in log space)

1. **Inactive readings** ("floor" values logged while the sensor is
   idle) are detected by a large log gap, by a value far below its
   neighbours, or by a long low run. They are removed from the series,
   but their timestamps still count for the insufficient-data rules.
2. **Isolated glitches** (one reading far from two agreeing neighbours)
   are dropped as values; their timestamps are kept.
3. **Two recurring operating levels** are aligned with a 2-means split
   on log values, guarded so a genuine trend is never mistaken for a
   level split (both clusters must recur across the whole span and
   neither may trend strongly over time).
4. A **quantile smoother** (rolling q0.65, window 11, then median
   filter 7) suppresses daily/weekly cycles and heavy-tailed noise
   while keeping steps and spikes of 3+ readings.
5. **Rules A/B/C** (fewer than 15 active readings, active span under
   14 days, or a clear departure only in the last 2–5 readings) return
   `insufficient_data`.
6. A genuine **multi-reading elevation that recovers** (found on a
   median-3 series, so short spikes are not smoothed away) is a
   `spike_recovery`; runs right after a floor block are restart
   transients, not spikes.
7. Otherwise a **two-constant least-squares split** finds a step and an
   **anchored linear post-fit** finds a rise; the better fit wins. A
   step whose post segment keeps drifting upward is reclassified as a
   rise. A step is rejected when the post level was already present
   earlier (flat, >=10 days, ending >=7 days before onset) with a dip
   in between — a return to an earlier regime, not a new step.
8. **Onset**: for a step, the first index near the split where the raw
   values cross the midpoint of the two levels; for a rise, the average
   of a two-line break time and a quadratic-anchored break time.

Deterministic: no randomness, no wall-clock, no environment-dependent
ordering. Two runs on the same input produce byte-identical output.

## Verification

Local dev run with the kit's scorer (`program/scorer/main.ts`):
**8/8 dev cases pass (100/100 dev points)** — dev-1
`sustained_rise` @ 41.27 (ref 42.09), dev-2 `no_change`, dev-3
`insufficient_data`, dev-4 `step_stable` @ 74.09 (ref 74.09), dev-5
`no_change`, dev-6 `step_stable` @ 50.99 (ref 50.99), dev-7
`spike_recovery` @ 38.71 (ref 38.99), dev-8 `no_change`.

Also stress-tested on 240 synthetic cases (all five labels, with floor
blocks, glitches, restart transients, bimodal operating levels, cycles,
AR noise and irregular sampling): 180/240, with strong scores on
`no_change` (55/60) and `insufficient_data` (73/90).

## License

MIT — see `LICENSE`.
