[![make.fun · u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) [![rank](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/jrflasher/makefun-vibration/rank.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08) [![reward](https://make.fun/badge/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08/jrflasher/makefun-vibration/reward.svg)](https://make.fun/bounty/u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08?utm_source=github&utm_medium=readme&utm_campaign=u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08)

# Vibration Trend Classification and Onset Estimation

Entry for the make.fun bounty
`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`.

`main.py` (Python 3.13, standard library only) reads one JSON line
`{"timestamps": [...], "values": [...]}` per `.in` file from
`MAKEFUN_INPUT_DIR` (default `/input`) and writes one JSON line
`{"label": ..., "onset_time": ...}` per matching `.out` file to
`MAKEFUN_OUTPUT_DIR` (default `/output`), using the same stem.

## Method (all analysis in log10 space)

1. **Floor filter.** Inactive periods log low "floor" readings. The
   largest gap (>= 0.15 dex) in the sorted log-values separates the floor
   cluster; a leading low block is undone when it is really a pre-step
   plateau (local level gap < 0.9 dex with a long high part after it).
   Floor readings are excluded from the active set (rules A/B count
   active readings only).
2. **Rules A/B.** Fewer than 15 active readings, or an active span under
   14 days, gives `insufficient_data`.
3. **Baseline and noise.** Baseline is a trimmed median of the first
   readings. Noise combines a median first-difference sigma with a
   trimmed MAD sigma. A trailing median (window 5) smooths the series
   while ignoring isolated glitches.
4. **Departure.** A level departure (smoothed series above baseline +
   `max(0.06, 3*sigma)`) or a raw reading confirmed by later raw
   readings. Early transients are skipped and the scan resumes.
5. **Rule C.** A tail-only departure with 2-5 elevated readings whose
   last-minus-midpoint time is under 7 days gives `insufficient_data`,
   unless the elevation recovers (then it is a spike/transient).
6. **Shape.** A tail returning to baseline with a clear peak is
   `spike_recovery`; a post-onset slope that keeps climbing is
   `sustained_rise`; otherwise `step_stable`. Onset is the earlier of a
   full-series two-line breakpoint and the departure for steps, and a
   continuous hinge (slope-change) fit for rises when the departure
   clearly lags.
7. **Confirmation.** A change needs >= 6 pre-onset readings spanning
   >= 10 days and >= 7 post-onset readings spanning >= 14 days,
   otherwise `insufficient_data`.

## Verification

- 8/8 public dev examples pass the kit's reference checker
  (`node examples/reference/checker/main.ts`).
- Deterministic (identical output bytes on repeated runs) and fast:
  a 30,000-reading series classifies in ~0.3 s (limit 1.2 s).
