# Vibration Trend Classification and Onset Estimation

A solver for the make.fun competition
`u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08`.

`main.py` (Python 3.13, standard library only) reads `.in` files
(UTF-8 JSON line, keys `timestamps` and `values`) from
`MAKEFUN_INPUT_DIR` (default `/input`) and writes same-stem `.out`
files (UTF-8 JSON line, keys `label` and `onset_time`) to
`MAKEFUN_OUTPUT_DIR` (default `/output`). Output is deterministic:
pure stdlib, sorted iteration, onset rounded to 4 decimals.

Labels: `sustained_rise`, `step_stable`, `spike_recovery`,
`no_change`, `insufficient_data`.

## Algorithm (see `DOSSIER.md` for the full design note)

1. **Separate inactive (floor) readings from active readings.**
   In log space, find the largest gap (≥ 0.12 dex) between sorted
   values; the lower side is the floor when it is a small cluster, or
   when the two sides are time-interleaved, or when the level ratio is
   ≥ 10×. A guard rejects the split when the sides are time-separated
   with a small ratio and similar sampling density (that is a genuine
   step, not a floor).
2. **Remove isolated glitches** (a reading deviating > 0.30 dex from
   the median of its neighbours on both sides while the sides agree),
   including one-sided checks for the first/last readings, for trend
   use only. Glitches still count for the Rule A/B insufficient-data
   checks.
3. **Rules A/B**: fewer than 15 active readings, or an active span
   under 14 days, is `insufficient_data`, regardless of shape.
4. **Window levels**: daily medians first (so a dense burst of
   readings cannot dominate), then the median of daily medians in
   ~7.5-day windows (capped at 24 windows). Sparse windows are merged
   with a neighbour.
5. **Two-pass baseline**: the baseline is the median of the three
   lowest window levels, then the median of the pre-departure levels;
   the departure is the first window after which the level never
   returns near baseline, or the first strong single-window peak.
   The departure threshold adapts to the noise of the daily medians.
6. **Shape** from the window levels: the post-peak level back at
   baseline, or a recovery fraction above 0.5, is a spike; a
   reading-level peak check (median of the five largest post-onset
   readings) catches a narrow spike diluted by window medians;
   otherwise a line fit over the post-onset windows (in log and raw
   space) separates a sustained rise from a step. A peak level that
   recurs in separated windows is a recurring operating level or a
   cycle peak, not a spike.
7. **Onset**:
   - *Rise*: a changepoint scan (flat pre + linear post, raw and log
     space) with a walk-back refinement, plus a log/linear line
     crossing of the baseline when one fit is clearly better; a
     reading-level log fit is used when there are too few windows
     for a scan.
   - *Step / spike*: a walk-back to the first run of elevated
     readings above a noise-adaptive threshold, tolerating one low
     outlier, with the onset at the midpoint with the previous
     reading. A reading-level spike check handles spikes that leave
     no window departure.
8. **Confirmed-change gates**: a change needs ≥ 6 readings before the
   onset spanning ≥ 10 days and ≥ 7 readings at or after it spanning
   ≥ 14 days; failing the post-onset gate is `insufficient_data`,
   failing the pre-onset gate falls through to Rule C / no change.
9. **Rule C**: a clear upward departure only at the very end with
   2–5 elevated readings is `insufficient_data`, unless the tail is
   a restart transient or a return to an earlier high regime (then
   `no_change`), and an earlier confirmed change is classified as
   such.

## Validation

- Public dev examples: **8/8** (checked with the kit's reference
  checker; dev-1 onset exactly 42.0869, dev-6 and dev-7 inside the
  ±4-day bracket tolerance).
- Curated synthetic suite: **35/35** (linear/exponential/two-stage/
  slow rises, abrupt/big/ramp/gap steps, full/partial/short spikes,
  no-change with drift/cycle/duty-cycle/gap/sparse sampling, Rules
  A/B/C, tail transient, tail return to an earlier high regime,
  step with overshoot, late rise, 18% step, 10⁵ baseline step,
  n = 4 minimum, 30000-point case).
- Randomised stress suites: **92/100** (two batches of 50, randomised
  span 60–180 days, baseline 0.3–100, noise 0.03–0.10 dex, floor
  fraction 0–0.45, cycle 0/0.12/0.2, irregular sampling with gaps,
  up to 4 heavy-tail glitches). The remaining failures are all
  exponential/linear-rise onsets off by 6–17 days, plus two sparse
  rises with only 4 windows and one spike whose recovery is so weak
  it is indistinguishable from a step.
- Runtime: the 35-case suite runs in ~0.3 s total; a 30000-point case
  is well under the 1.2 s per-case cap.
