# Design note — Vibration Trend Classification and Onset Estimation

## Task

Classify each vibration series into `sustained_rise`, `step_stable`,
`spike_recovery`, `no_change` or `insufficient_data`, and estimate the
onset time of a change to within the bracket of the two active readings
around the true onset, widened by 4 days. Inputs are 4–30000 positive
readings over up to 3650 days, with uneven sampling, inactive periods
that log low floor readings or nothing, restart transients, recurring
operating levels, daily/weekly cycles, heavy-tail noise and isolated
glitches. Standard library only, deterministic, 1.2 s per case.

## Method

The solver works in **log space** throughout (vibration amplitudes are
multiplicative: baselines range over five orders of magnitude and the
interesting effects — a 22% step, a doubling, a 0.2 dex cycle — are
ratios, not absolute differences). Every summary is a median, never a
mean, because the noise is heavy-tailed and time-correlated.

1. **Floor split.** Active readings and inactive floor readings form
   two clusters separated by a large log gap. The split uses the
   largest log gap ≥ 0.12 dex, accepted when the lower side is a small
   cluster, when the two sides are time-interleaved (a floor block
   inside active data), or when the level ratio is ≥ 10× (a floor
   block at the start). A guard rejects the split when the sides are
   time-separated with a small ratio and similar sampling density —
   that signature is a genuine step, not a floor. A floor can be up
   to 80% of the readings.
2. **Glitch removal (trend use only).** A reading deviating > 0.30
   dex from the median of its neighbours on both sides, while the
   two sides agree within 0.15 dex, is a glitch; the first/last
   readings are checked one-sided against up to 3 neighbours with a
   MAD condition. Glitches still count for Rules A/B.
3. **Rules A/B first.** Fewer than 15 active readings, or an active
   span under 14 days, is `insufficient_data` regardless of shape.
4. **Window levels.** Daily medians first, then the median of daily
   medians in ~7.5-day windows (capped at 24 windows, so a 3650-day
   span gives ~152-day windows); sparse windows (< 3 daily medians)
   are merged with a neighbour. Daily medians prevent a dense burst
   of readings at the end from dominating a window.
5. **Two-pass baseline and departure.** Pass 1 baseline = median of
   the three lowest window levels; departure = first window after
   which the level never returns near baseline (requiring at least
   one window after it, so a lone elevated last window is not
   sustained) or the first strong single-window peak (> 0.12 dex
   above baseline). Pass 2 re-estimates the baseline from the
   pre-departure windows and re-derives the departure once. The
   departure threshold δ = max(0.06 dex, 3σ_daily/√median days per
   window) adapts to the noise, and a departure must exceed
   max(δ, 2.5× MAD of the pre-departure levels).
6. **Shape.** From the window levels: post-peak level back at
   baseline → spike; recovery fraction (peak−end)/(peak−baseline)
   > 0.5 → spike; a reading-level peak check (median of the five
   largest post-onset readings vs the window-level end, threshold
   0.45) catches a narrow spike diluted by window medians;
   otherwise a line fit over the post-onset windows in both log and
   raw space separates a sustained rise from a step (total rise
   > 0.08 dex and slope > 2× its standard error; with only two
   points, end-to-end difference > 0.08 dex). A peak level that
   recurs in two or more separated blocks of windows is a recurring
   operating level or a cycle peak, not a spike.
7. **Onset.**
   - *Rise*: a changepoint scan (flat pre + linear post, in raw and
     in log space, over window boundaries) with a walk-back
     refinement; a log/linear line crossing of the baseline when one
     fit is clearly better (log fit much better → accelerating rise;
     raw fit at least as good and the extrapolation short → linear
     rise); a reading-level log fit when there are too few windows
     for a scan; and a log-crossing fallback when there are < 8
     windows and the log fit is the better of the two.
   - *Step / spike*: a walk-back to the first run of elevated
     readings above a noise-adaptive threshold
     (10^max(0.06, 2σ_daily)), falling back to 1.15×, tolerating one
     low outlier inside the run (3 of the next 4 readings above
     threshold, spanning ≤ 10 days); the onset is the midpoint with
     the previous reading. A reading-level spike check (a run of
     ≥ 4 elevated readings spanning ≥ 3 days, peaking ≥ 1.4×
     baseline, recovering afterwards) handles spikes that leave no
     window departure.
8. **Confirmed-change gates.** A change needs ≥ 6 readings before
   the onset spanning ≥ 10 days and ≥ 7 readings at or after it
   spanning ≥ 14 days. Failing the post-onset gate is
   `insufficient_data`; failing the pre-onset gate falls through to
   Rule C / no change.
9. **Rule C.** A clear upward departure only at the very end with
   2–5 elevated readings (median > 1.20× baseline, last reading
   > 1.15× baseline, midpoint time condition < 7 days) is
   `insufficient_data`, unless the tail is a restart transient
   (last reading decayed below 1.15× baseline) or a return to an
   earlier high regime (tail median < 1.15× the max window level
   excluding the tail's own window) — then `no_change` — and an
   earlier confirmed change is classified as such.

## Assumptions

- Changes are multiplicative (log space is the right scale); a
  baseline that wiggles ±15% or drifts +7% is no change, while a
  22% step is a change — so the departure threshold must sit
  between the wiggle and the smallest real change, and it adapts to
  the measured noise.
- The inactive floor is separated from the active level by a large
  log gap; floor readings never bracket an onset.
- A spike recovers (at least partially) after its peak; a step
  stays at its new level; a rise keeps rising.
- The generator excludes ambiguous cases between Rule C and
  confirmation (6 post-onset readings, or post-onset spans of
  7 to < 14 days), so the solver does not need to resolve them.

## Limitations

- **Slow exponential rises** are the weakest point: onsets are
  systematically late by 5–12 days when the rise is slow and the
  windows are few (the log crossing / scan / walk-back all lag a
  slow exponential), and a rise with only 4 windows and a late onset
  can be missed entirely (labelled `no_change` or
  `insufficient_data`).
- **A spike with almost no recovery** (peak 1.7×, post level 1.6×
  baseline) is indistinguishable from a step and is labelled
  `step_stable`.
- **A single-window peak just below 0.12 dex** above a quiet
  baseline is not treated as a departure (deliberate: lowering the
  threshold creates false departures on cyclic baselines).
- **A 1.4× spike on a strongly cyclic baseline** (amplitude 0.2)
  is close to the cycle's own peak and can be missed; the recurring
  -peak check protects the other direction (cycle peaks are not
  called spikes).
- The solver assumes the input is well-formed JSON with the stated
  keys; malformed input is treated as no data (the checker then
  fails that case, rather than the solver crashing).

## Validation summary

- Public dev examples: 8/8 (kit reference checker).
- Curated synthetic suite: 35/35 (rises, steps, spikes, no-change
  with drift/cycle/duty-cycle/gap/sparse sampling, Rules A/B/C,
  tail transient, tail return, overshoot, late rise, 18% step,
  10⁵ baseline, n = 4, 30000-point case).
- Randomised stress suites: 92/100 across two 50-case batches
  (span 60–180 d, baseline 0.3–100, noise 0.03–0.10 dex, floor
  0–45%, cycle 0/0.12/0.2, irregular sampling with gaps, up to 4
  heavy-tail glitches). Remaining failures are the limitations
  above: rise onsets off by 6–17 days, two sparse 4-window rises,
  one near-unrecovered spike.
- Runtime: ~0.3 s for the 35-case suite; a 30000-point case is well
  under the 1.2 s cap.
