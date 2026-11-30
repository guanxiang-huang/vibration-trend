"""Vibration trend classification and onset estimation.

Reads .in files (JSON lines with "timestamps" and "values") from
MAKEFUN_INPUT_DIR (default /input) and writes .out files (JSON lines with
"label" and "onset_time") to MAKEFUN_OUTPUT_DIR (default /output).

Standard library only. Deterministic: no randomness, no wall-clock, no
network, no files outside the input directory.

Method (see DOSSIER.md for the full design note):
  1. Split off low "inactive floor" readings in log space (largest log gap
     below the bulk, with guards so a genuine step is never mistaken for a
     floor), keeping glitches as active timestamps for rules A/B.
  2. Remove isolated single-reading glitches (a reading far from both its
     neighbours while the neighbours agree) for trend estimation only.
  3. Rules A/B on the active readings (count < 15, or span < 14 days).
  4. Robust window levels: daily medians first (so a dense burst at the
     end cannot dominate a window), then the median of the daily medians
     in ~7.5-day windows, sparse windows merged with a neighbour so every
     window holds at least 4 active readings.  The baseline is first the
     median of the three lowest window levels; the departure is the first
     window after which the level never returns near baseline (or a
     strong single-window peak, for spikes); the baseline is then
     re-estimated as the median of the pre-departure windows and the
     departure re-derived once.
  5. Shape from the window levels: recovered end -> spike_recovery;
     partial recovery -> spike_recovery; otherwise a line fit over the
     post-onset levels separates sustained_rise (significant positive
     slope, large total rise) from step_stable.
  6. Onset: for a rise, the post-onset line (fitted in raw space or log
     space, whichever fits better) extrapolated back to the baseline;
     for a step or spike, a confirmed-run walk-back to the last baseline
     reading.
  7. Rule C: a clear upward departure confined to the last 2-5 active
     readings, with the last active time less than 7 days after the
     midpoint between the last pre-departure and first tail reading,
     is insufficient_data (unless it is a restart transient, a return
     to an earlier high regime, or a lone glitch).
"""

import json
import math
import os

LOG10 = math.log10


def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return None
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def mad_sigma(xs, centre):
    """Robust sigma of xs around centre (1.4826 * MAD), 0 when degenerate."""
    if not xs:
        return 0.0
    devs = sorted(abs(x - centre) for x in xs)
    n = len(devs)
    m = devs[n // 2] if n % 2 else 0.5 * (devs[n // 2 - 1] + devs[n // 2])
    return 1.4826 * m


def linfit(xs, ys):
    """Least-squares line; returns (slope, intercept, rel_rms or None)."""
    m = len(xs)
    if m < 2:
        return None
    mx = sum(xs) / m
    my = sum(ys) / m
    den = sum((x - mx) ** 2 for x in xs)
    if den <= 0:
        return None
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / den
    inter = my - slope * mx
    if m >= 3:
        ss = sum((y - (inter + slope * x)) ** 2 for x, y in zip(xs, ys))
        rms = math.sqrt(ss / (m - 2)) if m > 2 else 0.0
        se = math.sqrt(ss / (m - 2) / den) if m > 2 and ss > 0 else 0.0
    else:
        rms = 0.0
        se = 0.0
    return slope, inter, rms, se


# ---------------------------------------------------------------- floor split

def split_floor(t, v):
    """Return a boolean list: True for active readings.

    The floor is the lowest value cluster, separated from the bulk by a
    clear gap in log space.  We take the largest qualifying gap; a gap
    qualifies when it is at least 0.12 dex, its lower side holds at least
    two readings, and the lower side's maximum is at most half the upper
    side's median.  A gap is rejected as a floor split when the two sides
    are time-separated, close in level (under 10x) and sampled at similar
    density, which is the signature of a genuine step rather than a floor.
    """
    n = len(v)
    active = [True] * n
    if n < 4:
        return active
    lv = [LOG10(x) if x > 0 else -30.0 for x in v]
    order = sorted(range(n), key=lambda i: (lv[i], t[i]))
    sv = [lv[i] for i in order]
    p60 = sv[int(0.6 * (n - 1))]
    span_all = t[-1] - t[0]
    cands = []
    for i in range(n - 1):
        gap = sv[i + 1] - sv[i]
        if gap < 0.12:
            continue
        lo_idx = order[: i + 1]
        hi_idx = order[i + 1:]
        if len(lo_idx) < 2 or len(hi_idx) < 2:
            continue
        lo_max = v[order[i]]
        hi_med = median([v[j] for j in hi_idx])
        if hi_med is None or lo_max > 0.5 * hi_med:
            continue
        lo_t = [t[j] for j in lo_idx]
        hi_t = [t[j] for j in hi_idx]
        overlap = min(max(lo_t), max(hi_t)) - max(min(lo_t), min(hi_t))
        interleaved = overlap >= 0.2 * span_all if span_all > 0 else False
        ratio = hi_med / lo_max if lo_max > 0 else 1e9
        # A gap above the 60th percentile is still a floor split when the
        # two sides are interleaved in time (a floor can be most of the
        # readings), or when the lower side is at most a tenth of the
        # upper median (a floor sits far below the active level, while
        # a genuine step is usually much closer); a genuine step is
        # time-separated, so the percentile cap still guards that case.
        if sv[i] < p60 or interleaved or ratio >= 10.0:
            cands.append((gap, i))
    cands.sort(key=lambda c: (-c[0], c[1]))
    for _gap, i in cands:
        lo_idx = order[: i + 1]
        hi_idx = order[i + 1:]
        if len(lo_idx) < 2 or len(hi_idx) < 2:
            continue
        lo_max = v[order[i]]
        hi_med = median([v[j] for j in hi_idx])
        if hi_med is None or lo_max > 0.5 * hi_med:
            continue
        ratio = hi_med / lo_max if lo_max > 0 else 1e9
        lo_t = [t[j] for j in lo_idx]
        hi_t = [t[j] for j in hi_idx]
        lo_span = max(lo_t) - min(lo_t)
        hi_span = max(hi_t) - min(hi_t)
        overlap = min(max(lo_t), max(hi_t)) - max(min(lo_t), min(hi_t))
        separated = overlap < 0.2 * span_all if span_all > 0 else False
        if separated and ratio < 10.0:
            dens_lo = len(lo_idx) / lo_span if lo_span > 0 else 1e9
            dens_hi = len(hi_idx) / hi_span if hi_span > 0 else 1e9
            dr = max(dens_lo, dens_hi) / max(min(dens_lo, dens_hi), 1e-12)
            if dr < 4.0:
                continue  # looks like a step, not a floor
        for j in lo_idx:
            active[j] = False
        return active
    return active


# ---------------------------------------------------------------- glitches

def remove_glitches(t, v, lv):
    """Drop isolated single-reading glitches (trend use only).

    A reading is a glitch when it deviates from the median of its two
    active neighbours on each side by more than 0.30 dex on both sides,
    while the two sides agree with each other within 0.15 dex.  A real
    step or spike onset agrees with one side, so it survives.
    """
    n = len(v)
    keep = [True] * n
    if n < 5:
        return keep
    for i in range(n):
        lo = [lv[j] for j in range(max(0, i - 2), i)]
        hi = [lv[j] for j in range(i + 1, min(n, i + 3))]
        if len(lo) < 1 or len(hi) < 1:
            # boundary reading: compare with up to three neighbours on
            # the one available side; a lone glitch at the very start
            # or end otherwise survives and lifts the last window and
            # the rule-C tail
            side = lo if len(hi) < 1 else hi
            side = side[-3:] if len(hi) < 1 else side[:3]
            if len(side) < 2:
                continue
            m = median(side)
            if abs(lv[i] - m) > 0.30 and mad_sigma(side, m) < 0.15:
                keep[i] = False
            continue
        mlo = median(lo)
        mhi = median(hi)
        if abs(mlo - mhi) > 0.15:
            continue
        if abs(lv[i] - mlo) > 0.30 and abs(lv[i] - mhi) > 0.30:
            keep[i] = False
    return keep


# ---------------------------------------------------------------- windows

def window_levels(t, lv):
    """Two-stage window levels: daily medians, then the median of the
    daily medians in ~7.5-day windows; sparse windows merged with a
    neighbour.  Returns (lo_edges, centres, levels, counts) with levels
    in log space and counts in readings."""
    n = len(t)
    if n == 0:
        return [], [], [], [], [], 0.05
    span = t[-1] - t[0]
    if span <= 0:
        return [t[0]], [t[0]], [median(lv)], [n], [1], 0.05
    # daily medians (1-day bins)
    days = []
    i = 0
    while i < n:
        j = i
        vals = []
        base = math.floor(t[i])
        while j < n and math.floor(t[j]) == base:
            vals.append(lv[j])
            j += 1
        days.append((t[i], median(vals), len(vals)))
        i = j
    nw = int(round(span / 7.5))
    nw = max(6, min(24, nw))
    width = span / nw
    wins = []  # [lo, hi, [daily levels], reading count]
    di = 0
    for w in range(nw):
        lo = t[0] + w * width
        hi = lo + width if w < nw - 1 else t[-1] + 1e-9
        dvals = []
        cnt = 0
        while di < len(days) and days[di][0] < hi:
            dvals.append(days[di][1])
            cnt += days[di][2]
            di += 1
        wins.append([lo, hi, dvals, cnt])
    while len(wins) > 3 and any(len(w[2]) < 3 for w in wins):
        k = min(range(len(wins)), key=lambda i: len(wins[i][2]))
        if len(wins[k][2]) >= 3:
            break
        if k == 0:
            nb = 1
        elif k == len(wins) - 1:
            nb = k - 1
        else:
            nb = k - 1 if len(wins[k - 1][2]) <= len(wins[k + 1][2]) else k + 1
        a, b = (k, nb) if k < nb else (nb, k)
        wins[a][1] = wins[b][1]
        wins[a][2] = wins[a][2] + wins[b][2]
        wins[a][3] += wins[b][3]
        del wins[b]
    los, centres, levels, counts = [], [], [], []
    ndays = []
    res = []
    for lo, hi, dvals, cnt in wins:
        if not dvals:
            continue
        los.append(lo)
        centres.append(0.5 * (lo + min(hi, t[-1])))
        lv_w = median(dvals)
        levels.append(lv_w)
        counts.append(cnt)
        ndays.append(len(dvals))
        res.extend(d - lv_w for d in dvals)
    sigma_daily = mad_sigma(res, 0.0) if res else 0.05
    return los, centres, levels, counts, ndays, sigma_daily


# ---------------------------------------------------------------- onset

def walkback_onset(tc, vc, b0, thresh_factor, start_idx=0, end_idx=None):
    """First run of elevated readings above b0*thresh_factor, confirmed
    by the median of the next 5 also being above it; onset is the
    midpoint with the previous reading.  One low outlier inside the run
    is tolerated (3 of the next 4 readings above the threshold), so a
    single heavy-tail dip does not push the onset past the transition.
    The three readings that confirm the run must span at most 10 days:
    with sparse sampling a run of isolated glitches can look like three
    consecutive active readings while being weeks apart in time.
    Returns None when no such run exists in [start_idx, end_idx]."""
    n = len(vc)
    if end_idx is None:
        end_idx = n - 1
    thr = b0 * thresh_factor
    for j in range(max(0, start_idx), min(n - 2, end_idx + 1)):
        if vc[j] <= thr:
            continue
        above = [m for m in range(j, min(j + 4, n)) if vc[m] > thr]
        if len(above) < 3:
            continue
        if tc[above[2]] - tc[above[0]] > 10.0:
            continue
        if median(vc[j:j + 5]) > thr:
            if j == 0:
                return tc[0]
            return 0.5 * (tc[j - 1] + tc[j])
    return None


def window_scan_tau(los, centres, levels, use_log=False):
    """Changepoint scan over window boundaries (flat before, linear
    after).  In raw space when use_log is False, in log space when True.
    Returns (tau, log_sse, j): the lo edge of the first post-onset
    window, the fit's residual sum of squares measured in log space
    (so the two spaces can be compared on the same scale), and the
    changepoint window index.  At least three windows on each side."""
    raw = [10.0 ** l for l in levels]
    m = len(raw)
    if m < 6:
        return None, None, None
    ys = levels if use_log else raw
    best = None
    best_j = None
    for j in range(3, m - 2):
        pre = ys[:j]
        m0 = sum(pre) / len(pre)
        sse_log = sum((math.log10(y) - math.log10(m0)) ** 2 for y in pre) if not use_log else sum((y - m0) ** 2 for y in pre)
        fit = linfit(centres[j:], ys[j:])
        if fit is None:
            continue
        sl, ic, _rms, _se = fit
        for x, y in zip(centres[j:], ys[j:]):
            pred = ic + sl * x
            if use_log:
                sse_log += (y - pred) ** 2
            else:
                if pred <= 0:
                    sse_log = 1e18
                    break
                sse_log += (math.log10(y) - math.log10(pred)) ** 2
        if best is None or sse_log < best:
            best = sse_log
            best_j = j
    if best_j is None:
        return None, None, None
    return los[best_j], best, best_j


def rise_test(post_c, post):
    """True when the post-onset window levels rise significantly.

    With at least three points, a line fit is tried in both log space
    and raw space; either may show the rise (a linear rise is straight
    in raw space, an accelerating one in log space).  A fit counts when
    its slope exceeds twice its standard error and its total rise
    exceeds 0.08 dex.  With only two points, the end-to-end difference
    is used."""
    if len(post) < 2:
        return False
    if len(post) == 2:
        return post[-1] - post[0] > 0.08
    for ys, is_log in ((post, True), ([10.0 ** l for l in post], False)):
        fit = linfit(post_c, ys)
        if fit is None:
            continue
        slope, ic, _rms, se = fit
        if slope <= 0 or slope <= 2.0 * se:
            continue
        if is_log:
            total = slope * (post_c[-1] - post_c[0])
        else:
            p0 = ic + slope * post_c[0]
            p1 = ic + slope * post_c[-1]
            if p0 <= 0 or p1 <= 0:
                continue
            total = math.log10(p1 / p0)
        if total > 0.08:
            return True
    return False


def rise_onset(tc, vc, los, centres, levels, b0_log, b0, k, width):
    """Onset of a sustained rise.

    An accelerating (log-linear) rise is recognised when the log-space
    line fits the post-onset windows far better than the raw-space line
    (residuals compared in log space); its onset is the log line's
    crossing of the baseline.  Otherwise the onset is the window-level
    changepoint, refined by a walk-back within one window width.
    Returns None when nothing can be estimated."""
    idx = list(range(k + 2, len(centres))) if len(centres) - (k + 2) >= 3 else list(range(k + 1, len(centres)))
    if len(idx) >= 3:
        xs = [centres[i] for i in idx]
        yl = [levels[i] for i in idx]
        yr = [10.0 ** l for l in yl]
        fl = linfit(xs, yl)
        fr = linfit(xs, yr)
        if fl is not None and fr is not None and fr[0] > 0:
            rlog = math.sqrt(sum((y - (fl[1] + fl[0] * x)) ** 2 for x, y in zip(xs, yl)) / max(1, len(xs) - 2))
            ss = 0.0
            for x, y in zip(xs, yr):
                pred = fr[1] + fr[0] * x
                if pred <= 0:
                    ss = 1e18
                    break
                ss += (math.log10(y) - math.log10(pred)) ** 2
            rraw = math.sqrt(ss / max(1, len(xs) - 2))
            if fl[0] > 0.001 and rlog < 0.35 * rraw:
                return (b0_log - fl[1]) / fl[0]
            if len(centres) < 8 and fl[0] > 0.001 and rlog < rraw:
                # with few windows the changepoint scan is poorly
                # constrained (it needs three pre-onset windows, so it
                # cannot find an early onset at all); when the log fit
                # is the better of the two, its crossing is the more
                # informative onset
                return (b0_log - fl[1]) / fl[0]
            if rraw < 0.02 and rlog > 0.7 * rraw:
                # The post-onset levels are nearly exactly linear in raw
                # space AND the raw fit is at least as good as the log
                # fit, so the raw line's crossing of the baseline is
                # exact; the window changepoint would only quantise it
                # to a (possibly very wide) window boundary.  Without
                # the rlog condition an exponential rise whose raw fit
                # happens to look linear over a short range would take
                # the raw crossing and land late.  Only trust the
                # crossing when the extrapolation back from the fit
                # range is short relative to the fit's own span, since
                # a long extrapolation amplifies small slope errors.
                raw_x = (b0 - fr[1]) / fr[0]
                if xs[0] - raw_x < 0.5 * (xs[-1] - xs[0]):
                    return raw_x
    tau_raw, sse_raw, j_raw = window_scan_tau(los, centres, levels, use_log=False)
    tau_log, sse_log, j_log = window_scan_tau(los, centres, levels, use_log=True)
    # pick the space whose changepoint model fits better in log space:
    # a linear rise is straight in raw space, an accelerating one in
    # log space; the raw scan alone is a poor model for an exponential
    # rise and lands far too late.  The log scan is only trusted when
    # it fits clearly better (at least 40% lower SSE): when the two
    # models are close the raw scan is the safer default, since a
    # linear rise's log levels are concave and a log scan can land on
    # an early wiggle instead of the true onset.
    tau = None
    use_log_scan = False
    if tau_raw is not None and tau_log is not None:
        if sse_log < 0.6 * sse_raw:
            tau = tau_log
            use_log_scan = True
        else:
            tau = tau_raw
    elif tau_raw is not None:
        tau = tau_raw
    elif tau_log is not None:
        tau = tau_log
        use_log_scan = True
    if tau is None:
        # too few windows for a scan: fit the log of the readings
        # after the departure window and cross it with the baseline
        xs = [tc[i] for i in range(len(tc)) if tc[i] >= los[k]]
        ys = [math.log10(vc[i]) for i in range(len(tc)) if tc[i] >= los[k]]
        if len(xs) >= 5:
            fit = linfit(xs, ys)
            if fit is not None and fit[0] > 0.001:
                return (b0_log - fit[1]) / fit[0]
        return None
    if use_log_scan and j_log is not None:
        # the log scan's own post-onset line, crossed with the
        # baseline, is a sharper onset than the scan boundary or a
        # walk-back: a slow exponential takes days to rise 15% above
        # baseline, so the walk-back's 1.15x crossing lands late
        fit = linfit(centres[j_log:], levels[j_log:])
        if fit is not None and fit[0] > 0.001:
            cross = (b0_log - fit[1]) / fit[0]
            if tau - width <= cross <= tau + width:
                return cross
    # refine with a walk-back inside one window width of the scan; the
    # walk-back is only accepted when it lands at or before the scan
    # boundary (a steep rise crosses 1.15x baseline just after onset,
    # so the walk-back refines the onset earlier; a slow rise crosses
    # it much later, so the scan boundary is the better estimate)
    lo_i = next((i for i in range(len(tc)) if tc[i] >= tau - width), 0)
    hi_i = next((i for i in range(len(tc) - 1, -1, -1) if tc[i] <= tau + width), len(tc) - 1)
    w = walkback_onset(tc, vc, b0, 1.15, start_idx=lo_i, end_idx=hi_i)
    if w is not None and tau - width <= w <= tau:
        return w
    return tau


def spike_run(tc, vc, b0):
    """Reading-level spike: a run of elevated readings (rolling median
    above baseline + 0.10 dex) with at least 4 elevated readings spanning
    at least 3 days, peaking at least 1.5x baseline, and recovering
    afterwards.  Returns (onset, first_run_index) or None.  This catches
    short spikes that a 7.5-day window level dilutes away."""
    n = len(tc)
    if n < 10 or b0 <= 0:
        return None
    b0_log = math.log10(b0)
    # rolling median of 3 (log space), centred
    sm = []
    for i in range(n):
        vals = [math.log10(vc[j]) for j in range(max(0, i - 1), min(n, i + 2))]
        sm.append(median(vals))
    elev = [s > b0_log + 0.10 for s in sm]
    i = 0
    while i < n:
        if not elev[i]:
            i += 1
            continue
        j = i
        gap = 0
        last = i
        while j < n:
            if elev[j]:
                last = j
                gap = 0
            else:
                gap += 1
                if gap > 2:
                    break
            j += 1
        run = [x for x in range(i, last + 1) if elev[x]]
        span = tc[last] - tc[i] if last > i else 0.0
        peak = max(vc[x] for x in run) / b0 if run else 0.0
        if len(run) >= 4 and span >= 3.0 and peak >= 1.4:
            # recovery: the median of the next 7 readings back near baseline
            nxt = vc[last + 1:last + 8]
            if nxt and median(nxt) < b0 * 1.25:
                onset = walkback_onset(tc, vc, b0, 1.15, start_idx=max(0, i - 3), end_idx=last)
                if onset is None:
                    onset = 0.5 * (tc[i - 1] + tc[i]) if i > 0 else tc[0]
                return onset, i
        i = last + 1
    return None


def recurring_peak(levels, b0_log, peak_log):
    """True when the peak level recurs in two or more separated blocks
    of windows: a recurring operating level or a cycle peak, not a
    single spike.  A window counts as elevated when it is at least
    halfway (in log space) from the baseline to the peak; blocks are
    runs of consecutive elevated windows."""
    if not levels or peak_log <= b0_log:
        return False
    thr = b0_log + 0.5 * (peak_log - b0_log)
    blocks = 0
    prev = False
    for l in levels:
        cur = l > thr
        if cur and not prev:
            blocks += 1
        prev = cur
    return blocks >= 2


def try_spike_run(ta, tc, vc, b0, levels=None, b0_log=None):
    """Reading-level spike with the confirmed-change gates applied.
    Returns ("spike_recovery", onset) or None."""
    found = spike_run(tc, vc, b0)
    if found is None:
        return None
    if levels is not None and b0_log is not None:
        peak_log = max(levels) if levels else b0_log
        if recurring_peak(levels, b0_log, peak_log):
            return None
    onset, _i = found
    pre = [x for x in ta if x < onset]
    post = [x for x in ta if x >= onset]
    ok_pre = len(pre) >= 6 and len(pre) > 1 and pre[-1] - pre[0] >= 10.0
    ok_post = len(post) >= 7 and len(post) > 1 and post[-1] - post[0] >= 14.0
    if not (ok_pre and ok_post):
        return None
    return "spike_recovery", onset


# ---------------------------------------------------------------- classify

def find_departure(levels, b0_log, delta):
    """First window after which the level never returns near baseline
    (sustained), or the first strong single-window peak (spike).
    Returns the window index or None."""
    k_sust = None
    for w in range(len(levels) - 1):
        # at least one window after w must stay elevated: a lone
        # elevated last window sustains nothing, it is just one window
        if min(levels[w:]) > b0_log + delta / 2.0:
            k_sust = w
            break
    k_spike = None
    for w in range(len(levels)):
        if levels[w] > b0_log + 0.12:
            k_spike = w
            break
    if k_sust is None:
        return k_spike
    if k_spike is None:
        return k_sust
    return min(k_sust, k_spike)


def classify(t, v):
    n = len(t)
    if n == 0:
        return "insufficient_data", None
    lv = [LOG10(x) if x > 0 else -30.0 for x in v]

    active = split_floor(t, v)
    ta = [t[i] for i in range(n) if active[i]]
    va = [v[i] for i in range(n) if active[i]]
    la = [lv[i] for i in range(n) if active[i]]

    # Rules A / B on the full active set (glitches count, floor excluded).
    if len(ta) < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14.0:
        return "insufficient_data", None

    keep = remove_glitches(ta, va, la)
    tc = [ta[i] for i in range(len(ta)) if keep[i]]
    vc = [va[i] for i in range(len(va)) if keep[i]]
    lc = [la[i] for i in range(len(la)) if keep[i]]
    if len(tc) < 15:
        tc, vc, lc = ta, va, la

    los, centres, levels, counts, ndays, sigma_daily = window_levels(tc, lc)
    if len(levels) < 3:
        return "no_change", None
    span = tc[-1] - tc[0]
    width = span / max(len(centres), 1)

    # departure threshold from the noise of daily medians
    sigma = sigma_daily if sigma_daily > 0 else 0.02
    med_days = median(ndays) or 4
    delta = max(0.06, 3.0 * sigma / math.sqrt(med_days))

    # pass 1: baseline from the three lowest windows
    b0_log = median(sorted(levels)[:3])
    k = find_departure(levels, b0_log, delta)
    if k is None:
        got = try_spike_run(ta, tc, vc, 10.0 ** b0_log, levels, b0_log)
        if got is not None:
            return got
        return rule_c_or_no_change(ta, va, tc, vc, 10.0 ** b0_log, levels)
    # pass 2: baseline from the pre-departure windows, re-derive k once
    if k >= 2:
        b0_log = median(levels[:k])
        k2 = find_departure(levels, b0_log, delta)
        if k2 is not None:
            k = k2
    b0 = 10.0 ** b0_log

    pre_levels = levels[:k] if k >= 2 else levels[:1]
    sig = mad_sigma(pre_levels, median(pre_levels)) if len(pre_levels) >= 2 else 0.0
    peak_idx = k + max(range(len(levels) - k), key=lambda i: levels[k + i])
    peak = levels[peak_idx]
    after = levels[peak_idx + 1:]
    end = median(after) if after else levels[-1]
    need = max(delta, 2.5 * sig)
    if peak - b0_log <= need:
        got = try_spike_run(ta, tc, vc, b0, levels, b0_log)
        if got is not None:
            return got
        return rule_c_or_no_change(ta, va, tc, vc, b0, levels)

    if end - b0_log <= delta:
        label = "spike_recovery"
    elif (peak - end) / max(peak - b0_log, 1e-9) > 0.5:
        label = "spike_recovery"
    else:
        # A partial recovery can leave the window levels high while the
        # readings still fall well back from their peak: a window median
        # dilutes a narrow peak, so compare a reading-level peak (the
        # median of the five largest post-onset readings, robust to a
        # single heavy-tail reading) with the window-level post-spike
        # level.
        label = "step_stable"
        post_vals = [vc[i] for i in range(len(tc)) if tc[i] >= los[k]]
        if len(post_vals) >= 5:
            top = sorted(post_vals)[-5:]
            peak_read = median(top)
            end_level = 10.0 ** end
            if peak_read > b0 and peak_read > end_level:
                rec = (peak_read - end_level) / (peak_read - b0)
                if rec > 0.45:
                    label = "spike_recovery"
        if label == "step_stable":
            # With fewer than three post-onset windows after k+1, use
            # the k: slice so the line fit has enough points to see a
            # gradual rise (the transitional window is included, but
            # its partial elevation makes a step's fit noisy, not
            # linear, so the slope test still rejects steps).
            if len(levels) - (k + 1) < 3:
                post = levels[k:]
                post_c = centres[k:]
            else:
                post = levels[k + 2:] if len(levels) - (k + 2) >= 4 else levels[k + 1:]
                post_c = centres[k + 2:] if len(levels) - (k + 2) >= 4 else centres[k + 1:]
            label = "sustained_rise" if rise_test(post_c, post) else "step_stable"

    # A level that recurs in separated windows is a recurring operating
    # level or a cycle peak, not a single spike.
    if label == "spike_recovery" and recurring_peak(levels, b0_log, peak):
        return "no_change", None

    start_idx = 0
    if k > 0:
        start_idx = next((i for i in range(len(tc)) if tc[i] >= los[k - 1]), 0)
    # Walk-back threshold: high enough to stay above the baseline's own
    # noise and cycles (a 1.15x threshold sits inside a 0.10 dex noise
    # band and fires on ordinary baseline wiggles), falling back to
    # 1.15x when the higher threshold finds no run at all, so a small
    # step on a noisy baseline is still located.
    walk_thr = 10.0 ** max(0.06, 2.0 * sigma)

    def walkback(thr_factor, lo_idx):
        w = walkback_onset(tc, vc, b0, thr_factor, start_idx=lo_idx)
        if w is None and thr_factor > 1.15:
            w = walkback_onset(tc, vc, b0, 1.15, start_idx=lo_idx)
        return w

    if label == "sustained_rise":
        onset = rise_onset(tc, vc, los, centres, levels, b0_log, b0, k, width)
        if onset is not None:
            onset = min(max(onset, los[k] - width), centres[k] + 2 * width)
        if onset is None:
            onset = walkback(walk_thr, start_idx)
    else:
        onset = walkback(walk_thr, start_idx)
        if onset is None and label == "step_stable":
            onset = rise_onset(tc, vc, los, centres, levels, b0_log, b0, k, width)
    if onset is None:
        return rule_c_or_no_change(ta, va, tc, vc, b0, levels)

    # confirmed-change gates on the full active set
    pre = [x for x in ta if x < onset]
    post = [x for x in ta if x >= onset]
    ok_pre = len(pre) >= 6 and len(pre) > 1 and pre[-1] - pre[0] >= 10.0
    ok_post = len(post) >= 7 and len(post) > 1 and post[-1] - post[0] >= 14.0
    if not (ok_pre and ok_post):
        if not ok_post:
            return "insufficient_data", None
        return rule_c_or_no_change(ta, va, tc, vc, b0, levels)
    return label, onset


def rule_c_or_no_change(ta, va, tc, vc, b0, levels):
    if rule_c(ta, va, tc, vc, b0, levels):
        return "insufficient_data", None
    return "no_change", None


def rule_c(ta, va, tc, vc, b0, levels):
    """True when the tail alone shows a clear upward departure of 2-5
    elevated readings inside the last 7 days (by the rule's midpoint
    formula), and it is not a restart transient or a return to an
    earlier high regime."""
    if len(vc) < 3 or b0 <= 0:
        return False
    thr = b0 * 1.10
    j = len(vc) - 1
    while j >= 0 and vc[j] > thr:
        j -= 1
    tail = vc[j + 1:]
    if not (2 <= len(tail) <= 5):
        return False
    if median(tail) is None or median(tail) < b0 * 1.20:
        return False
    if tail[-1] < b0 * 1.15:
        return False  # decayed back: a transient, not a departure
    if levels:
        # a return to a level seen before the tail (excluding the tail's
        # own window): the tail is at a level the series has already
        # occupied, so it is not a new departure, however far above the
        # baseline that level sits
        earlier = levels[:-1] if len(levels) > 1 else levels
        pre_max = 10.0 ** max(earlier)
        if median(tail) < 1.15 * pre_max:
            return False  # a return to a level seen before
    first_tail_t = tc[j + 1]
    idx = next((i for i in range(len(ta)) if ta[i] >= first_tail_t), None)
    if idx is None or idx == 0:
        return False
    mid = 0.5 * (ta[idx - 1] + ta[idx])
    if ta[-1] - mid >= 7.0:
        return False
    return True


# ---------------------------------------------------------------- driver

def solve_case(data):
    t = [float(x) for x in data.get("timestamps", [])]
    v = [float(x) for x in data.get("values", [])]
    if len(t) != len(v) or len(t) == 0:
        return {"label": "insufficient_data", "onset_time": None}
    pairs = sorted(zip(t, v))
    t = [p[0] for p in pairs]
    v = [p[1] for p in pairs]
    label, onset = classify(t, v)
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        if onset is None:
            onset = t[0]
        onset = min(max(onset, t[0]), t[-1])
        onset = round(float(onset), 4)
    else:
        onset = None
    return {"label": label, "onset_time": onset}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.loads(f.read())
        ans = solve_case(data)
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(ans, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    main()
