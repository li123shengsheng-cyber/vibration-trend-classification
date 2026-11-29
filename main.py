#!/usr/bin/env python3
"""Vibration trend classification and onset estimation.

Reads one JSON line per case from MAKEFUN_INPUT_DIR (default /input),
writes one JSON line per case to MAKEFUN_OUTPUT_DIR (default /output)
with the same stem and a .out suffix.

Input:  {"timestamps": [...], "values": [...]}  (elapsed days, amplitudes)
Output: {"label": ..., "onset_time": ...}        (onset null unless a change)

Labels: sustained_rise, step_stable, spike_recovery, no_change,
        insufficient_data.

Method (all work in log space, amplitudes are positive):
  * inactive ("floor") readings are recognised by a large log gap, by a
    value far below its neighbours, or by a long low run; they are
    removed before analysis but their timestamps still count for the
    insufficient-data rules. The gap split scans gaps largest-first
    (one glitch reading must not steal the split) and never mistakes
    a clean pre-change baseline for floor;
  * isolated sensor glitches (one reading far from agreeing neighbours)
    are removed as values but keep their timestamps;
  * two recurring operating levels are aligned by a 2-means split on the
    log values, guarded so a genuine trend is never mistaken for levels
    (a cluster sitting in one long run is a regime, not a level);
  * a quantile smoother (rolling q0.65, window 11, then median filter 7)
    suppresses daily/weekly cycles and heavy-tailed noise while keeping
    steps and spikes of >=3 readings;
  * rules A/B/C (too few active readings / too short a span / a clear
    departure only in the last few readings) return insufficient_data;
  * a genuine multi-reading elevation that recovers is a spike;
  * otherwise a two-constant least-squares split finds a step, and an
    anchored linear post-fit finds a rise; the better fit wins, with a
    step-to-rise switch only when the rise fit is competitive and the
    post segment keeps climbing. Rise onsets weight the
    quadratic-anchored break by how accelerating the post fit is;
    step onsets walk back from the midpoint crossing to 20% of the
    step height, the start of a finite ramp.

Standard library only. Fully deterministic: no randomness, no time,
no environment-dependent ordering.
"""

import json
import math
import os
import sys


# ---------------------------------------------------------------- utilities

def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    mid = n // 2
    if n % 2:
        return s[mid]
    return 0.5 * (s[mid - 1] + s[mid])


def clamp(x, lo, hi):
    return lo if x < lo else (hi if x > hi else x)


def quantile(sorted_xs, q):
    """Quantile of an already sorted list (nearest-rank, upper)."""
    n = len(sorted_xs)
    if n == 0:
        return 0.0
    return sorted_xs[min(n - 1, int(q * n))]


# ------------------------------------------------------------ floor / glitch

def detect_floor(ts, vs):
    """Mark inactive (floor) readings.

    Three signals, any one marks a reading as floor:
      1. a global split: the largest gap in sorted log values, when it
         separates a small low group from a much larger high group;
      2. a reading far below the median of its +-4 neighbours;
      3. a run of >=3 readings each below a quarter of the median of
         the non-floor values.
    """
    n = len(vs)
    floor = [False] * n
    if n < 4:
        return floor
    logs = [math.log(v) for v in vs]
    # 1. global gap split: scan the gaps largest-first and take the
    # first that separates a low group from a much larger high group.
    # (The single largest gap can isolate one glitch reading, or the
    # top of a spike, and so split nothing useful; the floor split
    # is then the next gap down.) A low group that is a clean
    # pre-change baseline -- a strict time prefix with >=6 readings
    # spanning >=10 days -- is not floor, it is the baseline a step
    # rises from, so such a gap is skipped, not accepted.
    order = sorted(range(n), key=lambda i: logs[i])
    cand = sorted(range(n - 1),
                  key=lambda k: logs[order[k + 1]] - logs[order[k]],
                  reverse=True)
    for k in cand:
        gap = logs[order[k + 1]] - logs[order[k]]
        if gap < 0.85:
            break
        low_set = set(order[:k + 1])
        low_vals = [vs[i] for i in low_set]
        high_vals = [vs[i] for i in range(n) if i not in low_set]
        if len(low_set) < 2 or len(high_vals) < 5:
            continue
        if median(high_vals) < 6.0 * median(low_vals):
            continue
        low_ts = [ts[i] for i in low_set]
        high_ts = [ts[i] for i in range(n) if i not in low_set]
        if (len(low_set) >= 6 and max(low_ts) - min(low_ts) >= 10.0
                and max(low_ts) < min(high_ts)):
            continue
        for i in low_set:
            floor[i] = True
        break
    # 2. local rule: far below the neighbourhood median
    for i in range(n):
        lo = max(0, i - 4)
        hi = min(n, i + 5)
        neigh = [logs[j] for j in range(lo, hi) if j != i]
        if neigh and logs[i] < median(neigh) - 2.3:
            floor[i] = True
    # 3. long low runs (median taken over readings not already floor)
    rest = [vs[i] for i in range(n) if not floor[i]]
    if rest:
        ref = median(rest)
        run = 0
        for i in range(n):
            if vs[i] < 0.25 * ref:
                run += 1
            else:
                if run >= 3:
                    for j in range(i - run, i):
                        floor[j] = True
                run = 0
        if run >= 3:
            for j in range(n - run, n):
                floor[j] = True
    return floor


def detect_glitch(vs, active):
    """Mark isolated one-reading spikes: a reading far from both
    neighbours while the neighbours agree with each other."""
    n = len(vs)
    glitch = [False] * n
    if n < 3:
        return glitch
    logs = [math.log(v) for v in vs]
    for i in range(1, n - 1):
        if not active[i]:
            continue
        left, right = logs[i - 1], logs[i + 1]
        if abs(left - right) < 1.0:
            mid = 0.5 * (left + right)
            if abs(logs[i] - mid) > 1.5:
                glitch[i] = True
    return glitch


# ------------------------------------------------------- operating levels

def align_levels(ct, rawz):
    """Align two recurring operating levels.

    A 2-means split on log values; the lower cluster is shifted up to
    the upper cluster's median. Applied only when the clusters are
    well separated, both recur across the whole span (interleaved in
    time), and neither cluster trends strongly over time (a split that
    follows a genuine trend is not two operating levels).
    """
    m = len(rawz)
    if m < 10:
        return rawz
    s = sorted(rawz)
    c0, c1 = quantile(s, 0.25), quantile(s, 0.75)
    if c1 - c0 < 0.28:
        return rawz
    # initialise by nearest centre: starting every reading in one
    # cluster would leave the other empty and the loop below would
    # return at once, so alignment would never happen.
    assign = [0 if abs(x - c0) <= abs(x - c1) else 1 for x in rawz]
    for _ in range(20):
        a0 = [rawz[i] for i in range(m) if assign[i] == 0]
        a1 = [rawz[i] for i in range(m) if assign[i] == 1]
        if not a0 or not a1:
            return rawz
        n0, n1 = median(a0), median(a1)
        if n1 <= n0:
            return rawz
        changed = False
        for i in range(m):
            new = 0 if abs(rawz[i] - n0) <= abs(rawz[i] - n1) else 1
            if new != assign[i]:
                assign[i] = new
                changed = True
        if not changed:
            break
    lo = [i for i in range(m) if assign[i] == 0]
    hi = [i for i in range(m) if assign[i] == 1]
    if len(lo) < 10 or len(hi) < 10:
        return rawz
    # recurrence guard: a recurring level alternates with the other
    # one, so neither cluster sits in one long unbroken run. A
    # cluster whose longest run holds more than ~35% of its readings
    # is a regime (one side of a step or a rise), not a recurring
    # level; aligning it would flatten the real change away.
    for grp in (lo, hi):
        longest = run = 0
        prev = -2
        for i in grp:
            run = run + 1 if i == prev + 1 else 1
            prev = i
            if run > longest:
                longest = run
        if longest > 0.35 * len(grp):
            return rawz
    span = ct[-1] - ct[0]
    if span <= 0:
        return rawz
    for grp in (lo, hi):
        gt = [ct[i] for i in grp]
        if min(gt) > ct[0] + 0.4 * span or max(gt) < ct[-1] - 0.4 * span:
            return rawz
        gaps = [gt[j + 1] - gt[j] for j in range(len(gt) - 1)]
        if gaps and max(gaps) > 0.5 * span:
            return rawz
    # trend guard
    t_lo = ct[0] + span / 3.0
    t_hi = ct[-1] - span / 3.0
    for grp in (lo, hi):
        early = [rawz[i] for i in grp if ct[i] <= t_lo]
        late = [rawz[i] for i in grp if ct[i] >= t_hi]
        if len(early) >= 3 and len(late) >= 3:
            if abs(median(late) - median(early)) > 0.35:
                return rawz
    shift = median([rawz[i] for i in hi]) - median([rawz[i] for i in lo])
    return [rawz[i] + shift if assign[i] == 0 else rawz[i] for i in range(m)]


# --------------------------------------------------------------- smoothing

def qsmooth(xs, win=11, q=0.65):
    n = len(xs)
    half = win // 2
    out = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out.append(quantile(sorted(xs[lo:hi]), q))
    return out


def medfilt(xs, win=7):
    n = len(xs)
    half = win // 2
    out = []
    for i in range(n):
        lo = max(0, i - half)
        hi = min(n, i + half + 1)
        out.append(median(xs[lo:hi]))
    return out


def noise_scale(cz):
    """Noise scale from the 25th percentile of successive diffs of the
    smoothed series (robust to real changes)."""
    if len(cz) < 4:
        return 0.02
    diffs = sorted(abs(cz[i + 1] - cz[i]) for i in range(len(cz) - 1))
    p25 = diffs[len(diffs) // 4]
    return max(0.02, 1.4826 * p25 / math.sqrt(2.0))


# ------------------------------------------------------- fitting helpers

def prefix(xs):
    out = [0.0]
    for x in xs:
        out.append(out[-1] + x)
    return out


def seg_cost(ps, ps2, i, j):
    """Sum of squared deviations from the mean on cz[i:j]."""
    n = j - i
    if n <= 0:
        return 0.0
    s = ps[j] - ps[i]
    return (ps2[j] - ps2[i]) - s * s / n


def line_rss(pt, pt2, ps, ptz, ps2, i, j):
    """Least-squares line fit on ct[i:j], cz[i:j] via prefix sums.
    Returns (rss, slope, intercept)."""
    n = j - i
    if n < 2:
        return 0.0, 0.0, 0.0
    st = pt[j] - pt[i]
    stt = pt2[j] - pt2[i]
    sy = ps[j] - ps[i]
    sty = ptz[j] - ptz[i]
    syy = ps2[j] - ps2[i]
    den = n * stt - st * st
    if den <= 0:
        return syy - sy * sy / n, 0.0, sy / n
    slope = (n * sty - st * sy) / den
    ic = (sy - slope * st) / n
    rss = syy - 2.0 * ic * sy - 2.0 * slope * sty + n * ic * ic \
        + 2.0 * ic * slope * st + slope * slope * stt
    return max(0.0, rss), slope, ic


def step_fit(ct, cz, ps, ps2):
    """Best upward two-constant split by least squares (prefix sums).

    Returns (rss, k, l0, l1) or None. Geometry constraints mirror the
    confirmed-change rules: >=6 pre readings spanning >=10 days and
    >=7 post readings spanning >=14 days.
    """
    m = len(ct)
    if m < 13:
        return None
    best = None
    for k in range(6, m - 6):
        if ct[k - 1] - ct[0] < 10.0 or ct[-1] - ct[k] < 14.0:
            continue
        l0 = (ps[k] - ps[0]) / k
        l1 = (ps[m] - ps[k]) / (m - k)
        if l1 <= l0:
            continue
        c = seg_cost(ps, ps2, 0, k) + seg_cost(ps, ps2, k, m)
        if best is None or c < best[0]:
            best = (c, k, l0, l1)
    return best


def anchored_rise_fit(ct, cz, ps, ps2, pt, pt2, ptz):
    """Best anchored linear post fit: post = l0 + slope*(t - ct[k]) with
    slope > 0, l0 the pre-segment mean. Returns (rss, k, l0, slope, endv)
    or None, where endv is the fitted value at the last reading."""
    m = len(ct)
    best = None
    for k in range(6, m - 6):
        if ct[k - 1] - ct[0] < 10.0 or ct[-1] - ct[k] < 14.0:
            continue
        cnt = m - k
        tk = ct[k]
        l0 = (ps[k] - ps[0]) / k
        st = pt[m] - pt[k]
        st2 = pt2[m] - pt2[k]
        sz = ps[m] - ps[k]
        stz = ptz[m] - ptz[k]
        suu = st2 - 2.0 * tk * st + cnt * tk * tk
        suw = stz - tk * sz - l0 * st + cnt * l0 * tk
        sww = (ps2[m] - ps2[k]) - 2.0 * l0 * sz + cnt * l0 * l0
        if suu <= 1e-9:
            continue
        slope = suw / suu
        if slope <= 0:
            continue
        rss_post = max(0.0, sww - slope * slope * suu)
        c = seg_cost(ps, ps2, 0, k) + rss_post
        endv = l0 + slope * (ct[-1] - tk)
        if best is None or c < best[0]:
            best = (c, k, l0, slope, endv)
    return best


def two_line_break(ct, cz, pt, pt2, ps, ptz, ps2):
    """Break index minimising the two-free-lines RSS (post slope must
    exceed the pre slope). Returns the index k or None."""
    m = len(ct)
    best = None
    for k in range(6, m - 6):
        if ct[k - 1] - ct[0] < 10.0 or ct[-1] - ct[k] < 14.0:
            continue
        r1, s1, _ = line_rss(pt, pt2, ps, ptz, ps2, 0, k)
        r2, s2, _ = line_rss(pt, pt2, ps, ptz, ps2, k, m)
        if s2 <= s1:
            continue
        c = r1 + r2
        if best is None or c < best[0]:
            best = (c, k)
    return None if best is None else best[1]


def quad_break(ct, cz, ps, ps2, pt, pt2, ptz, pt3, pt4, pt2z, thr):
    """Break index minimising the constant-pre / quadratic-post RSS
    (post = l0 + a*u + b*u^2, u = t - ct[k], a >= 0, fitted end rise and
    end slope non-negative). Returns the index k or None."""
    m = len(ct)
    best = None
    for k in range(6, m - 6):
        if ct[k - 1] - ct[0] < 10.0 or ct[-1] - ct[k] < 14.0:
            continue
        cnt = m - k
        tk = ct[k]
        l0 = (ps[k] - ps[0]) / k
        st = pt[m] - pt[k]
        st2 = pt2[m] - pt2[k]
        st3 = pt3[m] - pt3[k]
        st4 = pt4[m] - pt4[k]
        sz = ps[m] - ps[k]
        sz2 = ps2[m] - ps2[k]
        stz = ptz[m] - ptz[k]
        st2z = pt2z[m] - pt2z[k]
        suu = st2 - 2.0 * tk * st + cnt * tk * tk
        suuu = st3 - 3.0 * tk * st2 + 3.0 * tk * tk * st - cnt * tk ** 3
        suuuu = st4 - 4.0 * tk * st3 + 6.0 * tk * tk * st2 - 4.0 * tk ** 3 * st + cnt * tk ** 4
        suw = stz - tk * sz - l0 * st + cnt * l0 * tk
        suuw = st2z - 2.0 * tk * stz + tk * tk * sz - l0 * (st2 - 2.0 * tk * st + cnt * tk * tk)
        sww = sz2 - 2.0 * l0 * sz + cnt * l0 * l0
        det = suu * suuuu - suuu * suuu
        if abs(det) <= 1e-9:
            continue
        qa = (suw * suuuu - suuw * suuu) / det
        qb = (suu * suuw - suuu * suw) / det
        if qa < -1e-6:
            continue
        spanq = ct[-1] - tk
        endv = qa * spanq + qb * spanq * spanq
        if endv < max(0.25, thr):
            continue
        if qa + 2.0 * qb * spanq < -1e-6:
            continue
        cq = seg_cost(ps, ps2, 0, k) + max(0.0, sww - qa * suw - qb * suuw)
        if best is None or cq < best[0]:
            best = (cq, k)
    return None if best is None else best[1]


def quad_coefs(ct, ps, ps2, pt, pt2, ptz, pt3, pt4, pt2z, k):
    """Quadratic-anchored post coefficients at break k: post =
    l0 + qa*u + qb*u^2, u = t - ct[k]. Returns (qa, qb, endv) or None.
    Same moment algebra as quad_break."""
    m = len(ct)
    cnt = m - k
    tk = ct[k]
    l0 = (ps[k] - ps[0]) / k
    st = pt[m] - pt[k]
    st2 = pt2[m] - pt2[k]
    st3 = pt3[m] - pt3[k]
    st4 = pt4[m] - pt4[k]
    sz = ps[m] - ps[k]
    stz = ptz[m] - ptz[k]
    st2z = pt2z[m] - pt2z[k]
    suu = st2 - 2.0 * tk * st + cnt * tk * tk
    suuu = st3 - 3.0 * tk * st2 + 3.0 * tk * tk * st - cnt * tk ** 3
    suuuu = st4 - 4.0 * tk * st3 + 6.0 * tk * tk * st2 - 4.0 * tk ** 3 * st + cnt * tk ** 4
    suw = stz - tk * sz - l0 * st + cnt * l0 * tk
    suuw = st2z - 2.0 * tk * stz + tk * tk * sz - l0 * (st2 - 2.0 * tk * st + cnt * tk * tk)
    det = suu * suuuu - suuu * suuu
    if abs(det) <= 1e-9:
        return None
    qa = (suw * suuuu - suuw * suuu) / det
    qb = (suu * suuw - suuu * suw) / det
    spanq = ct[-1] - tk
    return qa, qb, qa * spanq + qb * spanq * spanq


def rise_onset_index(ct, cz, ps, ps2, pt, pt2, ptz, pt3, pt4, pt2z, thr, k2):
    """Combine the two-line break k2 with the quadratic-anchored
    break into one onset index.

    The two-line break lands late on accelerating rises (the early
    slope is near zero) while the quadratic break lands early on
    near-linear rises (its curvature extrapolates noise). Weight the
    quadratic break by the share of its fitted end rise that the
    quadratic term explains: near-linear -> trust the two-line
    break; strongly accelerating -> trust the quadratic break.
    """
    qk = quad_break(ct, cz, ps, ps2, pt, pt2, ptz, pt3, pt4, pt2z, thr)
    if qk is None:
        return k2
    wq = 0.5
    co = quad_coefs(ct, ps, ps2, pt, pt2, ptz, pt3, pt4, pt2z, qk)
    if co is not None:
        _, qb, endv = co
        spanq = ct[-1] - ct[qk]
        if endv > 0 and spanq > 0:
            wq = clamp(qb * spanq * spanq / endv, 0.25, 0.75)
    target = (1.0 - wq) * ct[k2] + wq * ct[qk]
    return min(range(len(ct)), key=lambda i: abs(ct[i] - target))


# ------------------------------------------------------------- classifier

def classify(ts, vs):
    """Return (label, onset_time or None)."""
    n = len(ts)
    floor = detect_floor(ts, vs)
    active = [not f for f in floor]
    glitch = detect_glitch(vs, active)

    # ---- rules A / B on active timestamps (glitch timestamps kept)
    act_ts = [ts[i] for i in range(n) if active[i]]
    if len(act_ts) < 15 or (act_ts and act_ts[-1] - act_ts[0] < 14.0):
        return "insufficient_data", None

    clean = [i for i in range(n) if active[i] and not glitch[i]]
    if len(clean) < 15:
        return "insufficient_data", None
    ct = [ts[i] for i in clean]
    raw = [math.log(vs[i]) for i in clean]
    rawz = align_levels(ct, raw)
    cz = medfilt(qsmooth(rawz), 7)
    m = len(ct)
    sig = noise_scale(cz)
    thr = max(0.12, 3.5 * sig)

    # ---- rule C: a clear upward departure only at the very end
    base = median(cz[:max(6, m // 3)])
    thr_tail = max(0.22, 2.5 * sig)
    j = m
    while j > 0 and rawz[j - 1] > base + thr_tail:
        j -= 1
    tail_n = m - j
    if 2 <= tail_n <= 5 and j >= 6:
        tail_med = median(rawz[j:])
        height = tail_med - base
        mid = 0.5 * (ct[j - 1] + ct[j]) if j > 0 else ct[0]
        if ct[-1] - mid < 7.0:
            abrupt = rawz[j - 1] < base + 0.35 * height
            decaying = rawz[-1] < base + 0.5 * height
            # not a return to an earlier high regime
            earlier = False
            for w0 in range(0, max(1, j - 6)):
                if abs(median(cz[w0:w0 + 7]) - tail_med) < 0.25:
                    earlier = True
                    break
            if abrupt and not decaying and not earlier:
                return "insufficient_data", None

    # ---- spike: genuine multi-reading elevation that then recovers
    z3 = [median(rawz[max(0, i - 1):min(m, i + 2)]) for i in range(m)]
    l0e = median(cz[:max(6, m // 3)])
    thr_spike = max(thr, 0.30)
    floor_times = [ts[i] for i in range(n) if floor[i]]
    spike = None
    i = 0
    while i < m and spike is None:
        if z3[i] > l0e + thr_spike:
            j = i
            gap_below = 0
            while j < m:
                if z3[j] > l0e + thr_spike:
                    gap_below = 0
                    j += 1
                elif gap_below == 0:
                    gap_below = 1
                    j += 1
                else:
                    break
            if gap_below:
                j -= 1
            a, b = i, j
            need_span = 0.5 if b - a < 3 else 1.5
            if (b - a >= 2 and ct[b - 1] - ct[a] >= need_span and a >= 6
                    and ct[a - 1] - ct[0] >= 10.0 and m - b >= 5):
                l0r = median(cz[:a])
                peak = median(z3[a:b])
                h = peak - l0r
                need_h = max(thr_spike, 0.5) if b - a < 3 else thr_spike
                if h > need_h:
                    rec = median(cz[b:])
                    near_gap = any(abs(ct[a] - ft) < 3.0 for ft in floor_times)
                    if not near_gap and rec < peak - 0.25 and rec < l0r + 0.35:
                        k = a
                        while k > 0 and rawz[k - 1] > l0r + 0.5 * h:
                            k -= 1
                        spike = (k, peak, h, rec)
            i = b
        else:
            i += 1
    if spike:
        k, peak, h, rec = spike
        if m - k >= 7 and ct[-1] - ct[k] >= 14.0:
            onset = (ct[k - 1] + ct[k]) / 2.0 if k > 0 else ct[0]
            return "spike_recovery", onset

    # ---- step / rise fits on the smoothed series
    ps = prefix(cz)
    ps2 = prefix([x * x for x in cz])
    pt = prefix(ct)
    pt2 = prefix([x * x for x in ct])
    ptz = prefix([ct[i] * cz[i] for i in range(m)])
    pt3 = prefix([x ** 3 for x in ct])
    pt4 = prefix([x ** 4 for x in ct])
    pt2z = prefix([ct[i] ** 2 * cz[i] for i in range(m)])
    total = seg_cost(ps, ps2, 0, m)

    best_step = step_fit(ct, cz, ps, ps2)
    best_rise = anchored_rise_fit(ct, cz, ps, ps2, pt, pt2, ptz)

    step_ok = (best_step is not None
               and best_step[3] - best_step[2] > thr
               and total - best_step[0] > 0.25 * total)
    rise_ok = (best_rise is not None
               and best_rise[4] - best_rise[2] > max(0.25, thr)
               and total - best_rise[0] > 0.25 * total)

    kind = None
    k = None
    if rise_ok and (not step_ok or best_rise[0] < 0.92 * best_step[0]):
        kind = "rise"
        k = best_rise[1]
        # refine the onset: two-line break lands late, the
        # quadratic-anchored break lands early; average the two
        # break times and take the nearest reading.
        k2 = two_line_break(ct, cz, pt, pt2, ps, ptz, ps2)
        if k2 is not None:
            k = rise_onset_index(ct, cz, ps, ps2, pt, pt2, ptz,
                                 pt3, pt4, pt2z, thr, k2)
    elif step_ok:
        kind = "step"
        k = best_step[1]

    if kind == "step" and best_rise is not None \
            and best_rise[4] - best_rise[2] > max(0.25, thr) \
            and best_rise[0] < 1.10 * best_step[0]:
        # a slowing/linear rise can look like a step; if the post
        # segment keeps climbing, it is a rise, not a plateau. The
        # rise fit must also be competitive with the step fit: a
        # step whose post segment merely wobbles (drift from noise
        # or a ramp tail) must not switch, however large its late
        # drift looks in isolation.
        _, pslope, _ = line_rss(pt, pt2, ps, ptz, ps2, k, m)
        drift = pslope * (ct[-1] - ct[k])
        mid_post = k + (m - k) // 2
        _, lslope, _ = line_rss(pt, pt2, ps, ptz, ps2, mid_post, m)
        drift_late = lslope * (ct[-1] - ct[mid_post])
        if drift > max(0.30, 2.5 * sig) or drift_late > 0.12:
            kind = "rise"
            k2 = two_line_break(ct, cz, pt, pt2, ps, ptz, ps2)
            if k2 is not None:
                k = rise_onset_index(ct, cz, ps, ps2, pt, pt2, ptz,
                                     pt3, pt4, pt2z, thr, k2)

    if kind is None:
        return "no_change", None

    # ---- post-selection tail check on the final split index
    post_n = m - k
    post_span = ct[-1] - ct[k] if k < m else 0.0
    if post_n < 7 or post_span < 14.0:
        if 2 <= post_n <= 5:
            mid = (ct[k - 1] + ct[k]) / 2.0 if k >= 1 else ct[0]
            if ct[-1] - mid < 7.0:
                return "insufficient_data", None
        return "insufficient_data", None

    if kind == "step":
        l1 = (ps[m] - ps[k]) / (m - k)
        pre = cz[:k]
        l0g = median(pre)
        # return-to-regime guard: the post level was already present
        # (flat, for >=10 days, ending >=7 days before onset) in the
        # pre segment, with a dip below it in between.
        for s in range(3, max(4, len(pre) - 13)):
            w1 = pre[s:s + 7]
            w2 = pre[s + 7:s + 14]
            tol = max(0.06, 0.4 * (l1 - l0g))
            if len(w2) >= 7 and abs(median(w1) - l1) < tol \
                    and abs(median(w2) - l1) < tol \
                    and abs(median(w1) - median(w2)) < 0.09 \
                    and ct[s + 13] - ct[s] >= 10.0 \
                    and ct[k] - ct[s + 13] >= 7.0:
                mid_seg = cz[s + 14:k]
                if mid_seg and median(mid_seg) < l0g + 0.3 * (l1 - l0g):
                    return "no_change", None
        # refine: first index near the split where raw and next raw are
        # both above the midpoint of the two levels
        l0s = (ps[k] - ps[0]) / k
        l1s = (ps[m] - ps[k]) / (m - k)
        mid = 0.5 * (l0s + l1s)
        for kk in range(max(1, k - 12), min(m - 1, k + 13)):
            if rawz[kk] > mid and rawz[kk + 1] > mid:
                k = kk
                break
        # a finite ramp crosses its midpoint halfway through the
        # transition, so the midpoint crossing lands late; walk back
        # along the median-3 raw series to where it first rises above
        # 20% of the step height -- the start of the transition.
        # (For an abrupt step the pre-side median-3 sits at the low
        # level, so the walk stops at once.)
        z3s = [median(rawz[max(0, i - 1):min(m, i + 2)])
               for i in range(m)]
        th20 = l0s + 0.20 * (l1s - l0s)
        j = k
        while j > 0 and z3s[j - 1] > th20:
            j -= 1
        k = j

    onset = (ct[k - 1] + ct[k]) / 2.0 if 0 < k < m else ct[0]
    onset = clamp(onset, ct[0], ct[-1])
    label = "step_stable" if kind == "step" else "sustained_rise"
    return label, onset


# ------------------------------------------------------------------- I/O

def process_file(in_path, out_path):
    with open(in_path, "r", encoding="utf-8") as fh:
        line = fh.read().strip()
    case = json.loads(line)
    ts = [float(x) for x in case["timestamps"]]
    vs = [float(x) for x in case["values"]]
    label, onset = classify(ts, vs)
    out = {"label": label, "onset_time": None if onset is None else round(float(onset), 4)}
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(out, ensure_ascii=False) + "\n")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    names = sorted(os.listdir(in_dir))
    for name in names:
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        process_file(os.path.join(in_dir, name),
                     os.path.join(out_dir, stem + ".out"))


if __name__ == "__main__":
    main()
