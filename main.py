"""Vibration trend classification and onset estimation.

Reads one JSON line {"timestamps": [...], "values": [...]} from the input
directory and writes one JSON line {"label": ..., "onset_time": ...} to
the output directory, using the same file stem.

Method, in brief: inactive floor readings are separated out first, then
isolated downward dips are dropped. The remaining active series is tested
against the brief's data rules (too few readings, or too short a span,
means insufficient data). Otherwise a change is hunted with local
baseline comparisons: a sharp scan for abrupt departures, a short-window
scan for brief spikes, and a wide scan for slow trends. The first
departure found is walked back to the first elevated reading, and the
post-onset shape decides the label: still climbing at the end means a
sustained rise, a flat higher level means a step, and a tall peak that
falls back toward the old level means a spike. A departure confined to
the last few readings is insufficient data, not a change.
"""

import bisect
import json
import math
import os
import statistics
import sys

LN112 = math.log(1.12)
LN115 = math.log(1.15)
LN118 = math.log(1.18)


def med(a):
    return statistics.median(a)


def pct(a, q):
    s = sorted(a)
    if not s:
        return float("nan")
    i = min(len(s) - 1, max(0, int(q * len(s))))
    return s[i]


def find_floor(vals):
    """Boolean mask, True for inactive floor readings.

    Floor readings sit far below the working level. They are found two
    ways: values under 30% of the median that form a separated low
    cluster, or, when the low cluster is the majority and drags the
    median down with it, the largest multiplicative gap in the sorted
    values. A low cluster only counts as floor when it is also small in
    absolute terms, so a genuine low baseline before a big step is not
    mistaken for the floor.
    """
    m = med(vals)
    thr = 0.30 * m
    low_idx = [i for i, v in enumerate(vals) if v < thr]
    if low_idx:
        rest = [v for v in vals if v >= thr]
        lows = [vals[i] for i in low_idx]
        if rest and pct(rest, 0.10) >= 1.5 * max(lows) \
                and med(lows) <= 0.30 * med(rest) \
                and (max(lows) <= 0.25 or med(lows) <= 0.08 * med(rest)):
            mask = [False] * len(vals)
            for i in low_idx:
                mask[i] = True
            return mask
    s = sorted(vals)
    best_i, best_r = None, 1.0
    for i in range(len(s) - 1):
        if s[i] <= 0:
            continue
        r = s[i + 1] / s[i]
        if r > best_r:
            best_r, best_i = r, i
    if best_i is not None and best_r >= 2.5:
        lower, upper = s[:best_i + 1], s[best_i + 1:]
        if max(lower) <= 0.25 and med(lower) <= 0.35 * med(upper):
            cut = max(lower)
            return [v <= cut for v in vals]
    return [False] * len(vals)


def remove_glitches(ts, vs):
    """Drop isolated downward dips far below their neighbours in log space.

    Upward outliers are left in: every detector downstream uses medians,
    so one high reading cannot move it, while a sparse spike's lone high
    readings must survive (they are indistinguishable from a glitch alone).
    """
    n = len(vs)
    if n < 5:
        return ts, vs
    ly = [math.log(v) for v in vs]
    keep_t, keep_v = [], []
    for i in range(n):
        lo = max(0, i - 3)
        hi = min(n, i + 4)
        neigh = [ly[j] for j in range(lo, hi) if j != i]
        if len(neigh) < 3:
            keep_t.append(ts[i])
            keep_v.append(vs[i])
            continue
        m = med(neigh)
        spread = max(neigh) - min(neigh)
        if ly[i] < m - math.log(2.5) and spread < 0.8:
            continue
        keep_t.append(ts[i])
        keep_v.append(vs[i])
    return keep_t, keep_v


def linfit(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx <= 0:
        return 0.0, my
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    return b, my - b * mx


def prior_window(ts, y, j, pre_n):
    """The pre-candidate baseline: the pre_n readings before j. The caller
    requires them to span at least 10 days, which also keeps brief
    transients near the start from ever becoming candidates."""
    return y[max(0, j - pre_n):j]


def walk_back(ts, y, j):
    """Walk back from candidate index j to the first elevated reading.

    A reading only counts as the start when it clears 12% above the
    fixed pre-candidate baseline and the readings after it stay clearly
    elevated, so a slow pre-change creep cannot drag the onset back.
    """
    b0 = med(y[max(0, j - 12):j])
    k = j
    while k > 6:
        if ts[j] - ts[k - 1] > 14.0:
            break
        if y[k - 1] <= b0 + LN112:
            break
        nxt = y[k - 1:k + 4]
        if len(nxt) < 3 or med(nxt) <= b0 + math.log(1.18):
            break
        k -= 1
    return k


def onset_midpoint(active_t, t_onset):
    """Midpoint between the last active reading before t and t itself."""
    prev = None
    for tt in active_t:
        if tt < t_onset - 1e-12:
            prev = tt
        else:
            break
    if prev is None:
        return t_onset
    return (prev + t_onset) / 2.0


def decisive_onset(ct, y, k, b0_lin, active_t, fallback):
    """First index from k where the trailing 3-reading median clears 1.18x
    the baseline: the point the new level is established (step/spike)."""
    thr = math.log(b0_lin * 1.18)
    for i in range(k, len(y)):
        w = y[max(k, i - 2):i + 1]
        if len(w) >= 2 and med(w) > thr:
            return onset_midpoint(active_t, ct[i])
    return fallback


def scan_candidate(ts, y, wide=False):
    """First index whose forward window sits clearly above the local
    baseline. Forward windows are time-bounded so they cannot straddle a
    long inactive gap and fire before the change. For very long series
    only every k-th index is tested (walk-back recovers the exact onset).
    """
    n = len(y)
    step = max(1, n // 3000)
    if wide:
        fwd_n, fwd_days, fthr, fcnt_thr = 15, 21.0, LN118, LN112
        min_fwd, max_days, max_n = 10, 45.0, 200
    else:
        fwd_n, fwd_days, fthr, fcnt_thr = 7, 10.0, LN118, LN115
        min_fwd, max_days, max_n = 5, 30.0, 150
    for j in range(6, n - 6, step):
        pre = prior_window(ts, y, j, 20 if wide else 12)
        if len(pre) < 6:
            continue
        if ts[j - 1] - ts[j - len(pre)] < 10.0:
            continue
        if n - j < 7 or ts[-1] - ts[j] < 14.0:
            continue
        b = med(pre)
        fwd = [y[m] for m in range(j, min(n, j + fwd_n)) if ts[m] - ts[j] <= fwd_days]
        if len(fwd) < min_fwd:
            continue
        fmed = med(fwd)
        fcnt = sum(1 for f in fwd if f > b + fcnt_thr)
        if fmed > b + fthr and fcnt >= max(min_fwd - 1, len(fwd) - 2):
            return j
    return None


def scan_spike(ts, y):
    """First index where the next few readings jump far above baseline:
    catches brief spikes whose elevation a 7-reading median would dilute.
    """
    n = len(y)
    step = max(1, n // 3000)
    for j in range(6, n - 4, step):
        pre = prior_window(ts, y, j, 12)
        if len(pre) < 6:
            continue
        if ts[j - 1] - ts[j - len(pre)] < 10.0:
            continue
        if n - j < 7 or ts[-1] - ts[j] < 14.0:
            continue
        b = med(pre)
        nxt = [y[m] for m in range(j, min(n, j + 5)) if ts[m] - ts[j] <= 7.0]
        if len(nxt) < 4:
            continue
        if med(nxt) > b + math.log(1.5) and sum(1 for f in nxt if f > b + math.log(1.4)) >= 4:
            return j
    return None


def classify(ts, vs):
    fmask = find_floor(vs)
    at = [t for t, f in zip(ts, fmask) if not f]
    av = [v for v, f in zip(vs, fmask) if not f]
    # Rules A / B on the active set, glitches included.
    if len(at) < 15 or (at[-1] - at[0] if at else 0) < 14.0:
        return "insufficient_data", None
    ct, cv = remove_glitches(at, av)
    if len(ct) < 8:
        return "insufficient_data", None
    # Dense series (median gap under half a day) are binned to one
    # reading per day, so the fixed-count baseline windows span the same
    # time they do on ordinary series. Rules A/B above already used the
    # full active set; only detection works on the binned series.
    gaps = [ct[i + 1] - ct[i] for i in range(len(ct) - 1)]
    if gaps and med(gaps) < 0.5 and len(ct) > 500:
        bins = {}
        for tt, vv in zip(ct, cv):
            bins.setdefault(int((tt - ct[0]) // 1.0), []).append((tt, vv))
        ct = [med([p[0] for p in bins[b]]) for b in sorted(bins)]
        cv = [med([p[1] for p in bins[b]]) for b in sorted(bins)]
    y = [math.log(v) for v in cv]
    n = len(y)

    j = scan_candidate(ct, y, wide=False)
    if j is None:
        j = scan_spike(ct, y)
    if j is None:
        j = scan_candidate(ct, y, wide=True)

    if j is not None:
        k = walk_back(ct, y, j)
        # Classification baseline: median of up to 20 pre-onset readings
        # (wider than the walk-back's 12, so noise cannot drag it low).
        b_pre = math.exp(med(y[max(0, k - 20):k]))
        post = cv[k:]
        post_y = y[k:]
        end_level = med(cv[-7:])
        # Rolling median-5 peak over the post-onset stretch.
        roll = []
        for i in range(len(post_y)):
            roll.append(med(post_y[max(0, i - 2):i + 3]))
        peak_roll = math.exp(max(roll))
        # Elevated run above 1.3x baseline (allow one gap).
        thr = b_pre * 1.30
        best_c, best_s = 0, 0.0
        c, start_t, last_t, gaps = 0, None, None, 0
        for tt, vv in zip(ct[k:], cv[k:]):
            if vv > thr:
                if c == 0:
                    start_t = tt
                c += 1
                last_t = tt
                gaps = 0
            else:
                gaps += 1
                if gaps >= 2:
                    if c > best_c:
                        best_c, best_s = c, (last_t - start_t if last_t else 0.0)
                    c, gaps = 0, 0
        if c > best_c:
            best_c, best_s = c, (last_t - start_t if last_t else 0.0)
        run_count, run_span = best_c, best_s
        # Last time the rolling median exceeds the recovery bar: a spike's
        # peak must end well before the series ends (recovery stretch
        # after it). The bar is the higher of 1.6x baseline and 0.6x the
        # peak, so a noisy recovery cannot trip it when the peak is tall.
        recov_bar = max(b_pre * 1.60, peak_roll * 0.60)
        last_hi = None
        for idx, r in enumerate(roll):
            if math.exp(r) > recov_bar:
                last_hi = idx
        recov_ok = False
        if last_hi is not None:
            tail = post_y[last_hi + 1:]
            if len(tail) >= 7 and (ct[-1] - ct[k + last_hi]) >= 7.0:
                recov_ok = True
        is_spike = (peak_roll >= b_pre * 1.8 and peak_roll >= end_level * 1.35
                    and end_level <= b_pre * 1.55
                    and run_count >= 2 and run_span >= 2.0 and recov_ok)
        if is_spike:
            onset = onset_midpoint(at, ct[k])
            if k > 0 and ct[k] - ct[k - 1] <= 7.0:
                onset = decisive_onset(ct, y, k, b_pre, at, onset)
            return "spike_recovery", onset
        # Rise vs step: compare the end level with the middle of the
        # post-onset stretch, with a fitted-slope check as a second vote.
        mid_post = med(post_y[len(post_y) // 4: 3 * len(post_y) // 4]) if len(post_y) >= 4 else med(post_y)
        end_y = math.log(end_level)
        rising = end_y > mid_post + math.log(1.12)
        if not rising:
            seg_t = ct[k + len(post_y) // 5:]
            seg_y = post_y[len(post_y) // 5:]
            if len(seg_y) >= 5:
                slope, _ = linfit(seg_t, seg_y)
                if slope > 0 and slope * (ct[-1] - seg_t[0]) > math.log(1.15) \
                        and end_y > mid_post + math.log(1.05):
                    rising = True
        if rising:
            onset = onset_midpoint(at, ct[k])
            # Line-crossing refinement: fit the rising edge and find where
            # it leaves the pre-change level. Only when the fit window
            # itself keeps rising (not flat, not slowing), so a two-stage
            # rise or a slowing rise falls back to the walk-back onset.
            fw_t = ct[j:j + 21]
            fw_y = y[j:j + 21]
            if len(fw_y) >= 10:
                half = len(fw_y) // 2
                if med(fw_y[half:]) >= med(fw_y[:half]) + math.log(1.05):
                    third = len(fw_y) // 3
                    m1 = med(fw_y[:third])
                    m2 = med(fw_y[third:2 * third])
                    m3 = med(fw_y[2 * third:])
                    inc1, inc2 = m2 - m1, m3 - m2
                    slope, icept = linfit(fw_t, fw_y)
                    if slope > 0.002 and not (inc1 > 0.05 and inc2 < 0.75 * inc1):
                        tc = (math.log(b_pre) - icept) / slope
                        if ct[k] - 30.0 <= tc <= onset:
                            onset = tc
            return "sustained_rise", onset
        onset = onset_midpoint(at, ct[k])
        if k > 0 and ct[k] - ct[k - 1] <= 7.0:
            onset = decisive_onset(ct, y, k, b_pre, at, onset)
        return "step_stable", onset

    # No sharp/wide departure: a slow global rise is the last change to
    # check for. A step would show the same first-vs-last gap, so the
    # rise must also keep climbing quarter by quarter.
    q = max(6, n // 4)
    m_first = med(y[:q])
    m_last = med(y[-q:])
    if m_last > m_first + math.log(1.30):
        q2 = med(y[q:2 * q])
        q3 = med(y[2 * q:3 * q])
        if q3 > q2 + math.log(1.10) and m_last > q3 + math.log(1.05):
            seg_t = ct[3 * n // 5:]
            seg_y = y[3 * n // 5:]
            slope, icept = linfit(seg_t, seg_y)
            onset = ct[0]
            if slope > 0:
                tc = (m_first - icept) / slope
                if ct[0] <= tc <= ct[-1]:
                    onset = tc
            return "sustained_rise", onset

    # Tail-only departure (rule C territory).
    b_all = med(cv)
    thr_y = math.log(b_all) + math.log(1.18)
    tail_len = 0
    for i in range(n - 1, -1, -1):
        if y[i] > thr_y:
            tail_len += 1
        else:
            break
    if tail_len >= 2:
        tail_med = med(cv[-tail_len:])
        pre_tail = cv[:-tail_len] if tail_len < n else []
        # Return to an earlier high regime, not a new departure.
        if len(pre_tail) >= 5:
            best_win = max(med(pre_tail[i:i + 5]) for i in range(len(pre_tail) - 4))
            if best_win >= tail_med * 0.85:
                return "no_change", None
        # Restart transient: long gap before the tail and decay inside it.
        t_first_tail = ct[-tail_len]
        prev_t = max(tt for tt in at if tt < t_first_tail)
        if t_first_tail - prev_t >= 7.0 and cv[-1] < cv[-tail_len] * 0.85:
            return "no_change", None
        return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    if not names:
        return 0
    for name in names:
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            data = json.load(f)
        label, onset = classify(data["timestamps"], data["values"])
        if label in ("sustained_rise", "step_stable", "spike_recovery"):
            if onset is None:
                onset = data["timestamps"][0]
            onset = min(max(onset, data["timestamps"][0]), data["timestamps"][-1])
        else:
            onset = None
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
