"""Vibration trend classification and onset estimation (make.fun).

Reads a JSON line {"timestamps": [...], "values": [...]} per .in file and
writes {"label": ..., "onset_time": ...} per matching .out file.
Stdlib only. Deterministic. All analysis in log10 space.
"""
import json
import math
import os


def med(a):
    a = sorted(a)
    n = len(a)
    if n == 0:
        return 0.0
    return a[n // 2] if n % 2 else 0.5 * (a[n // 2 - 1] + a[n // 2])


def mad_sigma(a):
    m = med(a)
    return 1.4826 * med([abs(x - m) for x in a])


def otsu_floor(t, y):
    """Indices of low 'floor' (inactive) readings, or empty set.

    Floor readings form a tight low cluster separated from the active
    level by a real gap. Take the largest gap (>=0.15 dex) in the sorted
    values; the readings below it are floor candidates. A low cluster is
    a leading block (a pre-step plateau, not a floor) only when almost no
    high reading precedes the last low reading; then it is undone when
    the high part after it is long enough to confirm a step and the local
    level gap (to the high readings right after the block) is < 0.9 dex.
    """
    n = len(y)
    lo, hi = min(y), max(y)
    if hi - lo < 0.4 or n < 5:
        return set()
    order = sorted(range(n), key=lambda i: y[i])
    sv = [y[i] for i in order]
    best_gap, best_k = -1.0, -1
    for k in range(len(sv) - 1):
        g = sv[k + 1] - sv[k]
        if g >= 0.15 and k + 1 >= 2 and len(sv) - (k + 1) >= 5:
            if g > best_gap:
                best_gap, best_k = g, k
    if best_k < 0:
        return set()
    low = set(order[:best_k + 1])
    high = order[best_k + 1:]
    d = med([y[i] for i in high]) - med([y[i] for i in low])
    if d < 0.4:
        return set()
    last_low = max(low)
    high_before = [i for i in high if i < last_low]
    if len(high_before) <= 2:
        after = [i for i in high if i > last_low]
        if len(after) >= 7:
            dloc = med([y[i] for i in after[:10]]) - med([y[i] for i in low])
            span = t[after[-1]] - t[after[0]] if len(after) >= 2 else 0.0
            if dloc < 0.9 and span >= 14.0:
                return set()
    return set(low)


def trailing_median(y, w=5):
    out = []
    for i in range(len(y)):
        lo = max(0, i - w + 1)
        out.append(med(y[lo:i + 1]))
    return out


def theil_sen(t, y):
    """Robust slope (median pairwise slope), capped; plus intercept.

    Subsamples to <=250 points: pairwise slopes are O(n^2) and a 30000
    reading series would need ~450M pairs (OOM).
    """
    n = len(t)
    if n < 2:
        return 0.0, med(y) if y else 0.0
    if n > 250:
        step = n / 250.0
        idx = [int(i * step) for i in range(250)]
        t = [t[i] for i in idx]
        y = [y[i] for i in idx]
        n = len(t)
    slopes = []
    for i in range(n):
        for j in range(i + 1, n):
            if t[j] > t[i]:
                slopes.append((y[j] - y[i]) / (t[j] - t[i]))
    s = med(slopes) if slopes else 0.0
    s = max(-0.01, min(0.01, s))
    b = med([y[i] - s * t[i] for i in range(n)])
    return s, b


def two_line_break(t, y, lo_i, hi_i):
    """Best breakpoint index minimising two-line LS SSE (prefix sums, O(n))."""
    n = len(t)
    if hi_i - lo_i < 1 or n < 10:
        return None, float("inf")
    Pt = [0.0] * (n + 1)
    Py = [0.0] * (n + 1)
    Ptt = [0.0] * (n + 1)
    Pty = [0.0] * (n + 1)
    Pyy = [0.0] * (n + 1)
    for i in range(n):
        Pt[i + 1] = Pt[i] + t[i]
        Py[i + 1] = Py[i] + y[i]
        Ptt[i + 1] = Ptt[i] + t[i] * t[i]
        Pty[i + 1] = Pty[i] + t[i] * y[i]
        Pyy[i + 1] = Pyy[i] + y[i] * y[i]

    def seg_sse(a, b):
        m = b - a
        if m < 3:
            return float("inf")
        St = Pt[b] - Pt[a]
        Sy = Py[b] - Py[a]
        Stt = Ptt[b] - Ptt[a]
        Sty = Pty[b] - Pty[a]
        Syy = Pyy[b] - Pyy[a]
        ctt = Stt - St * St / m
        cty = Sty - St * Sy / m
        cyy = Syy - Sy * Sy / m
        if ctt <= 1e-12:
            return max(0.0, cyy)
        return max(0.0, cyy - cty * cty / ctt)

    best, best_sse = None, float("inf")
    for b in range(max(3, lo_i), min(n - 2, hi_i) + 1):
        s = seg_sse(0, b) + seg_sse(b, n)
        if s < best_sse:
            best_sse, best = s, b
    return best, best_sse


def hinge_break(t, y, lo_i, hi_i):
    """Best continuous hinge (slope-change) breakpoint index.

    Model: y = a + s*t + d*max(0, t - t_b). Solved via 3x3 normal
    equations with prefix sums; O(n). Returns (best_index, sse).
    """
    n = len(t)
    if hi_i - lo_i < 1 or n < 10:
        return None, float("inf")
    Pt = [0.0] * (n + 1)
    Py = [0.0] * (n + 1)
    Ptt = [0.0] * (n + 1)
    Pty = [0.0] * (n + 1)
    Pyy = [0.0] * (n + 1)
    for i in range(n):
        Pt[i + 1] = Pt[i] + t[i]
        Py[i + 1] = Py[i] + y[i]
        Ptt[i + 1] = Ptt[i] + t[i] * t[i]
        Pty[i + 1] = Pty[i] + t[i] * y[i]
        Pyy[i + 1] = Pyy[i] + y[i] * y[i]
    Syy = Pyy[n]
    best, best_sse = None, float("inf")
    for b in range(max(3, lo_i), min(n - 3, hi_i) + 1):
        tb = t[b]
        m2 = n - (b + 1)
        if m2 < 3:
            continue
        St2 = Pt[n] - Pt[b + 1]
        Stt2 = Ptt[n] - Ptt[b + 1]
        Sty2 = Pty[n] - Pty[b + 1]
        Sy2 = Py[n] - Py[b + 1]
        Sh = St2 - m2 * tb
        Shh = Stt2 - 2 * tb * St2 + m2 * tb * tb
        Sth = Stt2 - tb * St2
        Shy = Sty2 - tb * Sy2
        St, Stt, Sy, Sty = Pt[n], Ptt[n], Py[n], Pty[n]
        # solve 3x3 normal equations by Gaussian elimination
        Mx = [[float(n), St, Sh, Sy],
              [St, Stt, Sth, Sty],
              [Sh, Sth, Shh, Shy]]
        ok = True
        for c in range(3):
            p = max(range(c, 3), key=lambda r: abs(Mx[r][c]))
            Mx[c], Mx[p] = Mx[p], Mx[c]
            if abs(Mx[c][c]) < 1e-12:
                ok = False
                break
            for r in range(c + 1, 3):
                f = Mx[r][c] / Mx[c][c]
                for k in range(c, 4):
                    Mx[r][k] -= f * Mx[c][k]
        if not ok:
            continue
        beta = [0.0] * 3
        for r in range(2, -1, -1):
            beta[r] = (Mx[r][3] - sum(Mx[r][k] * beta[k]
                                      for k in range(r + 1, 3))) / Mx[r][r]
        sse = Syy - (beta[0] * Sy + beta[1] * Sty + beta[2] * Shy)
        if sse < best_sse:
            best_sse, best = sse, b
    return best, best_sse


def classify(t, v):
    n = len(t)
    if n < 4:
        return "insufficient_data", None
    y = [math.log10(x) for x in v]
    fl = otsu_floor(t, y)
    act = [i for i in range(n) if i not in fl]
    if len(act) < 15:
        return "insufficient_data", None
    ta = [t[i] for i in act]
    ya = [y[i] for i in act]
    if ta[-1] - ta[0] < 14:
        return "insufficient_data", None

    m = len(ta)
    # baseline: trimmed median of the first readings (guaranteed pre-onset)
    k0 = min(10, m)
    b0 = med(ya[:k0])
    near = [x for x in ya[:min(15, m)] if abs(x - b0) <= 0.12]
    if len(near) >= 5:
        b0 = med(near)
    # noise: median absolute first difference over the whole series
    # (robust to a few large jumps), plus a trimmed MAD of the first part
    diffs = []
    for j in range(m - 1):
        if ta[j + 1] - ta[j] <= 5.0:
            diffs.append(ya[j + 1] - ya[j])
    sig_diff = 0.0
    if len(diffs) >= 5:
        dm = med(diffs)
        sig_diff = 1.4826 * med([abs(x - dm) for x in diffs]) / math.sqrt(2)
    sig = max(sig_diff, 0.6 * mad_sigma(near) if len(near) >= 5 else 0.0, 0.015)
    sm = trailing_median(ya, 5)
    thr_level = max(0.06, 3.0 * sig)  # level departure
    elev_thr = max(0.03, 1.0 * sig)   # "elevated" for tail/spike counts

    def confirmable(on):
        import bisect
        k = bisect.bisect_left(ta, on)
        pre_n, post_n = k, m - k
        pre_span = (ta[k - 1] - ta[0]) if k >= 2 else 0.0
        post_span = (ta[-1] - ta[k]) if post_n >= 2 else 0.0
        return (pre_n >= 6 and pre_span >= 10
                and post_n >= 7 and post_span >= 14)

    def raw_confirmed(i):
        """Raw reading elevated and confirmed by later raw readings.

        Catches a change the trailing median misses when data is sparse
        or a long gap follows. A lone glitch fails: the following
        readings are back at baseline.
        """
        if ya[i] - b0 <= thr_level:
            return False
        cnt = 0
        for j in range(i + 1, min(m, i + 5)):
            if ya[j] - b0 > thr_level * 0.6:
                cnt += 1
        return cnt >= 2

    def find_dep(start):
        """First confirmable departure at/after index start.

        Returns (index, status): status 'ok', 'insufficient' (a change
        stays elevated but cannot be confirmed), or 'none' (no departure).
        Skips early transients and resumes after them.
        """
        s = start
        while s < m:
            cand = None
            for i in range(s, m):
                if sm[i] - b0 > thr_level:
                    if i + 2 >= m or sm[i + 2] - b0 > thr_level * 0.5:
                        cand = i
                        break
                elif raw_confirmed(i):
                    cand = i
                    break
            if cand is None:
                return None, "none"
            if confirmable(ta[cand]):
                return cand, "ok"
            back = None
            for j in range(cand + 1, min(m, cand + 12)):
                if sm[j] - b0 <= thr_level * 0.5:
                    back = j
                    break
            if back is not None:
                s = back + 1
                continue
            return None, "insufficient"
        return None, "none"

    dep, status = find_dep(0)
    if dep is None:
        if status == "insufficient":
            return "insufficient_data", None
        return "no_change", None
    t_dep = ta[dep]
    post_idx = [i for i in range(dep, m) if sm[i] - b0 > elev_thr]

    # tail-only departure -> rule C / no_change, but only when the
    # elevation is at the very end. A mid-series elevation that recovers
    # to baseline afterwards is a spike/transient, not a tail departure.
    if len(post_idx) <= 5:
        last_elev = post_idx[-1]
        after = [i for i in range(last_elev + 1, m)]
        recovered = (len(after) >= 3
                     and med([sm[i] for i in after[-3:]]) - b0 <= elev_thr)
        if not recovered:
            if len(post_idx) >= 2:
                first_tail = ta[post_idx[0]]
                last_pre = ta[dep - 1] if dep > 0 else ta[0]
                mid = 0.5 * (last_pre + first_tail)
                if ta[-1] - mid < 7:
                    tail_med = med([ya[i] for i in post_idx])
                    early = [ya[i] for i in range(m) if ta[i] < t_dep]
                    if not early or abs(tail_med - med(early)) > 0.15:
                        return "insufficient_data", None
            return "no_change", None

    # brief transient: raw readings return to baseline a few days
    # after the departure (a restart transient / glitch cluster).
    # An empty window (a gap) is not evidence of a return.
    win = [i for i in range(dep + 1, m) if t_dep + 2.0 < ta[i] <= t_dep + 7.0]
    if len(win) >= 2 and med([ya[i] for i in win]) - b0 <= thr_level * 0.5:
        dep2, status2 = find_dep(win[-1] + 1)
        if dep2 is None:
            if status2 == "insufficient":
                return "insufficient_data", None
            return "no_change", None
        dep = dep2
        t_dep = ta[dep]
        post_idx = [i for i in range(dep, m) if sm[i] - b0 > elev_thr]
        if len(post_idx) <= 5:
            return "no_change", None

    # shape of the post-departure series
    post_sm = sm[dep:]
    peak = max(post_sm) if post_sm else b0
    tail_n = max(1, len(post_sm) // 3)
    tail_med = med(post_sm[-tail_n:]) if post_sm else b0
    peak_excess = peak - b0
    elev = [i for i in range(dep, m) if sm[i] - b0 > elev_thr]
    elev_span = (ta[elev[-1]] - ta[elev[0]]) if len(elev) >= 2 else 0.0

    # spike: tail back near baseline, clear peak, multi-day elevation
    if (abs(tail_med - b0) <= max(0.10, 2.5 * sig)
            and peak_excess > max(0.15, 4 * sig)
            and len(elev) >= 3 and elev_span >= 2.0):
        on = t_dep
        for i in range(max(0, dep - 3), m):
            if ya[i] - b0 > elev_thr:
                on = ta[i]
                break
        if confirmable(on):
            return "spike_recovery", round(on, 4)
        return "insufficient_data", None

    # two-line breakpoint over the full series (confirmation-constrained)
    t_brk = t_dep
    bidx, _ = two_line_break(ta, sm, 3, m - 3)
    if bidx is not None:
        pre_n, post_n = bidx, m - bidx
        pre_span = ta[bidx - 1] - ta[0] if bidx >= 2 else 0.0
        post_span = ta[-1] - ta[bidx] if post_n >= 2 else 0.0
        if pre_n >= 6 and pre_span >= 10 and post_n >= 7 and post_span >= 14:
            t_brk = ta[bidx]
    on = min(t_brk, t_dep)

    # post-onset slope (robust line on the smoothed post part,
    # starting 10 days after the onset so a step jump cannot inflate
    # the slope into a fake rise when the onset is estimated early)
    aft = [(ta[i], sm[i]) for i in range(m) if ta[i] >= on + 10.0]
    if len(aft) < 5:
        aft = [(ta[i], sm[i]) for i in range(m) if ta[i] >= on]
    if len(aft) >= 5:
        s_post, _ = theil_sen([a[0] for a in aft], [a[1] for a in aft])
        rise = (med([a[1] for a in aft[-3:]]) - med([a[1] for a in aft[:3]])
                if len(aft) >= 6 else 0.0)
    else:
        s_post, rise = 0.0, 0.0

    # a rise keeps climbing: either a clear slope, or a large total rise
    # that is still increasing late (a slow rise over a long span has a
    # small per-day slope but a large total rise; a step plateaus, so its
    # late level equals its mid level)
    is_rise = (s_post > 0.0025 and rise > 0.18)
    if not is_rise and rise > 0.5 and len(aft) >= 10:
        mid = med([a[1] for a in aft[len(aft) // 2 - 2:len(aft) // 2 + 3]])
        late = med([a[1] for a in aft[-3:]])
        if late > mid + 0.05:
            is_rise = True
    label = "sustained_rise" if is_rise else "step_stable"
    if label == "sustained_rise":
        # the hinge (continuous slope change) is the best rise-onset
        # estimator when the level departure lags on a slow rise; when
        # the series already drifts up before the onset the departure
        # itself is the accurate onset, so only use the hinge when it
        # is clearly earlier than the departure.
        hidx, _ = hinge_break(ta, sm, 3, m - 3)
        if hidx is not None:
            t_h = ta[hidx]
            if t_dep - 20.0 <= t_h <= t_dep - 6.0:
                on = t_h
    if confirmable(on):
        on = max(ta[0], min(ta[-1], on))
        return label, round(on, 4)
    return "insufficient_data", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    if os.path.isfile(in_dir):
        stem = os.path.splitext(os.path.basename(in_dir))[0]
        jobs = [(in_dir, os.path.join(out_dir, stem + ".out"))]
    else:
        jobs = []
        for name in sorted(os.listdir(in_dir)):
            if name.endswith(".in"):
                stem = name[:-3]
                jobs.append((os.path.join(in_dir, name),
                             os.path.join(out_dir, stem + ".out")))
    for inp, outp in jobs:
        with open(inp, encoding="utf-8") as f:
            data = json.load(f)
        label, onset = classify(data["timestamps"], data["values"])
        with open(outp, "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
