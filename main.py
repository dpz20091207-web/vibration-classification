import json
import math
import os

LABELS = ["sustained_rise", "step_stable", "spike_recovery", "no_change", "insufficient_data"]
CHANGES = ("sustained_rise", "step_stable", "spike_recovery")


def median(a):
    a = sorted(a)
    n = len(a)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return a[m]
    return 0.5 * (a[m - 1] + a[m])


def floor_threshold(vs):
    """Split inactive floor readings from active readings.

    Returns a value threshold, or None if no clear floor cluster exists.
    The floor is the lowest cluster, separated from the active level by
    the largest multiplicative gap in the sorted log values.
    """
    lv = sorted(math.log(v) for v in vs if v > 0)
    if len(lv) < 8:
        return None
    best = None  # (gap, index)
    for i in range(len(lv) - 1):
        g = lv[i + 1] - lv[i]
        if g >= 0.35:
            lower_max = math.exp(lv[i])
            upper = [math.exp(x) for x in lv[i + 1:]]
            if lower_max < 0.50 * median(upper):
                if best is None or g > best[0]:
                    best = (g, i)
    if best is None:
        return None
    _, i = best
    return math.sqrt(math.exp(lv[i]) * math.exp(lv[i + 1]))


def rolling_median(y, k):
    half = k // 2
    m = len(y)
    out = []
    for i in range(m):
        a = i - half
        if a < 0:
            a = 0
        b = i + half + 1
        if b > m:
            b = m
        out.append(median(y[a:b]))
    return out


def change_point_onset(ta, y, b0, b1, sig):
    """Onset for a rise/step: first time the smoothed log level exceeds
    the baseline by max(12% of the total change, 3*sigma) and stays
    above it. The threshold scales with the size of the change, so a
    small step is caught early while baseline wander (which is far
    below a big rise) cannot trigger a big rise early."""
    m = len(ta)
    if m == 0:
        return ta[0] if ta else 0.0
    s = rolling_median(y, 5)
    total = b1 - b0
    thr = b0 + max(0.12 * total, 3.0 * sig)
    for i in range(m):
        if s[i] > thr:
            # must stay elevated: the median of the next 10 smoothed
            # values is also above the threshold (rejects a brief
            # early glitch cluster that returns to baseline)
            nxt = s[i:min(i + 10, m)]
            if median(nxt) > thr:
                return ta[i]
    return ta[-1]


def spike_onset(ta, y, b0, sig):
    """Start of a bump: first time the smoothed level clearly exceeds the
    baseline (high threshold, so baseline wander cannot trigger it)."""
    m = len(ta)
    if m == 0:
        return ta[0] if ta else 0.0
    s = rolling_median(y, 5)
    thr = b0 + max(0.15, 3.0 * sig)
    for i in range(m):
        if s[i] > thr:
            return ta[i]
    return ta[-1]


def find_onset(ta, y, b0, b1, sig):
    return change_point_onset(ta, y, b0, b1, sig)


def confirmed(ta_onset, ats):
    """Confirmed-change evidence around the estimated onset.

    ats: timestamps of active-period readings (glitches included).
    Needs >=6 strictly before onset spanning >=10d, and >=7 at/after
    onset spanning >=14d.
    """
    onset = ta_onset
    pre = [t for t in ats if t < onset]
    if len(pre) < 6:
        return False
    if pre[-1] - pre[0] < 10.0:
        return False
    post = [t for t in ats if t >= onset]
    if len(post) < 7:
        return False
    if post[-1] - post[0] < 14.0:
        return False
    return True


def still_rising(p, c, onset, t_end, thresh, sig):
    """Is the level still climbing at the end (rise) or flat (step)?

    Fit a slope over the windows in the last 70% of the post-onset span.
    """
    if len(p) < 4:
        return False
    cut = onset + 0.3 * (t_end - onset)
    xs = []
    ys = []
    for ci, pi in zip(c, p):
        if ci >= cut:
            xs.append(ci)
            ys.append(pi)
    if len(xs) < 2:
        return False
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    num = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    den = sum((x - mx) ** 2 for x in xs)
    if den <= 0:
        return False
    slope = num / den
    total = slope * (xs[-1] - xs[0])
    return total > max(0.10, 2.0 * sig)


def analyze(A, ats):
    """A: active-by-value readings [(t, v)] sorted by t.
    ats: active-period timestamps (for evidence counts).
    Returns (label, onset_time_or_None)."""
    ta = [q[0] for q in A]
    va = [q[1] for q in A]
    m = len(A)
    y = [math.log(v) for v in va]
    # windowed profile, equal-count windows (finer for mid-size series
    # so a brief spike is not diluted across a wide window)
    W = min(12, max(4, m // 4))
    p = []
    c = []
    for w in range(W):
        a = w * m // W
        b = (w + 1) * m // W
        if b <= a:
            continue
        p.append(median(y[a:b]))
        c.append(median(ta[a:b]))
    if len(p) < 4:
        return "insufficient_data", None
    b0 = median(p[0:2])
    b1 = median(p[-3:])
    pmax = max(p)
    # noise in log space from first differences; cap it so strong
    # daily/weekly cycles cannot inflate the significance threshold
    # and hide a real change
    diffs = [abs(y[i + 1] - y[i]) for i in range(m - 1)]
    sig = 1.4826 * median(diffs) / math.sqrt(2.0) if diffs else 0.05
    if sig < 0.01:
        sig = 0.01
    if sig > 0.12:
        sig = 0.12
    thresh = max(0.12, 3.0 * sig)
    t_end = ta[-1]
    # rule C: a clear upward departure only at the very end (2-5
    # elevated active readings, <7 days from the midpoint between the
    # last pre-departure reading and the first elevated tail reading
    # to the end) is insufficient data, not a change. "Clear" means
    # at least 2x the baseline level, so a merely noisy late level
    # (e.g. after a spike) does not trigger it.
    tail_thr = b0 + math.log(2.0)
    n_tail = 0
    for q in range(m - 1, -1, -1):
        if y[q] > tail_thr:
            n_tail += 1
        else:
            break
    if 2 <= n_tail <= 5 and m - n_tail >= 1:
        mid = (ta[m - n_tail - 1] + ta[m - n_tail]) / 2.0
        if ta[-1] - mid < 7.0:
            return "insufficient_data", None
    # spike: peak well above both ends, recovered substantially, and the
    # peak is not at the very end (a peak in the last windows is a
    # rise/step still climbing, not a recovered spike)
    pw = p.index(pmax)
    if (pw <= len(p) - 3 and (pmax - b0 > thresh) and (pmax - b1 > 0.8 * thresh) and (pmax - b1 > 0.35 * (pmax - b0))):
        onset = spike_onset(ta, y, b0, sig)
        if not confirmed(onset, ats):
            return "insufficient_data", None
        return "spike_recovery", onset
    # elevated at the end: rise or step
    if b1 - b0 > thresh:
        onset = find_onset(ta, y, b0, b1, sig)
        if not confirmed(onset, ats):
            return "insufficient_data", None
        if still_rising(p, c, onset, t_end, thresh, sig):
            return "sustained_rise", onset
        return "step_stable", onset
    return "no_change", None


def classify(ts, vs):
    n = len(ts)
    if n < 4:
        return "insufficient_data", None
    thr = floor_threshold(vs)
    is_floor = [v < thr for v in vs] if thr is not None else [False] * n
    # inactive stretches: runs of floor readings of length >= 2
    active_period = [True] * n
    i = 0
    while i < n:
        if is_floor[i]:
            j = i
            while j < n and is_floor[j]:
                j += 1
            if j - i >= 2:
                for k in range(i, j):
                    active_period[k] = False
            i = j
        else:
            i += 1
    active_idx = [i for i in range(n) if active_period[i]]
    if len(active_idx) < 15:
        return "insufficient_data", None
    ats = [ts[i] for i in active_idx]
    if ats[-1] - ats[0] < 14.0:
        return "insufficient_data", None
    A = [(ts[i], vs[i]) for i in range(n) if not is_floor[i]]
    if len(A) < 8:
        return "insufficient_data", None
    return analyze(A, ats)


def main():
    inp_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = [f for f in os.listdir(inp_dir) if f.endswith(".in")]
    os.makedirs(out_dir, exist_ok=True)
    for fn in names:
        stem = fn[:-3]
        with open(os.path.join(inp_dir, fn), "r", encoding="utf-8") as f:
            data = json.load(f)
        ts = data["timestamps"]
        vs = data["values"]
        label, onset = classify(ts, vs)
        out_path = os.path.join(out_dir, stem + ".out")
        with open(out_path, "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}))
        try:
            os.chmod(out_path, 0o644)
        except OSError:
            pass


if __name__ == "__main__":
    main()
