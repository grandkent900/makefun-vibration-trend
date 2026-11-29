"""Vibration trend classification. Stdlib only, deterministic.

Log10 values (scale-invariant). A low floor cluster is split off via the
largest log-gap (>0.7 dex) for rule A/B counting, and used as the trend
series only when it looks like an inactive floor (active readings on both
sides, interleaved, or a sparse low prefix), so a genuine step/spike
baseline is never removed. Spike is checked first (rolling q75 level up
>=0.15 dex for >=4 readings / >=3 days, then recovery within 0.12 dex).
Rise/step come from prefix-sum changepoint scans (constant/constant and
constant/linear in log space); onset is the midpoint between the adjacent
readings bracketing the change. Otherwise rule C (a 2-5 reading elevated
tail inside 7 days) or a late unconfirmed large elevation gives
insufficient_data; else no_change.
"""
import json
import math
import os
import statistics


def _q(vals, p):
    s = sorted(vals)
    n = len(s)
    if n == 1:
        return s[0]
    idx = (n - 1) * p
    lo = int(math.floor(idx))
    hi = min(lo + 1, n - 1)
    f = idx - lo
    return s[lo] * (1 - f) + s[hi] * f


def _med(vals):
    return statistics.median(vals)


def classify(t, v):
    y = [math.log10(x) for x in v]
    n = len(y)
    if n == 0:
        return "insufficient_data", None
    ys = sorted(y)
    bg, bc = 0.0, None
    for c in range(2, int(0.6 * n) + 1):
        g = ys[c] - ys[c - 1]
        if g > bg:
            bg, bc = g, c
    split = None
    if bg > 0.7 and bc is not None:
        thr = (ys[bc - 1] + ys[bc]) / 2
        if ys[bc - 1] < _q([yy for yy in y if yy > thr], 0.5) - 0.52:
            split = thr
    act = [(tt, yy) for tt, yy in zip(t, y) if split is None or yy > split]
    if len(act) < 15:  # rule A
        return "insufficient_data", None
    if act[-1][0] - act[0][0] < 14:  # rule B
        return "insufficient_data", None
    fl = False
    if split is not None:
        mask = [yy > split for yy in y]
        low = [(tt, yy) for tt, yy in zip(t, y) if yy <= split]
        trans = sum(1 for a, b in zip(mask, mask[1:]) if a != b)
        before = sum(1 for tt, _ in act if tt < low[0][0])
        after = sum(1 for tt, _ in act if tt > low[-1][0])
        ld = len(low) / max(1e-9, low[-1][0] - low[0][0]) if len(low) > 1 else 99
        hd = len(act) / max(1e-9, act[-1][0] - act[0][0]) if len(act) > 1 else 99
        sparse_prefix = (before == 0 and ld < 0.4 * hd
                         and (low[-1][0] - low[0][0]) >= 20)
        fl = (before >= 3 and after >= 3) or trans >= 4 or sparse_prefix
    if fl:
        tt = [a for a, _ in act]
        yy = [b for _, b in act]
    else:
        tt, yy = list(t), list(y)
    m = len(yy)
    s = [_q(yy[max(0, i - 3):min(m, i + 4)], 0.75) for i in range(m)]
    # --- spike_recovery ---
    base = _q(s, 0.25)
    elev = [x > base + 0.15 for x in s]
    runs = []
    i = 0
    while i < m:
        if not elev[i]:
            i += 1
            continue
        j = i
        while j + 1 < m:
            if elev[j + 1]:
                j += 1
            elif j + 2 < m and elev[j + 2]:
                j += 2
            elif j + 3 < m and elev[j + 3]:
                j += 3
            else:
                break
        runs.append((i, j))
        i = j + 1
    for a, b in runs:
        if b - a + 1 < 4 or tt[b] - tt[a] < 3:
            continue
        if max(s[a:b + 1]) < base + 0.20:
            continue
        if a < 6 or tt[a - 1] - tt[0] < 10:
            continue
        rec = False
        k = b + 1
        while k < m:
            if abs(s[k] - base) <= 0.12:
                k2 = k
                while k2 + 1 < m and abs(s[k2 + 1] - base) <= 0.12:
                    k2 += 1
                if k2 - k + 1 >= 3 and tt[k2] - tt[k] >= 2:
                    rec = True
                break
            k += 1
        if not rec:
            continue
        cand = a
        for k in range(max(1, a - 3), min(m, a + 4)):
            if yy[k] > base + 0.15 and yy[k - 1] <= base + 0.15:
                cand = k
                break
        if cand < 6 or m - cand < 7:
            continue
        if tt[cand - 1] - tt[0] < 10 or tt[-1] - tt[cand] < 14:
            continue
        return "spike_recovery", (tt[cand - 1] + tt[cand]) / 2
    # --- changepoint scans (prefix sums, O(n)) ---
    sy = [0.0]
    sy2 = [0.0]
    st = [0.0]
    st2 = [0.0]
    sty = [0.0]
    for ti, yi in zip(tt, yy):
        sy.append(sy[-1] + yi)
        sy2.append(sy2[-1] + yi * yi)
        st.append(st[-1] + ti)
        st2.append(st2[-1] + ti * ti)
        sty.append(sty[-1] + ti * yi)

    def seg(a, b):
        return (b - a, sy[b] - sy[a], sy2[b] - sy2[a], st[b] - st[a],
                st2[b] - st2[a], sty[b] - sty[a])

    def sse_c(a, b):
        mm, ss, s2, _, _, _ = seg(a, b)
        return s2 - ss * ss / mm if mm > 0 else 0.0

    def sse_l(a, b):
        mm, ss, s2, stt, st2t, styt = seg(a, b)
        if mm <= 2:
            return 0.0
        den = mm * st2t - stt * stt
        if abs(den) < 1e-12:
            return sse_c(a, b)
        return max(0.0, (s2 - ss * ss / mm)
                   - (mm * styt - stt * ss) ** 2 / (mm * den))

    def slope(a, b):
        mm, ss, _, stt, st2t, styt = seg(a, b)
        den = mm * st2t - stt * stt
        return (mm * styt - stt * ss) / den if abs(den) > 1e-12 else 0.0

    bcc = (1e18, None)
    bcl = (1e18, None)
    for k in range(m):
        if k < 6 or m - k < 7:
            continue
        if tt[k - 1] - tt[0] < 10 or tt[-1] - tt[k] < 14:
            continue
        v1 = sse_c(0, k) + sse_c(k, m)
        if v1 < bcc[0]:
            bcc = (v1, k)
        v2 = sse_c(0, k) + sse_l(k, m)
        if v2 < bcl[0]:
            bcl = (v2, k)
    l0 = _med(yy[:15])
    l1 = _med(yy[-15:])
    # --- sustained_rise ---
    if l1 - l0 > 0.15 and bcl[1] is not None:
        k = bcl[1]
        implied = slope(k, m) * (tt[-1] - tt[k])
        late_early = _q(yy[-8:], 0.75) - _q(yy[k:k + 8], 0.75)
        if (implied >= 0.12 or late_early > 0.10) and bcl[0] < 0.95 * bcc[0]:
            thr_hi = l0 + max(0.08, 0.15 * (l1 - l0))
            onset = None
            for i in range(m):
                if s[i] > thr_hi and all(x > thr_hi for x in s[i:i + 3]):
                    onset = (tt[i - 1] + tt[i]) / 2 if i > 0 else tt[i]
                    break
            if onset is None:
                onset = (tt[k - 1] + tt[k]) / 2
            return "sustained_rise", onset
    # --- step_stable ---
    if bcc[1] is not None:
        k = bcc[1]
        shift = _med(yy[k:]) - _med(yy[:k])
        if shift > 0.045 and (l1 - l0) > 0.045:
            lc = _med(yy[k:k + 8]) - _med(yy[max(0, k - 8):k])
            if lc > 0.5 * shift and lc > 0.03:
                return "step_stable", (tt[k - 1] + tt[k]) / 2
    # --- rule C: only a 2-5 reading elevated tail inside 7 days ---
    if m > 10:
        base_med = _med(yy[:-8])
        base_q90 = _q(yy[:-8], 0.9)
        run = 0
        j = m - 1
        while j >= 0 and yy[j] > base_med + 0.12 and yy[j] > base_q90 + 0.03:
            run += 1
            j -= 1
        if 2 <= run <= 5:
            t_pre = tt[j] if j >= 0 else tt[0]
            if tt[-1] - (t_pre + tt[j + 1]) / 2 < 7:
                return "insufficient_data", None
    # --- late unconfirmed large elevation -> insufficient ---
    if bcc[1] is None:
        bb = (1e18, None)
        for k in range(2, m - 1):
            v1 = sse_c(0, k) + sse_c(k, m)
            if v1 < bb[0]:
                bb = (v1, k)
        if bb[1] is not None:
            k = bb[1]
            sh = _med(yy[k:]) - _med(yy[:k])
            if sh > 0.15 and (tt[-1] - tt[k] < 14 or m - k < 7):
                return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", ".")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", ".")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        try:
            with open(os.path.join(in_dir, name)) as f:
                d = json.load(f)
            lab, on = classify(d["timestamps"], d["values"])
        except Exception:
            lab, on = "insufficient_data", None
        out = {"label": lab, "onset_time": on}
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
