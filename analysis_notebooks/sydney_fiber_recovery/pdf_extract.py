# Exact dot coordinates from the vector figures in the Simpson et al. Nat Med 2022 article PDF.
# Each panel: dots of one fill colour inside a box on a page; axes calibrated from the tick-mark
# line segments and the numeric tick labels beside them (a straight-line fit, residual reported).
# Imported by sydney_fiber_recovery.py.
import pymupdf, numpy as np, re, collections


def panel(page, box, colours, size_rng, xvals=None, yvals=None):
    x0, y0, x1, y1 = box
    dots = []
    for d in page.get_drawings():
        r = d["rect"]; f = d.get("fill")
        if f is None or not (size_rng[0] <= r.width <= size_rng[1]) or abs(r.width - r.height) > 0.3: continue
        cx, cy = r.x0 + r.width / 2, r.y0 + r.height / 2
        if not (x0 <= cx <= x1 and y0 <= cy <= y1): continue
        for name, col in colours.items():
            if max(abs(a - b) for a, b in zip(f, col)) < 0.05: dots.append((name, cx, cy))
    # tick marks: short axis-aligned line segments
    hz, vt = [], []
    for d in page.get_drawings():
        for it in d["items"]:
            if it[0] != "l": continue
            a, b = it[1], it[2]
            if not (x0 - 30 <= a.x <= x1 + 5 and y0 - 5 <= a.y <= y1 + 30): continue
            L = abs(a.x - b.x) + abs(a.y - b.y)
            if 1 < L < 6:
                if abs(a.y - b.y) < 0.05: hz.append((min(a.x, b.x), max(a.x, b.x), a.y))
                elif abs(a.x - b.x) < 0.05: vt.append((a.x, min(a.y, b.y), max(a.y, b.y)))
    # numeric labels
    labs = []
    for b in page.get_text("dict")["blocks"]:
        for l in b.get("lines", []):
            for s in l["spans"]:
                t = s["text"].strip().replace(",", "")
                if re.fullmatch(r"\d+(\.\d+)?", t):
                    bb = s["bbox"]; labs.append((float(t), (bb[0] + bb[2]) / 2, (bb[1] + bb[3]) / 2, bb))
    def fit(ticks, axis):
        pairs = []
        for t in ticks:
            if axis == "y":                       # label to the left of the tick, same height
                c = [l for l in labs if l[3][2] <= t[0] + 1 and t[0] - l[3][2] < 12 and abs(l[2] - t[2]) < 3]
                if c: pairs.append((t[2], min(c, key=lambda l: t[0] - l[3][2])[0]))
            else:                                 # label below the tick, same x
                c = [l for l in labs if l[3][1] >= t[2] - 1 and l[3][1] - t[2] < 12 and abs(l[1] - t[0]) < 4]
                if c: pairs.append((t[0], min(c, key=lambda l: l[3][1] - t[2])[0]))
        pairs = sorted(set(pairs))
        vals = xvals if axis == "x" else yvals
        if len(pairs) < 2 and vals is not None:      # labels drawn as outlines: assign values in axis order
            # real ticks share an anchor: x ticks hang from one axis height, y ticks end at one x
            anchor = collections.Counter(round(t[1], 1) for t in ticks)
            best = None
            for a, _ in anchor.most_common():
                sel = [t for t in ticks if abs(t[1] - a) < 0.15]
                p = sorted(set(round(t[0] if axis == "x" else t[2], 1) for t in sel))
                m = []
                for q in p:
                    if m and q - m[-1][-1] < 1.6: m[-1].append(q)
                    else: m.append([q])
                if len(m) == len(vals): best = sel; break
            pos = sorted(t[0] if axis == "x" else t[2] for t in (best or ticks))
            merged = []
            for q in pos:
                if merged and q - merged[-1][-1] < 1.6: merged[-1].append(q)
                else: merged.append([q])
            pos = [np.mean(m) for m in merged]
            if axis == "y": pos = pos[::-1]          # page y grows downward
            if len(pos) != len(vals): raise ValueError(f"{axis}: {len(pos)} ticks for {len(vals)} values: {pos}")
            pairs = list(zip(pos, vals))
        A = np.array(pairs); k = np.polyfit(A[:, 0], A[:, 1], 1)
        return k, pairs, np.abs(np.polyval(k, A[:, 0]) - A[:, 1]).max()
    if xvals == "categorical": kx, px, ex = np.array([1.0, 0.0]), [], 0.0   # keep page x
    else: kx, px, ex = fit(vt, "x")
    ky, py, ey = fit(hz, "y")
    out = [(n, float(np.polyval(kx, cx)), float(np.polyval(ky, cy))) for n, cx, cy in dots]
    return out, dict(x_ticks=px, y_ticks=py, x_resid=ex, y_resid=ey)
