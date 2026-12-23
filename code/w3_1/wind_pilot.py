"""W3-1 winding pilot: certified quadrant labels of G = P/F along s = 1/2 + i t, t in [t0, t1].
Each segment is enclosed in one acb ball; label L in {0,1,2,3} certified when Re G>0, Im G>0,
-Re G>0, -Im G>0 holds on the whole ball; otherwise bisect (depth cap). Adjacent labels must differ
by at most 1 (mod 4) for the arg change to be determined; the net change/4 is the winding along the
piece. Prints segment count and time so the |t|<=1024 budget can be extrapolated.
Usage: wind_pilot.py NAME M t0 t1"""
import sys, time
from flint import acb, arb, ctx
from arbeval import Space
ctx.prec = 110

def label(g):
    if g.real > 0: return 0
    if g.imag > 0: return 1
    if g.real < 0: return 2
    if g.imag < 0: return 3
    return None

def run(sp, t0, t1, cap=40):
    segs, labs, fails = 0, [], 0
    stack = [(t1, t0)]  # process in increasing t
    out = []
    while stack:
        b, a = stack.pop()
        mid, rad = (a + b) / 2, (b - a) / 2
        s = acb(arb(0.5), arb(mid, rad))
        K, J = sp.params(b)
        P = sp.P(s, K, J)
        lab = label(P / sp.F(s)) if P is not None else None
        segs += 1
        if lab is None and (b - a) > 2.0 ** -cap:
            stack.append((b, mid)); stack.append((mid, a)); continue
        if lab is None: fails += 1
        out.append(lab)
    wind = 0; bad = 0
    for u, v in zip(out, out[1:]):
        if u is None or v is None: bad += 1; continue
        dlt = (v - u) % 4
        if dlt == 1: wind += 1
        elif dlt == 3: wind -= 1
        elif dlt == 2: bad += 1
    return segs, len(out), wind, bad, fails, out[0], out[-1]

if __name__ == '__main__':
    name, m, t0, t1 = sys.argv[1], (None if sys.argv[2] == '-' else int(sys.argv[2])), float(sys.argv[3]), float(sys.argv[4])
    sp = Space(name, m); T = time.time()
    segs, leaves, w, bad, fails, l0, l1 = run(sp, t0, t1)
    print(f"{sp.name} t in [{t0},{t1}]: evals {segs} leaves {leaves} quarter-turns {w} ambiguous {bad} fails {fails} labels {l0}->{l1} time {time.time()-T:.2f}s")
