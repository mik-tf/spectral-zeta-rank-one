"""W3-1 budget probe (NOT a certificate): point-evaluated quadrant labels of G=P/F on s=1/2+it
at step h, to count label changes (lower bound on certified segments) and time per point.
Usage: label_scan.py NAME M t0 t1 h"""
import sys, time
from flint import acb, arb, ctx
from arbeval import Space
ctx.prec = 80
def lab(g):
    x, y = float(g.real.mid()), float(g.imag.mid())
    return 0 if x > abs(y) else 1 if y > abs(x) else 2 if -x > abs(y) else 3
name, m = sys.argv[1], (None if sys.argv[2] == '-' else int(sys.argv[2]))
t0, t1, h = map(float, sys.argv[3:6]); sp = Space(name, m); T = time.time()
t, prev, ch, n, w, maxabs = t0, None, 0, 0, 0, 0.0
while t <= t1:
    s = acb(0.5, t); g = sp.P(s, *sp.params(t)) / sp.F(s); L = lab(g); n += 1
    if prev is not None and L != prev:
        ch += 1; d = (L - prev) % 4; w += 1 if d == 1 else -1 if d == 3 else 0
    prev = L; t += h
print(f"{sp.name} [{t0},{t1}] step {h}: points {n} label changes {ch} net quarter-turns {w} time {time.time()-T:.1f}s ({(time.time()-T)/n*1e3:.2f} ms/pt)")
