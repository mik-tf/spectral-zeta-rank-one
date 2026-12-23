"""W3-1 Pass 6: compare the ball evaluator ratio_G with the mpmath values in the p6_indep.py logs. A cross-check, not a proof step.

Usage: python3 p6_contain.py LOG...    Exit 1 on any failure.

The printed mpmath value (30 digits) becomes a ball g0 with a relative rounding radius of 1e-29 per component.
At every point:  the point enclosure must overlap g0;  the enclosure on a wide ball around the point must contain g0.
"""
import re
import sys
from flint import arb, acb, ctx
from rm import Sp
from p6_cert import ratio_G

ctx.prec = 256


def num(t):
    x = arb(t)
    return x + abs(x) * arb(0, 1e-29)


n = bad = 0
for f in sys.argv[1:]:
    for l in open(f):
        m = re.match(r'(\w+) s = (\S+) \+ (\S+)i  G = \((\S+) \+ (\S+)j\)', l)
        if not m:
            continue
        k, x, y, gr, gi = m.groups()
        assert len(re.sub(r'\D', '', gr).lstrip('0')) >= 26, 'log printed with too few digits'
        g0 = acb(num(gr), num(gi))
        r = 0.001 if float(x) > -30 else 0.01
        g = ratio_G(Sp(k), acb(arb(x), arb(y)))
        w = ratio_G(Sp(k), acb(arb(x) + arb(0, r), arb(y)))
        ok = g is not None and w is not None and bool(g.overlaps(g0)) and bool(w.contains(g0))
        n += 1
        bad += not ok
        print(k, x, y, 'abs(dG) <=', abs(g - g0).upper().str(3, radius=False) if g is not None else None, 'wide radius', r, 'OK' if ok else 'FAIL')
print('points', n, 'FAILURES', bad)
sys.exit(1 if bad or not n else 0)
