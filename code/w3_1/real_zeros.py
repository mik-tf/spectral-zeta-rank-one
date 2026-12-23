"""W3-1: real zeros of P=Z/C on [-L, 0) by rigorous Arb sign evaluation on a grid (step h);
each sign change is a certified zero (P real-analytic, no poles on s<0). Even counts per
gap are not excluded by this alone. Usage: real_zeros.py NAME M L h"""
import sys
from flint import acb, arb, ctx
from arbeval import Space
ctx.prec = 128
name, m = sys.argv[1], (None if sys.argv[2] == '-' else int(sys.argv[2])); L, h = float(sys.argv[3]), float(sys.argv[4])
sp = Space(name, m); K, J = 12, 2 * sp.d + 30
n = int(L / h); prev = None; zs = []; unk = 0
for i in range(1, n + 1):
    s = -i * h; v = sp.P(acb(s), K, J).real
    sg = 1 if v > 0 else -1 if v < 0 else 0
    if sg == 0: unk += 1; continue
    if prev is not None and sg != prev[1]: zs.append((s, prev[0]))
    prev = (s, sg)
print(f"{sp.name}: certified sign changes on [-{L},0): {len(zs)}; undetermined points {unk}")
print('  brackets:', ' '.join(f"({a:.3f},{b:.3f})" for a, b in zs))
