"""W3-1 Pass 3: independent mpmath check of G = P/F for RP^4 (no flint in the mpmath branch).

Head sum plus binomial-Hurwitz tail at two truncations, compared with the Arb enclosure of rm.py.
Points: box corners, left edge, ray, and G(1/2). This is a cross-check, not a proof step.
Usage: python3 p3_rp4_indep.py     (exit 1 on any mismatch; refuses python -O)
"""
import sys
if not __debug__:
    raise SystemExit('refusing to run under python -O')
import mpmath as mp
from flint import acb, ctx
import rm

mp.mp.dps = 90
a = mp.mpf(3) / 4


def P(s, K, J):
    tot = mp.mpc(0)
    for k in range(1, K):
        x = k + a
        tot += (x**3 - x / 16) * (x * x - a * a) ** (-s / 2)
    X = K + a
    w = mp.mpf(1)
    for j in range(J):
        tot += w * a ** (2 * j) * (mp.zeta(s - 3 + 2 * j, X) - mp.zeta(s - 1 + 2 * j, X) / 16)
        w *= (s / 2 + j) / (j + 1)
    return tot


PTS = [('1/2', '0'), ('1/2', '8'), ('1/2', '64'), ('-15', '64'), ('-15', '32'), ('-15', '1/4'),
       ('-15', '0'), ('-33', '1/4'), ('-57', '1/4')]
S = rm.Sp('RP4')
bad = 0
for re, im in PTS:
    s = mp.mpc(mp.mpf(rm.Fr(re).numerator) / rm.Fr(re).denominator, mp.mpf(rm.Fr(im).numerator) / rm.Fr(im).denominator)
    F = mp.zeta(s - 3, a)
    g1, g2 = P(s, 30, 70) / F, P(s, 40, 90) / F
    z = acb(rm.A(re), rm.A(im))
    ctx.prec = 128
    K, J, p = rm.auto(S, z)
    while True:
        ctx.prec = p
        g = S.Gdir(z, K, J)
        if g is not None and g.real.rad() < 1e-20 and g.imag.rad() < 1e-20:
            break
        p *= 2
        if p > 100000:
            raise SystemExit('precision blow-up')
    dre = abs(mp.mpf(g.real.mid().str(40, radius=False)) - g2.real)
    dim = abs(mp.mpf(g.imag.mid().str(40, radius=False)) - g2.imag)
    ok = abs(g1 - g2) < 1e-20 and dre < 1e-18 and dim < 1e-18
    bad += not ok
    print('s = %s + %si  G = %s  |G-1| = %s  mp-mp %s  mp-arb %s  %s' % (
        re, im, mp.nstr(g2, 12), mp.nstr(abs(g2 - 1), 10), mp.nstr(abs(g1 - g2), 2),
        mp.nstr(max(dre, dim), 2), 'OK' if ok else 'MISMATCH'), flush=True)
print('MISMATCHES', bad)
sys.exit(1 if bad else 0)
