"""W3-1 Pass 4: independent mpmath check of G = P/F for HP2, OP2, HP3, CP6 (no flint in the mpmath branch).

Head sum plus binomial-Hurwitz tail (Hurwitz zeta by Euler-Maclaurin) at two truncations, compared with the Arb point value of p4_core.Gpoint (relative radius < 1e-12).
Points: box corners, left and right edge points, top edge. This is a cross-check, not a proof step.
Usage: python3 p4_indep.py KEY...   (exit 1 on any mismatch; refuses python -O)
"""
import sys
if not __debug__:
    raise SystemExit('refusing to run under python -O')
import mpmath as mp
import rm
from p4_core import Gpoint

mp.mp.dps = 120  # the head sums at Re s = -L cancel about 50 digits
BOX = {'HP2': ('-41/2', 384), 'OP2': ('-81/2', 1536), 'HP3': ('-41/2', 640), 'CP6': ('-25/2', 512)}


def mpf(x):
    f = rm.Fr(x)
    return mp.mpf(f.numerator) / f.denominator


B2 = None


def hz(w, X):
    """Hurwitz zeta(w, X) by Euler-Maclaurin (own code, so mpmath's zeta internals are not used)."""
    global B2
    if B2 is None:
        B2 = [mp.bernoulli(2 * k) / mp.factorial(2 * k) for k in range(1, 41)]
    N = int(abs(w) / 3) + 60
    tot = mp.fsum((X + n) ** (-w) for n in range(N))
    Y = X + N
    tot += Y ** (1 - w) / (w - 1) + Y ** (-w) / 2
    poch = w
    Yp = Y ** (-w - 1)
    for k in range(40):
        tot += B2[k] * poch * Yp
        poch *= (w + 2 * k + 1) * (w + 2 * k + 2)
        Yp /= Y * Y
    return tot


def make_P(S):
    a, q, d, c = mpf(str(S.aF)), mpf(str(S.qF)), S.d, [mpf(str(x)) for x in S.cF]

    def P(s, K, J):
        tot = mp.mpc(0)
        for k in range(1, K):
            x = a + k
            tot += sum(cl * x ** (d - 1 - 2 * l) for l, cl in enumerate(c)) * (x * x - a * a) ** (-s / 2)
        X = a + K
        w = mp.mpf(1)
        for j in range(J):
            tot += w * a ** (2 * j) * sum(cl * hz(s + 2 * j + 2 * l + 1 - d, X) for l, cl in enumerate(c))
            w *= (s / 2 + j) / (j + 1)
        return tot
    return P, q, d


bad = 0
for key in sys.argv[1:]:
    S = rm.Sp(key)
    P, q, d = make_P(S)
    L, T = BOX[key]
    pts = [('1/2', '0'), ('1/2', '8'), ('1/2', str(T // 2)), ('1/2', str(T)), ('-5', str(T)),
           (L, str(T)), (L, '64'), (L, '1/4'), ('-3/2', '1/4')]
    for re, im in pts:
        s = mp.mpc(mpf(re), mpf(im))
        F = hz(s + 1 - d, q)
        # head length K chosen so that a^2 |s| / (2 X^2) < 1/8: the binomial tail then converges fast
        K = int(2 * float(S.aF) * float(abs(s) + 1) ** 0.5) + 30
        g1, g2 = P(s, K, 160) / F, P(s, K + 20, 220) / F
        g, _, _ = Gpoint(S, rm.Fr(re), rm.Fr(im), tol=1e-12)
        dre = abs(mp.mpf(g.real.mid().str(40, radius=False)) - g2.real)
        dim = abs(mp.mpf(g.imag.mid().str(40, radius=False)) - g2.imag)
        sc = max(1, abs(g2))
        ok = abs(g1 - g2) < 1e-20 * sc and dre < 1e-10 * sc and dim < 1e-10 * sc
        bad += not ok
        print('%s s = %s + %si  G = %s  mp-mp %s  mp-arb %s  %s' % (
            key, re, im, mp.nstr(g2, 10), mp.nstr(abs(g1 - g2), 2),
            mp.nstr(max(dre, dim), 2), 'OK' if ok else 'MISMATCH'), flush=True)
print('MISMATCHES', bad)
sys.exit(1 if bad else 0)
