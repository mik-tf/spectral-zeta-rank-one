"""Non-rigorous sanity checks for height.py: (i) the functional-equation identity used in (8);
(ii) the true |G-1| at a few heights is below the certified bound."""
import mpmath as mp
from spec_data import space, check_poly, Z_hurwitz
mp.mp.dps = 40
s = mp.mpc(0.5, 300); p = 7
lhs = abs(mp.zeta(s - p)); rhs = (2*mp.pi)**(-p) * abs(mp.zeta(1 - s + p)) * mp.fprod(abs(r - s) for r in range(1, p + 1))
print('FE identity rel err', mp.nstr(abs(lhs - rhs) / lhs, 3))
for name, m, ts in [('OP2', None, [100, 300, 1024]), ('HP', 2, [60, 256])]:
    S = space(name, m); C, c = check_poly(name, m, 5); d = S['d']
    for t in ts:
        s = mp.mpc(0.5, t)
        P = Z_hurwitz(C, c, S['a'], d, s, J=140, K=40, mult=S['mult']) / (mp.mpf(C.numerator) / C.denominator)
        F = mp.zeta(s + 1 - d, 0.5)
        print(name, m, 't=%d' % t, '|G-1|=', mp.nstr(abs(P / F - 1), 4))
