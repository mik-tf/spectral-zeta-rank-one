"""W3-1 (Hurwitz expansion plus residue terms, equivalent to paper eq. (5)): exact rational values Z_M(-2r)/C via zeta(-n, x) = -B_{n+1}(x)/(n+1) (the Hurwitz
expansion terminates at s=-2r, no pole is hit for these d). Prints sign pattern."""
from fractions import Fraction as Fr
from math import comb
from spec_data import space, check_poly
from functools import lru_cache
@lru_cache(None)
def B(n):  # Bernoulli numbers, B1 = -1/2
    if n == 0: return Fr(1)
    return -sum(comb(n + 1, k) * B(k) for k in range(n)) / (n + 1)
def Bpoly(n, x):
    return sum(comb(n, k) * B(k) * x ** (n - k) for k in range(n + 1))
def hz_neg(n, x):  # zeta(-n, x) = -B_{n+1}(x)/(n+1), n >= 0
    return -Bpoly(n + 1, x) / (n + 1)
def Zneg(name, m, r):
    S = space(name, m); C, c = check_poly(name, m, 5); a, d = S['a'], S['d']
    tot = Fr(0); poch = Fr(1)
    for j in range(r + 1):
        for l, cl in enumerate(c):
            w = -2 * r + 1 - d + 2 * j + 2 * l
            assert w != 1
            tot += poch * a ** (2 * j) * cl * hz_neg(-w, 1 + a)
        poch = poch * (Fr(-r) + j) / (j + 1)
    # residue terms: j > r with s+1-d+2j+2l = 1 at s=-2r; (s/2)_j has a simple zero there and
    # zeta(w,x) has residue 1, giving (1/2) prod_{i<j, i!=r}(i-r) a^{2j} c_l / j!
    for l, cl in enumerate(c):
        j = r + d // 2 - l
        if j > r and cl != 0:
            pr = Fr(1)
            for i in range(j):
                if i != r: pr *= (i - r)
            fj = 1
            for i in range(2, j + 1): fj *= i
            tot += Fr(1, 2) * pr * a ** (2 * j) * cl / fj
    return tot
for name, m in [('CP', 2), ('CP', 3), ('OP2', None), ('HP', 2), ('HP', 3)]:
    v = [Zneg(name, m, r) for r in range(0, 13)]
    print(f"{name}{m or ''}: Z(0)/C={v[0]}  signs r=0..12: {''.join('+' if x > 0 else '-' if x < 0 else '0' for x in v)}")
