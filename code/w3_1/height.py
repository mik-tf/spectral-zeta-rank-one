"""W3-1: explicit large-height bound |G-1| on Re s = 1/2 (Lemma 7.1 of Xu-Xu arXiv:2612.33218,
generalised to any space whose multiplicity is C x Q(x^2) with mult/C <= x^{d-1}, shift q in {1/2, 1}).
Outward-rounded with python-flint arb.  Usage: python height.py"""
import sys
from fractions import Fraction as Fr
from flint import arb, ctx
from spec_data import space, coeffs, check_poly
ctx.prec = 128

def A_(fr):
    return arb(fr.numerator) / arb(fr.denominator)

def bound(name, m, T, K):
    S = space(name, m); C, c = check_poly(name, m, 5)
    a, d = A_(S['a']), S['d']
    mp_ = d // 2                       # m' = d/2 retained orders h < m'
    q_half = (S['a'].denominator == 2)  # a half-integer -> lattice 1/2+Z
    T = arb(T); X = arb(K) + a; pi2 = 2 * arb.pi()
    cabs = [abs(A_(x)) for x in c]
    # |s/2 + r| <= beta t for 0 <= r < m'  (s = 1/2 + it, t >= T)
    beta = (1 + ((2 * (mp_ - 1) + arb(1) / 2) / T) ** 2).sqrt() / 2
    def Bh(h):
        return sum(cabs[l] * (beta * T * a * a) ** (h - l) / arb.fac_ui(h - l) for l in range(min(h, len(c) - 1) + 1))
    def rho(p):  # prod_{r<=p} |r-s|/t <= rho(p)
        out = arb(1)
        for r in range(1, p + 1):
            out *= (1 + ((arb(r) - arb(1) / 2) / T) ** 2).sqrt()
        return out
    def eps(p):
        return arb(2) ** (arb(1) / 2 - p) if q_half else arb(0)
    def zt(p):  # zeta(p + 1/2) bounds both |zeta(1-s+p)| and its reciprocal
        return (arb(p) + arb(1) / 2).zeta()
    L = (T / pi2) ** (d - 1) * (1 - eps(d - 1)) / zt(d - 1)
    U = lambda p: (T / pi2) ** p * rho(p) * (1 + eps(p)) * zt(p)
    Aterm = (1 - a * a / (a + 1) ** 2) ** (-arb(1) / 4) * X ** (d - arb(1) / 2) / (d - arb(1) / 2)
    Bterm = sum(Bh(h) * X ** (d - arb(1) / 2 - 2 * h) / (d - arb(1) / 2 - 2 * h) for h in range(mp_))
    Cterm = Bh(mp_) * (1 - a * a / X ** 2) ** (-mp_ - arb(1) / 4) * 2 / (X - 1).sqrt()
    Dterm = sum(Bh(h) * U(d - 1 - 2 * h) for h in range(1, mp_))
    parts = [Aterm / L, Bterm / L, Cterm / L, Dterm / L]
    return parts, sum(parts)

def fmt(x):
    return float(x.upper())

if __name__ == '__main__':
    rows = []
    # code check against Table 2 of the paper (our constants are sharper, so sums must be smaller)
    for name, m, T, K in [('CP', 2, 256, 6), ('CP', 3, 256, 8), ('CP', 4, 256, 9), ('CP', 5, 512, 14)]:
        p, s = bound(name, m, T, K); rows.append((f"{name}{m}", T, K, [fmt(x) for x in p], fmt(s)))
    # search smallest power-of-2-ish T with sum < 1 and best K
    for name, m in [('OP2', None), ('HP', 2), ('HP', 3), ('CP', 6)]:
        best = None
        for T in [64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048, 3072, 4096, 6144, 8192]:
            cand = min(((fmt(bound(name, m, T, K)[1]), K) for K in range(2, 60, 2)))
            if cand[0] < 1:
                best = (T, cand[1]); break
        T, K = best
        p, s = bound(name, m, T, K); rows.append((f"{name}{m or ''}", T, K, [fmt(x) for x in p], fmt(s)))
        # also report value at a target 0.77 like the paper
    for r in rows:
        print(r[0], 'T=%d K=%d' % (r[1], r[2]), 'A,B,C,D/L=' + ','.join('%.3g' % x for x in r[3]), 'sum<=%.4f' % r[4])
