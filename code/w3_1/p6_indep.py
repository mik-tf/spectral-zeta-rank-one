"""W3-1 Pass 6: independent mpmath check (no flint anywhere). A cross-check, not a proof step.

Usage: python3 p6_indep.py KEY...    KEY in HP2, CP6, HP3.  Exit 1 on any failure.

Own spectral polynomial from the multiplicity formula, own evaluation of
  P(s) = sum_{k>=1} p(a+k) ((a+k)^2 - a^2)^(-s/2)  as head k < K plus binomial tail in zeta(w, K+a), with
  zeta(w, q+n) = zeta(w, q) - sum_{i<n} (q+i)^(-w) for Re w <= 2 and Euler-Maclaurin for Re w > 2.
At every point:  two truncations agree;  abs(H-1) < 1.
For Re s <= -R0 also the Lemma C chain, coded again from the written formulas:
  abs(F) >= Flow(M),  abs(G-1-u) <= g(M),  abs(H-1) <= B(M) < 1.
Last, B(M) < 1 on a grid of step 1/8 for M in [M0, Mbig + 200].
"""
import sys
from math import comb
from multiprocessing import Pool
import mpmath as mp
if not __debug__:
    raise SystemExit('refusing to run under python -O')

mp.mp.dps = 420
mpf, mpc = mp.mpf, mp.mpc
# key: d, 2a, 2q, 2L, R0, Mbig, multiplicity up to a constant factor
DATA = {'HP2': (8, 5, 1, 41, 104, 250), 'CP6': (12, 6, 2, 25, 149, 700), 'HP3': (12, 7, 1, 41, 207, 900)}
V = mpf(9) / 10


def mult(key, k):
    if key == 'CP6':
        return mpf(2 * k + 6) * comb(k + 5, 5) ** 2
    m = int(key[2])
    return mpf((2 * k + 2 * m + 1) * comb(k + 2 * m, 2 * m) * comb(k + 2 * m - 1, 2 * m - 1)) / (k + 1)


def poly(key):
    """c_l with mult(k)/lead = sum_l c_l x^(d-1-2l), x = k + a, by a linear solve; checked at extra k."""
    d, a = DATA[key][0], mpf(DATA[key][1]) / 2
    n = d // 2
    M = mp.matrix(n, n); r = mp.matrix(n, 1)
    for i in range(n):
        for l in range(n):
            M[i, l] = (i + 1 + a) ** (d - 1 - 2 * l)
        r[i] = mult(key, i + 1)
    c = mp.lu_solve(M, r)
    c = [x / c[0] for x in c]
    lead = mult(key, 1) / sum(c[l] * (1 + a) ** (d - 1 - 2 * l) for l in range(n))
    for k in (20, 33):
        assert abs(mult(key, k) / lead / sum(c[l] * (k + a) ** (d - 1 - 2 * l) for l in range(n)) - 1) < mpf(10) ** -300
    return [mpf(0) if abs(x) < mpf(10) ** -300 else x for x in c]


BERN = [mp.bernoulli(2 * k) / mp.factorial(2 * k) for k in range(1, 61)]


def zq(w, q):
    return (mpf(2) ** w - 1) * mp.zeta(w) if q != 1 else mp.zeta(w)


def hz(w, q, n):
    """zeta(w, q + n)"""
    if w.real <= 2:
        return zq(w, q) - mp.fsum((q + i) ** (-w) for i in range(n))
    N = int(abs(w) / 2) + 80
    X = q + n
    Y = X + N
    t = mp.fsum((X + i) ** (-w) for i in range(N)) + Y ** (1 - w) / (w - 1) + Y ** (-w) / 2
    f = w * Y ** (-w - 1)
    for k in range(60):
        t += BERN[k] * f
        f *= (w + 2 * k + 1) * (w + 2 * k + 2) / Y ** 2
    return t


class C:
    def __init__(self, key):
        d, a2, q2, L2, self.R0, self.Mbig = DATA[key]
        self.key, self.d, self.a, self.q = key, d, mpf(a2) / 2, mpf(q2) / 2
        self.c, self.half = poly(key), q2 == 1
        self.lam, self.L = 2 * mp.pi ** 2 * self.a ** 2, mpf(L2) / 2

    def p(self, x):
        return sum(c * x ** (self.d - 1 - 2 * l) for l, c in enumerate(self.c))

    def F(self, s):
        return zq(s + 1 - self.d, self.q)

    def P(self, s, K, J):
        a, d, nl = self.a, self.d, len(self.c)
        t = mp.fsum(self.p(a + k) * ((a + k) ** 2 - a * a) ** (-s / 2) for k in range(1, K))
        b, w = [mpc(0)] * (J + nl - 1), mpf(1)
        for j in range(J):
            for l, c in enumerate(self.c):
                b[j + l] += w * c
            w *= a * a * (s / 2 + j) / (j + 1)
        n = int(K + a - self.q)
        return t + mp.fsum(b[k] * hz(s + 1 - d + 2 * k, self.q, n) for k in range(len(b)))

    # ---- Lemma C, coded from the written statement; pointwise in M, J = floor(M/2) + 2 ----
    def zall(self):
        lo, best = -self.d // 2 - 2, mp.zeta(2, self.q)
        with mp.workdps(20):
            for i in range(200):
                u = mpc(lo + mpf(2 - lo) * i / 199, 0.25)
                best = max(best, abs(zq(u, self.q)))
            x = mpf(1) / 2
            while x >= lo:
                best = max([best] + [abs(zq(mpc(x, mpf(i) / 80), self.q)) for i in range(21)])
                x -= 2
        return best

    def flow(self, M):
        r = 2 * mp.gamma(M) * mp.exp(-1 / (32 * (M - 1))) * (2 * mp.pi) ** (-M) * mp.sinh(mp.pi / 8) * (2 - mp.zeta(M))
        return r * (1 - mpf(2) ** (1 - M)) if self.half else r

    def g(self, M, Zall):
        d, a, lam, tp = self.d, self.a, self.lam, 2 * mp.pi
        J = int(mp.floor(M / 2)) + 2
        z2 = 2 - mp.zeta(M)
        two = lambda e: mpf(2) ** e
        tot, Aj = mpf(0), mpf(1)
        for j in range(J):
            for l, c in enumerate(self.c):
                k = j + l
                mu = M - 2 * k
                if (j, l) in ((0, 0), (1, 0)) or mu < mpf(d) / 2 + 1:
                    continue
                den = mp.fprod(M - i for i in range(2 * j + 1, 2 * k + 1))
                psi = mp.zeta(mu) / z2
                if self.half:
                    psi *= (1 + two(1 - mu)) / (1 - two(1 - M))
                tot += abs(c) * Aj * tp ** (2 * l) / den * psi
            if M - 1 - 2 * j <= 0:
                break
            Aj *= lam / ((j + 1) * (M - 1 - 2 * j))
        eps = 3 * two(1 - M) / (1 - two(1 - M)) if self.half else mpf(0)
        R1 = ((mp.zeta(M - 2) - 1) * (1 + eps) + eps + mp.zeta(M) - 1) / z2
        tot += lam * R1 / (M - 2) + lam * (d - 3 + 2 / M) / ((M - 1) * (M - 2))
        Sc = sum(abs(c) for c in self.c)
        c2 = two((M - d + mpf(1) / 4) / 2 + 1)
        mid = Sc * c2 * Zall * a ** (M + 4) / (a * a - 1)
        nu0 = (a / (a + 1)) ** 2
        rem = Sc * (a * a / V) ** J * (1 + V) ** ((M - d) / 2) * mp.exp(mp.pi / 16) * mp.zeta(3, a + 1) / (1 - nu0 / V)
        lat, y = mpf(0), self.q
        while y <= a:
            py = self.p(y)
            if abs(py) > mpf(10) ** -200:
                lat += abs(py) * y ** (M - d) * c2 * J * (a / y) ** (2 * (J - 1))
            y += 1
        return tot + (mid + rem + lat) / self.flow(M)

    def B(self, M, Zall):
        return mp.exp(-self.lam * M / (M * M + mpf(1) / 16)) * self.g(M, Zall) + self.lam ** 2 / (2 * M * M)


def point(a):
    key, re, im, Zall = a
    S = C(key)
    s = mpc(mpf(re), mpf(im))
    F, K = S.F(s), int(2 * S.a * mp.sqrt(abs(s) + 1)) + 20
    Js = int(abs(s) / 2) + 50
    g1, g2 = S.P(s, K, Js) / F, S.P(s, K + 9, Js + 20) / F
    z = S.d - s
    u = S.lam / z
    h = abs(g2 / mp.exp(u) - 1)
    ok = h < 1 and abs(g1 - g2) < mpf(10) ** -15 * abs(g2)
    line = '%s s = %s + %si  G = %s  |H-1| %s  trunc diff %s' % (key, re, im, mp.nstr(g2, 30), mp.nstr(h, 6), mp.nstr(abs(g1 - g2), 2))
    if -s.real >= S.R0:
        M = z.real
        fl, gb, B = S.flow(M), S.g(M, Zall), S.B(M, Zall)
        x = abs(g2 - 1 - u)
        ok = ok and abs(F) >= fl and x <= gb and h <= B < 1
        line += '  | |F|/Flow %s  |G-1-u| %s <= %s  B %s' % tuple(mp.nstr(t, 5) for t in (abs(F) / fl, x, gb, B))
    return bool(ok), line + ('  OK' if ok else '  FAIL')


def grid(a):
    key, i0, Zall = a
    mp.mp.dps = 40
    S = C2(key)
    M0 = S.d + S.R0
    return max((S.B(M0 + mpf(i) / 8, Zall), i) for i in range(i0, 8 * (S.Mbig + 200 - M0) + 1, 32))


def C2(key):
    mp.mp.dps = 420
    S = C(key)
    mp.mp.dps = 40
    return S


if __name__ == '__main__':
    bad = 0
    with Pool(int(sys.argv.pop(1)[1:]) if sys.argv[1][0] == '-' else 5) as pool:
        for key in sys.argv[1:]:
            S = C(key)
            Zall, L, R0 = S.zall(), int(S.L + mpf(1) / 2), S.R0
            step = (R0 - L) // 6
            pts = [(str(-(L + i * step)), '0.25') for i in range(6)] + [('-%d.5' % (R0 - 7), '0.25'), (str(-R0), '0.25')]
            cut = lambda x: '-%d.5' % (x + x % 2)                # 2m - 1/2 = -(even) - 1/2
            pts += [(cut(x), im) for x in (L + 3, (L + R0) // 2, R0 - 3) for im in ('0', '0.125', '0.25')]
            pts += [(str(-R0 - 30), '0.25'), (cut(R0 + 1), '0'), (cut(R0 + 40), '0.125')]
            for ok, line in pool.imap(point, [(key, r, i, Zall) for r, i in pts]):
                bad += not ok
                print(line, flush=True)
            b, i = max(pool.map(grid, [(key, i, Zall) for i in range(32)]))
            bad += not b < 1
            print('%s Zall (sampled) %s, max over grid of B(M) = %s at M = %s' % (key, mp.nstr(Zall, 8), mp.nstr(b, 8), S.d + R0 + i / 8), flush=True)
    print('FAILURES', bad)
    sys.exit(1 if bad else 0)
