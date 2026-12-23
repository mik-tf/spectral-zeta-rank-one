"""W3-1 Pass 5: effective Lemma C for H = G e^(-lambda/z), z = d - s, on the far ray and cuts.

Region: Re s <= -R0 with Im s = 1/4 (ray) or Re s = 2m - 1/2, |Im s| <= 1/4 (thin strip cuts).
In z = d - s: M = Re z >= M0 = d + R0, |Im z| <= 1/4, and |u - 1| >= 1/4 for every Hurwitz argument u.

|H - 1| <= exp(-lam M/(M^2 + 1/16)) |G - 1 - u| + lam^2/(2 M^2),   u = lam/z, lam = 2 pi^2 a^2.
|G - 1 - u| <= Main + J10 + (Mid + Rem + Lam)/Flow, every piece an explicit outward rounded Arb bound
(see PASS5_UNCONDITIONAL_CLOSURE.md, section 3).  Interval sweep [M1, M2] of width <= 2 from M0 to Mbig,
then a closed tail bound for all M >= Mbig.  Prints one JSON line per space.
"""
import sys, json
from fractions import Fraction as Fr
from flint import arb, acb, ctx
from rm import Sp, A

ctx.prec = 256
PI = arb.pi()
TWO = arb(2)
W = 2           # sweep step (= interval width) in M
LO_PAD = 2      # Zall rectangle extends this far below 1 - mu* (non main terms classified at M1)


def zr(x):
    return arb(x).zeta()


def gt1(x):
    return x > 1


class LemmaC:
    def __init__(self, key, v):
        self.sp = sp = Sp(key)
        self.d = sp.d
        self.half = sp.qF == Fr(1, 2)
        self.lam = 2 * PI ** 2 * sp.a ** 2
        self.mus = Fr(sp.d, 2) + 1
        self.Sc = sum(sp.cabs, arb(0))
        self.v = A(v)
        self.nu0 = sp.a ** 2 / (sp.a + 1) ** 2
        assert self.v > self.nu0 and self.v < 1
        self.Zall = self.zall()

    # ---- sup |zeta(u, q)| over the Hurwitz arguments that occur in non main terms ----
    def zall(self):
        sp, q = self.sp, self.sp.q
        lo = 1 - self.mus - LO_PAD
        # arguments 2 <= Re u <= d + 1 also occur (k = j + l <= J - 1 + d/2 - 1): there
        # |zeta(u, q)| <= zeta(Re u, q), convex in Re u, so the two endpoint values bound it
        best = self._mx(arb(2).zeta(q), arb(self.d + 1).zeta(q))
        # ray: Im u = 1/4, Re u in [lo, 2] (conjugate symmetric, so Im u = -1/4 is the same)
        n = int((2 - lo) * 64)
        for i in range(n):
            x0 = A(lo) + (A(2) - A(lo)) * i / n
            x1 = A(lo) + (A(2) - A(lo)) * (i + 1) / n
            xm, xr = (x0 + x1) / 2, (x1 - x0) / 2
            u = acb(arb(xm.mid(), xr.upper()), arb(1) / 4)
            best = self._mx(best, abs(u.zeta(acb(q))))
        # cuts: Re u = 1/2 - 2n in [lo, 2], Im u in [0, 1/4]
        x = Fr(1, 2)
        while x >= lo:
            m = 32
            for i in range(m):
                y0, y1 = arb(i) / (4 * m), arb(i + 1) / (4 * m)
                u = acb(A(x), arb(((y0 + y1) / 2).mid(), ((y1 - y0) / 2).upper()))
                best = self._mx(best, abs(u.zeta(acb(q))))
            x -= 2
        return best

    @staticmethod
    def _mx(a, b):
        return arb(max(a.upper(), b.upper()))

    # ---- pieces ----
    def Psi(self, M, mu):
        M, mu = A(M), A(mu)
        if self.half:
            return zr(mu) * (1 + TWO ** (1 - mu)) / ((2 - zr(M)) * (1 - TWO ** (1 - M)))
        return zr(mu) / (2 - zr(M))

    def Aj(self, M, j):
        M = A(M)
        r = arb(1)
        for i in range(j):
            r = r * self.lam / ((i + 1) * (M - 1 - 2 * i))
        return r

    def term(self, M, j, l):
        Mf = Fr(M)
        k = j + l
        t = self.sp.cabs[l] * self.Aj(Mf, j) * (2 * PI) ** (2 * l)
        for i in range(2 * j + 1, 2 * j + 2 * l + 1):
            t = t / (A(Mf) - i)
        return t * self.Psi(Mf, Mf - 2 * k)

    def main(self, M1):
        """explicit sum of all main terms (M1 - 2k >= mu*), k >= 1, (j, l) != (1, 0); decreasing in M."""
        tot, n, j = arb(0), 0, 0
        while 2 * j + self.mus <= M1:
            for l in range(self.sp.L):
                k = j + l
                if k == 0 or (j == 1 and l == 0) or M1 - 2 * k < self.mus:
                    continue
                tot += self.term(M1, j, l)
                n += 1
            j += 1
        return tot, n

    def J10(self, M1):
        M = A(M1)
        eps = 3 * TWO ** (1 - M) / (1 - TWO ** (1 - M)) if self.half else arb(0)
        R1 = ((zr(M - 2) - 1) * (1 + eps) + eps + (zr(M) - 1)) / (2 - zr(M))
        return R1 / (M - 2) * self.lam + self.lam * ((self.d - 3) + 2 / M) / ((M - 1) * (M - 2))

    def flow(self, M1):
        M = A(M1)
        f = 2 * M.gamma() * (-1 / (32 * (M - 1))).exp() * (2 * PI) ** (-M) * (PI / 8).sinh() * (2 - zr(M))
        if self.half:
            f = f * (1 - TWO ** (1 - M))
        return f

    def env(self, M1, M2):
        """Mid + Rem + Lam upper bound for all M in [M1, M2]; J(M) = floor(M/2) + 2 in (M/2 + 1, M/2 + 2]."""
        sp, a = self.sp, self.sp.a
        m1, m2 = A(M1), A(M2)
        c2 = TWO ** ((m2 - self.d + arb(1) / 4) / 2 + 1)      # 2^(sigma + 1), base sqrt 2 > 1
        Jup = m2 / 2 + 2
        mid = self.Sc * c2 * self.Zall * a ** (m2 + 4) / (a ** 2 - 1)
        v = self.v
        rem = (self.Sc * (a ** 2 / v) ** Jup * (1 + v) ** ((m2 - self.d) / 2) * (PI / 16).exp()
               * arb(3).zeta(a + 1) / (1 - self.nu0 / v))
        lam = arb(0)
        for y, py in sp.Y:
            yb = y ** ((m1 if y < 1 else m2) - self.d)
            lam += abs(py) * yb * c2 * Jup * (a / y) ** (2 * (Jup - 1))
        return mid + rem + lam

    def B(self, M1, M2):
        m1, m2 = A(M1), A(M2)
        mn, n = self.main(M1)
        g = mn + self.J10(M1) + self.env(M1, M2) / self.flow(M1)
        ex = (-self.lam * m2 / (m2 ** 2 + arb(1) / 16)).exp()
        return ex * g + self.lam ** 2 / (2 * m1 ** 2), n

    # ---- tail M >= Mbig ----
    def tail(self, Mbig, j0):
        sp = self.sp
        mb = A(Mbig)
        assert mb > self.lam + 1
        assert Mbig - 2 * (j0 - 1 + sp.L - 1) >= self.mus
        qb = self.lam / (mb - 1)
        ex = arb(0)
        for j in range(j0):
            for l in range(sp.L):
                if (j, l) in ((0, 0), (1, 0)):
                    continue
                ex += self.term(Mbig, j, l)
        geo = sum(((sp.cabs[l] * (2 * PI / A(self.mus)) ** (2 * l)) for l in range(sp.L)), arb(0))
        mainT = ex + self.Aj(Mbig, j0) / (1 - qb) * geo * self.Psi(Mbig, self.mus)
        # envelope ratio decreasing for M >= Mbig
        beta = sp.a * max(TWO.sqrt().upper(), ((1 + self.v) / self.v).sqrt().upper())
        mono = bool(mb.digamma() > (2 * PI * beta).log() + 1 / mb)
        g = mainT + self.J10(Mbig) + self.env(Mbig, Mbig) / self.flow(Mbig)
        return g + self.lam ** 2 / (2 * mb ** 2), mono


def run(key, v, M0, Mbig, j0=3):
    L = LemmaC(key, v)
    worst, worstM, nmax, fails = arb(0), None, 0, []
    M1 = Fr(M0)
    while M1 < Mbig:
        M2 = min(M1 + W, Fr(Mbig))
        b, n = L.B(M1, M2)
        nmax = max(nmax, n)
        if not (b < 1):
            fails.append(str(M1))
        if b.upper() > worst.upper():
            worst, worstM = arb(b.upper()), str(M1)
        M1 = M2
    bt, mono = L.tail(Mbig, j0)
    ok = (not fails) and bool(bt < 1) and mono
    return dict(key=key, d=L.d, lam=L.lam.mid().str(6), v=str(v), M0=str(M0), R0=str(Fr(M0) - L.d),
                Mbig=str(Mbig), Zall=L.Zall.upper().str(6), sweep_max=worst.upper().str(6), at=worstM,
                tail=arb(bt.upper()).str(6), tail_monotone=mono, max_main_terms=nmax,
                fails=fails, ok=ok, c=arb(max(worst.upper(), bt.upper())).str(6))


def scan(key, v, lo, hi):
    """first M1 (integer + 1/2 grid) from which every single interval [M1, M1+2] passes (exploration)."""
    L = LemmaC(key, v)
    out = []
    M = Fr(lo) + Fr(1, 2)
    while M < hi:
        b, _ = L.B(M, M + W)
        out.append((float(M), float(b.upper())))
        M += 4
    return out


if __name__ == '__main__':
    if sys.argv[1] == 'scan':
        print(json.dumps(scan(sys.argv[2], Fr(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))))
    else:
        key, v, M0, Mbig = sys.argv[1], Fr(sys.argv[2]), Fr(sys.argv[3]), Fr(sys.argv[4])
        print(json.dumps(run(key, v, M0, Mbig)))
