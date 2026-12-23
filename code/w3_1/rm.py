"""W3-1 Pass 3: rigorous ball evaluation of G = P/F for OP2, HP2, HP3, CP6, RP4 (python-flint).

P(s) = sum_{k>=1} p(a+k) ((a+k)^2 - a^2)^(-s/2),  p(x) = sum_l c_l x^(d-1-2l)  (c_0 = 1),
F(s) = zeta(s+1-d, q),  q = 1/2 (OP2, HP), 1 (CP6), 3/4 (RP4).

Two evaluators, both rigorous enclosures:
 * Gdir(s, K, J): head k < K plus Hurwitz zeta at X = K + a plus tail bound (Pass 1 arbeval).
 * Grm(s, J): identity (*) at X = q with exact functional-equation ratios
       rho_k = zeta(w+2k, q)/zeta(w, q) = (2pi)^(2k) / prod_{i=1}^{2k} (z-i) * Phi_q(z-2k)/Phi_q(z),  z = d - s,
   for Re(z-2k) >= 3/2, direct Arb zeta for the other k, lattice correction Lambda (q <= y <= a),
   and remainder |Rem| <= a^(2J) |(s/2)_J|/J! nu^-(J - sigma'/2) sum_l |c_l| sum_{y>=a+1} y^(sigma'+d-1-2l-2J).
"""
from fractions import Fraction as Fr
from flint import arb, acb, ctx
from spec_data import space, check_poly, fit_RP

KEYS = {'OP2': ('OP2', None), 'HP2': ('HP', 2), 'HP3': ('HP', 3), 'CP6': ('CP', 6), 'RP4': ('RP', 4)}
T0 = {'OP2': 1024, 'HP2': 256, 'HP3': 384, 'CP6': 384, 'RP4': 64}
# Pass 1 / Pass 2 certified sup of |G-1| on Re s = 1/2, |t| >= T0
LINE_M = {'OP2': 0.7956, 'HP2': 0.8546, 'HP3': 0.9031, 'CP6': 0.5964, 'RP4': 0.9315}


def A(x):
    x = Fr(x)
    return arb(x.numerator) / arb(x.denominator)


def ball(x, r):
    return arb(x, r)


class Sp:
    def __init__(self, key):
        name, m = KEYS[key]
        S = space(name, m)
        if name == 'RP':
            C, c = fit_RP(m)
            qF = Fr(3, 4)
        else:
            C, c = check_poly(name, m, 5)
            qF = Fr(1, 2) if S['a'].denominator == 2 else Fr(1)
        self.key, self.d, self.aF, self.qF, self.cF = key, S['d'], Fr(S['a']), qF, list(c)
        self.a, self.q, self.L = A(self.aF), A(qF), len(c)
        self.c = [A(x) for x in c]
        self.cabs = [abs(x) for x in self.c]
        self.Y = []
        y = qF
        while y <= self.aF:
            py = self.pF(y)
            if py != 0:
                self.Y.append((A(y), A(py)))
            y += 1
        self.nu = 1 - self.a ** 2 / (self.a + 1) ** 2
        self._head = {}

    def pF(self, x):
        return sum(cl * x ** (self.d - 1 - 2 * l) for l, cl in enumerate(self.cF))

    # ---------- comparison function ----------
    def Fdir(self, s):
        w = s + (1 - self.d)
        if self.qF == 1:
            return w.zeta()
        if self.qF == Fr(1, 2):
            return (acb(2) ** w - 1) * w.zeta()
        return w.zeta(acb(self.q))

    def beta(self, z):
        return (acb(4) ** (-z)) * (z.zeta(acb(arb(1) / 4)) - z.zeta(acb(arb(3) / 4)))

    def Phi(self, z):
        pi = arb.pi()
        if self.qF == 1:
            return (pi * z / 2).cos() * z.zeta()
        if self.qF == Fr(1, 2):
            return (acb(2) ** (1 - z) - 1) * (pi * z / 2).cos() * z.zeta()
        Az = (acb(2) ** (-z)) * (1 - acb(2) ** (1 - z)) * z.zeta()
        return -(pi * z / 2).cos() * Az - (pi * z / 2).sin() * self.beta(z)

    def Ffe(self, s):
        z = self.d - s
        return 2 * z.gamma() * (acb(2 * arb.pi()) ** (-z)) * self.Phi(z)

    def Ffe_abs_lower(self, s):
        """|F| >= 2 (2pi)^-M |Gamma(z)| |Phi(z)| via log-gamma (tighter on wide balls)."""
        z = self.d - s
        lg = z.lgamma()
        v = (lg.real + arb(2).log() - z.real * (2 * arb.pi()).log()).exp() * self.Phi(z).abs_lower()
        return v.lower()

    # psi_k = Phi(z-2k)/Phi(z) with the trigonometric factor cancelled
    def make_psi(self, z):
        if self.qF in (1, Fr(1, 2)):
            zz = z.zeta()
            e2 = (acb(2) ** (1 - z) - 1) if self.qF == Fr(1, 2) else None

            def psi(k):
                zk = z - 2 * k
                r = (zk.zeta() / zz)
                if e2 is not None:
                    r = r * (acb(2) ** (1 - zk) - 1) / e2
                return r if k % 2 == 0 else -r
            return psi
        pi = arb.pi()
        cot = (pi * z / 2).cos() / (pi * z / 2).sin()

        def AA(x):
            return (acb(2) ** (-x)) * (1 - acb(2) ** (1 - x)) * x.zeta()
        den = cot * AA(z) + self.beta(z)

        def psi(k):
            zk = z - 2 * k
            r = (cot * AA(zk) + self.beta(zk)) / den
            return r if k % 2 == 0 else -r
        return psi

    # ---------- direct evaluator (head + Hurwitz at X = K + a) ----------
    def Pdir(self, s, K, J):
        d, a = self.d, self.a
        X = arb(K) + a
        tot = acb(0)
        for k in range(1, K):
            if k not in self._head:
                x = Fr(k) + self.aF
                self._head[k] = (A(self.pF(x)), A(x * x - self.aF * self.aF).log())
            co, lg = self._head[k]
            tot += co * (-(s / 2) * lg).exp()
        poch = acb(1); a2 = a * a; aj = arb(1)
        for j in range(J):
            wgt = poch * aj
            for l, cl in enumerate(self.c):
                if cl != 0:
                    tot += wgt * cl * (s + (1 - d + 2 * j + 2 * l)).zeta(acb(X))
            poch = poch * (s / 2 + j) / (j + 1); aj *= a2
        res = s.real.lower(); sabs = abs(s).upper()
        eta = (a / X) ** 2 * (1 + sabs / (2 * J))
        if not (eta < 1):
            return None
        uJ = abs(poch).upper() * a2 ** J
        R = arb(0)
        for l, cl in enumerate(self.cabs):
            p = res + 1 - d + 2 * J + 2 * l
            if not (p > 1):
                return None
            R += cl * uJ * X ** (-p) * (1 + X / (p - 1))
        R = (R / (1 - eta)).upper()
        return tot + acb(arb(0, R), arb(0, R))

    def Gdir(self, s, K, J):
        P = self.Pdir(s, K, J)
        if P is None:
            return None
        return P / self.Fdir(s)

    # ---------- ratio-method evaluator ----------
    def Grm(self, s, J=None, Fmode='fe'):
        d, a, L = self.d, self.a, self.L
        sp_max = (-s.real).upper()          # sigma' upper bound on the ball
        Jmin = max(int((float(sp_max) + d + 3) / 2) + 2, 4)
        J = max(J or 0, Jmin)
        z = d - s
        w = s + (1 - d)
        a2 = a * a
        # b_k = sum_{j+l=k} c_l (s/2)_j a^{2j}/j!
        Kmax = J - 1 + L - 1
        b = [acb(0)] * (Kmax + 1)
        poch = acb(1); aj = arb(1)
        for j in range(J):
            wgt = poch * aj
            for l, cl in enumerate(self.c):
                if cl != 0:
                    b[j + l] += wgt * cl
            poch = poch * (s / 2 + j) / (j + 1); aj *= a2
        pochJ = poch
        # ratio regime: Re(z - 2k) >= 3/2
        zre = z.real.lower()
        kr = -1
        while kr + 1 <= Kmax and zre - 2 * (kr + 1) >= arb(3) / 2:
            kr += 1
        Ssum = acb(0)
        if kr >= 0:
            psi = self.make_psi(z)
            Ssum = b[0]
            twopi2 = (2 * arb.pi()) ** 2
            fac = acb(1)
            for k in range(1, kr + 1):
                fac = fac * twopi2 / ((z - (2 * k - 1)) * (z - 2 * k))
                Ssum += b[k] * fac * psi(k)
        # mid terms: direct Hurwitz values
        Mid = acb(0)
        for k in range(kr + 1, Kmax + 1):
            Mid += b[k] * (w + 2 * k).zeta(acb(self.q))
        # lattice correction
        Lam = acb(0)
        for (y, py) in self.Y:
            u = a2 / (y * y)
            T = acb(0); pp = acb(1); uj = arb(1)
            for j in range(J):
                T += pp * uj
                pp = pp * (s / 2 + j) / (j + 1); uj *= u
            Lam += py * (-(s) * y.log()).exp() * T
        # remainder
        e0 = sp_max + d - 1 - 2 * J
        R = arb(0)
        y0 = a + 1
        for l, cl in enumerate(self.cabs):
            e = e0 - 2 * l
            R += cl * y0 ** e * (1 + y0 / (-e - 1))
        R = (abs(pochJ).upper() * a2 ** J * self.nu ** (-(J - sp_max / 2)) * R).upper()
        small = Mid - Lam + acb(arb(0, R), arb(0, R))
        if kr < 0:
            F = self.Fdir(s) if Fmode != 'fe' else self.Ffe(s)
            return small / F
        Fl = self.Ffe_abs_lower(s)
        if not (Fl > 0):
            return None
        r = (abs(small).upper() / Fl).upper()
        return Ssum + acb(arb(0, r), arb(0, r))


def auto(S, s):
    """Adaptive (K, J, prec) for the direct evaluator at a point/ball s."""
    sig = max(0.0, -float(s.real.mid()))
    t = abs(float(s.imag.mid()))
    J = int((sig + S.d) / 2) + 12
    a = float(S.a.mid())
    absS = (sig * sig + t * t) ** 0.5 + 1
    X = a * (2 * (1 + absS / (2 * J))) ** 0.5 + 1
    K = max(8, int(X - a) + 2, int(t / 4) + 6)
    prec = 128 + int(3 * sig) + int(t / 2)
    return K, J, prec


def G(S, s, extra=0, tol=1e-6, maxprec=200000):
    """Direct G at s with precision doubling until the ball radius of G is <= tol.
    Arb's Hurwitz zeta at large negative Re s and small shift X cancels heavily, so the
    working precision must adapt; every returned ball is rigorous at whatever precision."""
    K, J, prec = auto(S, s)
    old = ctx.prec
    prec += extra
    try:
        while True:
            ctx.prec = prec
            g = S.Gdir(s, K, J)
            if g is None or (g.real.rad() < tol and g.imag.rad() < tol) or prec >= maxprec:
                return g
            prec *= 2
    finally:
        ctx.prec = old
