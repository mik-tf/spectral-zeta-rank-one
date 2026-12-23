"""W3-1: rigorous ball evaluation of P(s) = Z_M(s)/C (python-flint acb, outward rounded).
P(s) = sum_{1<=k<K} (mult_k/C)(x_k^2-a^2)^{-s/2}
     + sum_l c_l sum_{j<J} (s/2)_j a^{2j}/j! zeta(s+1-d+2j+2l, X) + R,  X = K+a,
|R| <= sum_l |c_l| |(s/2)_J| a^{2J}/J! X^{-p_l} (1 + X/(p_l-1)) / (1-eta),
p_l = Re s + 1 - d + 2J + 2l > 1, eta = (a/X)^2 (1 + |s|/(2J)) < 1  (term ratio bound).
Rigour of the Hurwitz values comes from Arb's acb.zeta."""
from fractions import Fraction as Fr
from flint import arb, acb, ctx
from spec_data import space, check_poly

def fr2arb(x):
    return arb(x.numerator) / arb(x.denominator)

class Space:
    def __init__(self, name, m=None):
        S = space(name, m); C, c = check_poly(name, m, 5)
        self.name, self.d, self.aF, self.C = f"{name}{m or ''}", S['d'], S['a'], C
        self.a = fr2arb(S['a']); self.c = [fr2arb(x) for x in c]
        self.mult = S['mult']; self.q = arb(1) / 2 if S['a'].denominator == 2 else arb(1)
        self._head = {}
    def headcoef(self, k):
        if k not in self._head:
            x = Fr(k) + self.aF
            self._head[k] = (fr2arb(self.mult(k) / self.C), fr2arb(x * x - self.aF * self.aF).log())
        return self._head[k]
    def P(self, s, K, J):
        d, a = self.d, self.a
        X = arb(K) + a
        tot = acb(0)
        for k in range(1, K):
            co, lg = self.headcoef(k)
            tot += co * (-(s / 2) * lg).exp()
        poch = acb(1); a2 = a * a; aj = arb(1)
        for j in range(J):
            w = poch * aj
            for l, cl in enumerate(self.c):
                if cl != 0:
                    tot += w * cl * (s + (1 - d + 2 * j + 2 * l)).zeta(X)
            poch = poch * (s / 2 + j) / (j + 1); aj *= a2
        # tail
        res = s.real.lower(); sabs = abs(s).upper()
        eta = (a / X) ** 2 * (1 + sabs / (2 * J))
        uJ = abs(poch).upper() * a2 ** J
        if not (eta < 1):
            return None
        R = arb(0)
        for l, cl in enumerate(self.c):
            p = res + 1 - d + 2 * J + 2 * l
            if not (p > 1):
                return None
            R += abs(cl) * uJ * X ** (-p) * (1 + X / (p - 1))
        R = R / (1 - eta)
        return tot + acb(arb(0, R.upper()), arb(0, R.upper()))
    def F(self, s):
        w = s + (1 - self.d)
        if self.q == 1:
            return w.zeta()
        return ((acb(2) ** w) - 1) * w.zeta()  # zeta(w,1/2) = (2^w - 1) zeta(w); tighter on wide balls
    def params(self, t):
        """K, J heuristics: X ~ t/4 + 8, J so that tail is tiny."""
        t = abs(t)
        K = max(4, int(t / 4) + 6)
        return K, 2 * (self.d // 2) + 12
