"""W3-1 Pass 2: constants of the RP^4 beta lemma (outward rounded with python-flint arb).

RP^4: x in 3/4 + Z, x > a = 3/4, P(s) = sum x Q(x^2) (x^2 - a^2)^(-s/2), Q(v) = v - 1/16, C = 8/3, d = 4.
Hurwitz functional equation at q = 3/4 gives F(s) = zeta(s - 3, 3/4) = H(s) (1 + cot(pi D/2) W(D)),
  H = -2 (2 pi)^(-D) Gamma(D) sin(pi D/2) beta(D),  W = z (1 - 2 z) zeta(D) / beta(D),  z = 2^(-D),  D = 4 - s.
Checks:
 (1) |W| <= w(mu) := q (1 + 2 q) / (1 - q) * R(mu), q = 2^-mu, R(mu) = (1 - 2^-mu) zeta(mu) / beta(mu), at mu = 7/2 and 13/4.
 (2) |cot(pi w / 2)| <= coth(pi/8) when dist(w, 2Z) >= 1/4 (grid check, the bound itself is proved in the text).
 (3) the line height T0: 1 - w(7/2) - (A + B + C + D) / L_H > 0 for all t >= T0 (same terms as height.py, with
     L_H = (T/2pi)^3 / K_beta, K_beta = prod_{p odd} (1 + p^-7/2), and U(p) multiplied by the trig factor tau).
Usage: python rp4_beta.py"""
from flint import arb, acb, ctx
import mpmath as mp
ctx.prec = 128
pi = arb.pi()

def beta_real(mu):  # Dirichlet beta at real mu > 1 via Hurwitz: 4^-mu (zeta(mu,1/4) - zeta(mu,3/4))
    mu = arb(mu)
    return (arb(4) ** (-mu)) * (acb(mu).zeta(acb(arb(1) / 4)).real - acb(mu).zeta(acb(arb(3) / 4)).real)

def wbound(mu):
    mu = arb(mu); q = arb(2) ** (-mu)
    R = (1 - q) * mu.zeta() / beta_real(mu)
    return q * (1 + 2 * q) / (1 - q) * R

def cot_grid():
    mp.mp.dps = 30; worst = 0
    for i in range(0, 401):
        for j in range(0, 401):
            w = mp.mpc(0.25 + 1.75 * i / 400, 3.0 * j / 400)
            if abs(w - 2) < 0.25: continue
            worst = max(worst, abs(mp.cot(mp.pi * w / 2)))
    return worst, float(mp.coth(mp.pi / 8))

def height_sum(T, K):
    a = arb(3) / 4; d = 4; mp_ = 2; T = arb(T); X = arb(K) + a; pi2 = 2 * pi
    cabs = [arb(1), arb(1) / 16]
    beta = (1 + ((2 * (mp_ - 1) + arb(1) / 2) / T) ** 2).sqrt() / 2
    def Bh(h):
        return sum(cabs[l] * (beta * T * a * a) ** (h - l) / arb.fac_ui(h - l) for l in range(min(h, 1) + 1))
    def rho(p):
        out = arb(1)
        for r in range(1, p + 1):
            out *= (1 + ((arb(r) - arb(1) / 2) / T) ** 2).sqrt()
        return out
    sh = (pi * T / 2).sinh()
    tau = ((1 + sh * sh) / (arb(1) / 2 + sh * sh)).sqrt()   # sup |cos(pi D'/2 - 2 pi n q)| / |sin(pi D/2)| on the line
    mu = arb(7) / 2
    Kb = mu.zeta() * (1 - arb(2) ** (-mu)) / ((2 * mu).zeta() * (1 - arb(2) ** (-2 * mu)))
    L = (T / pi2) ** (d - 1) / Kb
    U = lambda p: (T / pi2) ** p * rho(p) * tau * (arb(p) + arb(1) / 2).zeta()
    A = (1 - a * a / (a + 1) ** 2) ** (-arb(1) / 4) * X ** (d - arb(1) / 2) / (d - arb(1) / 2)
    B = sum(Bh(h) * X ** (d - arb(1) / 2 - 2 * h) / (d - arb(1) / 2 - 2 * h) for h in range(mp_))
    Cc = Bh(mp_) * (1 - a * a / X ** 2) ** (-mp_ - arb(1) / 4) * 2 / (X - 1).sqrt()
    D = sum(Bh(h) * U(d - 1 - 2 * h) for h in range(1, mp_))
    return float(((A + B + Cc + D) / L).upper())

if __name__ == '__main__':
    w72, w134 = wbound(arb(7) / 2), wbound(arb(13) / 4)
    print('w(7/2) <= %.5f  w(13/4) <= %.5f' % (float(w72.upper()), float(w134.upper())))
    worst, cth = cot_grid()
    print('grid max |cot(pi w/2)|, dist(w,2Z)>=1/4: %.5f  coth(pi/8) = %.5f' % (worst, cth))
    print('far field: coth(pi/8) * w(13/4) <= %.4f' % (cth * float(w134.upper())))
    for T in [16, 24, 32, 48, 64, 96, 128]:
        best = min((height_sum(T, K), K) for K in range(1, 40))
        print('T0=%d best K=%d  (A+B+C+D)/L_H <= %.4f  margin 1-w-sum = %.4f' % (T, best[1], best[0], 1 - float(w72.upper()) - best[0]))
