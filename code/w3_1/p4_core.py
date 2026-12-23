"""W3-1 Pass 4: rigorous ball evaluation of H = G/E, G = P/F, E(z) = exp(lambda/z), z = d - s,
lambda = 2 pi^2 a^2, for HP2, OP2, HP3, CP6 (python-flint / Arb).

Two evaluators, both rigorous:
 * model(): Taylor polynomials of Ptrunc and F at an exact point, Cauchy remainder from a crude Arb
   enclosure on a square of half-width rho, tail bound of Pass 3 for P - Ptrunc;
 * rm.Sp.Grm: the functional-equation ratio form of Pass 3, used where Re s <= -L and abs(Im s) <= 1/4.
Every decision is an Arb comparison that is True only when certain. Refuses python -O.
"""
import math
from fractions import Fraction as Fr
if not __debug__:
    raise SystemExit('refusing to run under python -O')
from flint import arb, acb, acb_series, ctx
from rm import Sp, auto, A

UP = 1 + 2.0 ** -40
PM = {}
NMAX = 200


def setup(key):
    S = Sp(key)
    ctx.prec = 256
    return S


def lam(S):
    return 2 * arb.pi() ** 2 * S.a ** 2


def Efun(S, z):
    return (lam(S) / z).exp()


def tail_R(S, s, K, J):
    """abs(P - Ptrunc) <= R on the ball s (same bound as Pass 3)."""
    d, a = S.d, S.a
    X = arb(K) + a
    poch = acb(1)
    for j in range(J):
        poch = poch * (s / 2 + j) / (j + 1)
    res = s.real.lower(); sabs = abs(s).upper()
    eta = (a / X) ** 2 * (1 + sabs / (2 * J))
    if not (eta < 1):
        return None
    uJ = abs(poch).upper() * (a * a) ** J
    R = arb(0)
    for l, cl in enumerate(S.cabs):
        p = res + 1 - d + 2 * J + 2 * l
        if not (p > 1):
            return None
        R += cl * uJ * X ** (-p) * (1 + X / (p - 1))
    return (R / (1 - eta)).upper()


def Ptrunc(S, s, K, J):
    """Head + Hurwitz sum with the terms of equal k = j + l combined (one Hurwitz value per k)."""
    d, a2 = S.d, S.a ** 2
    X = acb(arb(K) + S.a)
    tot = acb(0)
    for k in range(1, K):
        x = Fr(k) + S.aF
        tot += A(S.pF(x)) * (-(s / 2) * A(x * x - S.aF * S.aF).log()).exp()
    b = [acb(0)] * (J + S.L - 1)
    poch = acb(1); aj = arb(1)
    for j in range(J):
        for l, cl in enumerate(S.c):
            b[j + l] += poch * (aj * cl)
        poch = poch * (s / 2 + j) / (j + 1); aj *= a2
    for k, bk in enumerate(b):
        tot += bk * (s + (1 - d + 2 * k)).zeta(X)
    return tot


def series_PF(S, s0, K, J, N):
    ctx.cap = N
    x = acb_series([s0, 1])
    d, a2 = S.d, S.a ** 2
    X = acb(arb(K) + S.a)
    tot = acb_series([0])
    for k in range(1, K):
        xk = Fr(k) + S.aF
        tot += (x * acb(-A(xk * xk - S.aF * S.aF).log() / 2)).exp() * acb(A(S.pF(xk)))
    b = [acb_series([0]) for _ in range(J + S.L - 1)]
    poch = acb_series([1]); aj = arb(1)
    for j in range(J):
        for l, cl in enumerate(S.c):
            b[j + l] += poch * acb(aj * cl)
        poch = poch * (x * acb(arb(1) / 2) + j) * acb(arb(1) / (j + 1)); aj *= a2
    for k, bk in enumerate(b):
        tot += bk * (x + (1 - d + 2 * k)).zeta(X)
    return tot, (x + (1 - d)).zeta(acb(S.q))


def params(S, s):
    K, J, p = auto(S, s)
    return K, J, p


def Gpoint(S, x, y, tol=1e-10):
    """Point value of G with relative radius < tol; remembers the precision that worked."""
    s = acb(A(x), A(y))
    K, J, p0 = params(S, s)
    key = (S.key, math.floor(x), math.floor(y / 4))
    p = PM.get(key, 128)
    while True:
        ctx.prec = p
        R = tail_R(S, s, K, J)
        P = Ptrunc(S, s, K, J) + acb(arb(0, R), arb(0, R))
        F = S.Fdir(s)
        g = P / F
        m = abs(g).lower()
        if g.is_finite() and m > 0 and g.real.rad() < tol * m and g.imag.rad() < tol * m:
            PM[key] = p
            return g, P, F
        p *= 2
        if p > 60000:
            raise SystemExit('precision blow-up at %s %s' % (x, y))


def horner(ser, h, N):
    v = acb(0)
    for k in range(N - 1, -1, -1):
        v = v * h + ser[k]
    return v


def square_max(S, x, y, rho, K, J, h=Fr(1, 2)):
    """Upper bounds for abs(Ptrunc), abs(F) on the square of half-width rho about x+iy.
    rho <= 1/2: one ball. Larger rho: maximum principle, balls of half-width h covering the boundary
    (needs y > rho + h, so the closed square is free of real poles)."""
    def box(cx, cy, w):
        D = acb(arb(A(cx), float(w) * UP), arb(A(cy), float(w) * UP))
        return abs(Ptrunc(S, D, K, J)).upper(), abs(S.Fdir(D)).upper()
    if rho <= Fr(1, 2):
        return box(x, y, rho)
    if not y > rho + h:
        raise ValueError('square too close to the real axis')
    n = math.ceil(rho / h)
    MP = MF = arb(0)
    pts = set()
    for i in range(-n, n + 1):
        o = min(max(i * h, -rho), rho)
        pts |= {(x + o, y - rho), (x + o, y + rho), (x - rho, y + o), (x + rho, y + o)}
    for cx, cy in pts:
        p, f = box(cx, cy, h)
        MP = MP.max(p); MF = MF.max(f)
    return MP.upper(), MF.upper()


def model(S, x, y, ux, uy, r, rho):
    """Enclosures of G on the segment {x+iy + h (ux + i uy): abs(h) <= r}, (ux,uy) a unit axis vector.
    Returns None or (G0, [(s-ball, G-ball), ...covering the segment], Gminus, Gplus, N)."""
    g, P0, F0 = Gpoint(S, x, y)
    ctx.prec = ctx.prec + 64
    s0 = acb(A(x), A(y))
    seg = acb(arb(s0.real, float(r) * UP) if ux else s0.real, arb(s0.imag, float(r) * UP) if uy else s0.imag)
    K, J, _ = params(S, s0)
    MP, MF = square_max(S, x, y, rho, K, J)
    R = tail_R(S, seg, K, J)
    if R is None or not (MP.is_finite() and MF.is_finite()):
        return None
    qq = A(Fr(r) / Fr(rho))
    ctx.cap = 2
    f2 = (acb_series([s0, 1]) + (1 - S.d)).zeta(acb(S.q))
    c = f2[1] / f2[0]
    c = acb(c.real.mid(), c.imag.mid())          # exact; exp(-c h) flattens P and F and cancels in P/F
    cb = abs(c.real) + abs(c.imag)
    big = (cb * A(rho)).exp()
    MP, MF = (MP * big).upper(), (MF * big).upper()
    R = (R * (cb * A(r)).exp()).upper()
    aFb = ((MP + MF * abs(g).upper()) / abs(P0).upper()).log().upper()
    if not aFb.is_finite():
        return None
    aF = float(aFb)
    N = min(NMAX, max(4, int((aF + 10) / math.log(Fr(rho) / Fr(r))) + 1))
    Ps, Fs = series_PF(S, s0, K, J, N)
    fl = (acb_series([0, 1]) * (-c)).exp()
    Ps, Fs = Ps * fl, Fs * fl
    g0 = Ps[0] / Fs[0]
    G0 = acb(g0.real.mid(), g0.imag.mid())
    Hs = Ps - Fs * G0
    tf = qq ** N / (1 - qq)
    eH = ((MP + abs(G0).upper() * MF) * tf + R).upper(); eF = (MF * tf).upper()
    u = acb(ux, uy)

    def ev(h):
        h = u * h
        Hb = horner(Hs, h, N) + acb(arb(0, eH), arb(0, eH))
        Fb = horner(Fs, h, N) + acb(arb(0, eF), arb(0, eF))
        if not (abs(Fb).lower() > 0):
            return None
        return G0 + Hb / Fb
    m = 2
    w = Fr(r) / m
    balls = []
    for i in range(m):
        h = arb(A(-Fr(r) + (2 * i + 1) * w), float(w) * UP)
        G = ev(h)
        if G is None:
            return None
        balls.append((s0 + u * h, G))
    lo, hi = ev(-A(r)), ev(A(r))
    if lo is None or hi is None:
        return None
    return G0, balls, lo, hi, N
