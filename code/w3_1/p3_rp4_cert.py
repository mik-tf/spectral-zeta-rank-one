"""W3-1 Pass 3: rigorous Arb ball-arithmetic certificate for the Xu-Xu conjecture on RP^4.

Usage: python3 p3_rp4_cert.py EXTRA PIECE TAG [PARTS] [SEGMENTS]
  EXTRA  extra working bits on top of the converged point precision
  PIECE  initial piece length (power of two, e.g. 0.5 or 0.25); pieces bisect on failure
  TAG    output tag; writes p3_out/rp4_cert_TAG.json

Parts:
 (a) |G-1| < 1 on the top edge Im s = 64, Re s in [-15, 1/2] and left edge Re s = -15, Im s in [0, 64]
 (b) right edge Re s = 1/2, t in [0, 64]: certified argument tracking, winding of G around B
 (c) certified real sign changes of P (and F) on (-15, 1/2)
 (d) |G-1| < 1 on the ray Im s = 1/4, Re s in [-57, -15] and on Re s = -17, ..., -57, Im s in [0, 1/4]
 (e) Lemma C constants at M1 = 61 and spot checks of |G-1| beyond Re s = -57
Every decision is an Arb comparison that is True only when certain. Refuses python -O.
"""
import sys, json, math, time
from fractions import Fraction as Fr

if not __debug__:
    raise SystemExit('refusing to run under python -O')

from flint import arb, acb, acb_series, ctx
import rm
from rm import Sp, auto, A

EXTRA = int(sys.argv[1]); PIECE = Fr(sys.argv[2]); TAG = sys.argv[3]
MAXDEPTH = 14
S = Sp('RP4')
LOG = {'tag': TAG, 'extra': EXTRA, 'piece': str(PIECE), 'parts': {}}
FAILS = []
PMEMO = {}


def conv_prec(z):
    """Working precision at which the point value of G at z has radius < 1e-12 (memoised by bucket)."""
    key = (int(math.floor(float(z.real))), int(math.floor(float(z.imag) / 4)))
    if key in PMEMO:
        return PMEMO[key]
    s = acb(A(z.real), A(z.imag))
    K, J, p = auto(S, s)
    while True:
        ctx.prec = p
        g = S.Gdir(s, K, J)
        if g is not None and g.real.rad() < 1e-12 and g.imag.rad() < 1e-12:
            break
        p *= 2
        if p > 100000:
            raise SystemExit('precision blow-up at %s' % z)
    PMEMO[key] = p
    return p


class Cz:
    """Exact complex number with Fraction parts."""
    def __init__(self, re, im):
        self.real, self.imag = Fr(re), Fr(im)


def seg_ball(z0, z1, u0, u1):
    um, ur = (u0 + u1) / 2, (u1 - u0) / 2
    u = A(um) + arb(0, float(ur) * (1 + 2.0 ** -40))
    dre, dim = z1.real - z0.real, z1.imag - z0.imag
    zm = Cz(z0.real + dre * um, z0.imag + dim * um)
    return acb(A(z0.real) + A(dre) * u, A(z0.imag) + A(dim) * u), zm


NTAY = 60            # Taylor order
RHO = Fr(1, 5)       # Cauchy square half-width (keeps D off the real axis on Im s = 1/4)


def tail_R(s, K, J):
    """|P - Ptrunc| <= R uniformly on the ball s (the Pdir tail bound)."""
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


def series_PF(s0, K, J):
    """Taylor series (length NTAY) of Ptrunc and F at the exact point s0."""
    ctx.cap = NTAY
    x = acb_series([s0, 1])
    d, a = S.d, S.a
    X = acb(arb(K) + a)
    tot = acb_series([0])
    for k in range(1, K):
        xk = Fr(k) + S.aF
        co, lg = A(S.pF(xk)), A(xk * xk - S.aF * S.aF).log()
        tot += (x * acb(-lg / 2)).exp() * acb(co)
    poch = acb_series([1]); a2 = a * a; aj = arb(1)
    for j in range(J):
        for l, cl in enumerate(S.c):
            if cl != 0:
                tot += poch * acb(aj * cl) * (x + (1 - d + 2 * j + 2 * l)).zeta(X)
        poch = poch * (x * acb(arb(1) / 2) + j) * acb(arb(1) / (j + 1)); aj *= a2
    Fs = (x + (1 - d)).zeta(acb(S.q))
    return tot, Fs


def horner(ser, h):
    v = acb(0)
    for k in range(NTAY - 1, -1, -1):
        v = v * h + ser[k]
    return v


def G_ball(s, zm, z0, z1, ur):
    """Rigorous enclosure of G on the segment ball s (midpoint zm, offsets h = (z1-z0) * [-ur, ur]).
    Taylor model at the exact midpoint plus a Cauchy remainder: on the square D of half-width
    rho = 1/5 >= 8 r (r = |h|max) a crude Arb enclosure bounds |Ptrunc| <= Mp and |F| <= MF, so the
    degree >= NTAY tail is <= M (r/rho)^NTAY / (1 - r/rho); P - Ptrunc is bounded by tail_R."""
    p = conv_prec(zm) + EXTRA
    ctx.prec = p
    s0 = acb(A(zm.real), A(zm.imag))
    K, J, _ = auto(S, s)
    U = arb(0, float(ur) * (1 + 2.0 ** -40))
    dre, dim = z1.real - z0.real, z1.imag - z0.imag
    h = acb(A(dre) * U, A(dim) * U)
    r = abs(h).upper()
    rho = A(RHO)
    if not (r * 8 <= rho):
        return None
    D = acb(arb(s0.real, rho), arb(s0.imag, rho))
    PD = S.Pdir(D, K, J)
    if PD is None:
        return None
    Mp = abs(PD).upper(); MF = abs(S.Fdir(D)).upper()
    if not (Mp.is_finite() and MF.is_finite()):
        return None
    R = tail_R(s, K, J)
    if R is None:
        return None
    qq = (r / rho).upper()
    tf = qq ** NTAY / (1 - qq)
    Ps, Fs = series_PF(s0, K, J)
    # G = G0 + H/F exactly, H = P - G0 F, for the exact constant G0 (midpoint of the centre value);
    # the series of H keeps the P/F correlation that a plain quotient of enclosures loses.
    g0 = Ps[0] / Fs[0]
    G0 = acb(g0.real.mid(), g0.imag.mid())
    Hs = Ps - Fs * G0
    eH = (Mp * tf + abs(G0).upper() * MF * tf + R).upper(); eF = (MF * tf).upper()
    Hb = horner(Hs, h) + acb(arb(0, eH), arb(0, eH))
    Fb = horner(Fs, h) + acb(arb(0, eF), arb(0, eF))
    return G0 + Hb / Fb


def G_point(z, tol=1e-15):
    s = acb(A(z.real), A(z.imag))
    K, J, p = auto(S, s)
    p = max(p, conv_prec(z)) + EXTRA
    while True:
        ctx.prec = p
        g = S.Gdir(s, K, J)
        if g is not None and g.real.rad() < tol and g.imag.rad() < tol:
            return g
        p *= 2
        if p > 200000:
            raise SystemExit('point precision blow-up at %s' % z)


def disk_check(name, z0, z1):
    """Certify |G-1| < 1 on the segment z0 -> z1. Returns (pieces, min margin lower bound)."""
    n = int(max(abs(z1.real - z0.real), abs(z1.imag - z0.imag)) / PIECE)
    n = max(n, 1)
    stack = [(Fr(i, n), Fr(i + 1, n), 0) for i in range(n)][::-1]
    pieces, mn = 0, 1.0
    while stack:
        u0, u1, dep = stack.pop()
        s, zm = seg_ball(z0, z1, u0, u1)
        g = G_ball(s, zm, z0, z1, (u1 - u0) / 2)
        if g is not None:
            e = abs(g - 1)
            if e < 1:
                pieces += 1
                mn = min(mn, float((1 - e).lower()))
                continue
        if dep >= MAXDEPTH:
            FAILS.append((name, float(u0), float(u1)))
            continue
        um = (u0 + u1) / 2
        stack.append((um, u1, dep + 1)); stack.append((u0, um, dep + 1))
    return pieces, mn


def part_segment(spec):
    """|G-1| < 1 on one segment 'x0,y0,x1,y1' (exact rationals); splits (a) and (d) across cores."""
    t = time.time()
    x0, y0, x1, y1 = [Fr(v) for v in spec.split(',')]
    n, mn = disk_check(spec, Cz(x0, y0), Cz(x1, y1))
    LOG['parts'].setdefault('segments', []).append(
        {'from': [str(x0), str(y0)], 'to': [str(x1), str(y1)], 'pieces': n, 'min_margin': mn,
         'sec': time.time() - t})
    print('segment', spec, n, mn, flush=True)


def part_a():
    t = time.time()
    top = disk_check('top', Cz(Fr(1, 2), 64), Cz(-15, 64))
    left = disk_check('left', Cz(-15, 64), Cz(-15, 0))
    LOG['parts']['a'] = {'top_pieces': top[0], 'top_min_margin': top[1],
                         'left_pieces': left[0], 'left_min_margin': left[1], 'sec': time.time() - t}
    print('a top', top, 'left', left, flush=True)


def part_b():
    t = time.time()
    z0, z1 = Cz(Fr(1, 2), 0), Cz(Fr(1, 2), 64)
    n = int(64 / PIECE)
    stack = [(Fr(i, n), Fr(i + 1, n), 0) for i in range(n)][::-1]
    delta = arb(0); pieces = 0; mn = 10.0
    while stack:
        u0, u1, dep = stack.pop()
        s, zm = seg_ball(z0, z1, u0, u1)
        g = G_ball(s, zm, z0, z1, (u1 - u0) / 2)
        c = G_point(zm)
        if g is not None and abs(g - c) < abs(c):
            ga = G_point(Cz(Fr(1, 2), 64 * u0)); gb = G_point(Cz(Fr(1, 2), 64 * u1))
            delta += (gb / ga).arg()
            pieces += 1
            mn = min(mn, float((abs(c) - abs(g - c)).lower()))
            continue
        if dep >= MAXDEPTH:
            FAILS.append(('right', float(u0), float(u1)))
            continue
        um = (u0 + u1) / 2
        stack.append((um, u1, dep + 1)); stack.append((u0, um, dep + 1))
    gtop = G_point(z1)
    W = (delta - gtop.arg()) / arb.pi()
    lo, hi = math.floor(float(W.lower())), math.floor(float(W.upper()))
    wint = None
    cands = [k for k in range(lo - 1, hi + 2) if arb(k).overlaps(W)]
    if len(cands) == 1:
        wint = cands[0]
    else:
        FAILS.append(('winding not isolated', str(W)))
    g0 = G_point(z0)
    # G is real on the real axis and positive at Re s = -15 (part a), so sign G(1/2) = (-1)^winding.
    parity_ok = wint is not None and bool(g0.real > 0 if wint % 2 == 0 else g0.real < 0)
    if not (parity_ok and g0.imag.contains(0)):
        FAILS.append(('sign of G(1/2) disagrees with winding parity', str(g0)))
    LOG['parts']['b'] = {'pieces': pieces, 'min_sep': mn, 'delta_right': str(delta),
                         'arg_G_top': str(gtop.arg()), 'winding_ball': str(W), 'winding': wint,
                         'G_half': str(g0), 'sec': time.time() - t}
    print('b pieces', pieces, 'min_sep', mn, 'W', W, 'wint', wint, flush=True)
    return wint


def sign_real(fn, x):
    s = acb(A(x))
    K, J, p = auto(S, s)
    p = p + EXTRA
    while True:
        ctx.prec = p
        v = fn(s, K, J)
        if v is not None:
            if v.real > 0:
                return 1
            if v.real < 0:
                return -1
        p *= 2
        if p > 200000:
            raise SystemExit('sign undetermined at %s' % x)


def part_c():
    t = time.time()
    step = Fr(1, 64) if PIECE >= Fr(1, 2) else Fr(1, 128)
    # grid offset by step/2: even integers are removable poles of individual Hurwitz terms
    xs = []
    x = Fr(-15) + step / 2
    while x < Fr(1, 2):
        xs.append(x); x += step
    sp = [sign_real(S.Pdir, x) for x in xs]
    sf = [sign_real(lambda s, K, J: S.Fdir(s), x) for x in xs]
    chP = [float(xs[i]) for i in range(len(xs) - 1) if sp[i] != sp[i + 1]]
    chF = [float(xs[i]) for i in range(len(xs) - 1) if sf[i] != sf[i + 1]]
    LOG['parts']['c'] = {'grid_step': str(step), 'points': len(xs), 'P_sign_changes': len(chP),
                         'P_change_left_ends': chP, 'F_sign_changes': len(chF),
                         'F_change_left_ends': chF, 'sec': time.time() - t}
    print('c P changes', len(chP), chP, 'F changes', len(chF), flush=True)
    return len(chP), len(chF)


def part_d():
    t = time.time()
    ray = disk_check('ray', Cz(-15, Fr(1, 4)), Cz(-57, Fr(1, 4)))
    sides = {}
    mn = ray[1]
    for x in range(-17, -58, -2):
        r = disk_check('side%d' % x, Cz(x, 0), Cz(x, Fr(1, 4)))
        sides[x] = r; mn = min(mn, r[1])
    LOG['parts']['d'] = {'ray_pieces': ray[0], 'ray_min_margin': ray[1],
                         'sides': {str(k): v for k, v in sides.items()}, 'min_margin': mn,
                         'sec': time.time() - t}
    print('d ray', ray, 'sides min', mn, flush=True)


def part_e():
    t = time.time()
    ctx.prec = 256
    M = arb(61); pi = arb.pi()
    r8 = pi / 8
    Kc = r8.cosh() / r8.sinh()
    sinb = (r8 ** 2 - r8 ** 4 / 3).sqrt()
    ok_sin = bool(sinb > arb('0.38'))

    def zM(m):
        return m.zeta()

    def den(m):
        return 2 - (1 - arb(2) ** (-m)) * zM(m) - Kc * arb(2) ** (-m) * (1 + arb(2) ** (1 - m)) * zM(m)

    dM = den(M)

    def Psi(mu):
        return ((1 - arb(2) ** (-mu)) * zM(mu) + Kc * arb(2) ** (-mu) * (1 + arb(2) ** (1 - mu)) * zM(mu)) / dM

    lam = 9 * pi ** 2 / 8
    q = lam / (M - 1)
    pre = 1 + (M - arb('1.5')) / (9 * (M - 2))
    R1 = pre * (Psi(M / 2) * q / (1 - q) + Psi(arb('1.5')) * q ** (M / 4) / (1 - q))
    # Zmax: sup |zeta(w,3/4) - 1/(w-1)| on boundary of [-1/2,7] x [-1/4,1/4] (entire, max modulus)
    zs = 0.0
    corners = [Cz(Fr(-1, 2), Fr(-1, 4)), Cz(7, Fr(-1, 4)), Cz(7, Fr(1, 4)), Cz(Fr(-1, 2), Fr(1, 4))]
    for i in range(4):
        z0, z1 = corners[i], corners[(i + 1) % 4]
        L = max(abs(z1.real - z0.real), abs(z1.imag - z0.imag))
        n = int(L * 256)
        for j in range(n):
            s, _ = seg_ball(z0, z1, Fr(j, n), Fr(j + 1, n))
            v = s.zeta(acb(A(Fr(3, 4)))) - 1 / (s - 1)
            zs = max(zs, float(abs(v).upper()))
    Zmax = arb(zs) * (1 + arb(2) ** -30) + 4
    Jup = (M + 6) / 2
    Ebase = arb(2) ** ((M - arb('3.75')) / 2)
    Rem = arb(49) / 31 * arb(5).zeta(A(Fr(7, 4))) * Ebase * (arb(9) / 8) ** Jup
    Lam = arb(3) / 8 * (arb(3) / 4) ** (M - 4) * arb(2) ** ((M - arb('3.75')) / 2 + 1 + Jup)
    Mid = 5 * arb(10) / 9 * Ebase * (arb(9) / 8) ** Jup * Zmax
    Flow = 2 * arb('0.38') * dM * (-1 / (32 * (M - 1))).exp() * M.gamma() * (2 * pi) ** (-M)
    Ebar = (Rem + Lam + Mid) / Flow
    bound = R1 + Ebar
    c = 1 - bound
    ok_mono = bool((3 * pi).log() < M.digamma())
    out = {'M1': 61, 'Kc': str(Kc), 'sin_bound': str(sinb), 'sin_ok': ok_sin, 'den_M1': str(dM),
           'q': str(q), 'R1bar': str(R1), 'Zmax': str(Zmax), 'Rem': str(Rem), 'Lam': str(Lam),
           'Mid': str(Mid), 'Flow': str(Flow), 'Ebar': str(Ebar), 'sup_G_minus_1': str(bound),
           'c': str(c), 'c_lower': float(c.lower()), 'Ebar_monotone_ok': ok_mono}
    if not (ok_sin and ok_mono and c > 0):
        FAILS.append(('lemma C constants', str(c)))
    # spot checks beyond Re s = -57 (Lemma C region)
    spots = []
    for z in [Cz(-57, Fr(1, 4)), Cz(Fr(-161, 2), 0), Cz(-101, Fr(1, 4)), Cz(-57, 0), Cz(-201, Fr(1, 8))]:
        g = G_point(z, tol=1e-10)
        e = abs(g - 1)
        spots.append({'s': [float(z.real), float(z.imag)], 'abs_G_minus_1': float(e.upper()),
                      'within_bound': bool(e < bound)})
        if not (e < bound):
            FAILS.append(('lemma C spot', float(z.real), float(z.imag)))
    out['spots'] = spots
    out['sec'] = time.time() - t
    LOG['parts']['e'] = out
    print('e', {k: out[k] for k in ('R1bar', 'Ebar', 'c_lower', 'Zmax')}, flush=True)
    print('e spots', [(sp['s'], round(sp['abs_G_minus_1'], 4)) for sp in spots], flush=True)


if __name__ == '__main__':
    t0 = time.time()
    parts = sys.argv[4] if len(sys.argv) > 4 else 'abcde'
    if 'e' in parts:
        part_e()
    if 'c' in parts:
        nP, nF = part_c()
        if nF != 8:
            FAILS.append(('F real sign changes', nF))
    if 'a' in parts:
        part_a()
    if 'b' in parts:
        w = part_b()
        # N_F(B) = 8 by Lemma B, so N_P(B) = 8 + w; closure needs N_P(B) real sign changes
        LOG['N_P_box'] = None if w is None else 8 + w
        if 'c' in parts and (w is None or nP != 8 + w):
            FAILS.append(('zero count mismatch', w, nP))
    if 'd' in parts:
        part_d()
    if 's' in parts:                 # explicit segments: ... TAG s x0,y0,x1,y1 [x0,y0,x1,y1 ...]
        for spec in sys.argv[5:]:
            part_segment(spec)
    LOG['fails'] = FAILS
    LOG['failed_count'] = len(FAILS)
    LOG['total_sec'] = time.time() - t0
    import os
    os.makedirs('p3_out', exist_ok=True)
    with open('p3_out/rp4_cert_%s.json' % TAG, 'w') as f:
        json.dump(LOG, f, indent=1, default=str)
    print('FAILED', len(FAILS), FAILS[:10], 'sec', round(LOG['total_sec'], 1), flush=True)
