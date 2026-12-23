"""W3-1: exact spectral data for OP^2, HP^m, RP^n, CP^m and check of the shifted
Hurwitz-zeta expansion against direct summation (non-rigorous mpmath check)."""
from fractions import Fraction as Fr
from math import comb, factorial
import mpmath as mp

def polymul(p, q):
    r = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r

def space(name, m=None):
    """Return dict: a (shift param), d, C, c (coeffs in x^{d-1-2l}), mult(k), scale (eigen = scale*(x^2-a^2))."""
    if name == 'OP2':
        a, d = Fr(11, 2), 16
        C = Fr(12, factorial(7) * factorial(11))
        roots = [Fr(1, 4), Fr(1, 4), Fr(9, 4), Fr(9, 4), Fr(25, 4), Fr(49, 4), Fr(81, 4)]
        mult = lambda k: Fr(6 * (2*k + 11) * factorial(k + 7) * factorial(k + 10), factorial(7) * factorial(11) * factorial(k) * factorial(k + 3))
        scale = 1
    elif name == 'HP':
        a, d = Fr(2*m + 1, 2), 4*m
        C = Fr(2, factorial(2*m + 1) * factorial(2*m - 1))
        roots = [Fr((2*h - 1)**2, 4) for h in range(1, m + 1)] + [Fr((2*h - 1)**2, 4) for h in range(1, m)]
        mult = lambda k: Fr(2*k + 2*m + 1, (2*m + 1) * (k + 1)) * comb(k + 2*m, 2*m) * comb(k + 2*m - 1, 2*m - 1)
        scale = 1
    elif name == 'CP':
        a, d = Fr(m, 2), 2*m
        C = Fr(2, factorial(m) * factorial(m - 1))
        roots = [(a - h)**2 for h in range(1, m)]
        mult = lambda k: Fr(2*k + m, m) * comb(k + m - 1, m - 1)**2
        scale = 1
    elif name == 'RP':  # RP^n: even degrees 2k on S^n, eigenvalue 2k(2k+n-1) = 4((k+a)^2-a^2)
        n = m
        a, d = Fr(n - 1, 4), n
        sph = lambda j: comb(j + n, n) - comb(j + n - 2, n)
        mult = lambda k: Fr(sph(2*k))
        # sph(2k) = 2(2x)^{n-1}... fit exact polynomial in x below
        C, roots, scale = None, None, 4
    Q = [Fr(1)]
    if roots is not None:
        for r in roots:
            Q = polymul(Q, [-r, Fr(1)])  # ascending in v
    return dict(a=a, d=d, C=C, Q=Q, mult=mult, scale=scale)

def fit_RP(n):
    """sph(2k) as a polynomial in x=k+a: return C and c_l (descending powers x^{n-1-2l})."""
    S = space('RP', n)
    a, d = S['a'], S['d']
    # solve for coefficients of x^{d-1-2l}, l=0..floor((d-1)/2)
    L = (d - 1) // 2 + 1
    import itertools
    pts = [k for k in range(1, L + 1)]
    A = [[(k + a)**(d - 1 - 2*l) for l in range(L)] for k in pts]
    b = [S['mult'](k) for k in pts]
    # Gaussian elimination over Fractions
    M = [row[:] + [bb] for row, bb in zip(A, b)]
    for i in range(L):
        p = next(r for r in range(i, L) if M[r][i] != 0); M[i], M[p] = M[p], M[i]
        for r in range(L):
            if r != i and M[r][i] != 0:
                f = M[r][i] / M[i][i]; M[r] = [x - f*y for x, y in zip(M[r], M[i])]
    coef = [M[i][L] / M[i][i] for i in range(L)]
    # check at more points
    for k in range(0, 40):
        x = k + a
        assert sum(coef[l] * x**(d - 1 - 2*l) for l in range(L)) == S['mult'](k), (n, k)
    return coef[0], [c / coef[0] for c in coef]

def coeffs(S):
    """c_l with mult = C sum_l c_l x^{d-1-2l}; from x Q(x^2), Q ascending in v of degree (d-2)/2."""
    Q = S['Q']; deg = len(Q) - 1
    return [Q[deg - l] for l in range(deg + 1)]

def check_poly(name, m=None, K=60):
    S = space(name, m)
    a, d, C = S['a'], S['d'], S['C']
    c = coeffs(S)
    for k in range(K):
        x = k + a
        val = C * sum(c[l] * x**(d - 1 - 2*l) for l in range(len(c)))
        assert val == S['mult'](k), (name, m, k, val, S['mult'](k))
    return C, c

def Z_direct(S, s, N=4000):
    tot = mp.mpf(0)
    for k in range(1, N):
        lam = S['scale'] * k * (k + 2 * S['a']) if S['scale'] == 1 else 2*k*(2*k + 4*S['a'])
        tot += S['mult'](k) * mp.mpf(lam) ** (-s/2)
    return tot

def Z_hurwitz(C, c, a, d, s, scale=1, J=80, K=1, mult=None):
    """Expansion with cutoff: direct terms 1<=k<K, shifted Hurwitz series at X=K+a."""
    head = mp.mpf(0)
    for k in range(1, K):
        x = k + a
        head += mult(k) * mp.mpf(x * x - a * a) ** (-s/2)
    a = mp.mpf(a.numerator) / a.denominator
    tot = mp.mpf(0)
    for j in range(J):
        pj = mp.rf(s/2, j) * a**(2*j) / mp.factorial(j)
        for l, cl in enumerate(c):
            tot += pj * mp.mpf(cl.numerator) / cl.denominator * mp.zeta(s + 1 - d + 2*j + 2*l, K + a)
    return mp.mpf(scale) ** (-s/2) * ((mp.mpf(C.numerator) / C.denominator) * tot + head)

if __name__ == '__main__':
    mp.mp.dps = 30
    out = []
    for name, m in [('OP2', None), ('HP', 2), ('HP', 3), ('CP', 2), ('CP', 6)]:
        C, c = check_poly(name, m)
        out.append(f"{name}{m or ''}: poly identity OK k<60; C={C}; c={[str(x) for x in c]}")
    for n in [2, 3, 4, 5]:
        C, c = fit_RP(n)
        out.append(f"RP{n}: C={C}; c={[str(x) for x in c]}")
    # expansion vs direct, s real large and complex
    for name, m, s in [('OP2', None, mp.mpf(40)), ('OP2', None, mp.mpc(36, 3)), ('HP', 2, mp.mpc(24, 5))]:
        S = space(name, m); C, c = check_poly(name, m, 5)
        zd = Z_direct(S, s, 3000); zh = Z_hurwitz(C, c, S['a'], S['d'], s, K=1)
        zk = Z_hurwitz(C, c, S['a'], S['d'], s, K=12, mult=S['mult'])
        out.append(f"{name}{m or ''} s={mp.nstr(s,4)}: rel diff K=1 {mp.nstr(abs(zd-zh)/abs(zd),3)}, K=12 {mp.nstr(abs(zd-zk)/abs(zd),3)}")
    S = space('RP', 4); C, c = fit_RP(4)
    s = mp.mpc(14, 2)
    zd = Z_direct(S, s, 3000); zh = Z_hurwitz(C, c, S['a'], S['d'], s, scale=4)
    out.append(f"RP4 s={mp.nstr(s,4)}: rel diff {mp.nstr(abs(zd-zh)/abs(zh),3)}")
    print("\n".join(out))
