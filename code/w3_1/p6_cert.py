"""W3-1 Pass 6: ray Im s = 1/4 and thin-strip cuts, Re s from -L to -R0, by the functional-equation
ratio evaluator on plain balls (no Taylor model, so no radius blowup at large negative Re s).

Usage: python3 p6_cert.py KEY...     KEY in HP2, CP6, HP3.  Writes p6_out/KEY.json.

Certifies abs(H - 1) < 1, H = (P/F)/exp(lambda/z), z = d - s, on
  * the ray  Im s = 1/4, -R0 <= Re s <= -NEAR                    (closed segment, tiled exactly)
  * the cuts Re s = 2m - 1/2, 0 <= Im s <= 1/4, at every such value in [-R0, -NEAR].
The part from -L to -NEAR belongs to p4_cert.py (Taylor models): plain balls need about twice as many
pieces for each unit step to the right. p6_combine.py checks that the two parts overlap.
Each segment is bisected into closed pieces with rational ends; each piece is enclosed in an acb ball
whose radius is rounded outward. A piece passes only if the Arb comparison is certain.

ratio_G below is a corrected copy of rm.Sp.Grm. The Taylor remainder of (1-u)^(-s/2) at order J carries
nu^(-(J - sigma'/2)), sigma' = -Re s, 0 < nu < 1. This is largest at the SMALLEST sigma' of the ball;
rm.Sp.Grm uses the largest one, which is right at a point but not a bound on a wide ball.
"""
import sys, os, json, time, hashlib
from fractions import Fraction as Fr
if not __debug__:
    raise SystemExit('refusing to run under python -O')
from flint import arb, acb, ctx
from rm import Sp, A

SPACES = {'HP2': 104, 'CP6': 149, 'HP3': 207}     # R0
PREC, R_START, MAXDEPTH = 256, Fr(1, 16), 10
UP = 1 + 2.0 ** -40


def ratio_G(S, s):
    """Enclosure of P/F on the ball s; needs Re s < 0. Returns None if F is not bounded away from 0."""
    d, a, L = S.d, S.a, S.L
    sp_max, sp_min = (-s.real).upper(), (-s.real).lower()
    J = max(int((float(sp_max) + d + 3) / 2) + 2, 4)
    assert 2 * J > sp_max + d + 1 and sp_min > 0
    z, w, a2 = d - s, s + (1 - d), a * a
    Kmax = J + L - 2
    b = [acb(0)] * (Kmax + 1)
    poch, aj = acb(1), arb(1)
    for j in range(J):
        for l, cl in enumerate(S.c):
            b[j + l] += poch * aj * cl
        poch = poch * (s / 2 + j) / (j + 1)
        aj *= a2
    zre, kr = z.real.lower(), -1
    while kr + 1 <= Kmax and zre - 2 * (kr + 1) >= arb(3) / 2:
        kr += 1
    if kr < 0:
        return None
    psi, tp2, fac, main = S.make_psi(z), (2 * arb.pi()) ** 2, acb(1), b[0]
    for k in range(1, kr + 1):
        fac = fac * tp2 / ((z - (2 * k - 1)) * (z - 2 * k))
        main += b[k] * fac * psi(k)
    small = acb(0)
    for k in range(kr + 1, Kmax + 1):
        small += b[k] * (w + 2 * k).zeta(acb(S.q))
    for (y, py) in S.Y:                       # lattice points q <= y <= a are not in P
        u, T, pp, uj = a2 / (y * y), acb(0), acb(1), arb(1)
        for j in range(J):
            T += pp * uj
            pp = pp * (s / 2 + j) / (j + 1)
            uj *= u
        small -= py * (-s * y.log()).exp() * T
    R, y0 = arb(0), a + 1
    for l, cl in enumerate(S.cabs):
        e = sp_max + d - 1 - 2 * J - 2 * l
        R += cl * y0 ** e * (1 + y0 / (-e - 1))
    R = (abs(poch).upper() * a2 ** J * S.nu ** (-(J - sp_min / 2)) * R).upper()
    Fl = S.Ffe_abs_lower(s)
    if not (Fl > 0):
        return None
    r = ((abs(small).upper() + R) / Fl).upper()
    return main + acb(arb(0, r), arb(0, r))


def cover(S, x0, x1, y0, y1):
    """Certify one closed axis-parallel segment; returns (pieces, min margin, fails)."""
    horiz = y0 == y1
    lo, hi = (x0, x1) if horiz else (y0, y1)
    n = max(1, (-((lo - hi) / (2 * R_START)).__floor__()))
    h = (hi - lo) / n
    stack = [(lo + i * h, lo + (i + 1) * h, 0) for i in range(n)]
    done, fails, margin = [], [], 2.0
    while stack:
        u, v, dep = stack.pop()
        m, r = (u + v) / 2, (v - u) / 2
        wide = arb(A(m).mid(), float(r) * UP)
        assert wide.contains(A(u)) and wide.contains(A(v))
        s = acb(wide, A(y0)) if horiz else acb(A(x0), wide)
        g = ratio_G(S, s)
        e = None if g is None else abs(g / (2 * arb.pi() ** 2 * S.a ** 2 / (S.d - s)).exp() - 1)
        if e is not None and e < 1:
            done.append((u, v))
            margin = min(margin, float((1 - e).lower()))
        elif dep >= MAXDEPTH:
            fails.append([str(x) for x in (u, v, x0, y0)])
        else:
            stack += [(m, v, dep + 1), (u, m, dep + 1)]
    done.sort()
    if not fails:
        assert done[0][0] == lo and done[-1][1] == hi
        assert all(p[1] == q[0] for p, q in zip(done, done[1:]))
    return len(done), margin, fails


def job(a):
    """One segment in a worker process: (key, kind, x0, x1, y0, y1)."""
    ctx.prec = PREC
    t = time.time()
    r = cover(Sp(a[0]), *a[2:])
    print('  %s %s [%s, %s]: %d pieces, margin %.4f, failed %d, %.1f s'
          % (a[0], a[1], a[2], a[3], r[0], r[1], len(r[2]), time.time() - t), file=sys.stderr, flush=True)
    return r


def main(key, pool):
    R0, L = SPACES[key], Fr(os.environ.get('P6_NEAR', '40'))
    t0 = time.time()
    q = Fr(1, 4)
    ends = [Fr(-R0) + i for i in range(int(R0 - L) + 1)]       # ray cut into closed unit segments
    if ends[-1] != -L:
        ends.append(-L)
    assert ends[0] == -R0 and ends[-1] == -L and all(u < v for u, v in zip(ends, ends[1:]))
    cuts = [Fr(4 * m - 1, 2) for m in range(-R0, 0) if -R0 <= Fr(4 * m - 1, 2) <= -L]
    jobs = [(key, 'ray', u, v, q, q) for u, v in zip(ends, ends[1:])] + [(key, 'cut', x, x, Fr(0), q) for x in cuts]
    res = pool.map(job, jobs, chunksize=1)
    assert len(res) == len(jobs)
    ray, cut = res[:len(ends) - 1], res[len(ends) - 1:]
    fails = [f for r in res for f in r[2]]
    n, mr, nc, mc = sum(r[0] for r in ray), min(r[1] for r in ray), sum(r[0] for r in cut), min(r[1] for r in cut)
    rec = {'key': key, 'ray': [str(-R0), str(-L)], 'ray_pieces': n, 'ray_min_margin': mr,
           'cuts': [str(x) for x in cuts], 'cut_pieces': nc, 'cut_min_margin': mc, 'fails': fails,
           'prec': PREC, 'sec': round(time.time() - t0, 1),
           'code_sha256': {f: hashlib.sha256(open(f, 'rb').read()).hexdigest()
                           for f in ('p6_cert.py', 'rm.py', 'spec_data.py')}}
    os.makedirs('p6_out', exist_ok=True)
    with open('p6_out/%s.json' % key, 'w') as fh:
        json.dump(rec, fh, indent=1)
    print('%s ray [%s, %s]: %d pieces, min margin %.4f; %d cuts (%s to %s): %d pieces, min margin %.4f; failed %d; %.0f s; %s'
          % (key, -R0, -L, n, mr, len(cuts), cuts[0], cuts[-1], nc, mc, len(fails), rec['sec'],
             'CERTIFIED' if not fails else 'OPEN'), flush=True)
    return bool(fails)


if __name__ == '__main__':
    from multiprocessing import Pool
    with Pool(int(os.environ.get('P6_PROCS', '6'))) as pool:
        bad = [main(k, pool) for k in sys.argv[1:]]
    sys.exit(1 if any(bad) else 0)
