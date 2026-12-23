"""Combine the Pass 4 certificate pieces: winding W, real sign counts, kappa. Refuses python -O."""
import sys, json, glob, hashlib
from fractions import Fraction as Fr
if not __debug__:
    raise SystemExit('refusing to run under python -O')
from flint import arb, acb, ctx
from p4_core import setup, Gpoint, Efun, lam, A

SP = {'HP2': (Fr(-41, 2), 384), 'OP2': (Fr(-81, 2), 1536), 'HP3': (Fr(-41, 2), 640), 'CP6': (Fr(-25, 2), 512)}
res = {}
for key in sys.argv[1:]:
    L, T = SP[key]
    S = setup(key)
    files = sorted(glob.glob('p4_out/%s_t*.json' % key))
    jobs, fails, shas = [], [], {}
    for fn in files:
        d = json.load(open(fn)); jobs += d['jobs']; fails += d['fails']
        shas[fn] = hashlib.sha256(open(fn, 'rb').read()).hexdigest()
    cover = {'H': [], 'W': [], 'R': []}
    for j in jobs:
        cover[j['job'][0]].append(j)
    npc = {k: sum(j.get('pieces', 0) for j in v) for k, v in cover.items()}
    mm = {k: min([j['min_margin'] for j in v] or [None]) for k, v in cover.items() if k != 'R'}
    # coverage check: vertical H and W chunks must tile [0,T], top must tile [L,1/2]
    def tiles(v, idx, a, b):
        iv = sorted((Fr(j['job'].split(',')[idx[0]]), Fr(j['job'].split(',')[idx[1]])) for j in v)
        cur = a
        for u0, u1 in iv:
            if u0 != cur:
                return False
            cur = u1
        return cur == b
    left = [j for j in cover['H'] if Fr(j['job'].split(',')[1]) == Fr(j['job'].split(',')[3])]
    top = [j for j in cover['H'] if j not in left]
    cov = tiles(left, (2, 4), 0, T) and tiles(top, (1, 3), L, Fr(1, 2)) and tiles(cover['W'], (2, 4), 0, T)
    ctx.prec = 256
    delta = arb(0)
    for j in cover['W']:
        delta += arb(j['delta_mid'], j['delta_rad'] * 2 + 1e-12)
    g, _, _ = Gpoint(S, Fr(1, 2), Fr(T))
    z1 = acb(A(S.d) - A(Fr(1, 2)), -A(T))
    H1 = g / Efun(S, z1)
    Wb = (delta - (lam(S) / z1).imag - H1.arg()) / arb.pi()
    ints = [n for n in range(-60, 61) if Wb.overlaps(arb(n))]
    W = ints[0] if len(ints) == 1 and abs(Wb - ints[0]) < 0.25 else None
    pts = sorted((Fr(x), sp, sf) for j in cover['R'] for x, sp, sf in j['points'])
    npts = len(pts); expect = int((Fr(1, 2) - L) * 64)
    nP = sum(1 for a, b in zip(pts, pts[1:]) if a[1] != b[1])
    nF = sum(1 for a, b in zip(pts, pts[1:]) if a[2] != b[2])
    nFtrue = int((-L - Fr(1, 2)) / 2)
    gsign = pts[-1][1] * pts[-1][2]; g0sign = pts[0][1] * pts[0][2]
    ok = (not fails and cov and W is not None and npts == expect and nF == nFtrue and nP == nF + W
          and g0sign == 1 and gsign == (-1) ** W)
    res[key] = {'L': str(L), 'T1': T, 'files': len(files), 'fails': len(fails), 'coverage': cov,
                'pieces': npc, 'min_margin': mm, 'W_ball': str(Wb), 'W': W, 'kappa': (-W if W is not None else None),
                'grid_points': npts, 'nP': nP, 'nF': nF, 'nF_expected': nFtrue,
                'sign_G_last': gsign, 'box_certified': ok, 'piece_sha256': shas}
    print(key, {k: v for k, v in res[key].items() if k != 'piece_sha256'}, flush=True)
json.dump(res, open('p4_out/combined_%s.json' % '_'.join(sys.argv[1:]), 'w'), indent=1)
