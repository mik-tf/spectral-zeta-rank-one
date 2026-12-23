"""W3-1 Pass 4: certified box winding for HP2, OP2, HP3, CP6 (python-flint / Arb).

Usage: python3 p4_cert.py KEY TAG JOB [JOB ...]
  JOB = H,x0,y0,x1,y1   certify abs(H-1) < 1 on the axis-parallel segment (H = G/E, E = exp(lambda/z))
  JOB = W,x0,y0,x1,y1   right edge: disk criterion abs(G-c) < abs(c) per piece, accumulate arg change of G
  JOB = R,x0,x1,i,m     real axis: signs of P and F at x0 + (k+1/2)/64 for k = i, i+m, i+2m, ...
Writes p4_out/KEY_TAG.json. Every decision is an Arb comparison that is True only when certain.
Refuses python -O.
"""
import sys, json, time, hashlib
from fractions import Fraction as Fr
if not __debug__:
    raise SystemExit('refusing to run under python -O')
from flint import arb, acb, ctx
from p4_core import setup, model, Efun, Gpoint, A

MAXDEPTH = 10
KEY, TAG = sys.argv[1], sys.argv[2]
S = setup(KEY)
LOG = {'key': KEY, 'tag': TAG, 'jobs': [], 'fails': []}
T0 = time.time()


def rho_for(y, r, horiz):
    """Cauchy square half-width: 4r, allowed when 4r <= 1/2 or the boundary cover stays off the axis."""
    rho = 4 * r
    if rho <= Fr(1, 2) or y - rho - Fr(1, 2) > 0:
        return rho
    return None


def piece(kind, x, y, ux, uy, r):
    """Returns (ok, margin, info) for the piece centred at x+iy, half-length r, direction (ux,uy)."""
    lo_y = y - (r if uy else 0)
    rho = rho_for(lo_y if uy else y, r, ux)
    if rho is None:
        return False, None, None
    out = model(S, x, y, ux, uy, r, rho)
    if out is None:
        return False, None, None
    G0, balls, Gm, Gp, N = out
    if kind == 'H':
        worst = arb(0)
        for sb, G in balls:
            z = S.d - sb
            Hb = G / Efun(S, z)
            e = abs(Hb - 1)
            if not (e < 1):
                return False, None, None
            worst = worst.max(e)
        return True, float((1 - worst).lower()), None
    c = G0
    worst = arb(0)
    for G in [b[1] for b in balls] + [Gm, Gp]:
        e = abs(G - c) / abs(c)
        if not (e < 1):
            return False, None, None
        worst = worst.max(e)
    # arg change of G across the piece, both ends in the disk abs(w - c) < abs(c)
    da = (Gp / c).arg() - (Gm / c).arg()
    return True, float((1 - worst).lower()), da


def segment(kind, x0, y0, x1, y1):
    ux, uy = (1, 0) if y0 == y1 else (0, 1)
    if ux:
        a, b = (x0, x1) if x0 < x1 else (x1, x0)
    else:
        a, b = (y0, y1) if y0 < y1 else (y1, y0)
    # initial piece half-length
    stack = []
    L = b - a
    if ux or a >= 3:
        r0 = Fr(1, 2)
    else:
        r0 = Fr(1, 8)
    n = max(1, int((L / (2 * r0)).__ceil__()))
    h = L / n
    for i in range(n):
        stack.append((a + i * h, a + (i + 1) * h, 0))
    npieces, margin = 0, 2.0
    delta = arb(0)
    done = []
    while stack:
        u0, u1, dep = stack.pop()
        r = (u1 - u0) / 2
        m = (u0 + u1) / 2
        x, y = (m, y0) if ux else (x0, m)
        ok, mg, da = piece(kind, x, y, ux, uy, r)
        if ok:
            npieces += 1
            margin = min(margin, mg)
            if da is not None:
                done.append((u0, da))
            continue
        if dep >= MAXDEPTH:
            LOG['fails'].append([kind, str(u0), str(u1), str(x0), str(y0)])
            continue
        stack.append((m, u1, dep + 1))
        stack.append((u0, m, dep + 1))
    for _, da in sorted(done, key=lambda t: t[0]):
        delta += da
    return npieces, margin, delta


def real_job(x0, x1, i, m):
    x0, x1 = Fr(x0), Fr(x1)
    n = int((x1 - x0) * 64)
    pts = []
    for k in range(int(i), n, int(m)):
        x = x0 + (Fr(k) + Fr(1, 2)) / 64
        g, P, F = Gpoint(S, x, Fr(0))
        sp = 1 if P.real > 0 else (-1 if P.real < 0 else 0)
        sf = 1 if F.real > 0 else (-1 if F.real < 0 else 0)
        if sp == 0 or sf == 0:
            raise SystemExit('sign undetermined at %s' % x)
        pts.append([str(x), sp, sf])
    return pts


for job in sys.argv[3:]:
    f = job.split(',')
    t = time.time()
    if f[0] in 'HW':
        x0, y0, x1, y1 = map(Fr, f[1:5])
        npc, mg, delta = segment(f[0], x0, y0, x1, y1)
        rec = {'job': job, 'pieces': npc, 'min_margin': mg,
               'delta_mid': float(delta.mid()), 'delta_rad': float(delta.rad())}
    else:
        rec = {'job': job, 'points': real_job(*f[1:5])}
    rec['sec'] = round(time.time() - t, 1)
    LOG['jobs'].append(rec)
    print(KEY, job, rec.get('pieces'), rec.get('min_margin'), rec['sec'], 'fails', len(LOG['fails']), flush=True)

LOG['sec'] = round(time.time() - T0, 1)
LOG['code_sha256'] = {fn: hashlib.sha256(open(fn, 'rb').read()).hexdigest()
                      for fn in ('p4_cert.py', 'p4_core.py', 'rm.py')}
import os
os.makedirs('p4_out', exist_ok=True)
with open('p4_out/%s_%s.json' % (KEY, TAG), 'w') as fh:
    json.dump(LOG, fh, indent=1)
