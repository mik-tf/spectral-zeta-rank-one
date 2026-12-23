"""W3-1 Pass 6: B(M) < 1 on a coarse grid, for the Lemma C bound coded in p6_indep.py (mpmath, 40 digits). A cross-check, not a proof step.

Usage: python3 p6_grid.py KEY [STEP]    M from M_0 to M_big + 200, step STEP (default 2).
"""
import sys
from multiprocessing import Pool
from mpmath import mp, mpf
import p6_indep as I


def f(a):
    key, M, Zall = a
    S = I.C2(key)
    return S.B(mpf(M), Zall), M


if __name__ == '__main__':
    key, step = sys.argv[1], int((sys.argv + ['2'])[2])
    S = I.C(key)
    Z = S.zall()
    with Pool(4) as p:
        r = p.map(f, [(key, M, Z) for M in range(S.d + S.R0, S.Mbig + 201, step)], chunksize=4)
    mono = all(x[0] > y[0] for x, y in zip(r, r[1:]))
    bad = sum(not b < 1 for b, _ in r)
    print(key, 'points', len(r), 'step', step, 'max B(M)', mp.nstr(max(r)[0], 8), 'at M =', max(r)[1], 'decreasing on the grid', mono, 'FAILURES', bad)
    sys.exit(1 if bad else 0)
