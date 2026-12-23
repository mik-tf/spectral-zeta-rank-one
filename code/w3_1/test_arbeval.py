import time, mpmath as mp
from flint import acb, arb, ctx
from arbeval import Space
from spec_data import space, check_poly, Z_hurwitz
ctx.prec = 110
mp.mp.dps = 30
for name, m, s in [('OP2', None, (0.5, 37.0)), ('OP2', None, (-6.0, 3.0)), ('HP', 2, (0.5, 11.0))]:
    sp = Space(name, m); K, J = sp.params(s[1])
    t0 = time.time(); v = sp.P(acb(*s), K, J); dt = time.time() - t0
    S = space(name, m); C, c = check_poly(name, m, 5)
    ref = Z_hurwitz(C, c, S['a'], S['d'], mp.mpc(*s), J=120, K=40, mult=S['mult']) / (mp.mpf(C.numerator) / C.denominator)
    print(sp.name, s, 'arb', v.str(5, radius=False), 'mp', mp.nstr(ref, 6), 'rad', float(v.real.rad()), '%.3fs' % dt)
sp = Space('OP2'); t0 = time.time()
for t in [200.0, 600.0, 1000.0]:
    K, J = sp.params(t); v = sp.P(acb(0.5, t), K, J)
    print('t', t, 'K', K, 'rel rad', float(v.real.rad()) / float(abs(v).mid()), '%.3fs' % (time.time() - t0)); t0 = time.time()
