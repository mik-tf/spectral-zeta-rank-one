/* cert_w3_1_wtest.c: outward-rounded Section 8 W-test for the spectral zeta
 * functions of the rank-1 spaces OP2, HP2, HP3, CP6 and RP4.
 *
 * Standalone C99. No libm, no math.h, no hardware square root, no fused
 * multiply-add (build with -ffp-contract=off -mno-fma, see replay.sh).
 * Every real is an interval [lo, hi]; every IEEE result computed in the
 * default round-to-nearest mode is widened by one ulp on each side, which
 * encloses the exact result. exp, log, sin, cos are Taylor or atanh series
 * evaluated in interval arithmetic with explicit truncation bounds.
 *
 * Functions (normalised as in code/w3_1/arbeval.py):
 *   P(s) = sum_{k>=1} x_k Q(x_k^2) (x_k^2 - a^2)^{-s/2},  x_k = a + k,
 *          so that Z_M(s) = C * scale^{-s/2} * P(s);
 *   F(s) = zeta(s + 1 - d, q)   (Hurwitz);
 *   G-mode tests P(s) * conj(F(s)), whose argument is arg(P/F).
 * P: direct sum for k <= K, then the binomial expansion of
 * (1 - a^2/x^2)^{-s/2} to J terms with an explicit remainder, and each
 * Hurwitz tail sum_{i>=0} (X+i)^{-w} by Euler-Maclaurin with M Bernoulli
 * terms and the remainder 4 |(w)_{2M}| (2 pi)^{-2M} X^{1-Re w-2M}/(Re w+2M-1).
 *
 * Complex values are midpoint-radius balls (re, im intervals plus a radius
 * r): the disc of radius r about any point of the rectangle encloses the
 * value. Every operation propagates r by the standard ball rules, so one call
 * on a ball of radius rho about s encloses f on the whole disc |s' - s| <= rho.
 * The double backend loses about log10(sum |terms| / |f|) digits of radius
 * (measured: output radius ~ 3.7e3 rho for P, ~ 1.25e3 rho for F at
 * s = 0.25 + 2i on RP4), so pieces must be ~1e-4 long; a multiprecision or
 * Taylor-model backend is the Pass 3 plan for the full sweep.
 *
 * Winding: the upper half of the boundary of the box
 * [sigL, sigR] x [-T, T] is walked (sigR,0) -> (sigR,T) -> (sigL,T) ->
 * (sigL,0). Points get labels in units of pi/4 (even = half-axis, odd =
 * open quadrant); a piece is accepted when the enclosure of the function on
 * the whole piece lies in an open half-plane, and then its lifted label
 * change is exact. Real symmetry gives the lower half, so
 *   winding = (sum of upper label changes) / 4.
 * For P (entire on Re s <= 1/2 for even d) this is the number of zeros of P
 * in the box, with multiplicity.
 *
 * Usage:
 *   cert_w3_1_wtest point SPACE sr si          enclosures of P and F at s
 *   cert_w3_1_wtest box   SPACE sr si r        enclosures on the disc |s - (sr+i si)| <= r
 *   cert_w3_1_wtest wind  SPACE MODE sigL sigR T h MAXEVAL
 *        SPACE in OP2 HP2 HP3 CP6 RP4, MODE in P F G, h initial piece length,
 *        MAXEVAL evaluation budget (0 = default 2e6; exhausted = FAIL)
 * Exit code 0 = certified, 2 = could not certify (never a false claim).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef struct { double lo, hi; } I;
typedef struct { I re, im; double r; } Z;

static int FAIL = 0;
static long NEVAL = 0;

static double nu(double x) {
    uint64_t u;
    if (x != x) { FAIL = 1; return x; }
    if (x > 1.79e308) return x;
    if (x == 0) { u = 1; memcpy(&x, &u, 8); return x; }
    memcpy(&u, &x, 8);
    if (x > 0) u++; else u--;
    memcpy(&x, &u, 8);
    return x;
}
static double nd(double x) { return -nu(-x); }
static double dmin(double a, double b) { return a < b ? a : b; }
static double dmax(double a, double b) { return a > b ? a : b; }

static I ip(double x) { I r; r.lo = x; r.hi = x; return r; }
static I iw(double lo, double hi) { I r; r.lo = lo; r.hi = hi; return r; }
static I iadd(I a, I b) { return iw(nd(a.lo + b.lo), nu(a.hi + b.hi)); }
static I isub(I a, I b) { return iw(nd(a.lo - b.hi), nu(a.hi - b.lo)); }
static I ineg(I a) { return iw(-a.hi, -a.lo); }
static I imul(I a, I b) {
    double p1 = a.lo * b.lo, p2 = a.lo * b.hi, p3 = a.hi * b.lo, p4 = a.hi * b.hi;
    if (p1 != p1 || p2 != p2 || p3 != p3 || p4 != p4) { FAIL = 1; return iw(-1e308, 1e308); }
    return iw(nd(dmin(dmin(p1, p2), dmin(p3, p4))), nu(dmax(dmax(p1, p2), dmax(p3, p4))));
}
static I idiv(I a, I b) {
    if (b.lo <= 0 && b.hi >= 0) { FAIL = 1; return iw(-1e308, 1e308); }
    return imul(a, iw(nd(1.0 / b.hi), nu(1.0 / b.lo)));
}
static double imag(I a) { return dmax(a.lo < 0 ? -a.lo : a.lo, a.hi < 0 ? -a.hi : a.hi); }
static I irad(double r) { return iw(-r, r); }
static long lround_(double x) { return (long)(x >= 0 ? x + 0.5 : x - 0.5); }

/* constants: the nearest double and its neighbours enclose the real value */
static I LN2, TWOPI;
static void init_consts(void) {
    double l = 0.69314718055994530942, t = 6.28318530717958647693;
    LN2 = iw(nd(l), nu(l));
    TWOPI = iw(nd(t), nu(t));
}

static I exp_pt(double x) {
    if (x > 709) { FAIL = 1; return iw(0, 1e308); }
    if (x < -700) return iw(0, 1e-300);
    long k = lround_(x / 0.6931471805599453);
    I r = isub(ip(x), imul(ip((double)k), LN2));
    if (imag(r) > 0.36) { FAIL = 1; return iw(0, 1e308); }
    I p = ip(1);
    for (int n = 27; n >= 1; n--) p = iadd(ip(1), idiv(imul(r, p), ip((double)n)));
    p = iadd(p, irad(1e-30));          /* |r|^28/28! * e^|r| < 1e-30 */
    uint64_t u = (uint64_t)(1023 + k) << 52;
    double two_k; memcpy(&two_k, &u, 8);
    return imul(p, ip(two_k));
}
static I iexp(I x) { return iw(exp_pt(x.lo).lo, exp_pt(x.hi).hi); }

static I log_pt(double x) {
    uint64_t u;
    if (!(x >= 2.3e-308)) { FAIL = 1; return iw(-1e308, 1e308); }
    memcpy(&u, &x, 8);
    long e = (long)((u >> 52) & 0x7ff) - 1023;
    u = (u & 0x000fffffffffffffULL) | ((uint64_t)1023 << 52);
    double m; memcpy(&m, &u, 8);
    if (m > 1.4142135) { m *= 0.5; e++; }
    I z = idiv(isub(ip(m), ip(1)), iadd(ip(m), ip(1)));
    if (imag(z) > 0.172) { FAIL = 1; return iw(-1e308, 1e308); }
    I z2 = imul(z, z), p = idiv(ip(1), ip(29));
    for (int k = 13; k >= 0; k--) p = iadd(idiv(ip(1), ip(2.0 * k + 1)), imul(z2, p));
    p = iadd(imul(ip(2), imul(z, p)), irad(1e-22)); /* 2|z|^31/(31(1-z^2)) < 1e-22 */
    return iadd(imul(ip((double)e), LN2), p);
}

static void isincos(I y, I *S, I *C) {
    if (y.hi - y.lo > 2.0 || imag(y) > 1e9) { *S = *C = iw(-1, 1); return; }
    long k = lround_(0.5 * (y.lo + y.hi) / 6.283185307179586);
    I r = isub(y, imul(ip((double)k), TWOPI));
    if (imag(r) > 4.5) { *S = *C = iw(-1, 1); return; }
    I r2 = imul(r, r), ps = ip(1), pc = ip(1);
    for (int j = 30; j >= 1; j--) {
        ps = isub(ip(1), idiv(imul(r2, ps), ip((2.0 * j) * (2.0 * j + 1))));
        pc = isub(ip(1), idiv(imul(r2, pc), ip((2.0 * j - 1) * (2.0 * j))));
    }
    I s = iadd(imul(r, ps), irad(1e-30)), c = iadd(pc, irad(1e-30)); /* 4.5^61/61! < 1e-30 */
    s.lo = dmax(s.lo, -1); s.hi = dmin(s.hi, 1); c.lo = dmax(c.lo, -1); c.hi = dmin(c.hi, 1);
    *S = s; *C = c;
}

/* complex balls: the centre is a pair of tight intervals (rounding only),
 * r >= 0 bounds the modulus of the propagated input uncertainty, so the
 * enclosed set is {c + e : c in re x im, |e| <= r}. Midpoint-radius form
 * keeps the relative radius additive under products (no wrapping growth). */
static Z zc(I re, I im) { Z v; v.re = re; v.im = im; v.r = 0; return v; }
static Z zr(double x) { return zc(ip(x), ip(0)); }
static I isqr(I a) {
    if (a.lo >= 0) return imul(a, a);
    if (a.hi <= 0) return imul(ineg(a), ineg(a));
    return imul(iw(0, imag(a)), iw(0, imag(a)));
}
static double sqrt_up(double x) { /* y >= sqrt(x), no hardware sqrt */
    if (!(x > 0)) return 0;
    if (!(x <= 1.7e308)) { FAIL = 1; return 1.7e308; } /* inf: no finite bound */
    if (x < 1e-300) return 1e-150;                        /* sqrt(1e-300) = 1e-150 */
    /* start at an exact power of two above sqrt(x): x < 2^(E+1), so 2^(E/2+1) works */
    uint64_t b; memcpy(&b, &x, 8);
    int E = (int)((b >> 52) & 0x7ff) - 1023; /* subnormals: E = -1023, still an upper start */
    int h = (E >= 0 ? E / 2 : -((-E) / 2)) + 1;
    uint64_t yb = (uint64_t)(h + 1023) << 52; double y; memcpy(&y, &yb, 8);
    for (int i = 0; i < 200; i++) { double z = 0.5 * (y + x / y); if (!(z < y)) break; y = z; }
    while (imul(ip(y), ip(y)).lo < x) y = nu(y);
    return y;
}
static double cabs_up(Z a) { /* upper bound of |centre| */
    return sqrt_up(iadd(isqr(a.re), isqr(a.im)).hi);
}
static double zmag(Z a) { return nu(cabs_up(a) + a.r); } /* upper bound of |a| */
static double rup(double x) { return x < 0 ? 0 : nu(x); }
static Z zadd(Z a, Z b) { Z v = zc(iadd(a.re, b.re), iadd(a.im, b.im)); v.r = rup(a.r + b.r); return v; }
static Z zsub(Z a, Z b) { Z v = zc(isub(a.re, b.re), isub(a.im, b.im)); v.r = rup(a.r + b.r); return v; }
static Z zmul(Z a, Z b) {
    Z v = zc(isub(imul(a.re, b.re), imul(a.im, b.im)), iadd(imul(a.re, b.im), imul(a.im, b.re)));
    double ma = cabs_up(a), mb = cabs_up(b);
    v.r = rup(rup(rup(ma * b.r) + rup(mb * a.r)) + rup(a.r * b.r));
    return v;
}
static Z zsc(Z a, I x) { Z v = zc(imul(a.re, x), imul(a.im, x)); v.r = rup(imag(x) * a.r); return v; }
static Z zconj(Z a) { Z v = zc(a.re, ineg(a.im)); v.r = a.r; return v; }
static Z zdiv(Z a, Z b) {
    /* 1/b: centre 1/c, radius r/(|c|(|c|-r)) with |c| >= m lower bound */
    I den = iadd(isqr(b.re), isqr(b.im));
    double m = den.lo > 0 ? nd(1.0 / sqrt_up(nu(1.0 / den.lo))) : 0; /* m <= |c| */
    if (!(m > b.r)) { FAIL = 1; return zr(0); }
    Z inv = zc(idiv(b.re, den), ineg(idiv(b.im, den)));
    inv.r = rup(b.r / nd(m * nd(m - b.r)));
    return zmul(a, inv);
}
static Z zwiden(Z a, double r) { a.r = rup(a.r + r); return a; }
/* rectangle enclosure of the ball */
static Z zrect(Z a) {
    Z v = zc(iw(nd(a.re.lo - a.r), nu(a.re.hi + a.r)), iw(nd(a.im.lo - a.r), nu(a.im.hi + a.r)));
    if (a.r == 0) v = zc(a.re, a.im);
    return v;
}

/* x^{-w} for an exact double x > 0 and a ball w (centre point-like):
 * x^{-w} = x^{-c} x^{-e}, |x^{-e} - 1| <= exp(r |log x|) - 1 */
static Z cpow_neg(double x, Z w) {
    I L = log_pt(x), S, C;
    I mag = iexp(ineg(imul(w.re, L)));
    isincos(ineg(imul(w.im, L)), &S, &C);
    Z v = zc(imul(mag, C), imul(mag, S));
    v.r = 0;
    if (w.r > 0) {
        I g = isub(iexp(imul(ip(w.r), ip(imag(L)))), ip(1));
        v.r = rup(cabs_up(v) * g.hi);
    }
    return v;
}

/* Bernoulli numbers B_2..B_28 */
#define MEM 14
static const double BN[MEM] = {1, -1, 1, -1, 5, -691, 7, -3617, 43867, -174611, 854513,
                               -236364091, 8553103, -23749461029.0};
static const double BD[MEM] = {6, 30, 42, 30, 66, 2730, 6, 510, 798, 330, 138, 2730, 6, 870};
static I BC[MEM]; /* B_{2k}/(2k)! */
static I TWOPI2M_LO;
static void init_bern(void) {
    I f = ip(1);
    for (int k = 1; k <= MEM; k++) {
        f = imul(f, ip((2.0 * k - 1) * (2.0 * k)));
        BC[k - 1] = idiv(idiv(ip(BN[k - 1]), ip(BD[k - 1])), f);
    }
    I t = ip(1);
    for (int k = 0; k < 2 * MEM; k++) t = imul(t, TWOPI);
    TWOPI2M_LO = t;
}

/* sum_{i>=0} (X+i)^{-w}, Euler-Maclaurin */
static Z hurwitz_tail(Z w, double X) {
    double sl = nd(w.re.lo - w.r);
    if (!(sl + 2 * MEM - 1 > 0.5)) { FAIL = 1; return zr(0); }
    Z p = cpow_neg(X, w);
    I invX = idiv(ip(1), ip(X)), invX2 = imul(invX, invX);
    Z t = zdiv(zsc(p, ip(X)), zsub(w, zr(1)));
    t = zadd(t, zsc(p, ip(0.5)));
    Z poch = w, q = zsc(p, invX), pe = zr(0);
    for (int k = 1; k <= MEM; k++) {
        t = zadd(t, zsc(zmul(poch, q), BC[k - 1]));
        pe = zmul(poch, zadd(w, zr(2.0 * k - 1)));
        poch = zmul(pe, zadd(w, zr(2.0 * k)));
        q = zsc(q, invX2);
    }
    I xp = iexp(imul(ip(1 - sl - 2 * MEM), log_pt(X)));
    I R = idiv(imul(imul(ip(4 * zmag(pe)), xp), ip(1)), imul(TWOPI2M_LO, ip(sl + 2 * MEM - 1)));
    return zwiden(t, R.hi);
}

/* space data: c_l are the descending coefficients of Q */
typedef struct { const char *name; int d, L; double a, q; double cn[8], cd[8]; } Space;
static const Space SPACES[] = {
    {"OP2", 16, 7, 5.5, 0.5, {1, -175, 10437, -262075, 2864323, -13020525, 18445239, -8037225},
     {1, 4, 16, 64, 256, 1024, 4096, 16384}},
    {"HP2", 8, 3, 2.5, 0.5, {1, -11, 19, -9}, {1, 4, 16, 64}},
    {"HP3", 12, 5, 3.5, 0.5, {1, -45, 309, -1565, 4581, -2025}, {1, 4, 8, 32, 256, 1024}},
    {"CP6", 12, 5, 3.0, 1.0, {1, -10, 33, -40, 16, 0}, {1, 1, 1, 1, 1, 1}},
    {"RP4", 4, 1, 0.75, 0.75, {1, -1}, {1, 16}},
};
static const Space *SP;
static I CL[8];

#define JB 20
static Z evalP(Z s) {
    const Space *S = SP;
    double sabs = zmag(s), a = S->a;
    int K = (int)(sabs / 4) + 4;
    if (K < (int)(4 * a) + 4) K = (int)(4 * a) + 4;
    Z half = zsc(s, ip(0.5)), tot = zr(0);
    for (int k = 1; k <= K; k++) {
        I x = ip(a + k), x2 = imul(x, x), m = ip(0);
        for (int l = 0; l <= S->L; l++) m = iadd(imul(m, x2), CL[l]);
        m = imul(m, x);
        tot = zadd(tot, zsc(cpow_neg((double)k * (k + 2 * a), half), m));
    }
    double X0 = a + K + 1;
    /* coefficient of x^{-(s+e)}, e = 2j - 2(L-l) - 1, index e + 2L + 1 */
    Z coef[2 * JB + 20];
    for (int i = 0; i < 2 * JB + 20; i++) coef[i] = zr(0);
    Z h = zr(1);
    I a2 = imul(ip(a), ip(a));
    for (int j = 0; j < JB; j++) {
        for (int l = 0; l <= S->L; l++) {
            int idx = 2 * j + 2 * l;
            coef[idx] = zadd(coef[idx], zsc(h, CL[l]));
        }
        h = zsc(zmul(h, zadd(half, zr((double)j))), idiv(a2, ip(j + 1.0)));
    }
    for (int idx = 0; idx < 2 * JB + 2 * S->L; idx += 2) {
        double e = idx - 2.0 * S->L - 1;
        tot = zadd(tot, zmul(coef[idx], hurwitz_tail(zadd(s, zr(e)), X0)));
    }
    /* binomial remainder: |sum_{j>=J}| <= |h_J|-type bound / (1-rho) */
    double sl = nd(s.re.lo - s.r);
    I hJ = ip(1);
    for (int j = 0; j < JB; j++) hJ = imul(hJ, idiv(ip(sabs / 2 + j), ip(j + 1.0)));
    I ratio = idiv(ip(sabs / 2 + JB), ip(JB + 1.0));
    if (ratio.hi < 1) ratio = ip(1);
    I rho = imul(ratio, idiv(a2, ip(X0 * X0)));
    if (!(rho.hi < 1)) { FAIL = 1; return tot; }
    I a2J = ip(1);
    for (int j = 0; j < JB; j++) a2J = imul(a2J, a2);
    I sum = ip(0), lX = log_pt(X0);
    for (int l = 0; l <= S->L; l++) {
        double pp = 2.0 * JB + sl - 2.0 * (S->L - l) - 1;
        if (!(pp > 1.5)) { FAIL = 1; return tot; }
        I xm = iexp(imul(ip(-pp), lX));
        I tl = iadd(xm, idiv(imul(xm, ip(X0)), ip(pp - 1)));
        sum = iadd(sum, imul(ip(imag(CL[l])), tl));
    }
    I R = idiv(imul(imul(hJ, a2J), sum), isub(ip(1), rho));
    return zwiden(tot, R.hi);
}

static Z evalF(Z s) {
    const Space *S = SP;
    Z w = zadd(s, zr(1.0 - S->d)), tot = zr(0);
    int N = (int)(zmag(w) / 4) + 6;
    for (int n = 0; n < N; n++) tot = zadd(tot, cpow_neg(n + S->q, w));
    return zadd(tot, hurwitz_tail(w, N + S->q));
}

static char MODE = 'P';
static Z evalf(Z s) {
    NEVAL++;
    if (MODE == 'P') return zrect(evalP(s));
    if (MODE == 'F') return zrect(evalF(s));
    return zrect(zmul(evalP(s), zconj(evalF(s))));
}

/* label in units of pi/4: 0..7, or -1 if undetermined */
static int label(Z v) {
    int rp = v.re.lo > 0, rn = v.re.hi < 0, ipos = v.im.lo > 0, ineg_ = v.im.hi < 0;
    int iz = (v.im.lo == 0 && v.im.hi == 0);
    if (iz && rp) return 0;
    if (iz && rn) return 4;
    if (rp && ipos) return 1;
    if (rn && ipos) return 3;
    if (rn && ineg_) return 5;
    if (rp && ineg_) return 7;
    return -1;
}
static int halfplane(Z v) {
    if (v.re.lo > 0) return 0;
    if (v.im.lo > 0) return 2;
    if (v.re.hi < 0) return 4;
    if (v.im.hi < 0) return 6;
    return -1;
}
static Z pointval(double sr, double si) {
    Z v = evalf(zc(ip(sr), ip(si)));
    if (si == 0) v.im = ip(0); /* real on the real axis by symmetry */
    return v;
}

static int MAXDEPTH = 0, NPIECE = 0, STOP = 0;
static long MAXEVAL = 2000000; /* evaluation budget; exceeding it is a FAIL, never a claim */
/* lifted label change from point A to point B along a straight piece */
static int piece(double ar, double ai, int La, double br, double bi, int Lb, int depth) {
    if (FAIL || STOP) return 0;
    if (NEVAL > MAXEVAL) { STOP = 1; FAIL = 1; return 0; }
    if (depth > MAXDEPTH) MAXDEPTH = depth;
    if (depth > 40) { FAIL = 1; return 0; }
    /* the segment lies in the ball with centre its midpoint, radius half its length */
    double cr = 0.5 * (ar + br), ci = 0.5 * (ai + bi);
    double hr = dmax(cr - dmin(ar, br), dmax(ar, br) - cr), hi = dmax(ci - dmin(ai, bi), dmax(ai, bi) - ci);
    Z box = zc(ip(cr), ip(ci));
    box.r = nu(nu(hr) + nu(hi)); /* |(dr, di)| <= |dr| + |di| */
    Z v = evalf(box);
    if (!FAIL && halfplane(v) >= 0 && La >= 0 && Lb >= 0) {
        int dl = ((Lb - La) % 8 + 8) % 8;
        if (dl > 4) dl -= 8;
        if (dl < -2 || dl > 2) { FAIL = 1; return 0; }
        NPIECE++;
        return dl;
    }
    FAIL = 0;
    static const double fr[3] = {0.5, 0.375, 0.625};
    for (int i = 0; i < 3; i++) {
        double mr = ar + fr[i] * (br - ar), mi = ai + fr[i] * (bi - ai);
        int Lm = label(pointval(mr, mi));
        if (FAIL) return 0;
        if (Lm >= 0)
            return piece(ar, ai, La, mr, mi, Lm, depth + 1) + piece(mr, mi, Lm, br, bi, Lb, depth + 1);
    }
    FAIL = 1;
    return 0;
}

static int edge(double ar, double ai, double br, double bi, double h, int *La) {
    double len = (br - ar) + (bi - ai);
    if (len < 0) len = -len;
    int n = (int)(len / h) + 1, tot = 0;
    for (int i = 1; i <= n && !FAIL; i++) {
        double tr = ar + (br - ar) * i / n, ti = ai + (bi - ai) * i / n;
        double pr = ar + (br - ar) * (i - 1) / n, pi = ai + (bi - ai) * (i - 1) / n;
        if (i == n) { tr = br; ti = bi; }
        int Lb = label(pointval(tr, ti));
        if (Lb < 0) { /* shift the node slightly */
            tr = pr + (tr - pr) * 0.97; ti = pi + (ti - pi) * 0.97;
            if (i == n) { FAIL = 1; break; }
            Lb = label(pointval(tr, ti));
            if (Lb < 0) { FAIL = 1; break; }
        }
        tot += piece(pr, pi, *La, tr, ti, Lb, 0);
        *La = Lb;
    }
    return tot;
}

static void set_space(const char *nm) {
    SP = 0;
    for (unsigned i = 0; i < sizeof SPACES / sizeof SPACES[0]; i++)
        if (!strcmp(SPACES[i].name, nm)) SP = &SPACES[i];
    if (!SP) { fprintf(stderr, "unknown space %s\n", nm); exit(1); }
    for (int l = 0; l <= SP->L; l++) CL[l] = idiv(ip(SP->cn[l]), ip(SP->cd[l]));
}

int main(int argc, char **argv) {
    init_consts();
    init_bern();
    if (argc == 5 && !strcmp(argv[1], "point")) {
        set_space(argv[2]);
        Z s = zc(ip(atof(argv[3])), ip(atof(argv[4])));
        Z p = zrect(evalP(s)), f = zrect(evalF(s));
        printf("space %s s = %.17g %+.17gi\n", SP->name, s.re.lo, s.im.lo);
        printf("P re [%.17g, %.17g] im [%.17g, %.17g]\n", p.re.lo, p.re.hi, p.im.lo, p.im.hi);
        printf("F re [%.17g, %.17g] im [%.17g, %.17g]\n", f.re.lo, f.re.hi, f.im.lo, f.im.hi);
        printf("status %s\n", FAIL ? "FAIL" : "ok");
        return FAIL ? 2 : 0;
    }
    if (argc == 6 && !strcmp(argv[1], "box")) {
        set_space(argv[2]);
        double sr = atof(argv[3]), si = atof(argv[4]), w = atof(argv[5]);
        Z s = zc(ip(sr), ip(si));
        s.r = w; /* ball of radius w */
        Z p = zrect(evalP(s)), f = zrect(evalF(s));
        printf("P re [%.6g, %.6g] im [%.6g, %.6g]\n", p.re.lo, p.re.hi, p.im.lo, p.im.hi);
        printf("F re [%.6g, %.6g] im [%.6g, %.6g] %s\n", f.re.lo, f.re.hi, f.im.lo, f.im.hi, FAIL ? "FAIL" : "ok");
        return FAIL ? 2 : 0;
    }
    if (argc == 9 && !strcmp(argv[1], "wind")) {
        set_space(argv[2]);
        MODE = argv[3][0];
        double sL = atof(argv[4]), sR = atof(argv[5]), T = atof(argv[6]), h = atof(argv[7]);
        if (atol(argv[8]) > 0) MAXEVAL = atol(argv[8]);
        int La = label(pointval(sR, 0));
        if (La < 0 || FAIL) { printf("start point undetermined\n"); return 2; }
        int tot = edge(sR, 0, sR, T, h, &La);
        tot += edge(sR, T, sL, T, h, &La);
        tot += edge(sL, T, sL, 0, h, &La);
        printf("space %s mode %c box [%g,%g]x[-%g,%g] h %g\n", SP->name, MODE, sL, sR, T, T, h);
        printf("pieces %d evals %ld maxdepth %d\n", NPIECE, NEVAL, MAXDEPTH);
        if (FAIL || tot % 4) { printf("status FAIL (sum %d)\n", tot); return 2; }
        printf("upper label change %d (pi/4 units)\nwinding %d\nstatus CERTIFIED\n", tot, tot / 4);
        return 0;
    }
    fprintf(stderr, "usage: %s point SPACE sr si | wind SPACE MODE sigL sigR T h MAXEVAL\n", argv[0]);
    return 1;
}
