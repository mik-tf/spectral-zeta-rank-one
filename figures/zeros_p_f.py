"""Real zeros of P (filled) against the zeros of the Hurwitz term F (open)
for the four spaces, in the part of the real axis inside each certified box.
Floating-point illustration: no part of a proof. Writes zeros_p_f.pdf/.png."""
import pathlib
from multiprocessing import Pool
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpmath import mp, mpf, zeta, rf, factorial, findroot

mp.dps = 60
SP = [  # name, d, q, a, coefficients of Q (descending), left end of the box
    (r"$\mathbb{R}P^4$", 4, mpf(3) / 4, mpf(3) / 4, [1, -mpf(1) / 16], -15),
    (r"$\mathbb{H}P^2$", 8, mpf(1) / 2, mpf(5) / 2,
     [1, -mpf(11) / 4, mpf(19) / 16, -mpf(9) / 64], -20.5),
    (r"$\mathbb{H}P^3$", 12, mpf(1) / 2, mpf(7) / 2,
     [1, -mpf(45) / 4, mpf(309) / 8, -mpf(1565) / 32, mpf(4581) / 256,
      -mpf(2025) / 1024], -20.5),
    (r"$\mathbb{C}P^6$", 12, mpf(1), mpf(3), [1, -10, 33, -40, 16, 0], -12.5),
]


def P(s, d, q, a, c, N=12, J=30):
    """Head up to N lattice steps, then the binomial expansion of the tail."""
    def Q(v):
        r = mpf(0)
        for x in c:
            r = r * v + x
        return r
    head = sum((a + k) * Q((a + k) ** 2) * ((a + k) ** 2 - a * a) ** (-s / 2)
               for k in range(1, N))
    x0 = a + N
    z = [zeta(s + 1 - d + 2 * k, x0) for k in range(J + len(c))]
    tail = sum(cl * a ** (2 * j) * rf(s / 2, j) / factorial(j) * z[l + j]
               for l, cl in enumerate(c) if cl for j in range(J))
    return head + tail


def real_zeros(f, lo, hi, n):
    xs = [lo + (hi - lo) * (mpf(i) + mpf("0.37")) / n for i in range(n)]
    v = [f(x) for x in xs]
    out = []
    for i in range(n - 1):
        if v[i] * v[i + 1] < 0:
            out.append(float(findroot(f, (xs[i], xs[i + 1]),
                                      solver="anderson", tol=1e-12,
                                      verify=False)))
    return out


def zeros_of(i):
    name, d, q, a, c, lo = SP[i]
    lo, hi = mpf(lo), mpf("0.5")
    return (real_zeros(lambda s: P(s, d, q, a, c), lo, hi, 45),
            real_zeros(lambda s: zeta(s + 1 - d, q), lo, hi, 45))


if __name__ == "__main__":
    plt.rcParams.update({"font.size": 10, "mathtext.fontset": "cm",
                         "font.family": "serif"})
    with Pool(4) as pool:
        found = pool.map(zeros_of, range(len(SP)))
    fig, ax = plt.subplots(figsize=(6.6, 2.7))
    for i, (name, d, q, a, c, lo) in enumerate(SP):
        y = len(SP) - 1 - i
        zp, zf = found[i]
        print(name, len(zp), [round(z, 4) for z in zp], len(zf))
        ax.plot([lo, 0.5], [y, y], color="0.75", lw=0.8, zorder=1)
        ax.plot(zf, [y] * len(zf), "o", mfc="white", mec="#b5651d", ms=7,
                mew=1.2, zorder=2, label="zeros of $F$" if i == 0 else None)
        ax.plot(zp, [y] * len(zp), "o", color="#1f4e79", ms=3.8, zorder=3,
                label="zeros of $Z_X$" if i == 0 else None)
    ax.axvline(0.5, color="0.4", lw=0.8, ls="--")
    ax.set_xticks(range(-20, 1, 4))
    ax.set_yticks(range(len(SP)))
    ax.set_yticklabels([s[0] for s in SP][::-1])
    ax.set_ylim(-0.6, len(SP) - 0.4)
    ax.set_xlim(-21.2, 1.2)
    ax.set_xlabel("$s$")
    for k in ("top", "right", "left"):
        ax.spines[k].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2,
              frameon=False)
    fig.tight_layout()
    here = pathlib.Path(__file__).resolve().parent
    fig.savefig(here / "zeros_p_f.pdf", metadata={"CreationDate": None})
    fig.savefig(here / "zeros_p_f.png", dpi=200)
