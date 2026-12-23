---
title: "Zeros of Spectral Zeta Functions on Four Rank-One Symmetric Spaces"
description: "For real projective 4-space, the quaternionic projective spaces of quaternionic dimension 2 and 3, and complex projective 6-space, every zero of the spectral zeta function in the closed half-plane Re s ≤ 1/2 is real."
author: "Michaël Perreault"
date: "2026-12-23"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Spectral zeta zeros on rank-one spaces"
header-includes:
  - \newtheorem{proposition}{Proposition}
  - \AtBeginDocument{\everymath{}}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** The spectral zeta function of a compact Riemannian manifold is $Z(s)=\sum\lambda^{-s/2}$, summed over the nonzero Laplace eigenvalues and continued to the complex plane. Xu and Xu conjectured that on a compact rank-one symmetric space of dimension at least two every nonreal zero of $Z$ has real part greater than $1/2$. We prove this for four spaces: the real projective space $\mathbb{R}P^4$, the quaternionic projective spaces $\mathbb{H}P^2$ and $\mathbb{H}P^3$, and the complex projective space $\mathbb{C}P^6$. On each of them, every zero with $\mathrm{Re}\,s\le 1/2$ is real and simple. The proof compares $Z$ with one Hurwitz zeta function whose zeros are known. Explicit estimates treat the line $\mathrm{Re}\,s=1/2$ and the far left, and interval arithmetic treats a bounded region. We also prove, for all complex and quaternionic projective spaces of real dimension at least four and for the Cayley plane, that all but finitely many zeros with $\mathrm{Re}\,s\le 3/4$ are real; this part uses no computer and is new for $\mathbb{H}P^m$ with $m\ge2$ and for the Cayley plane.

**Keywords.** Spectral zeta function, compact rank-one symmetric space, projective space, Hurwitz zeta function, zeros of Dirichlet series, interval arithmetic.

*Version 1.0.1, 2026-12-23. DOI: [10.5281/zenodo.25571373](https://doi.org/10.5281/zenodo.25571373). CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

Let $X$ be a compact connected Riemannian manifold of dimension $d$, and let $0=\lambda_0<\lambda_1\le\lambda_2\le\cdots$ be the eigenvalues of its Laplace operator, repeated according to multiplicity. The *spectral zeta function* of $X$ is
$$
Z_X(s)=\sum_{n\ge1}\lambda_n^{-s/2},\qquad \mathrm{Re}\,s>d .
$$
Minakshisundaram and Pleijel [MP49] showed that it continues to a meromorphic function on $\mathbb{C}$. With this normalization the circle of length $2\pi$ gives $Z(s)=2\zeta(s)$, where $\zeta$ is the Riemann zeta function.

The compact rank-one symmetric spaces are the round spheres, the real, complex and quaternionic projective spaces $\mathbb{R}P^n$, $\mathbb{C}P^m$, $\mathbb{H}P^m$, and the Cayley plane $\mathbb{O}P^2$. Each carries a standard metric, unique up to a constant factor, and a constant factor $c$ in the eigenvalues multiplies $Z_X$ by the zero-free function $c^{-s/2}$. Xu and Xu [XX26a] conjectured that on every such space each nonreal zero of $Z_X$ satisfies $\mathrm{Re}\,s\ge1/2$, with strict inequality in dimension at least two. On the circle this is the Riemann hypothesis. They proved the strict bound for $\mathbb{R}P^2$, $\mathbb{R}P^3$ and $\mathbb{C}P^m$ with $2\le m\le5$ in [XX26a], and for all round spheres of dimension at least two in [XX26b].

```{=latex}
\begin{theorem}[Four spaces]\label{thm.main}
Let $X$ be $\mathbb{R}P^4$, $\mathbb{H}P^2$, $\mathbb{H}P^3$ or $\mathbb{C}P^6$ with its standard metric. Every zero of $Z_X$ in the closed half-plane $\mathrm{Re}\,s\le1/2$ is real and simple, and none lies on the line $\mathrm{Re}\,s=1/2$. Consequently every nonreal zero of $Z_X$ satisfies $\mathrm{Re}\,s>1/2$.
\end{theorem}
```

<!-- statement
id: thm.main
label: PROVED
certificate: code/w3_1/p6_out/combine.txt, code/rp4_archive_check.txt
-->

The proof uses interval arithmetic, in which every rounding error is enclosed. The second theorem has a proof on paper and covers infinitely many spaces, but it does not say where its asymptotic range begins.

```{=latex}
\begin{theorem}[Far field]\label{thm.far}
Let $X$ be $\mathbb{C}P^m$ with $m\ge2$, $\mathbb{H}P^m$ with $m\ge1$, or $\mathbb{O}P^2$. There is a number $R_*$ depending on $X$ such that every zero of $Z_X$ with $\mathrm{Re}\,s\le3/4$ and $|s|\ge R_*$ is real and simple. For each integer $h\ge R_*$, the disk of radius $1/4$ about $-h$ contains exactly one zero if $h$ is odd and none if $h$ is even, and there are no other zeros with $\mathrm{Re}\,s\le3/4$ and $|s|\ge R_*+1$. In particular all but finitely many zeros with $\mathrm{Re}\,s\le3/4$ are real.
\end{theorem}
```

<!-- statement
id: thm.far
label: PROVED
-->

For the complex projective spaces a far-field theorem of this kind is already in [XX26a]. What is new here is Theorem \ref{thm.main} for the four spaces, and Theorem \ref{thm.far} for $\mathbb{H}P^m$ with $m\ge2$ and for $\mathbb{O}P^2$.

On 23 December 2026 we searched arXiv, Crossref, Zenodo, GitHub and Hexagon for zeros of spectral zeta functions on compact rank-one symmetric spaces, for Minakshisundaram-Pleijel zeta functions, and for spectral forms of the Riemann hypothesis on symmetric spaces. We found no earlier proof of Theorem \ref{thm.main} for any of the four spaces. The nearest works are [XX26a] and [XX26b].

Zeta functions of rank-one spaces have a long history. Cahn and Wolf [CW76] computed their asymptotic expansions and special values, and Carletti and Monti Bragadin [CM94] studied the case of spheres. Teo [Teo14] treated spheres and real projective spaces. The zeros of the Hurwitz zeta function, which serve here as the model, were studied by Spira [Spi76].

**How the proof goes.** The eigenvalues of $X$ are $x^2-a^2$, up to a constant, with $x$ in a shifted integer lattice, and the multiplicities are values of an odd polynomial in $x$ of degree $d-1$. To leading order $Z_X$ is therefore a constant times
$$
F(s)=\zeta(s+1-d,q),\qquad \zeta(u,q)=\sum_{n\ge0}(n+q)^{-u},
$$
a Hurwitz zeta function with $q\in\{1/2,3/4,1\}$. The zeros of $F$ in $\mathrm{Re}\,s\le1/2$ are real and simple and close to equally spaced. We compare $Z_X$ with $F$ on the boundary of suitable regions and transfer the count of zeros. For three of the spaces the quotient $Z_X/F$ is not close to $1$ until $|s|$ is very large. Its leading deviation comes from the curvature shift $a$, and dividing by $\exp(2\pi^2a^2/(d-s))$ removes it. Section \ref{sec.data} fixes the data, and Section \ref{sec.far} proves Theorem \ref{thm.far}. Section \ref{sec.criterion} reduces Theorem \ref{thm.main} to a list of inequalities on lines, segments and one box. Sections \ref{sec.height} to \ref{sec.rp4} prove those inequalities that involve unbounded sets, Section \ref{sec.interval} reports the interval computations on the bounded sets, and Section \ref{sec.proof} puts the parts together. Figure \ref{fig.zeros} shows the real zeros in question.

```{=latex}
\begin{figure}[H]
\centering
\includegraphics[width=\linewidth]{figures/zeros_p_f.pdf}
\caption{Real zeros of $Z_X$ (filled) and of the comparison function $F$ (open) in the part of the real axis inside the box of Section \ref{sec.interval} (grey). The dashed line marks $\mathrm{Re}\,s=1/2$. The function $Z_X$ has one zero fewer than $F$ for $\mathbb{R}P^4$ and $\mathbb{C}P^6$, and two fewer for $\mathbb{H}P^2$ and $\mathbb{H}P^3$. The positions were computed in floating point as an illustration and are not used in a proof.\label{fig.zeros}}
\end{figure}
```

<!-- audio-description
Figure 1 has one row for each of the four spaces. Each row is a piece of the real axis with filled points for the zeros of the spectral zeta function and open points for the zeros of the comparison function. A dashed line marks real part one half. The filled points lie near the open ones, and there is one fewer filled point for the real and complex projective spaces and two fewer for the two quaternionic ones.
-->

We now fix the data from which the two functions in the figure are built.

# Spectral data and continuation {#sec.data}

The spectra are classical; see Cahn and Wolf [CW76] and Helgason [Hel00]. For each space there are a dimension $d$ (even in all our cases), numbers $q\in(0,1]$ and $a\in q+\mathbb{Z}$ with $a>0$, a constant $C_X>0$, and a monic real polynomial
$$
Q(v)=\sum_{l=0}^{d/2-1}c_l\,v^{d/2-1-l},\qquad c_0=1,
$$
such that, after scaling the metric, the nonzero eigenvalues are $x^2-a^2$ for $x=a+k$, $k\ge1$, with multiplicity $C_X\,x\,Q(x^2)$. Table 1 lists the data.

For $\mathbb{C}P^m$ the eigenvalues are $k(k+m)$, so $d=2m$ and $a=m/2$. The multiplicity is $\frac{2k+m}{m}\binom{k+m-1}{k}^2$, and $q=1$ for even $m$ and $q=1/2$ for odd $m$. For $\mathbb{H}P^m$ they are $k(k+2m+1)$, so $d=4m$, $a=m+\frac12$ and $q=\frac12$, with
$$
Q(v)=\Bigl(v-(m-\tfrac12)^2\Bigr)\prod_{j=1}^{m-1}\Bigl(v-(j-\tfrac12)^2\Bigr)^2 .
$$
For $\mathbb{O}P^2$ they are $k(k+11)$, so $d=16$, $a=\frac{11}2$ and $q=\frac12$, with $Q(v)=(v-\frac14)^2(v-\frac94)^2(v-\frac{25}4)(v-\frac{49}4)(v-\frac{81}4)$. The spectrum of $\mathbb{R}P^4$ consists of the eigenvalues $l(l+3)$ of the round sphere $S^4$ with $l=2k$ even, and $l(l+3)=4(x^2-\frac9{16})$ with $x=k+\frac34$.

: Spectral data.

| Space | $d$ | $q$ | $a$ | $1/C_X$ | $Q(v)$ |
|:------|----:|:----:|:----:|-------:|:----------------------------------|
| $\mathbb{R}P^4$ | 4 | $\frac34$ | $\frac34$ | $\frac38$ | $v-\frac1{16}$ |
| $\mathbb{H}P^2$ | 8 | $\frac12$ | $\frac52$ | 360 | $(v-\frac14)^2(v-\frac94)$ |
| $\mathbb{H}P^3$ | 12 | $\frac12$ | $\frac72$ | 302400 | $(v-\frac14)^2(v-\frac94)^2(v-\frac{25}4)$ |
| $\mathbb{C}P^6$ | 12 | 1 | 3 | 43200 | $v(v-1)^2(v-4)^2$ |

In every case the square roots of the roots of $Q$ are at most $a$ in absolute value. Hence
$$
0<Q(x^2)\le x^{d-2}\qquad(x\ge a+1). \tag{1}
$$

We work with
$$
P(s)=\sum_{k\ge1}x\,Q(x^2)\,(x^2-a^2)^{-s/2},\quad x=a+k,\qquad F(s)=\zeta(s+1-d,q),\qquad G=\frac PF .
$$
Up to a nonvanishing factor $C_Xc^{-s/2}$, the function $P$ is $Z_X$. Throughout, $w=d-s$, $\mu=\mathrm{Re}\,w$, $\Lambda=2\pi^2a^2$, and $(z)_j=z(z+1)\cdots(z+j-1)$.

For $0\le y<1$ and $J\ge1$, Taylor's formula with integral remainder gives
$$
(1-y)^{-s/2}=\sum_{j<J}\frac{(s/2)_j}{j!}y^j+\varrho_J(y),\qquad
|\varrho_J(y)|\le\frac{|(s/2)_J|}{J!}\,y^J\,(1-y)^{-|\mathrm{Re}\,s|/2-J}. \tag{2}
$$
With $y=a^2/x^2$, the sum over $j<J$ and over all lattice points $x\ge x_0$ contributes to $P(s)$ the terms
$$
c_l\,a^{2j}\,\frac{(s/2)_j}{j!}\,\zeta\bigl(s+1-d+2(l+j),x_0\bigr). \tag{3}
$$
Letting $J$ grow, this continues $P$ meromorphically. The Hurwitz function $\zeta(u,x_0)$ has only the pole $u=1$. In (3) this is $s=d-2(l+j)$, an even integer. If it is $-2n\le0$, then $j=n+d/2-l>n$, so $(s/2)_j$ vanishes there. Hence $P$ is holomorphic in $\mathrm{Re}\,s<2$. It is real on the real axis there, so $P(\bar s)=\overline{P(s)}$, and the same holds for $F$.

For $q=1$ and $q=1/2$ the zeros of $F$ follow from $\zeta(u,1)=\zeta(u)$ and $\zeta(u,\frac12)=(2^u-1)\zeta(u)$. In the half-plane $\mathrm{Re}\,s\le3/4$ these are simple, and they are exactly the odd negative integers when $d\ge4$ is even. The other zeros, those of $\zeta$ in the critical strip and of $2^u-1$ on $\mathrm{Re}\,u=0$, have $\mathrm{Re}\,s\ge d-1$. For $\mathbb{R}P^4$, where $q=3/4$, the zeros are located in Section \ref{sec.rp4}.

The functional equation of the Riemann zeta function [Apo76, Chapter 12] reads
$$
\zeta(1-w)=2(2\pi)^{-w}\,\Gamma(w)\cos\frac{\pi w}2\,\zeta(w). \tag{4}
$$

# The far field {#sec.far}

In this section $d\ge4$ is even, $q\in\{\frac12,1\}$, $a\in q+\mathbb{Z}$ is positive, and $Q$ is any monic real polynomial of degree $d/2-1$. The letter $C$ stands for positive constants that depend only on $d,q,a,Q$ and may change from line to line. We put $R=|w|$.

```{=latex}
\begin{proposition}[Comparison far from the origin]\label{prop.far}
There are $r_0$ and $C$ such that $|G(s)-1|\le C|s|^{-1/8}$ whenever $\mathrm{Re}\,s\le\frac34$, $\mathrm{dist}(s,\mathbb{Z})\ge\frac14$ and $|s|\ge r_0$.
\end{proposition}
```

<!-- statement
id: prop.far
label: PROVED
-->

*Proof.* Here $\mu\ge d-\frac34\ge\frac{13}4$. Let $N$ be the largest lattice point in $q+\mathbb{Z}$ with $N\le\sqrt R$, and let $J=\lceil\mu/2\rceil+1$, so that $\mu/2+1\le J<\mu/2+2$. Apply (2) for $x>N$ and leave the terms $a<x\le N$ as they are. With $k=j+l$ and $S_k=\sum_{q\le x\le N}x^{\mu-1-2k}$, up to phases in the summands,
$$
P=\sum_{a<x\le N}xQ(x^2)(x^2-a^2)^{-s/2}+\sum_{l,\;j<J}c_l a^{2j}\frac{(s/2)_j}{j!}\Bigl[\zeta(1-w+2k,q)-S_{l,j}\Bigr]+\mathcal{R},
$$
where $|S_{l,j}|\le S_k$. The term $j=l=0$ of the Hurwitz values is $F$. We bound all others relative to $F$.

*Lower bound for $F$.* By (4), $F=2(2\pi)^{-w}\Gamma(w)\cos(\pi w/2)\zeta(w)$, with the additional factor $2^{1-w}-1$ if $q=\frac12$. For $\mu\ge\frac{13}4$ we have $|\zeta(w)|\ge\zeta(2\mu)/\zeta(\mu)$ and $|2^{1-w}-1|\ge1-2^{-9/4}$. Since $w$ has distance at least $\frac14$ from the integers, $|\cos(\pi w/2)|\ge C^{-1}e^{\pi|\mathrm{Im}\,w|/2}$. Stirling's formula and $|\mathrm{Im}\,w|(\frac\pi2-|\arg w|)\ge0$ then give
$$
|F|\ge C^{-1}(2\pi e)^{-\mu}R^{\mu-1/2}. \tag{5}
$$

*Remainder.* For $x>N$ we have $a^2/x^2\le a^2/R$, so the last factor in (2) is bounded. Moreover $|(s/2)_J|a^{2J}/J!\le(CR/J)^J$ and $\sum_{x>N}x^{\mu-1-2J}\le CR^{\mu/2-J}$. So $|\mathcal{R}|\le C^JJ^{-J}R^{\mu/2}$, and by (5) $|\mathcal{R}/F|\le C^\mu J^{-J}R^{(1-\mu)/2}=O(R^{-9/8})$.

*Head.* The first sum is at most $C^\mu R^{\mu/2}$, because $(x^2-a^2)^{-\mathrm{Re}\,s/2}\le Cx^{\mu-d}$ for the $x$ that occur. Divided by $F$ it is at most $C^\mu R^{(1-\mu)/2}$, which is $O(R^{-9/8})$ since $\mu\ge\frac{13}4$ and $C^{\mu-13/4}R^{-(\mu-13/4)/2}\le1$ for large $R$.

*Hurwitz values with $\mu-2k\ge\frac54$, $k\ge1$.* Apply (4) to numerator and denominator. The cosines have quotient $\pm1$ and the zeta factors are bounded above and below. For $1\le i\le2k<\mu$ one has $|w-i|\ge(R-i)/\sqrt2$, and $\prod_{i=1}^{2k}(R-i)\ge((R-1)/e)^{2k}$. Therefore $|\Gamma(w-2k)/\Gamma(w)|\le(4/(R-1))^{2k}$. With $|(s/2)_j|\le(R+d)^j$ the total is at most $\sum C^kR^{j-2k}/j!$, which is $O(R^{-1})$, because $2k-j=j+2l\ge1$.

*Hurwitz values with $\mu-2k<\frac54$.* The number of these is bounded, and $\sigma=1-\mu+2k$ lies in $(-\frac14,d+1]$. The standard convexity bound [Apo76, Chapter 12], together with $|w-2k|\ge\frac14$, gives $|\zeta(1-w+2k,q)|\le C(1+\log R)R^{e(\sigma)}$ with $e(\sigma)=\frac12-\sigma$ for $\sigma\le0$, $e(\sigma)=\frac{1-\sigma}2$ on $[0,1]$, and $e(\sigma)=0$ for $\sigma\ge1$; the logarithm can be dropped for $\sigma\ge\frac54$. As $|(s/2)_j|/j!\le(CR)^j/j!$, with $j!$ absorbing the factors $C^\mu$, division by (5) leaves the exponent $j+e(\sigma)+\frac12-\mu$, where $j\le k=(\sigma+\mu-1)/2$. If $\sigma\le0$ it is at most $\frac{1-\mu-\sigma}2\le-1$. If $0\le\sigma\le1$ it is at most $\frac{1-\mu}2\le-\frac98$. If $\sigma\ge1$, we use $j<\mu/2+1$ as well, and the exponent is less than $\frac{3-\mu}2\le-\frac18$; when $\sigma<\frac54$ it is at most $\frac{\sigma-\mu}2\le-1$, which absorbs the logarithm.

*Partial sums.* For $x\le N$ and $x^2\le R$, $R^jx^{\mu-2j}=R^{\mu/2}(R/x^2)^{j-\mu/2}$. For $j\le\mu/2$ this is at most $R^{\mu/2}$, and the sum over $x$ with weight $1/x$ costs a factor $1+\log R$; after division by (5) we get $O(R^{-9/8}\log R)$. For $j>\mu/2$ the excess $j-\mu/2$ is less than $1$, so one more power of $R$ is lost at most, which leaves $O(R^{(3-\mu)/2})=O(R^{-1/8})$. The terms with $l\ge1$ are smaller. $\square$

*Proof of Theorem \ref{thm.far}.* By Section \ref{sec.data} the listed spaces satisfy the hypotheses of this section; for $\mathbb{H}P^1=S^4$ we have $d=4$. Choose $R_*$ so large that Proposition \ref{prop.far} gives $|G-1|<1$ for $|s|\ge R_*-1$. Then $P\ne0$ at every $s$ with $\mathrm{Re}\,s\le\frac34$, $|s|\ge R_*$ and distance at least $\frac14$ from $\mathbb{Z}$. On the circle of radius $\frac14$ about $-h$ we have $|P-F|<|F|$. By Rouché's theorem $P$ and $F$ have equally many zeros inside, which is one for odd $h$ and none for even $h$. A single zero in a disk symmetric about the real axis is real, because $P(\bar s)=\overline{P(s)}$. The remaining zeros with $\mathrm{Re}\,s\le\frac34$ lie in a bounded set on which $P$ is holomorphic and not identically zero, so they are finite in number. $\square$

# A criterion for one space {#sec.criterion}

From here on $X$ is one of the four spaces of Theorem \ref{thm.main}. Put
$$
E(s)=\exp\frac{\Lambda}{d-s}\ \text{ for }\mathbb{H}P^2,\mathbb{H}P^3,\mathbb{C}P^6,\qquad E(s)=1\ \text{ for }\mathbb{R}P^4,\qquad H=\frac GE=\frac P{FE}.
$$
The factor $E$ has no zero or pole in $\mathrm{Re}\,s\le\frac12$. The reason for its form is that the term $(j,l)=(1,0)$ of (3) divided by $F$ is $\Lambda/w$ to leading order (Section \ref{sec.explicit}).

```{=latex}
\begin{proposition}[Criterion]\label{prop.criterion}
Let $T,L>0$, and let $\mathcal{B}=[-L,\frac12]\times[-T,T]$. Assume that $F$ has no zero with $\mathrm{Re}\,s\le\frac12$ and $|\mathrm{Im}\,s|\ge\frac14$ and none on the boundary of $\mathcal{B}$, that it has exactly $n_F$ zeros in $\mathcal{B}$, and that the following hold.
\begin{enumerate}
\item[(a)] $|H-1|<1$ on the half-line $\mathrm{Re}\,s=\frac12$, $\mathrm{Im}\,s\ge T$, on the top edge of $\mathcal{B}$, on the left edge of $\mathcal{B}$, and on the ray $\mathrm{Im}\,s=\frac14$, $\mathrm{Re}\,s\le-L$.
\item[(b)] There are $-L=\sigma_0>\sigma_1>\sigma_2>\cdots\to-\infty$ such that $|H-1|<1$ on each segment $\mathrm{Re}\,s=\sigma_i$, $|\mathrm{Im}\,s|\le\frac14$, and $F$ has exactly one zero in each rectangle $[\sigma_{i+1},\sigma_i]\times[-\frac14,\frac14]$.
\item[(c)] $P$ has no zero on the right edge of $\mathcal{B}$, the winding number of $G$ about $0$ along the boundary of $\mathcal{B}$ is $-\kappa$, and $P$ changes sign on at least $n_F-\kappa$ disjoint intervals in $(-L,\frac12)$.
\end{enumerate}
Then every zero of $P$ with $\mathrm{Re}\,s\le\frac12$ is real and simple, and none lies on $\mathrm{Re}\,s=\frac12$.
\end{proposition}
```

<!-- statement
id: prop.criterion
label: PROVED
-->

*Proof of Proposition \ref{prop.criterion}.* The half-plane $\mathrm{Re}\,s\le\frac12$ is the union of $\mathcal{B}$, the set $\Omega=\{\mathrm{Re}\,s\le\frac12,\ \mathrm{Im}\,s\ge\frac14\}\setminus\mathcal{B}$, its mirror image, and the strip $\mathrm{Re}\,s\le-L$, $|\mathrm{Im}\,s|\le\frac14$.

*The box.* By the argument principle $P$ has $n_F-\kappa$ zeros in $\mathcal{B}$, counted with multiplicity. By (c) that many real zeros exist in disjoint intervals, so these are all the zeros and they are simple.

*The set $\Omega$.* On the boundary of $\Omega$ we have $|H-1|<1$ by (a), and $H$ is holomorphic on a neighbourhood of the closure because $F$ has no zero there. By Lemma \ref{lem.growth} below, $|H(s)|\le\exp(C|s|\log|s|)$ in $\Omega$ for large $|s|$. Since $\Omega$ lies in a quarter-plane, for which the critical order of growth is $2$, the Phragmén-Lindelöf principle [PL08] gives $|H-1|\le1$ in $\Omega$. If equality held at an interior point, $H$ would be constant with $|H-1|=1$, against the boundary values. Thus $H\ne0$ and $P\ne0$ in $\Omega$. The mirror image follows by conjugation.

*The strip.* On the boundary of the rectangle between $\sigma_{i+1}$ and $\sigma_i$ we have $|H-1|<1$, by (a), (b) and conjugation. So $H$ has winding number $0$ there, and $P$ has as many zeros in the rectangle as $F$, namely one. It is real by conjugate symmetry.

Finally, the line $\mathrm{Re}\,s=\frac12$ consists of the right edge of $\mathcal{B}$, where $P\ne0$ by (c), and two half-lines where $H\neq0$ by (a). $\square$

```{=latex}
\begin{lemma}[Growth]\label{lem.growth}
For each of the four spaces there is $C$ with $|H(s)|\le\exp(C|s|\log|s|)$ for all $s\in\Omega$ with $|s|\ge2$.
\end{lemma}
```

<!-- statement
id: lem.growth
label: PROVED
-->

*Proof of Lemma \ref{lem.growth}.* Use (3) and (2) with $x_0=a+1$ and $J=\lfloor|s|\rfloor+d$. For $x\ge a+1$ the number $y=a^2/x^2$ is bounded away from $1$, and $|(s/2)_j|/j!\le e^{C|s|}$ for $j\le J$, so the remainder is at most $e^{C|s|}\sum_xx^{d-1-\mathrm{Re}\,s-2J}\le e^{C|s|}$, the exponent being at most $1-d-|s|$. There are $O(|s|)$ Hurwitz values. The function $(u-1)\zeta(u,a+1)$ is entire of order $1$ and satisfies $|(u-1)\zeta(u,a+1)|\le\exp(C|u|\log|u|)$ for $|u|\ge2$, and $|u-1|\ge\frac14$ in $\Omega$. Hence $|P(s)|\le\exp(C|s|\log|s|)$. For $1/F$ use (4), or (12) below for $\mathbb{R}P^4$. The function $1/\Gamma$ is entire with the same growth, the trigonometric factor is bounded below at distance $\frac14$ from its zeros, $1/|\zeta(w)|$ is bounded for $\mu\ge d-\frac12$, and for $\mathbb{R}P^4$ the bracket in (12) and $1/\beta$ are controlled by Lemma \ref{lem.beta}. Finally $1/E$ is bounded because $|d-s|\ge d-\frac12$. $\square$

# The critical line at large height {#sec.height}

```{=latex}
\begin{proposition}[Line height]\label{prop.height}
On $\mathrm{Re}\,s=\frac12$ one has $|H-1|<1$ for $\mathrm{Im}\,s\ge T$, with $T=64$ for $\mathbb{R}P^4$, $T=384$ for $\mathbb{H}P^2$, $T=512$ for $\mathbb{C}P^6$ and $T=640$ for $\mathbb{H}P^3$.
\end{proposition}
```

<!-- statement
id: prop.height
label: PROVED
-->

The bound generalizes the line estimate of [XX26a] to an arbitrary multiplicity polynomial.

*Proof of Proposition \ref{prop.height}.* Let $s=\frac12+it$ with $t\ge T$, let $K\ge2$ be an integer, and let $Y=K+a$. Keep the terms $x<Y$ of $P$, and for $x\ge Y$ expand each term $c_l$ by (2) with $J=\frac d2-l$, that is, to total order $h=l+j<\frac d2$. Since $|\frac s2+i|\le b_Tt$ for $0\le i\le\frac d2-1$, where
$$
b_T=\tfrac12\sqrt{1+\bigl((d-\tfrac32)/T\bigr)^2},
$$
we have $|(s/2)_j|\le(b_Tt)^j$. Put
$$
B_h=\sum_{l\le h}|c_l|\frac{(b_TTa^2)^{h-l}}{(h-l)!},\qquad 0\le h\le\tfrac d2,
$$
with $c_{d/2}=0$. At $t=T$ the head, the partial sums that turn $\zeta(\cdot,Y)$ into $\zeta(\cdot,q)$, the Taylor remainder and the Hurwitz values with $h\ge1$ are bounded respectively by
$$
\begin{aligned}
D_1&=\Bigl(1-\tfrac{a^2}{(a+1)^2}\Bigr)^{-1/4}\frac{Y^{d-1/2}}{d-1/2},&
D_2&=\sum_{h<d/2}B_h\frac{Y^{d-1/2-2h}}{d-1/2-2h},\\
D_3&=B_{d/2}\Bigl(1-\tfrac{a^2}{Y^2}\Bigr)^{-d/2-1/4}\frac2{\sqrt{Y-1}},&
D_4&=\sum_{1\le h<d/2}B_h\,U(d-1-2h).
\end{aligned}
$$
Here (1) and comparison of sums with integrals were used, and $U(p)$ bounds the Hurwitz value whose reflected argument has real part $p+\frac12$. By Stirling's product, for $\mathrm{Re}\,w'=p+\frac12$ and $|\mathrm{Im}\,w'|=t$,
$$
\bigl|2(2\pi)^{-w'}\Gamma(w')\cos\tfrac{\pi w'}2\bigr|=\Bigl(\frac t{2\pi}\Bigr)^p\prod_{r=1}^p\sqrt{1+\Bigl(\frac{r-1/2}t\Bigr)^2}, \tag{6}
$$
which follows from $|\Gamma(\frac12+it)|^2=\pi/\cosh\pi t$ and the recursion of $\Gamma$. Let $\pi_p(t)$ be the product in (6), and let $\nu(p)=2^{1/2-p}$ if $q=\frac12$ and $\nu(p)=0$ if $q=1$. Then (4) allows
$$
U(p)=\Bigl(\frac T{2\pi}\Bigr)^p\pi_p(T)(1+\nu(p))\zeta(p+\tfrac12),\qquad
|F|\ge F_0:=\Bigl(\frac T{2\pi}\Bigr)^{d-1}\frac{1-\nu(d-1)}{\zeta(d-\frac12)} .
$$
So $|G-1|\le(D_1+D_2+D_3+D_4)/F_0$ at $t=T$. For $t>T$ and fixed $K$, each quotient decreases: $F_0$ grows like $t^{d-1}$, while the numerators grow at most like $t^{d/2}$ in $D_1,D_2,D_3$ and like $t^{d-1-h}$ in $D_4$, and $\pi_p$ decreases. For the three spaces with $E\ne1$ we have $|1/E|<1$ and $|1/E-1|\le\Lambda/t$, since $\mathrm{Re}(\Lambda/w)>0$ and $|w|\ge t$. Hence $|H-1|\le|G-1|+\Lambda/T$. Table 2 gives the values, rounded up; the last column keeps the factor $|1/E|$.

For $\mathbb{R}P^4$ only the bounds for the Hurwitz values change. Hurwitz's formula [Apo76, Chapter 12] is $\zeta(1-w',\frac34)=2(2\pi)^{-w'}\Gamma(w')\sum_{n\ge1}n^{-w'}\cos(\frac{\pi w'}2-\frac{3\pi n}2)$. For real $\theta$ and $\mathrm{Re}\,w'\in\frac12+\mathbb{Z}$ we have $|\cos(\frac{\pi w'}2-\theta)|\le\tau|\cos\frac{\pi w'}2|$ with
$$
\tau^2=\frac{1+\sinh^2(\pi T/2)}{\frac12+\sinh^2(\pi T/2)},
$$
so $U(p)=(T/2\pi)^p\pi_p(T)\,\tau\,\zeta(p+\frac12)$. On the line, $|\cot(\pi w/2)|=1$, and Lemma \ref{lem.beta} with $\mu=\frac72$ gives
$$
|F|\ge\Bigl(\frac T{2\pi}\Bigr)^3\bigl(1-\omega(\tfrac72)\bigr)\frac{\zeta(7)(1-2^{-7})}{\zeta(\frac72)(1-2^{-7/2})},
$$
the last fraction being a lower bound for $|\beta(w)|$ from its Euler product. With $T=64$ and $K=3$ this yields $|G-1|\le0.8203/0.8805<0.932$. $\square$

: The estimate at height $T$ on the line $\mathrm{Re}\,s=\frac12$.

| Space | $T$ | $K$ | $\lvert G-1\rvert\le$ | $\Lambda/T\le$ | $\lvert H-1\rvert\le$ |
|:--|--:|--:|--:|--:|--:|
| $\mathbb{R}P^4$ | 64 | 3 | 0.932 | not used | 0.932 |
| $\mathbb{H}P^2$ | 384 | 13 | 0.4674 | 0.3213 | 0.7887 |
| $\mathbb{C}P^6$ | 512 | 15 | 0.4187 | 0.3470 | 0.7657 |
| $\mathbb{H}P^3$ | 640 | 20 | 0.4656 | 0.3779 | 0.8435 |

These numbers were evaluated in ball arithmetic.

# The explicit far field for three spaces {#sec.explicit}

Theorem \ref{thm.far} does not say where the asymptotic range begins. For $\mathbb{H}P^2$, $\mathbb{C}P^6$ and $\mathbb{H}P^3$ we now give an explicit beginning on the two kinds of sets that Proposition \ref{prop.criterion} needs.

```{=latex}
\begin{proposition}[Explicit far field]\label{prop.explicit}
Let $R_0=104$ for $\mathbb{H}P^2$, $R_0=149$ for $\mathbb{C}P^6$ and $R_0=207$ for $\mathbb{H}P^3$. If $\mathrm{Re}\,s\le-R_0$ and either $|\mathrm{Im}\,s|=\frac14$, or $\mathrm{Re}\,s\in2\mathbb{Z}-\frac12$ and $|\mathrm{Im}\,s|\le\frac14$, then $|H(s)-1|<0.97$.
\end{proposition}
```

<!-- statement
id: prop.explicit
label: PROVED
-->

*Proof of Proposition \ref{prop.explicit}.* By conjugation let $\mathrm{Im}\,s\in[0,\frac14]$. Then $\mu\ge d+R_0$. All the bounds below are explicit functions of $\mu$; they are evaluated at the end.

*Step 1, removing $E$.* Since $\mathrm{Re}(\Lambda/w)>0$ and $|(1+z)e^{-z}-1|\le|z|^2/2$ for $\mathrm{Re}\,z\ge0$,
$$
|H-1|\le\exp\Bigl(-\frac{\Lambda\mu}{\mu^2+1/16}\Bigr)\Bigl|G-1-\frac\Lambda w\Bigr|+\frac{\Lambda^2}{2\mu^2}. \tag{7}
$$

*Step 2, expansion.* Take (2) with $J=\lfloor\mu/2\rfloor+2$ for all $x\ge a+1$, and complete the lattice sums down to $q$. This gives
$$
P=\sum_{l,\;j<J}c_la^{2j}\frac{(s/2)_j}{j!}\zeta(1-w+2(j+l),q)-\mathcal{L}+\mathcal{R}, \tag{8}
$$
where $\mathcal{L}$ collects the lattice points $q\le y\le a$ and $\mathcal{R}$ the Taylor remainders. Put $k=j+l$ and $\mu_*=\frac d2+1$. We call a term of (8) a main term if $\mu-2k\ge\mu_*$, and a middle term otherwise.

*Step 3, main terms.* Apply (4) to a main term and to $F$. The cosines have quotient $\pm1$, and $|\zeta(w)|\ge2-\zeta(\mu)$, so the zeta factors contribute at most $\Psi(\mu,\mu-2k)$, where
$$
\Psi(\mu,m)=\frac{\zeta(m)}{2-\zeta(\mu)}\cdot\frac{1+2^{1-m}}{1-2^{1-\mu}}\ \ (q=\tfrac12),\qquad \Psi(\mu,m)=\frac{\zeta(m)}{2-\zeta(\mu)}\ \ (q=1).
$$
The quotient of Gamma factors is $(2\pi)^{2k}/\prod_{i=1}^{2k}|w-i|$. Also $|(s/2)_j|a^{2j}=(a^2/2)^j\prod_{i<j}|w-d-2i|$, and $|w-d-2i|\le|w-2-2i|$ because $\mu-2i\ge\mu_*$. Pairing this product with the factors $(w-1-2i)(w-2-2i)$, we bound the main term with indices $(j,l)$, divided by $F$, by
$$
|c_l|\,\Pi_j(\mu)\,\frac{(2\pi)^{2l}}{\prod_{i=2j+1}^{2j+2l}(\mu-i)}\,\Psi(\mu,\mu-2k),\qquad
\Pi_j(\mu)=\prod_{i<j}\frac{\Lambda}{(i+1)(\mu-1-2i)} . \tag{9}
$$
Let $\mathcal{M}(\mu)$ be the sum of (9) over all main terms except $(0,0)$, which is $F$, and $(1,0)$.

*Step 4, the leading correction.* The quotient of the term $(1,0)$ by $F$ is $\Lambda\frac{w-d}{(w-1)(w-2)}$ times a quotient of zeta factors that differs from $1$ by at most
$$
\eta(\mu)=\frac{(\zeta(\mu-2)-1)(1+\varepsilon)+\varepsilon+\zeta(\mu)-1}{2-\zeta(\mu)},\qquad
\varepsilon=\frac{3\cdot2^{1-\mu}}{1-2^{1-\mu}}\ (q=\tfrac12),\quad \varepsilon=0\ (q=1).
$$
As $\frac{w-d}{(w-1)(w-2)}-\frac1w=-\frac{(d-3)w+2}{w(w-1)(w-2)}$, the term $(1,0)$ over $F$ differs from $\Lambda/w$ by at most
$$
\mathcal{N}(\mu)=\frac{\eta(\mu)\Lambda}{\mu-2}+\Lambda\,\frac{(d-3)+2/\mu}{(\mu-1)(\mu-2)} .
$$

*Step 5, the lower bound for $F$.* On the sets in question $|\cos(\pi w/2)|\ge\sinh(\pi/8)$. From $|\Gamma(\mu+it)|\ge\Gamma(\mu)\exp(-t^2/(2(\mu-1)))$ we obtain
$$
|F|\ge\Phi(\mu)=2\,\Gamma(\mu)\,e^{-1/(32(\mu-1))}(2\pi)^{-\mu}\sinh(\tfrac\pi8)\,(2-\zeta(\mu))\cdot\begin{cases}1-2^{1-\mu},&q=\frac12,\\1,&q=1.\end{cases} \tag{10}
$$

*Step 6, middle terms, remainder and small lattice points.* Let $\mu\in[M_1,M_2]$ and $c_*=\sum|c_l|$. Cauchy's estimate for the coefficients of $(1-z)^{-s/2}$ on $|z|=\rho\le1$ gives
$$
\frac{|(s/2)_j|}{j!}\le\rho^{-j}(1+\rho)^{(\mu-d)/2}e^{\pi/16}. \tag{11}
$$
With $\rho\to1$ the right side is at most $\gamma=2^{(M_2-d+1/4)/2+1}$. All middle terms have $1-\mu_*-2\le\mathrm{Re}\,u\le d+1$, where $u=1-w+2k$, and $|u-1|\ge\frac14$. Let $\zeta_{\max}$ be the maximum of $|\zeta(u,q)|$ on this set, which is computed by interval arithmetic for $\mathrm{Re}\,u\le2$ and follows from $|\zeta(u,q)|\le\zeta(\mathrm{Re}\,u,q)$ and convexity for $2\le\mathrm{Re}\,u\le d+1$. The middle terms together are at most
$$
\mathcal{E}_1=c_*\,\gamma\,\zeta_{\max}\,\frac{a^{M_2+4}}{a^2-1}.
$$
For the remainder take $\rho=\frac9{10}$ in (11) and sum the geometric series in $j\ge J$. Since $J>\frac\mu2+1$, the lattice sum is at most $\zeta(3,a+1)$, and
$$
|\mathcal{R}|\le\mathcal{E}_2=c_*\Bigl(\frac{a^2}\rho\Bigr)^{M_2/2+2}(1+\rho)^{(M_2-d)/2}e^{\pi/16}\,\frac{\zeta(3,a+1)}{1-a^2/(\rho(a+1)^2)} .
$$
A lattice point $q\le y\le a$ contributes $yQ(y^2)y^{-s}$ times a partial Taylor sum in $a^2/y^2\ge1$. With $J'=M_2/2+2$ and $M_y=M_1$ if $y<1$, $M_y=M_2$ otherwise,
$$
|\mathcal{L}|\le\mathcal{E}_3=\gamma\sum_{q\le y\le a}|yQ(y^2)|\,y^{M_y-d}\,J'\,(a/y)^{2(J'-1)} .
$$

*Step 7, evaluation.* Altogether, for $\mu\in[M_1,M_2]$,
$$
\Bigl|G-1-\frac\Lambda w\Bigr|\le\mathcal{M}(M_1)+\mathcal{N}(M_1)+\frac{\mathcal{E}_1+\mathcal{E}_2+\mathcal{E}_3}{\Phi(M_1)},
$$
because $\mathcal{M}$ and $\mathcal{N}$ decrease and $\Phi$ increases in $\mu$; a main term present for some $\mu\in[M_1,M_2]$ but not at $M_1$ is a middle term at $M_1$ and is covered by $\mathcal{E}_1$, whose range of $\mathrm{Re}\,u$ was widened by $2$ for this purpose. We insert this in (7) and cover $d+R_0\le\mu\le M_\infty$ by intervals of length at most $2$. For $\mu\ge M_\infty>\Lambda+1$ we keep the terms $j\le2$ of $\mathcal{M}$ and bound the others with $(i+1)(\mu-1-2i)\ge\mu-1$ by
$$
\frac{\Pi_3(\mu)}{1-\Lambda/(\mu-1)}\,\Psi(\mu,\mu_*)\sum_l|c_l|\Bigl(\frac{2\pi}{\mu_*}\Bigr)^{2l}.
$$
The quotients $\mathcal{E}_i/\Phi$ decrease in $\mu$ as soon as $\Gamma'(\mu)/\Gamma(\mu)>\log(2\pi a\max(\sqrt2,\sqrt{(1+\rho)/\rho}))+\frac1\mu$, which holds from $M_\infty$ on. So the value at $M_\infty$ bounds the whole tail. Table 3 lists the results, computed in ball arithmetic with 256 bits. $\square$

: Bounds for $|H-1|$ in the explicit far field.

| Space | $R_0$ | $d+R_0$ | $M_\infty$ | bound for $\mu\le M_\infty$ | bound for $\mu\ge M_\infty$ |
|:--|--:|--:|--:|--:|--:|
| $\mathbb{H}P^2$ | 104 | 112 | 250 | 0.959828 | 0.660085 |
| $\mathbb{C}P^6$ | 149 | 161 | 700 | 0.965667 | 0.285837 |
| $\mathbb{H}P^3$ | 207 | 219 | 900 | 0.949630 | 0.391015 |

The largest value in each row of the fifth column occurs at the smallest $\mu$, that is, at the beginning of the range.

# Real projective 4-space {#sec.rp4}

For $\mathbb{R}P^4$ the parameter is $q=\frac34$, and the functional equation involves a second Dirichlet series. Let $\beta(w)=\sum_{n\ge0}(-1)^n(2n+1)^{-w}$ be the Dirichlet beta function, and let
$$
A(w)=2^{-w}(1-2^{1-w})\zeta(w),\qquad W(w)=\frac{A(w)}{\beta(w)} .
$$

```{=latex}
\begin{lemma}[Comparison function for $q=3/4$]\label{lem.beta}
Let $d=4$, $q=\frac34$ and $\mu=\mathrm{Re}\,w\ge\frac{13}4$. Then
\begin{equation}
F=F_\beta\Bigl(1+W(w)\cot\frac{\pi w}2\Bigr),\qquad F_\beta=-2(2\pi)^{-w}\,\Gamma(w)\sin\frac{\pi w}2\,\beta(w), \tag{12}
\end{equation}
and
\[
|W(w)|\le\omega(\mu)=t(1+2t)\frac{\zeta(\mu)}{\beta(\mu)},\quad t=2^{-\mu},\qquad \omega(\tfrac{13}4)\le0.1511,\quad \omega(\tfrac72)\le0.1195 .
\]
If $\mathrm{dist}(w,2\mathbb{Z})\ge\frac14$, then $|\cot(\pi w/2)|\le\coth(\pi/8)<2.6761$ and $|F|\ge0.595\,|F_\beta|$. The zeros of $F$ with $\mathrm{Re}\,s\le\frac34$ are real and simple, one in each disk $|s+2k|<\frac14$, $k=0,1,2,\dots$
\end{lemma}
```

<!-- statement
id: lem.beta
label: PROVED
-->

*Proof.* In Hurwitz's formula for $\zeta(1-w,\frac34)$ the even $n$ contribute $\cos(\pi w/2)\sum(-1)^{n/2}n^{-w}=-A(w)\cos(\pi w/2)$, and the odd $n$ contribute $-\beta(w)\sin(\pi w/2)$. This is (12). The numerator of $W$ is at most $t(1+2t)\zeta(\mu)$ in absolute value. In the quotient of the Euler products of $\zeta(w)$ and $\beta(w)$, the primes $p\equiv1$ modulo $4$ cancel, and the primes $p\equiv3$ leave $\frac{1+p^{-w}}{1-p^{-w}}$, which is largest in absolute value at $w=\mu$. The prime $2$ is treated the same way, and the bound $\omega(\mu)$, a decreasing function, follows.

Let $r=\frac\pi8$ and $z=x+iy$ with $|z|=r$. We have $|\cot z|^2=(c+1)/(c-1)$ with $c=\cosh2y/\cos2x$ when $\cos 2x>0$, so we need $\cosh(2\sqrt{r^2-x^2})\ge\cosh(2r)\cos2x$. Both sides agree at $x=0$. With $v=4x^2$, the logarithmic derivative of $\cosh\sqrt{4r^2-v}$ is at least $-\frac12$, that of $\cos\sqrt v$ is at most $-\frac12$, and the inequality follows. Hence $|\cot z|\le\coth r$ on $|z|=r$. The function $\cot$ has period $\pi$ and is bounded at $\pm i\infty$ by $1$, so the maximum principle extends the bound to all $z$ at distance at least $r$ from $\pi\mathbb{Z}$.

Then $|W\cot(\pi w/2)|\le0.1511\cdot2.6761<0.405$, which gives the bound for $|F|$. On each circle $|s+2k|=\frac14$, Rouché's theorem compares $F$ with $F_\beta$. The function $\beta(w)$ has no zero for $\mu>1$, so $F_\beta$ has only the simple zero $s=-2k$ inside and none with $\mathrm{Re}\,s\le\frac34$ outside the disks. The zero of $F$ is real by conjugate symmetry. $\square$

```{=latex}
\begin{proposition}[Explicit far field for real projective 4-space]\label{prop.rp4far}
Let $X=\mathbb{R}P^4$. If $\mathrm{Re}\,s\le-57$ and either $|\mathrm{Im}\,s|=\frac14$, or $\mathrm{Re}\,s$ is an odd integer and $|\mathrm{Im}\,s|\le\frac14$, then $|G(s)-1|\le0.2526$.
\end{proposition}
```

<!-- statement
id: prop.rp4far
label: PROVED
-->

*Proof of Proposition \ref{prop.rp4far}.* Here $\mu\ge61$, $a=\frac34$, $\Lambda=\frac{9\pi^2}8$, and $w$ has distance at least $\frac14$ from $2\mathbb{Z}$. Let $\chi=\coth(\pi/8)$ and
$$
\delta(\mu)=2-(1-2^{-\mu})\zeta(\mu)-\chi2^{-\mu}(1+2^{1-\mu})\zeta(\mu),\qquad
\Psi_1(m)=\frac{(1-2^{-m})\zeta(m)+\chi2^{-m}(1+2^{1-m})\zeta(m)}{\delta(61)} .
$$
Since $|\beta(w)-1|\le(1-2^{-\mu})\zeta(\mu)-1$, formula (12) gives $|F|\ge2(2\pi)^{-\mu}|\Gamma(w)\sin\frac{\pi w}2|\,\delta(\mu)$, and $\delta$ increases.

Take $J$ to be the smallest integer with $J\ge(\mu+4)/2$. As in (8),
$$
P=\sum_{j<J}\frac{(s/2)_j}{j!}\Bigl(\frac9{16}\Bigr)^j\Bigl[\zeta(s-3+2j,\tfrac34)-\tfrac1{16}\zeta(s-1+2j,\tfrac34)\Bigr]-\mathcal{L}+\mathcal{R} .
$$
Let $V_m$ be the term with the first Hurwitz value and $j=m$. If $1\le m$ and $\mu-2m\ge\frac32$, the pairing used for (9) and $(i+1)(\mu-1-2i)\ge\mu-1$ give
$$
\Bigl|\frac{V_m}F\Bigr|\le\theta^m\,\Psi_1(\mu-2m),\qquad\theta=\frac\Lambda{\mu-1}.
$$
The term with $-\frac1{16}$ and $j=m-1$ has the same Hurwitz value, and it is at most $\frac{2m}{9(\mu-2m)}$ times the bound for $V_m$. For $m\le\mu/4$ this factor is at most $\frac19$. For $m>\mu/4$ we kept too little in the product: its factors with $1\le i\le n=\lfloor(\mu-1)/4\rfloor$ exceed $\mu-1$ by the total factor $(n+1)!/2^n$ with $n\ge15$, which is far larger than $1+\frac{2m}{13.5}$. Adding up, with $\Psi_1$ decreasing,
$$
\sum_{\text{main}}\le\Bigl(1+\frac{\mu-\frac32}{9(\mu-2)}\Bigr)\Bigl[\Psi_1\bigl(\tfrac\mu2\bigr)\frac\theta{1-\theta}+\Psi_1\bigl(\tfrac32\bigr)\frac{\theta^{\mu/4}}{1-\theta}\Bigr]\le0.25253 .
$$

The other contributions are tiny. Put $\gamma_1=2^{(\mu-3.75)/2}$. As $|s|\le\mu-3.75$, the coefficients of $(1-z)^{-|s|/2}$, estimated at $z=\frac12$, give $|(s/2)_m|(\frac9{16})^m/m!\le\gamma_1(\frac98)^m$. The Hurwitz values with $\mu-2m<\frac32$ have $\mathrm{Re}\,u\in[-\frac12,7]$ and $|u-1|\ge\frac14$. They contribute at most $5\cdot\frac{10}9\,\gamma_1(\frac98)^J\zeta_1$, where $\zeta_1$ is $4$ plus the maximum of $|\zeta(u,\frac34)-\frac1{u-1}|$ on $[-\frac12,7]\times[-\frac14,\frac14]$. The remainder satisfies $|\mathcal{R}|\le\frac{49}{31}\zeta(5,\frac74)\gamma_1(\frac98)^J$, since the ratio of consecutive orders is at most $\frac98\cdot\frac{16}{49}=\frac{18}{49}$. The single lattice point $y=\frac34$ gives $|\mathcal{L}|\le\frac38(\frac34)^{\mu-4}\gamma_12^J$. Divided by $|F|\ge2(2\pi)^{-\mu}\Gamma(\mu)e^{-1/(32(\mu-1))}\sinh(\frac\pi8)\delta(61)$, the three together are below $2\cdot10^{-21}$ at $\mu=61$.

All bounds decrease in $\mu$: the main ones obviously, and the last three because they grow like $(3\pi)^\mu/\Gamma(\mu)$ and $\Gamma'(61)/\Gamma(61)>\log3\pi$. $\square$

# Interval computations {#sec.interval}

What remains is bounded. The sets are the top and left edges of $\mathcal{B}$, the ray $\mathrm{Im}\,s=\frac14$ from $-L$ to $-R_0$, finitely many cuts, the right edge of $\mathcal{B}$, and points of the real axis.

All these values were enclosed in midpoint-radius interval arithmetic with the library Arb of Johansson [Joh17], which includes a rigorous Hurwitz zeta function [Joh15]; for the method in general see Tucker [Tuc11]. The function $P$ is evaluated as a finite head plus the terms (3) with an explicit bound (2) for the remainder. A segment is divided into pieces, and on each piece $P$ and $F$ are replaced by Taylor polynomials at the midpoint with a Cauchy bound for the rest, or by a direct evaluation on a complex ball. A piece passes if the enclosure of $|H-1|$ is below $1$. If it does not, the piece is halved. The *margin* of a piece is $1$ minus the upper bound of $|H-1|$. Because subdivision stops at the first success, small margins reflect the size of the pieces and not the size of $|H-1|$.

```{=latex}
\begin{proposition}[Boxes]\label{prop.box}
Let $\mathcal{B}=[-L,\frac12]\times[-T,T]$ with $L$ and $T$ as in Table 4. On the top and left edges of $\mathcal{B}$ one has $|H-1|<1$. On the right edge $P\ne0$. The winding number of $G$ along the boundary of $\mathcal{B}$ is $-\kappa$, and $F$ and $P$ have $n_F$ and $n_F-\kappa$ zeros in $\mathcal{B}$. Those of $P$ are real and lie in disjoint intervals at whose ends $P$ has opposite signs.
\end{proposition}
```

<!-- statement
id: prop.box
label: PROVED
certificate: code/w3_1/p6_out/combine.txt, code/rp4_archive_check.txt
-->

Table 4 records these boxes, together with the number of zeros of each of the two functions inside them.

: The boxes and the zeros in them.

| Space | $L$ | $T$ | $\kappa$ | zeros of $F$ | zeros of $P$ |
|:--|--:|--:|--:|--:|--:|
| $\mathbb{R}P^4$ | 15 | 64 | 1 | 8 | 7 |
| $\mathbb{H}P^2$ | 41/2 | 384 | 2 | 10 | 8 |
| $\mathbb{H}P^3$ | 41/2 | 640 | 2 | 10 | 8 |
| $\mathbb{C}P^6$ | 25/2 | 512 | 1 | 6 | 5 |

*Proof of Proposition \ref{prop.box}.* The zeros of $F$ are known from Section \ref{sec.data} and Lemma \ref{lem.beta}. For the winding number it suffices, by conjugate symmetry, to follow $\arg G$ along the upper half of the boundary. On the right edge the pieces are chosen so that the enclosure of $G$ on each lies in a disk that does not contain $0$, so the change $\Delta$ of the argument from $\frac12$ to $\frac12+iT$ is enclosed. On the top and left edges $H$ stays in the disk $|H-1|<1$, so its principal argument is continuous, and $\arg E=\mathrm{Im}(\Lambda/w)$ (or $0$ for $\mathbb{R}P^4$) is explicit. As $H$ and $E$ are real and positive at $-L$, the winding number is
$$
\frac1\pi\Bigl(\Delta-\mathrm{Im}\,\frac{\Lambda}{d-\frac12-iT}-\mathrm{Arg}\,H(\tfrac12+iT)\Bigr),
$$
without the middle term for $\mathbb{R}P^4$. It is an integer, and the enclosures have radius below $0.04$ and contain $-\kappa$. The numbers of pieces and margins are in Table 5. Sign changes of $P$ were certified between points of the real axis. The argument principle gives $n_F-\kappa$ zeros in all, which is the number of sign changes. $\square$

: Pieces on the upper half of the boundary of the boxes. For $\mathbb{R}P^4$ the first count includes the ray of Proposition \ref{prop.cuts}, and on the right edge $|G|\ge0.912$; for the other spaces the right-edge margin is $1$ minus the largest relative radius of a disk containing the values of $G$.

| Space | edge pieces | least margin | right-edge pieces | least margin |
|:--|--:|--:|--:|--:|
| $\mathbb{R}P^4$ | 5209 | 0.0089 | 2048 | see caption |
| $\mathbb{H}P^2$ | 456 | 0.6727 | 434 | 0.7308 |
| $\mathbb{H}P^3$ | 712 | 0.3811 | 690 | 0.6946 |
| $\mathbb{C}P^6$ | 576 | 0.2500 | 562 | 0.6861 |

With the boxes settled, it remains to treat the ray and the cuts to the left of them.

```{=latex}
\begin{proposition}[Ray and cuts]\label{prop.cuts}
With $R_0=57$ for $\mathbb{R}P^4$ and $R_0$ as in Proposition \ref{prop.explicit} for the other spaces, $|H-1|<1$ holds on the segment $\mathrm{Im}\,s=\frac14$, $-R_0\le\mathrm{Re}\,s\le-L$. It also holds on the segments $\mathrm{Re}\,s=\sigma$, $|\mathrm{Im}\,s|\le\frac14$, for the 21 odd integers $\sigma$ from $-17$ to $-57$ if $X=\mathbb{R}P^4$, and otherwise for the $\sigma\in2\mathbb{Z}-\frac12$ from $-\frac{45}2$ to $-\frac{205}2$ (41 values, $\mathbb{H}P^2$), from $-\frac{29}2$ to $-\frac{297}2$ (68 values, $\mathbb{C}P^6$) and from $-\frac{45}2$ to $-\frac{413}2$ (93 values, $\mathbb{H}P^3$).
\end{proposition}
```

<!-- statement
id: prop.cuts
label: PROVED
certificate: code/w3_1/p6_out/combine.txt, code/rp4_archive_check.txt
-->

*Proof of Proposition \ref{prop.cuts}.* The proof is by enclosure on every piece, with no piece left undecided. For $\mathbb{R}P^4$ the ray is part of the first count in Table 5, and the cuts took 312 pieces with least margin $0.322$. For the other three spaces two evaluators divide the work. Taylor polynomials cover the part near the box, direct ball evaluation covers the part from $-R_0$ on, and the two overlap. Table 6 gives the ranges; the remaining cuts were done with Taylor polynomials. $\square$

: Certified ranges on the ray, and pieces for the direct ball evaluation.

| Space | Taylor range | ball range | pieces | least margin | cuts by balls | pieces | least margin |
|:-------|:------------------:|:-----------------:|-------:|--------:|--------:|-------:|--------:|
| $\mathbb{H}P^2$ | $-20.5$ to $-82.5$ | $-38$ to $-104$ | 821 | 0.0018 | 33 | 102 | 0.1943 |
| $\mathbb{C}P^6$ | $-12.5$ to $-46.5$ | $-44$ to $-149$ | 950 | 0.0016 | 53 | 122 | 0.2515 |
| $\mathbb{H}P^3$ | $-20.5$ to $-78.5$ | $-60$ to $-207$ | 1176 | 0.2114 | 74 | 148 | 0.5684 |

Together with the bounds of the earlier sections, these ranges are what the proof of the theorem uses on the ray.

# Proof of Theorem 1 {#sec.proof}

We verify the hypotheses of Proposition \ref{prop.criterion} for each space, with $L$ and $T$ from Table 4.

The zeros of $F$ in $\mathrm{Re}\,s\le\frac12$ are the negative odd integers for $\mathbb{H}P^2$, $\mathbb{H}P^3$ and $\mathbb{C}P^6$. For $\mathbb{R}P^4$ they are real, one in each disk of radius $\frac14$ about $0,-2,-4,\dots$ (Lemma \ref{lem.beta}). None lies on the boundary of $\mathcal{B}$.

Hypothesis (a) is Proposition \ref{prop.height} on the half-line, Proposition \ref{prop.box} on the top and left edges, and on the ray it is Proposition \ref{prop.cuts} up to $-R_0$ and Proposition \ref{prop.explicit} or \ref{prop.rp4far} beyond.

For (b), let $\sigma_i=-L-2i$. For $\mathbb{R}P^4$ these are the odd integers from $-15$ on, and between two consecutive ones there is one disk with one zero of $F$. For the other spaces they are the numbers in $2\mathbb{Z}-\frac12$ from $-L$ on, and between $2m-\frac52$ and $2m-\frac12$ there is the one odd integer $2m-1$. On the segment at $\sigma_0$ the bound is part of Proposition \ref{prop.box}, on those down to $-R_0$ it is Proposition \ref{prop.cuts}, and on all later ones it is Proposition \ref{prop.explicit} or \ref{prop.rp4far}.

Hypothesis (c) is Proposition \ref{prop.box}. Thus every zero of $P$, and so of $Z_X$, with $\mathrm{Re}\,s\le\frac12$ is real and simple, and none has real part $\frac12$. $\square$

# Concluding remarks {#sec.concl}

On $\mathbb{R}P^4$, $\mathbb{H}P^2$, $\mathbb{H}P^3$ and $\mathbb{C}P^6$ the closed half-plane $\mathrm{Re}\,s\le\frac12$ contains only real zeros of the spectral zeta function, and all of them are simple. This is the strict form of the bound conjectured by Xu and Xu, for these four spaces.

The mechanism is that the spectrum is a quadratic function on a shifted lattice. The leading Hurwitz function has zeros that the functional equation places on the real axis, one in every interval of length two, and the shift $a$ perturbs it by the factor $\exp(2\pi^2a^2/(d-s))$ to first order. Where the perturbation is small, each real zero of the Hurwitz function carries exactly one real zero of $Z_X$. Near the origin it is not small, and a few zeros are lost: one for $\mathbb{R}P^4$ and $\mathbb{C}P^6$, two for $\mathbb{H}P^2$ and $\mathbb{H}P^3$. The real zeros that remain account for every zero in the box.

The size of $\Lambda=2\pi^2a^2$ governs how far to the left the comparison must be carried, and this is why the explicit range begins at $-57$ for $\mathbb{R}P^4$, where $a=\frac34$, and at $-207$ for $\mathbb{H}P^3$, where $a=\frac72$. Theorem \ref{thm.far} holds for every complex and quaternionic projective space of real dimension at least four and for the Cayley plane, with a constant $R_*$ that depends on the space. It excludes infinitely many nonreal zeros in $\mathrm{Re}\,s\le\frac34$ but does not exclude finitely many. Theorem \ref{thm.main} is a statement about the four named spaces only.

# Code and data {#sec.code .unnumbered}

The programs and their archived outputs are in the directory `code/w3_1`, distributed with the source of this paper. They run under Python 3 with python-flint 0.9.0, which calls the ball arithmetic of FLINT 3.6.0, and mpmath 1.4.1.

For $\mathbb{R}P^4$, `rp4_beta.py` and `p3_rp4_cert.py` prove the bounds of Section \ref{sec.rp4} and the box computation; the list of its pieces is `p3_jobs.txt`. For the other three spaces, `p5_height.py` checks the constants of Section \ref{sec.height}, `p5_lemmaC.py` those of Section \ref{sec.explicit}, `p4_cert.py` the pieces of the box, the ray and the cuts listed by `p4_jobs.py` and `p5_jobs.py`, and `p6_cert.py` the segments of the ray and the cuts far to the left, by direct ball evaluation. The programs `p4_combine.py` and `p6_combine.py` verify that the pieces cover the stated sets without a gap and add up the winding numbers. A piece whose enclosure is too wide is halved, up to a fixed depth, and a piece that still does not pass is recorded as a failure. The files used here contain no failure.

Two checks use other software. The programs `p3_rp4_indep.py` and `p6_indep.py` evaluate the quotients with mpmath alone, at 9 points for $\mathbb{R}P^4$ and at 20 points for each of the other spaces, and the values agree with those of the interval programs. The C99 program `cert_w3_1_wtest.c` in the directory `code` evaluates the comparison with outward rounding in double precision; compiled without optimisation and with optimisation level 2 it gives identical output. It is a cross-check of values and does not certify a winding number.

Each output directory has a manifest `SHA256SUMS`. The command lines, in order, are in the file `code/w3_1/REPRODUCE.md`. Figure \ref{fig.zeros} is drawn by `figures/zeros_p_f.py`.

The code and data are archived at https://github.com/mik-tf/spectral-zeta-rank-one (DOI: 10.5281/zenodo.25571373).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Hao Xu and Jingyuan Xu, whose conjecture and line estimate in *A spectral Riemann hypothesis for compact rank-one symmetric spaces* [XX26a] are the starting point of the proof given here.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

\setlength{\parskip}{0.5\baselineskip}

[Apo76] T. M. Apostol, *Introduction to Analytic Number Theory*, Springer, 1976. https://doi.org/10.1007/978-1-4757-5579-4

[CM94] E. Carletti and G. Monti Bragadin, *On Minakshisundaram-Pleijel zeta functions of spheres*, Proc. Amer. Math. Soc. 122 (1994), no. 4, 993-1001. https://doi.org/10.1090/S0002-9939-1994-1249872-9

[CW76] R. S. Cahn and J. A. Wolf, *Zeta functions and their asymptotic expansions for compact symmetric spaces of rank one*, Comment. Math. Helv. 51 (1976), no. 1, 1-21. https://doi.org/10.1007/BF02568140

[Hel00] S. Helgason, *Groups and Geometric Analysis*, Mathematical Surveys and Monographs 83, American Mathematical Society, 2000. https://doi.org/10.1090/surv/083

[Joh15] F. Johansson, *Rigorous high-precision computation of the Hurwitz zeta function and its derivatives*, Numer. Algorithms 69 (2015), no. 2, 253-270. https://doi.org/10.1007/s11075-014-9893-1

[Joh17] F. Johansson, *Arb: Efficient Arbitrary-Precision Midpoint-Radius Interval Arithmetic*, IEEE Trans. Comput. 66 (2017), no. 8, 1281-1292. https://doi.org/10.1109/TC.2017.2690633

[MP49] S. Minakshisundaram and Å. Pleijel, *Some Properties of the Eigenfunctions of The Laplace-Operator on Riemannian Manifolds*, Canad. J. Math. 1 (1949), no. 3, 242-256. https://doi.org/10.4153/CJM-1949-021-5

[PL08] E. Phragmén and E. Lindelöf, *Sur une extension d'un principe classique de l'analyse et sur quelques propriétés des fonctions monogènes dans le voisinage d'un point singulier*, Acta Math. 31 (1908), 381-406.

[Spi76] R. Spira, *Zeros of Hurwitz zeta functions*, Math. Comp. 30 (1976), no. 136, 863-866. https://doi.org/10.1090/S0025-5718-1976-0409382-2

[Teo14] Lee-Peng Teo, *Zeta functions of spheres and real projective spaces*, preprint (2014). https://arxiv.org/abs/1412.0758

[Tuc11] W. Tucker, *Validated Numerics*, Princeton University Press, 2011. https://doi.org/10.1515/9781400838974

[XX26a] Hao Xu and Jingyuan Xu, *A spectral Riemann hypothesis for compact rank-one symmetric spaces*, preprint (2026). https://arxiv.org/abs/2612.33218

[XX26b] Hao Xu and Jingyuan Xu, *A half-plane bound for spectral zeta zeros on round spheres*, preprint (2026). https://arxiv.org/abs/2612.33189
