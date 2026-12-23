---
title: 'Which Zeros of a Spectral Zeta Function Are Real?'
description: "An introduction, in words, to the zeros of the zeta function built from the vibrations of a symmetric curved space, and to four spaces on which every zero in the left half-plane Re s ≤ 1/2 is real."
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
header_title: "Which zeros are real?"
header-includes:
  - \AtBeginDocument{\everymath{}}
  - \AtBeginDocument{\postdisplaypenalty=10000}
---

**Abstract.** This companion introduction to the research paper *Zeros of Spectral Zeta Functions on Four Rank-One Symmetric Spaces* [Per26], by the same author, explains in words how the vibrations of a symmetric curved space are packed into one function, what a recent conjecture says about the zeros of that function, and why the conjecture holds for four spaces: real projective 4-space, the quaternionic projective spaces of quaternionic dimension 2 and 3, and complex projective 6-space. The paper has the proofs and the code.

**Keywords.** Spectral zeta function, zeros, projective space, Riemann hypothesis, Hurwitz zeta function, interval arithmetic.

*Version 1.0.1, 2026-12-23. DOI: [10.5281/zenodo.25571373](https://doi.org/10.5281/zenodo.25571373). CC BY 4.0.*

# The objects, in words {#objects}

**The notes of a space.** A guitar string has a list of pure notes, and so does a drum. A closed curved space has one too. On a sphere, for example, a wave can run around and meet itself, and only certain waves fit. Each wave that fits has a number attached to it, an *eigenvalue* $\lambda$ of the Laplace operator, which is the square of its frequency. The same eigenvalue can belong to several independent waves, and then it is counted several times.

**Four symmetric spaces.** On most spaces nobody can write the eigenvalues down. On the most symmetric ones we can. This text is about projective spaces. The space $\mathbb{R}P^4$ is the four-dimensional sphere with opposite points glued together. The spaces $\mathbb{C}P^m$ and $\mathbb{H}P^m$ are made in the same spirit, with complex numbers and quaternions in place of real numbers. They have real dimension $2m$ and $4m$. In all of them every point looks like every other point, and so does every direction. Mathematicians call them compact symmetric spaces of rank one. The round spheres and one exceptional space, the Cayley plane, complete the family.

For $\mathbb{H}P^2$, which has dimension 8, the eigenvalues are $k(k+5)$ with $k=1,2,3,\dots$, that is $6, 14, 24$ and so on. The value 6 is counted 14 times and the value 14 is counted 90 times.

**One function for all the notes.** Take every eigenvalue except zero, raise it to a power, and add:
$$
Z(s)=\sum_{\lambda}\lambda^{-s/2}.
$$
This is the *spectral zeta function* of the space. The sum makes sense when $s$ is large, namely larger than the dimension. A theorem of Minakshisundaram and Pleijel [MP49] extends the function to all complex numbers $s$, apart from isolated points where it is infinite.

For a circle of length $2\pi$ the eigenvalues are $1,4,9,\dots$, each counted twice, and $Z(s)$ is twice the Riemann zeta function $1+2^{-s}+3^{-s}+\cdots$. So the most famous function of number theory is the simplest member of this family.

**The question.** Where is $Z$ equal to zero? For the circle, the Riemann hypothesis says that every zero that is not a real number has real part exactly $1/2$. Xu and Xu [XX26a] conjectured what remains true on the other spaces of the family: in dimension two or more, every nonreal zero has real part *greater* than $1/2$. In other words, a zero $s$ whose real part is at most $1/2$ must be a real number. They proved this for $\mathbb{R}P^2$, $\mathbb{R}P^3$ and $\mathbb{C}P^2$ to $\mathbb{C}P^5$, and in a second paper [XX26b] for all round spheres of dimension at least two.

# Four spaces {#four}

The first result of the paper settles the conjecture for four more spaces.

**Theorem.** *On $\mathbb{R}P^4$, $\mathbb{H}P^2$, $\mathbb{H}P^3$ and $\mathbb{C}P^6$, every zero of the spectral zeta function with real part at most $1/2$ is a real number. Each of these zeros is simple, and none has real part exactly $1/2$.*

Figure 1 shows the first of these real zeros. For $\mathbb{H}P^2$ they are near $-2.65$, $-5.24$, $-7.75$, $-10.18$ and so on. Further to the left they settle close to the odd negative integers.

![Real zeros of the spectral zeta function (filled) and of the simpler function it is compared with (open), for the four spaces. The dashed line marks real part $1/2$. The positions were computed in floating point as an illustration.](../figures/zeros_p_f.png){width=80%}

The rest of this text explains why the pattern in the figure persists, and how far to the left one has to look.

# Far to the left {#far}

The second result covers infinitely many spaces but says less about each of them.

**Theorem.** *Take $\mathbb{C}P^m$ with $m\ge2$, $\mathbb{H}P^m$ with $m\ge1$, or the Cayley plane. All zeros of the spectral zeta function with real part at most $3/4$ are real, except for at most finitely many. Far from the origin there is exactly one of them near each odd negative integer and none near the even ones.*

For the complex projective spaces a theorem of this kind is already in [XX26a]. It is new for the Cayley plane and for $\mathbb{H}P^m$ with $m\ge2$. Its proof uses no computer. It does not say how far is far, so it does not exclude a few nonreal zeros near the origin.

# How the proof goes {#proof}

**Completing the square.** The eigenvalues of $\mathbb{H}P^2$ are $k(k+5)=x^2-a^2$ with $x=k+\frac52$ and $a=\frac52$. The same trick works on all these spaces. If the shift $a$ were absent, $Z$ would be a sum of powers of equally spaced numbers. Its main part would be a single *Hurwitz zeta function*, a close relative of the Riemann zeta function,
$$
q^{-u}+(q+1)^{-u}+(q+2)^{-u}+\cdots,
$$
where $u$ is $s$ moved by a whole number and $q$ is $\frac12$, $\frac34$ or $1$ depending on the space. Call this simpler function $F$. In the half-plane we care about, its zeros are known: they are all real, and they are spaced about two units apart.

**Counting zeros by walking around them.** Walk once around a region and watch the value of a function. If the function has no poles inside, the number of times its value turns around zero equals the number of zeros inside. If the quotient $Z/F$ stays close to $1$ along the walk, it does not turn at all, and then $Z$ and $F$ have the same number of zeros in the region. Now take a small region around one real zero of $F$ that is its own mirror image in the real axis. It contains exactly one zero of $Z$. Nonreal zeros of $Z$ come in mirror pairs, so a single zero must be real.

**The effect of curvature.** On three of the four spaces $Z/F$ is not close to $1$ until $s$ is extremely far out. The reason is the shift $a$.

It multiplies $F$ by a factor close to
$$
\exp\Bigl(\frac{2\pi^2a^2}{d-s}\Bigr),
$$
where $d$ is the dimension. This factor is explicit and is never zero, so we divide it out. What is left is close to $1$ much sooner: from real part $-104$ on for $\mathbb{H}P^2$, $-149$ for $\mathbb{C}P^6$ and $-207$ for $\mathbb{H}P^3$. For $\mathbb{R}P^4$, where the shift is small, no division is needed and $-57$ is enough.

**Near the origin.** Closer to the origin the two functions really differ. In the box that we examined, $Z$ has one zero fewer than $F$ on $\mathbb{R}P^4$ and $\mathbb{C}P^6$, and two fewer on $\mathbb{H}P^2$ and $\mathbb{H}P^3$. There the walk around the box gives the exact number of zeros of $Z$. For $\mathbb{H}P^2$ this number is 8. Separately, $Z$ changes sign on the real axis 8 times inside the box, and each change of sign is a real zero. So the real zeros already account for all of them, and there is no room for a nonreal one.

**What the computer does.** Formulas on paper handle the unbounded parts, high up and far to the left. The bounded part is a long but finite set of inequalities, and a computer checks them with *interval arithmetic*. In this method a number is replaced by an interval that is guaranteed to contain it, and every rounding error makes the interval a little wider. The check covers whole segments and not only sample points, so its outcome is a proof about every point of the segment.

# What is proved and what is not {#scope}

The first theorem concerns the four named spaces and no others. The second allows finitely many exceptions on each space, so it does not decide the conjecture for any space by itself. Neither theorem says anything about the Riemann hypothesis, which is the case of the circle. There the nonreal zeros are expected to lie exactly on the line of real part $1/2$, while on the four spaces no zero at all lies on that line.

# Acknowledgements {-}

We are grateful to Hao Xu and Jingyuan Xu, whose conjecture and first results are the starting point of this work.

# Use of AI {-}

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {-}

The statements, the proofs, the constants and the code are in the preprint *Zeros of Spectral Zeta Functions on Four Rank-One Symmetric Spaces* [Per26].

# References {-}

[MP49] S. Minakshisundaram and Å. Pleijel, *Some Properties of the Eigenfunctions of The Laplace-Operator on Riemannian Manifolds*, Canad. J. Math. 1 (1949), no. 3, 242-256. https://doi.org/10.4153/CJM-1949-021-5

[Per26] M. Perreault, *Zeros of Spectral Zeta Functions on Four Rank-One Symmetric Spaces*, Preprint, 2026.

[XX26a] Hao Xu and Jingyuan Xu, *A spectral Riemann hypothesis for compact rank-one symmetric spaces*, preprint (2026). https://arxiv.org/abs/2612.33218

[XX26b] Hao Xu and Jingyuan Xu, *A half-plane bound for spectral zeta zeros on round spheres*, preprint (2026). https://arxiv.org/abs/2612.33189
