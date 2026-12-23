# Zeros of Spectral Zeta Functions on Four Rank-One Symmetric Spaces

Michaël Perreault

Version 1.0.1, 2026-12-23. (DOI: [10.5281/zenodo.25571373](https://doi.org/10.5281/zenodo.25571373))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25571373.svg)](https://doi.org/10.5281/zenodo.25571373)

A computer-assisted proof about where the zeros of the spectral zeta function lie on four compact rank-one symmetric spaces.

## Main Result

Let X be the real projective space RP^4, the quaternionic projective space HP^2 or HP^3, or the complex projective space CP^6, with its standard metric. Every zero of the spectral zeta function Z_X in the closed half-plane Re s <= 1/2 is real and simple, and none lies on the line Re s = 1/2. So every nonreal zero has Re s > 1/2, as conjectured by Xu and Xu for these spaces. The proof uses interval arithmetic on bounded regions.

The paper also proves, without a computer, that on all complex and quaternionic projective spaces of real dimension at least four and on the Cayley plane, all but finitely many zeros with Re s <= 3/4 are real.

## Repository Contents

- `paper.md`: the paper, with its PDF next to it.
- `intro/`: a short introduction in words, with its PDF.
- `code/`: the programs and their archived outputs. `code/w3_1/REPRODUCE.md` explains each run.
- `PROVENANCE.md`: timeline, checksums and authorship.

## Verification

The programs use Python 3 with python-flint 0.9.0 (FLINT 3.6.0) and mpmath 1.4.1. From `code/w3_1`:

```bash
for d in p3_out p4_out p5_out p6_out; do sha256sum --quiet -c $d/SHA256SUMS; done
python3 p6_combine.py HP2 CP6 HP3
```

The first line checks that the archived outputs are unchanged. The second combines the archived results for HP^2, CP^6 and HP^3. See `code/w3_1/REPRODUCE.md` for RP^4 and for running the computations again.

## License

Research manuscripts and figures: CC BY 4.0 (`LICENSE-paper.md`).
Verification scripts and programs: MIT (`LICENSE`).
