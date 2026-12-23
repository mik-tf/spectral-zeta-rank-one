# Provenance of "Zeros of Spectral Zeta Functions on Four Rank-One Symmetric Spaces"

This file records when the work was done, how it was checked, and who is responsible for it.

## Timeline

| Date | Step | Commit |
|---|---|---|
| 2026-12-22 | Far-field transfer theorem and first interval programs | `d22c7c4e` |
| 2026-12-22 | RP^4 case closed, computer assisted | `b2615e9b` |
| 2026-12-23 | Certified bounded regions for HP^2, HP^3 and CP^6 | `9e0d93c9` |
| 2026-12-23 | HP^2, HP^3 and CP^6 closed | `1094e02a` |
| 2026-12-23 | Paper version 1.0, introduction and literature check | `9d2c3c0e` |
| 2026-12-23 | AI referee rounds 1 to 3 and writing review | `e7f95f65`, `09615a71`, `fc30d83d` |
| 2026-12-23 | Font setting of the introduction | `b2167ee0` |

## What was computed, and where it is recorded

The paper's section "Code and data" lists the programs. Their outputs are in `code/w3_1`, and `code/w3_1/REPRODUCE.md` explains how to check and rerun them. The C99 program `code/cert_w3_1_wtest.c` is a cross-check of values only; it certifies no winding number.

The checks of the text were made by AI referees. No human referee has read the paper.

## SHA-256 Checksums

| File | SHA-256 |
|---|---|
| `p3_out/SHA256SUMS` | `c2cb63d985cdff6bbc7f9725e244e20fd8924b5ea1b4a35015a1e61a2444fb63` |
| `p4_out/SHA256SUMS` | `6c2766a45e79994a48b02c5a4f8e329ceb722d5471bff91f3b32004693b77e67` |
| `p5_out/SHA256SUMS` | `8f0264ef45206bf30c1a3f2921c1e8e3aeecc511227047acfe9f191942c11683` |
| `p6_out/SHA256SUMS` | `7164e7cb550eb0caa0aa61a7e4a449a09f21e80bc90387a725b079ccaaec1faf` |
| `code/cert_w3_1_wtest.c` | `817a953988f9d60a13f73639fb285faf8a77f0c85008ba00c1b12743ab1d8bf5` |

The four `SHA256SUMS` paths in the table are relative to `code/w3_1`. Each `SHA256SUMS` file lists the checksums of the outputs of that run, with paths relative to `code/w3_1`.

## Authorship

Michaël Perreault is the sole author. AI tools were used as stated in the section "Use of AI" of the paper. AI is never an author. The publish go is the author's.

## Facts no committed file gives

The commit ids above are from the private working repository. They do not resolve in the public repository, which starts from a single commit.
