# How to rerun the programs

Python 3 with python-flint 0.9.0 (FLINT 3.6.0) and mpmath 1.4.1. Run every command in this
directory. `-P n` is the number of processes. The programs write to `p3_out/`, `p4_out/`,
`p5_out/` and `p6_out/`; `SHA256SUMS` in each of these lists the archived files. The logs
record run times, so a rerun agrees in every field except the times. To check the archive as
distributed, run `sha256sum -c p3_out/SHA256SUMS` and the same for the other three.

## RP^4

    python3 rp4_beta.py
    python3 p3_rp4_cert.py 0 1/2 f_e e
    xargs -P 7 -L 1 sh -c 'T=$0; python3 p3_rp4_cert.py 0 1/2 f_$T "$@"' < p3_jobs.txt
    python3 p3_rp4_indep.py

The archived tags of the ray pieces beyond 45 start with `g_` and `h_`; the tag only names the file.

## Boxes of HP^2, HP^3 and CP^6

    python3 p4_jobs.py > p4_jobs.txt
    xargs -P 8 -L 1 python3 p4_cert.py < p4_jobs.txt
    python3 p4_combine.py HP2
    python3 p4_combine.py HP3
    python3 p4_combine.py CP6

## Constants, rays and cuts of HP^2, HP^3 and CP^6

    python3 p5_height.py
    python3 p5_lemmaC.py HP2 9/10 112 250
    python3 p5_lemmaC.py CP6 9/10 161 700
    python3 p5_lemmaC.py HP3 9/10 219 900
    python3 p5_jobs.py CP6 HP2 HP3 > p5_jobs.txt
    xargs -P 8 -L 1 python3 p4_cert.py < p5_jobs.txt
    P6_NEAR=38 python3 p6_cert.py HP2
    P6_NEAR=44 python3 p6_cert.py CP6
    P6_NEAR=60 python3 p6_cert.py HP3
    xargs -P 7 -L 1 python3 p4_cert.py < p6_out/hp3cuts.txt
    python3 p6_combine.py HP2 CP6 HP3

`p6_combine.py` reads the archived pieces, checks that they cover the ray and the cuts, and
prints the result for each space in under a second.

Five files of HP^2 in `p4_out/` (tags `ray0193`, `cut0193`, `cut0197`, `cut0201`, `cut0205`)
contain pieces that did not pass with the evaluation used there. They are not used:
`p6_cert.py` covers those segments with a corrected remainder bound, and all its pieces pass.

Files whose names contain `OP2` concern the Cayley plane. No theorem of the paper uses them.

## Checks with other software

    python3 p6_indep.py -4 HP2 CP6 HP3
    python3 p6_grid.py CP6
    python3 p6_grid.py HP3
    python3 p6_contain.py p6_out/indep_*.log

The C99 comparison is in the folder `code` of the paper; `replay.sh` compiles it twice and
compares the outputs.
