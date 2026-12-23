"""W3-1 Pass 5: combine the ray and thin-strip certificates.

Usage: p5_combine.py KEY...   (reads p5_jobs.txt and p4_out/KEY_TAG.json)
Checks, per space: every job of p5_jobs.txt has a certificate with fails == 0;
the ray pieces Im s = 1/4 tile [-R0, -L] with no gap; there is one cut Re s = 2m - 1/2,
0 <= Im s <= 1/4, at every 2m - 1/2 in [-R0, -L - 2].
"""
import json, sys
from fractions import Fraction as Fr

SP = {"HP2": (Fr(41, 2), 104), "CP6": (Fr(25, 2), 149), "HP3": (Fr(41, 2), 207)}
jobs = {}
for line in open("p5_jobs.txt"):
    k, tag, job = line.split()
    jobs.setdefault(k, []).append((tag, job))
bad = 0
for key in sys.argv[1:]:
    L, R0 = SP[key]
    ray, cuts, pieces, mm, secs, miss = [], [], 0, 9.0, 0.0, []
    for tag, job in jobs[key]:
        try:
            d = json.load(open("p4_out/%s_%s.json" % (key, tag)))
        except FileNotFoundError:
            miss.append(tag)
            continue
        assert d["jobs"][0]["job"] == job, (tag, job)
        if d["fails"]:
            miss.append(tag + ":fails")
            continue
        j = d["jobs"][0]
        pieces += j["pieces"]; mm = min(mm, j["min_margin"]); secs += j["sec"]
        _, x0, y0, x1, y1 = job.split(",")
        x0, y0, x1, y1 = map(Fr, (x0, y0, x1, y1))
        if tag.startswith("ray"):
            assert y0 == y1 == Fr(1, 4)
            ray.append((x0, x1))
        else:
            assert x0 == x1 and (y0, y1) == (0, Fr(1, 4))
            cuts.append(x0)
    ray.sort()
    gap = None
    if not miss:
        assert ray[0][0] <= -R0 and ray[-1][1] == -L, (ray[0], ray[-1])
        for (a, b), (c, e) in zip(ray, ray[1:]):
            if b != c:
                gap = (b, c)
        need = [Fr(4 * m - 1, 2) for m in range(-R0, 0) if -R0 <= Fr(4 * m - 1, 2) <= -L - 2]
        absent = sorted(set(need) - set(cuts))
    else:
        absent = []
    reach = -L
    for a, b in sorted(ray, key=lambda r: -r[1]):
        if b == reach:
            reach = a
    creach = -L
    while creach - 2 in set(cuts) or creach == -L:
        if creach - 2 not in set(cuts):
            break
        creach -= 2
    ok = not miss and gap is None and not absent
    bad += not ok
    print("%s ray %d pieces + cuts %d: total pieces %d, min margin %.4f, cpu %.0f s, missing %s, gap %s, absent cuts %s, ray contiguous to Re %s, cuts contiguous to Re %s, %s"
          % (key, len(ray), len(cuts), pieces, mm, secs, miss[:6], gap, absent[:4], reach, creach, "CLOSED" if ok else "OPEN"))
sys.exit(1 if bad else 0)
