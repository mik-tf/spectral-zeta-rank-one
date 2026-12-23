"""W3-1 Pass 6: join the Pass 5 Taylor certificates (near -L) with the Pass 6 ball certificates (far out).

Usage: p6_combine.py KEY...   (reads p5_jobs.txt, p5_out/cert/KEY_TAG.json, p6_out/cert/KEY_TAG.json, p6_out/KEY.json, p4_out/combined_KEY.json, p5_out/lc_*.json)
Checks, per space:
 * box: the Pass 4 combined certificate says certified, 0 fails, full coverage;
 * ray: Pass 5 pieces on Im s = 1/4 with 0 fails, contiguous from -L down to reach5, and the Pass 6 interval
   [-R0, -NEAR] with 0 fails and -NEAR >= reach5 (so the two overlap or touch);
 * cuts: every Re s = 2m - 1/2 in [-R0, -L - 2] is certified (0 fails) by Pass 5 or by Pass 6;
 * Lemma C: ok, c < 1, start M0 = d + R0, monotone, tail < 1;
 * every Pass 6 file was made by the code now in this directory (sha256).
Prints CLOSED only if all of these hold. The line height above T_1 is a separate certificate (p5_out/p5_height.log).
"""
import glob, hashlib, json, os, sys
from fractions import Fraction as Fr

SP = {"HP2": (Fr(41, 2), 104, 8), "CP6": (Fr(25, 2), 149, 12), "HP3": (Fr(41, 2), 207, 12)}
Q = Fr(1, 4)


def pass5(key):
    ray, cuts, bad = [], set(), []
    for line in open("p5_jobs.txt"):
        k, tag, job = line.split()
        if k != key:
            continue
        for f in ("p5_out/cert", "p6_out/cert"):       # the second holds Taylor cuts first run in Pass 6
            f = "%s/%s_%s.json" % (f, key, tag)
            if os.path.exists(f):
                break
        else:
            continue                                   # never run: simply not counted
        d = json.load(open(f))
        assert len(d["jobs"]) == 1 and d["jobs"][0]["job"] == job, (tag, job)
        if d["fails"] or not d["jobs"][0]["min_margin"] > 0:
            bad.append(tag)
            continue
        x0, y0, x1, y1 = map(Fr, job.split(",")[1:])
        if tag.startswith("ray"):
            assert y0 == y1 == Q and x0 < x1
            ray.append((x0, x1))
        else:
            assert x0 == x1 and (y0, y1) == (0, Q)
            cuts.add(x0)
    return ray, cuts, bad


def main():
    nopen = 0
    for key in sys.argv[1:]:
        L, R0, d = SP[key]
        why = []
        box = json.load(open("p4_out/combined_%s.json" % key))[key]
        if not (box["box_certified"] and box["coverage"] and box["fails"] == 0 and Fr(box["L"]) == -L):
            why.append("box")
        ray, cuts, bad5 = pass5(key)
        reach = -L
        while True:
            nxt = [a for a, b in ray if a < reach <= b]
            if not nxt:
                break
            reach = min(nxt)
        p6 = json.load(open("p6_out/%s.json" % key))
        assert p6["key"] == key
        lo, hi = map(Fr, p6["ray"])
        for f, h in p6["code_sha256"].items():
            if hashlib.sha256(open(f, "rb").read()).hexdigest() != h:
                why.append("hash of " + f)
        if p6["fails"]:
            why.append("Pass 6 fails")
        if not (p6["ray_min_margin"] > 0 and p6["cut_min_margin"] > 0):
            why.append("margin")
        if not lo <= -R0:
            why.append("ray does not reach -R0")
        if hi < reach:
            why.append("ray gap (%s, %s)" % (hi, reach))
        need = {Fr(4 * m - 1, 2) for m in range(-R0, 0) if -R0 <= Fr(4 * m - 1, 2) <= -L - 2}
        c6 = {Fr(c) for c in p6["cuts"]}
        absent = sorted(need - cuts - c6)
        if absent:
            why.append("%d cuts absent, %s to %s" % (len(absent), absent[0], absent[-1]))
        lc = [json.load(open(f)) for f in sorted(glob.glob("p5_out/lc_%s_*.json" % key))]
        good = [x for x in lc if x["ok"] and not x["fails"] and Fr(x["M0"]) == d + R0]
        if not good:
            why.append("Lemma C")
        nopen += bool(why)
        print("%s: Pass 5 ray %s to %s, Pass 6 ray %s to %s (overlap %s); cuts needed %d, Pass 5 %d, Pass 6 %d, both %d; "
              "Pass 5 pieces with fails %s; Lemma C files %d/%d ok; %s"
              % (key, -L, reach, hi, lo, hi - reach, len(need), len(need & cuts), len(need & c6), len(need & cuts & c6),
                 bad5, len(good), len(lc), "OPEN: " + "; ".join(why) if why else "CLOSED"))
    return nopen


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
