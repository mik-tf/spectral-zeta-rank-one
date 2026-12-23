"""Check the archived RP^4 box and ray outputs, and the manifest of the box outputs of the other spaces.

Recomputes no ball arithmetic: it verifies the SHA256SUMS manifests of w3_1/p3_out and w3_1/p4_out
and that every RP^4 record in w3_1/p3_out reports zero failed pieces. Standard library only.
"""
import glob, hashlib, json, os, sys

os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), "w3_1"))
bad = 0
for d in ("p3_out", "p4_out"):
    lines = [l.split() for l in open(d + "/SHA256SUMS") if l.strip()]
    wrong = sum(hashlib.sha256(open(f, "rb").read()).hexdigest() != h for h, f in lines)
    print("%s: %d files listed in SHA256SUMS, %d mismatches" % (d, len(lines), wrong))
    bad += wrong + (not lines)
records = [json.load(open(f)) for f in sorted(glob.glob("p3_out/rp4_cert_*.json"))]
failed = sum(r["failed_count"] + len(r["fails"]) for r in records)
print("RP4: %d records, %d failed pieces" % (len(records), failed))
sys.exit(1 if bad or failed or not records else 0)
