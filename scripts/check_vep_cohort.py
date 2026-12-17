"""Check the EBRAINS Virtual Epileptic Patient Cohort files against the sizes and SHA-256 checksums used in the paper.
Run from the repository root:  python3 scripts/check_vep_cohort.py"""
import hashlib, json, os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEST = os.path.join(ROOT, "data", "VirtualEpilepticCohort"); bad = 0
for f in json.load(open(os.path.join(ROOT, "data_manifests", "vep_cohort_files.json"))):
    p = os.path.join(DEST, f["path"])
    ok = os.path.exists(p) and os.path.getsize(p) == f["size"] and hashlib.sha256(open(p, "rb").read()).hexdigest() == f["checksum"]
    bad += not ok; print("OK " if ok else "BAD", f["path"])
print("all files OK" if not bad else "%d files missing or different" % bad)
