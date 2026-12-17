"""Download the HUP iEEG files used in the paper (OpenNeuro ds004100, CC0, no login), about 4 GB.
Reads data_manifests/hup_ds004100_files.tsv and fetches each file from the public OpenNeuro S3 bucket.
Run from the repository root:  python3 scripts/download_hup.py"""
import csv, os, sys, urllib.request
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEST = os.path.join(ROOT, "data", "HUP_iEEG_ds004100")
BASE = "https://s3.amazonaws.com/openneuro.org/ds004100/"
rows = list(csv.DictReader(open(os.path.join(ROOT, "data_manifests", "hup_ds004100_files.tsv")), delimiter="\t"))
for i, r in enumerate(rows, 1):
    out = os.path.join(DEST, r["path"]); size = int(r["size_bytes"])
    if os.path.exists(out) and os.path.getsize(out) == size: continue
    os.makedirs(os.path.dirname(out), exist_ok=True)
    urllib.request.urlretrieve(BASE + r["path"], out)
    if os.path.getsize(out) != size:
        print("size differs from the paper's copy (the dataset may have been updated):", r["path"])
    print("%d/%d %s" % (i, len(rows), r["path"])); sys.stdout.flush()
print("done:", len(rows), "files in", DEST)
