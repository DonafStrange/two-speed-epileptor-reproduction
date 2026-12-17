"""Download the Penn 3T-7T files used in the paper (NEMAR nm000454 v1.0.2, CC-BY-4.0, no login), sub-PID08 only.
Reads data_manifests/penn_nm000454_files.json. Run from the repository root:  python3 scripts/download_penn.py"""
import json, os, sys, urllib.request
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEST = os.path.join(ROOT, "data", "Penn3T7T_nm000454")
files = json.load(open(os.path.join(ROOT, "data_manifests", "penn_nm000454_files.json")))
for i, f in enumerate(files, 1):
    out = os.path.join(DEST, f["path"])
    if os.path.exists(out) and os.path.getsize(out) == f["size"]: continue
    os.makedirs(os.path.dirname(out), exist_ok=True)
    urllib.request.urlretrieve(f["url"], out)
    assert os.path.getsize(out) == f["size"], f["path"]
    print("%d/%d %s" % (i, len(files), f["path"])); sys.stdout.flush()
print("done:", len(files), "files in", DEST)
