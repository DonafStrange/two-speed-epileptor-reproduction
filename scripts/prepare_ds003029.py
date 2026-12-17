"""Put the ds003029 file listing and participants table where notebook 18 expects them.
Notebook 18 (section 2) then downloads only a 130 s window around each seizure (HTTP range requests, about 4 GB).
Run from the repository root:  python3 scripts/prepare_ds003029.py"""
import os, shutil
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEST = os.path.join(ROOT, "data", "ds003029_windows"); os.makedirs(DEST, exist_ok=True)
shutil.copy(os.path.join(ROOT, "data_manifests", "ds003029_listing.xml"), os.path.join(DEST, "ds003029_listing.xml"))
shutil.copy(os.path.join(ROOT, "data_manifests", "ds003029_participants.tsv"), os.path.join(DEST, "participants.tsv"))
print("ready:", DEST)
