"""Downloads the OLIVES labels (6.3 MB, CC BY 4.0) from Zenodo, checks the file and unzips it."""
import hashlib, urllib.request, zipfile
from pathlib import Path
URL = "https://zenodo.org/records/7105232/files/OLIVES_Dataset_Labels.zip?download=1"
MD5 = "e0b14b14f457e4abcafafdd60b8d3952"
z = Path("OLIVES_Dataset_Labels.zip")
md5 = lambda: hashlib.md5(z.read_bytes()).hexdigest()
if not z.exists() or md5() != MD5:
    print("Downloading OLIVES labels ...")
    req = urllib.request.Request(URL, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=300) as r:
        z.write_bytes(r.read())
if md5() != MD5:
    raise SystemExit("The downloaded file is incomplete or different. Delete OLIVES_Dataset_Labels.zip and try again.")
with zipfile.ZipFile(z) as f:
    f.extractall("labels")
hits = [p for p in Path("labels").rglob("full_labels") if (p / "OCT-DME.xlsx").exists()]
if not hits:
    raise SystemExit("Could not find full_labels/OCT-DME.xlsx inside the zip.")
Path("labels_path.txt").write_text(str(hits[0].parent))
print("Labels ready in", hits[0].parent)
