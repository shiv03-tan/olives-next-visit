"""Downloads the OLIVES labels (6.3 MB, CC BY 4.0) from Zenodo, checks the file and unzips it."""
import hashlib, urllib.request, zipfile
from pathlib import Path
URL = "https://zenodo.org/records/7105232/files/OLIVES_Dataset_Labels.zip?download=1"
MD5 = "e0b14b14f457e4abcafafdd60b8d3952"
md5 = lambda p: hashlib.md5(p.read_bytes()).hexdigest()
z = next((p for p in Path(".").glob("OLIVES_Dataset_Labels*.zip") if md5(p) == MD5), None)
if z is None:
    print("Downloading OLIVES labels ...")
    z = Path("OLIVES_Dataset_Labels.zip")
    try:
        with urllib.request.urlopen(URL, timeout=300) as r:
            z.write_bytes(r.read())
    except OSError as e:
        raise SystemExit(f"Download failed ({e}). Download the file in a browser from {URL} and put it in this folder.")
    if md5(z) != MD5:
        raise SystemExit("The downloaded file is incomplete or different. Delete it and try again.")
with zipfile.ZipFile(z) as f:
    f.extractall("labels")
hits = [p for p in Path("labels").rglob("full_labels") if (p / "OCT-DME.xlsx").exists()]
if not hits:
    raise SystemExit("Could not find full_labels/OCT-DME.xlsx inside the zip.")
Path("labels_path.txt").write_text(str(hits[0].parent))
print("Labels ready in", hits[0].parent)
