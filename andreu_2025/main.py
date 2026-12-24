#!/usr/bin/env python
"""Link-only workflow for andreu_2025 (STANDARDS.md §12.2).

The Dryad deposit doi:10.5061/dryad.rv15dv4k2 is CC0-1.0 but Dryad only serves its files to
logged-in users. This script never logs in or works around that gate. A user must download the
files themselves from https://datadryad.org/dataset/doi:10.5061/dryad.rv15dv4k2 (log in, click
each file name) and place them in DOWNLOAD_DIR:

    $ANDREU_2025_DIR (default: ~/pyrfume_downloads/andreu_2025/)
        Suppdata_AmOR.zip   sha256 651f2790...0517, 48168 bytes
        README.md           sha256 00c4c7e4...d551, 7659 bytes  (optional)

The script verifies each file against Dryad's published sha-256 digest and writes an inventory
of the zip to DOWNLOAD_DIR/build/zip_inventory.json. The tables (molecules.csv, stimuli.csv,
subjects.csv, physiology_N.csv) are NOT built yet: the zip's layout could not be seen when this
archive was written, and parsing unseen files would be guesswork; the script stops with
exit status 1 and a message saying so.
"""
import hashlib
import json
import os
import sys
import zipfile
from pathlib import Path

DOWNLOAD_DIR = Path(os.environ.get("ANDREU_2025_DIR", "~/pyrfume_downloads/andreu_2025")).expanduser()
BUILD_DIR = DOWNLOAD_DIR / "build"
EXPECTED = {  # Dryad API /api/v2/versions/408918/files (digestType sha-256)
    "Suppdata_AmOR.zip": ("651f27900acaf8bd4029528fd4dacb6f1eb318b4720670c985e65ef2725a0517", 48168, True),
    "README.md": ("00c4c7e4c78d4593bc13291e46432e46857dbe9f86ddaa4340d566c1ad1dd551", 7659, False),
}
LANDING = "https://datadryad.org/dataset/doi:10.5061/dryad.rv15dv4k2"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_files():
    for name, (digest, size, required) in EXPECTED.items():
        p = DOWNLOAD_DIR / name
        if not p.exists():
            if required:
                sys.exit(f"Missing {p}. Log in at {LANDING}, download {name}, put it in {DOWNLOAD_DIR}.")
            continue
        got = sha256(p)
        if got != digest or p.stat().st_size != size:
            sys.exit(f"{p}: sha256 {got} / {p.stat().st_size} bytes != Dryad {digest} / {size} bytes")
        print(f"ok {name} sha256 verified")


def inventory(zpath):
    rows = []
    with zipfile.ZipFile(zpath) as z:  # read only; nothing is extracted to disk
        for info in sorted(z.infolist(), key=lambda i: i.filename):
            rows.append({"name": info.filename, "size": info.file_size, "crc": f"{info.CRC:08x}"})
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    out = BUILD_DIR / "zip_inventory.json"
    out.write_text(json.dumps(rows, indent=1) + "\n", encoding="utf-8")
    print(f"wrote {out} ({len(rows)} members)")


def main():
    check_files()
    inventory(DOWNLOAD_DIR / "Suppdata_AmOR.zip")
    sys.exit("Table builder not implemented yet: the zip layout was unseen when this archive was "
             "written. Next step: read README.md and the zip members, then write the parser here. "
             "Since the data are CC0, the files can then be committed and the archive switched to "
             "license_class = open.")


if __name__ == "__main__":
    main()
