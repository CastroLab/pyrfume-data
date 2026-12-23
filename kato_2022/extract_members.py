#!/usr/bin/env python
"""Extract the small members of the Kato et al. (2022) Zenodo archive that main.py needs.

The Zenodo record 6387085 holds one 43.6 GB zip (Kato_et_al.zip, md5
8b32e500bc6331d5c32f331044778a95). Downloading it whole is impractical, so this script uses
HTTP range requests (the `remotezip` package) to pull only the members listed below (~0.4 MB in
total) into ./raw/, preserving their paths inside the zip. zipfile verifies each member's CRC-32
from the zip's central directory on extraction. Afterwards the sha256 of every extracted file is
compared with the values frozen in raw_sha256.json (committed), so a changed upstream file fails
loudly.

Run once (needs network + `pip install remotezip`); main.py itself works offline from ./raw/.
    python extract_members.py            # extract missing members and verify
    python extract_members.py --freeze   # (maintainer) rewrite raw_sha256.json
"""
import hashlib
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RAW = HERE / "raw"
SHA_FILE = HERE / "raw_sha256.json"
URL = "https://zenodo.org/api/records/6387085/files/Kato_et_al.zip/content"

# Members used (regexes on the path inside the zip). Nothing else is extracted.
PATTERNS = [
    r"^Kato_et_al/README\.txt$",
    r"^Kato_et_al/RawData/KM\d\d_s\d\d_\d\d\.txt$",                  # per-run trial logs (220)
    r"^Kato_et_al/ProcData/Perception/RawData/[a-z_A-Z]+\.mat$",      # perceptual ratings (7)
    r"^Kato_et_al/Analysis/Decoding/pairwise_(subjectwise|crosssubject)/GroupAccs\.mat$",
    r"^Kato_et_al/Analysis/Decoding/multiclass_(subjectwise|crosssubject)/GroupConfmat\.mat$",
    r"^Kato_et_al/Script/Function/decoding/(DecodingFormat|concat_timepoint|DecodingDownsample)\.m$",
    r"^Kato_et_al/Script/Function/Preprocessing/(save_prepdata|main_processing)\.m$",
    r"^Kato_et_al/Script/(Figure2_decoding|FigureS5_multiclass_decoding)\.m$",
]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def wanted(name):
    return any(re.search(p, name) for p in PATTERNS)


def extract():
    import remotezip  # only needed here
    with remotezip.RemoteZip(URL) as z:
        members = [i for i in z.infolist() if not i.is_dir() and wanted(i.filename)]
        for info in members:
            dest = RAW / info.filename
            if not dest.exists():
                z.extract(info, RAW)
    return sorted(m.filename for m in members)


def main():
    freeze = "--freeze" in sys.argv
    missing = not SHA_FILE.exists() or any(
        not (RAW / n).exists() for n in json.loads(SHA_FILE.read_text()))
    if missing or freeze:
        names = extract()
    else:
        names = sorted(json.loads(SHA_FILE.read_text()))
    sums = {n: sha256(RAW / n) for n in names}
    if freeze:
        SHA_FILE.write_text(json.dumps(sums, indent=1, sort_keys=True) + "\n")
        print(f"froze {len(sums)} sha256 values")
        return
    frozen = json.loads(SHA_FILE.read_text())
    bad = [n for n in frozen if sums.get(n) != frozen[n]]
    if bad or set(frozen) != set(sums):
        sys.exit(f"sha256 mismatch for {bad or sorted(set(frozen) ^ set(sums))}")
    print(f"ok: {len(sums)} members verified")


if __name__ == "__main__":
    main()
