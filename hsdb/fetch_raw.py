#!/usr/bin/env python
"""Download the HSDB 'Odor' and 'Odor Threshold (Complete)' annotations from PubChem PUG-View.

Run once by the curator (network); main.py never calls this. For every page it:
  1. downloads the exact JSON response and saves it to ORIG_DIR (default /home/user/raw/hsdb),
  2. records url, sha256, size, retrieval time and per-source annotation counts in download_log.json,
  3. writes a filtered copy (only annotations with SourceName == "Hazardous Substances Data Bank (HSDB)")
     into this archive as hsdb_<heading>_p<N>.json.

Why filter: the PUG-View heading pages also carry annotations from other PubChem sources whose
terms do not allow redistribution (Odor: 2 "Pertti (Bert) Hakkinen's Toxicology and Other Annotations"
rows without a license, 1 U.S. Chemical Safety Board row "All Rights Reserved"). Only the HSDB rows
(US-government work, NLM) are committed. The filter keeps each HSDB annotation object unchanged.

Why "Odor Threshold (Complete)" and not "Odor Threshold": the plain heading shows at most the first
few statements of each HSDB record and, for 14 records, ends with a pointer ("For more Odor Threshold
(Complete) data for ... please visit the HSDB record page"). The "(Complete)" heading holds every
statement (848 vs 807 incl. 14 pointers; verified to be a strict superset on 2026-12-24).

Usage: python fetch_raw.py [ORIG_DIR]
"""
import datetime as dt
import hashlib
import json
import sys
import urllib.parse
import urllib.request
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/annotations/heading/{}/JSON?page={}"
HEADINGS = {"odor": "Odor", "odor_threshold_complete": "Odor Threshold (Complete)"}
HSDB = "Hazardous Substances Data Bank (HSDB)"


def get(url):
    with urllib.request.urlopen(url, timeout=120) as r:
        return r.read()


def main():
    orig_dir = Path(sys.argv[1] if len(sys.argv) > 1 else "/home/user/raw/hsdb")
    orig_dir.mkdir(parents=True, exist_ok=True)
    log = {"retrieved_by": "fetch_raw.py", "filter": f"SourceName == {HSDB!r}", "pages": []}
    for key, heading in HEADINGS.items():
        page, total = 1, 1
        while page <= total:
            url = BASE.format(urllib.parse.quote(heading), page)
            raw = get(url)
            when = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
            orig = orig_dir / f"orig_{key}_p{page}.json"
            orig.write_bytes(raw)
            doc = json.loads(raw)
            ann = doc["Annotations"]
            total = int(ann["TotalPages"])
            by_src = Counter(a["SourceName"] for a in ann["Annotation"])
            ann["Annotation"] = [a for a in ann["Annotation"] if a["SourceName"] == HSDB]
            out = HERE / f"hsdb_{key}_p{page}.json"
            out.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
            log["pages"].append({
                "heading": heading, "page": page, "total_pages": total, "url": url,
                "retrieved_at": when, "original_sha256": hashlib.sha256(raw).hexdigest(),
                "original_size_bytes": len(raw), "annotations_by_source": dict(sorted(by_src.items())),
                "committed_file": out.name, "committed_annotations": len(ann["Annotation"]),
                "committed_sha256": hashlib.sha256(out.read_bytes()).hexdigest(),
            })
            print(url, dict(by_src))
            page += 1
    (HERE / "download_log.json").write_text(json.dumps(log, indent=1) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
