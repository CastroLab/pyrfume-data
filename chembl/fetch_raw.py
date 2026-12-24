#!/usr/bin/env python3
"""Download the raw ChEMBL REST API responses for this archive (run once; network required).

Saves every HTTP response body byte-for-byte under raw/ (not needed by main.py, which reads raw/ only).
Pinned release: the API serves the current ChEMBL release only; this script aborts unless
/status reports chembl_db_version == RELEASE, and status.json is saved with the responses.

Target list (documented query, see manifest extra):
  1. target.json?pref_name__icontains=<q> for q in QUERIES, and target/search.json?q=<q>
     (full-text) for q in SEARCH; responses saved as raw/targets_query_*.json.
  2. Cross-check against the release's chembl_uniprot_mapping.txt (grep for olfactory, odorant,
     trace amine, vomeronasal, pheromone): same 18 targets (raw/chembl_uniprot_mapping.txt).
  3. Kept: SINGLE PROTEIN targets whose pref_name is an olfactory receptor, a trace amine-associated
     receptor, a vomeronasal receptor, an odorant/pheromone-binding protein or an insect
     odorant/ionotropic/gustatory receptor or Orco (TARGETS below). Excluded: the tissue target
     'Olfactory bulb', CNG/HCN channels, amine oxidases, the pheromone-degrading enzyme, taste
     receptors (TAS1R/TAS2R; not olfactory).
"""
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

RELEASE = "ChEMBL_37"
BASE = "https://www.ebi.ac.uk/chembl/api/data/"
RAW = Path(__file__).resolve().parent / "raw"
QUERIES = ["olfactory", "odorant", "trace amine", "vomeronasal", "pheromone", "chemosensory",
           "gustatory", "ionotropic receptor", "coreceptor", "co-receptor", "orco"]
SEARCH = ["olfactory", "odorant", "trace amine", "vomeronasal", "pheromone", "orco"]
TARGETS = [
    "CHEMBL3721312", "CHEMBL4523454", "CHEMBL6067080",                   # human OR5K1, OR51E2, OR10J3
    "CHEMBL3833", "CHEMBL4908", "CHEMBL5857", "CHEMBL1926495",           # TAAR1 rat, mouse, human, macaque
    "CHEMBL2176792", "CHEMBL2176813", "CHEMBL3714046", "CHEMBL3784908",  # TAAR7b mouse/rat, TAAR5 human/mouse
    "CHEMBL4523902", "CHEMBL4523910", "CHEMBL4523911", "CHEMBL4523927",  # human TAAR8, 6, 9, 2
    "CHEMBL2366416", "CHEMBL2366417", "CHEMBL2366418",                   # pea aphid OBP1-3
]
PAGE = 1000
BATCH = 100


def get(path, params):
    url = BASE + path + "?" + urllib.parse.urlencode(params)
    for attempt in range(6):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read()
        except Exception as e:  # transient proxy/server errors
            print("retry", attempt, url, e, file=sys.stderr)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(url)


def save(name, body):
    (RAW / name).write_bytes(body)
    return json.loads(body)


def slug(q):
    return q.replace(" ", "_").replace("-", "_")


def main():
    RAW.mkdir(exist_ok=True)
    st = save("status.json", get("status.json", {}))
    if st["chembl_db_version"] != RELEASE:
        sys.exit(f"API serves {st['chembl_db_version']}, expected {RELEASE}")
    for q in QUERIES:
        save(f"targets_query_name_{slug(q)}.json",
             get("target.json", {"pref_name__icontains": q, "limit": 1000}))
    for q in SEARCH:
        save(f"targets_query_search_{slug(q)}.json", get("target/search.json", {"q": q, "limit": 1000}))
    save("targets.json", get("target.json", {"target_chembl_id__in": ",".join(TARGETS), "limit": 1000}))

    mols, docs, assays = set(), set(), set()
    for t in TARGETS:
        off = 0
        while True:
            d = save(f"activities_{t}_{off:05d}.json",
                     get("activity.json", {"target_chembl_id": t, "order_by": "activity_id",
                                           "limit": PAGE, "offset": off}))
            for a in d["activities"]:
                mols.update(x for x in (a["molecule_chembl_id"], a["parent_molecule_chembl_id"]) if x)
                docs.add(a["document_chembl_id"])
                assays.add(a["assay_chembl_id"])
            off += PAGE
            if off >= d["page_meta"]["total_count"]:
                break
    for name, ids, path, key in [("molecules", mols, "molecule.json", "molecule_chembl_id__in"),
                                 ("documents", docs, "document.json", "document_chembl_id__in"),
                                 ("assays", assays, "assay.json", "assay_chembl_id__in")]:
        ids = sorted(ids, key=lambda s: int(s[6:]))
        for i in range(0, len(ids), BATCH):
            chunk = ids[i:i + BATCH]
            d = save(f"{name}_{i // BATCH:03d}.json",
                     get(path, {key: ",".join(chunk), "limit": BATCH, "order_by": key.replace("__in", "")}))
            assert d["page_meta"]["total_count"] == len(chunk), (name, i)
    st2 = json.loads(get("status.json", {}))
    assert st2["chembl_db_version"] == RELEASE, "release changed during download"


if __name__ == "__main__":
    main()
