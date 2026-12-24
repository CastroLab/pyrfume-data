#!/usr/bin/env python
"""Build cids_cache.json for joussain_2013 with the offline PubChem resolver (tools/pubchem_bulk.py).

    PUBCHEM_BULK_DIR=/home/user/pubchem python joussain_2013/build_cids_cache.py

Identifiers: the CAS numbers printed in the paper (odorants.py). Rule (STANDARDS.md §5): the CAS lookup
must return exactly one CID; otherwise null. The printed names are not used to choose (several are
non-standard spellings, e.g. 'Heptanol1', 'Carvone-l'); they are recorded for review only.
"""
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
sys.path.insert(0, str(HERE))
import pubchem_bulk  # noqa: E402
from odorants import ODORANTS  # noqa: E402


def main():
    cas = [v[1] for v in ODORANTS.values()]
    hits = pubchem_bulk.resolve(cas=cas)  # ONE resolve call
    lookups, chosen = {}, set()
    for code, (name, c, _) in ODORANTS.items():
        cands = hits.get(c, {"cids": []})["cids"]
        cid = cands[0] if len(cands) == 1 else None
        lookups[c] = {"cid": cid, "via": "cas", "candidates": cands, "name_in_paper": name, "code": code,
                      "note": "unique CAS hit" if cid else ("ambiguous" if cands else "not found")}
        if cid is not None:
            chosen.add(cid)
    props = pubchem_bulk.cids_to_properties(sorted(chosen))  # ONE properties call
    snapshot = Path(os.environ.get("PUBCHEM_BULK_DIR", "~/pubchem")).expanduser() / "snapshot_date"
    cache = {"resolver": "pubchem_bulk", "pubchem_snapshot": snapshot.read_text().strip()[:10],
             "lookups": dict(sorted(lookups.items())), "properties": {str(k): props[k] for k in sorted(chosen)}}
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    for c, v in lookups.items():
        print(v["code"], c, v["cid"], v["candidates"], props.get(v["cid"], {}).get("name"))


if __name__ == "__main__":
    main()
