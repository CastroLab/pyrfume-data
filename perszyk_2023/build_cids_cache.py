#!/usr/bin/env python
"""Build cids_cache.json for perszyk_2023 with the offline PubChem resolver (tools/pubchem_bulk.py).

Run once:  PUBCHEM_BULK_DIR=/home/user/pubchem python perszyk_2023/build_cids_cache.py
main.py then reads the cache only (no network).

Only one stimulus names a compound: the rose odour, "phenylethyl alcohol white extra"
(International Flavors and Fragrances #001059147; dataset README). "white extra" is IFF's
grade name, so the lookup uses the compound name "phenylethyl alcohol" and must be unique
(STANDARDS.md §5: ambiguous -> null, never guess). The cookie odour ("cookie dough", IFF
#10610208) is a proprietary flavour with no stated composition and is not looked up.
"""
import json
import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402

NAMES = ["phenylethyl alcohol"]


def main():
    hits = pubchem_bulk.resolve(names=NAMES)  # one batched call
    cand = sorted({c for h in hits.values() for c in h["cids"]})
    props = pubchem_bulk.cids_to_properties(cand)  # one batched call
    lookups, chosen = {}, set()
    for n in NAMES:
        h = hits[n]
        cid = h["cids"][0] if len(h["cids"]) == 1 else None
        lookups[n] = {"cid": cid, "via": "name", "candidates": h["cids"],
                      "note": "" if cid else ("ambiguous" if h["cids"] else "not found")}
        if cid is not None:
            chosen.add(cid)
    snapshot = Path(os.environ.get("PUBCHEM_BULK_DIR", "~/pubchem")).expanduser() / "snapshot_date"
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": snapshot.read_text().strip()[:10],
        "lookups": lookups,
        "properties": {str(k): props[k] for k in sorted(chosen)},
        "candidate_properties": {str(k): props[k] for k in cand},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    print(json.dumps(lookups, indent=1))


if __name__ == "__main__":
    main()
