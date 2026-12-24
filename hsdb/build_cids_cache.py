#!/usr/bin/env python
"""Build cids_cache.json for hsdb with the offline PubChem bulk resolver (tools/pubchem_bulk.py).

Identifiers: each HSDB record (SourceID) carries PubChem's own link to compound records in
LinkedRecords.CID. That source CID is used ("via": "source_cid") when the record links exactly one
CID. Records linking 0 CIDs (mixtures, polymers, essential oils, ...) or several CIDs (e.g. VITAMIN D2
links 29) stay unresolved (cid null, the linked CIDs kept as candidates): we never pick one.

Verification: every accepted CID must exist in the PubChem bulk files (cids_to_properties); a CID
without properties is set to null. As an independent cross-check the HSDB record name is resolved
against PubChem synonyms (name_crosscheck: agrees / disagrees / no_hit); the name never selects a CID.

Usage: PUBCHEM_BULK_DIR=/home/user/pubchem python hsdb/build_cids_cache.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files in $PUBCHEM_BULK_DIR
RAW = sorted(HERE.glob("hsdb_odor_p*.json")) + sorted(HERE.glob("hsdb_odor_threshold_complete_p*.json"))


def records():
    recs = {}
    for f in RAW:
        for a in json.loads(f.read_text(encoding="utf-8"))["Annotations"]["Annotation"]:
            cids = a.get("LinkedRecords", {}).get("CID", [])
            prev = recs.setdefault(a["SourceID"], (a["Name"], cids))
            assert prev == (a["Name"], cids), f"record {a['SourceID']} differs between headings"
    return recs


def main():
    recs = records()
    names = sorted({n for n, _ in recs.values()})
    hits = resolve(names=names)
    lookups, cross = {}, {}
    for sid in sorted(recs, key=int):
        name, cids = recs[sid]
        key = f"hsdb:{sid}"
        cid = cids[0] if len(cids) == 1 else None
        lookups[key] = {"cid": cid, "via": "source_cid", "candidates": cids, "name": name}
        if cid is not None:
            nc = hits.get(name, {}).get("cids", [])
            cross[key] = {"name": name, "name_candidates": nc[:20],
                          "status": "no_hit" if not nc else ("agrees" if cid in nc else "disagrees")}
    want = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    props = cids_to_properties(want)
    for v in lookups.values():
        if v["cid"] is not None and v["cid"] not in props:
            print(f"WARNING: CID {v['cid']} not in PubChem bulk files; set unresolved")
            v["cid"] = None
            v["note"] = "linked CID absent from PubChem bulk snapshot"
    used = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": SNAPSHOT,
        "lookups": lookups,
        "name_crosscheck": cross,
        "properties": {str(c): props[c] for c in used},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    st = [v["status"] for v in cross.values()]
    print(len(lookups), "records;", len(used), "CIDs;",
          {s: st.count(s) for s in sorted(set(st))})


if __name__ == "__main__":
    main()
