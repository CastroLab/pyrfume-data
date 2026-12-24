#!/usr/bin/env python
"""Build cids_cache.json for villiere_2019 (run once; main.py then runs offline).

Identifiers: every CAS RN given by the source (List_VOC, List_GC-MS-O and the GC-MS-O sheet zone
keys), normalised and check-digit-validated by main.normalize_cas, plus every compound name the
source gives for that CAS (used only to confirm or disambiguate). One resolve call and one
properties call against the PubChem FTP bulk files (tools/pubchem_bulk.py).

Rule per CAS:
- CAS matches exactly one CID -> that CID (via "cas"); the source name(s) are looked up too and
  recorded, and agreement is reported (name_confirms).
- CAS matches several CIDs -> the CID shared with the source name lookup, if exactly one; else null.
- CAS matches no CID -> the source name lookup, if it gives exactly one CID (via "name"); else null.
Never hand-picked. Requires PUBCHEM_BULK_DIR.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE))
sys.path.insert(1, str(HERE.parent / "tools"))
from main import compound_identifiers  # noqa: E402

SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files used


def main():
    from pubchem_bulk import cids_to_properties, resolve

    ident = compound_identifiers()
    names = sorted({n for v in ident.values() for n in v})
    hits = resolve(names=names, cas=list(ident))  # the single resolve call

    lookups = {}
    for cas, nms in ident.items():
        cc = hits.get(cas, {"cids": []})["cids"]
        nc = sorted({c for n in nms for c in hits.get(n, {"cids": []})["cids"]})
        per_name = {n: hits.get(n, {"cids": []})["cids"] for n in nms}
        cid, via, note = None, "cas", ""
        if len(cc) == 1:
            cid = cc[0]
            note = ("source name confirms CAS CID" if cid in nc else
                    "source name not a PubChem synonym of this CID" if nms else "no source name")
        elif len(cc) > 1:
            common = sorted(set(cc) & set(nc))
            if len(common) == 1:
                cid, note = common[0], "CAS ambiguous; resolved by source name (second identifier)"
            else:
                note = "CAS ambiguous and not resolved by name; left unresolved"
        else:
            if len(nc) == 1:
                cid, via, note = nc[0], "name", "CAS not a PubChem synonym; unique source-name match"
            else:
                note = "CAS not found and name lookup not unique; left unresolved"
        lookups[cas] = {"cid": cid, "via": via, "candidates": cc, "names": nms,
                        "name_candidates": per_name, "note": note}

    cids = sorted({v["cid"] for v in lookups.values() if v["cid"]})
    props = cids_to_properties(cids)  # the single properties call
    missing = [c for c in cids if c not in props]
    cache = {"resolver": "pubchem_bulk", "pubchem_snapshot": SNAPSHOT, "lookups": lookups,
             "properties": {str(c): props[c] for c in cids if c in props}}
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n",
                                          encoding="utf-8")
    for cas, v in lookups.items():
        p = props.get(v["cid"], {})
        print(f"{cas:12s} cid={v['cid']} cas_cand={v['candidates']} names={v['names']} "
              f"name_cand={v['name_candidates']} -> {p.get('name')} | {v['note']}")
    if missing:
        sys.exit(f"no properties for CIDs {missing}")


if __name__ == "__main__":
    main()
