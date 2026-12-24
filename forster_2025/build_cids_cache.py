#!/usr/bin/env python
"""Build cids_cache.json for forster_2025 with the offline PubChem resolver (tools/pubchem_bulk.py).

Run once from the repository root with PUBCHEM_BULK_DIR set:
    python forster_2025/build_cids_cache.py

Identifiers: the CAS numbers of the Sniffin' Sticks pen components in Supplementary Data 14.
Rule (STANDARDS.md section 5): a CAS that maps to exactly one CID is accepted ("cas"). A CAS that maps
to several CIDs is accepted only if the source's own name/synonyms for that row narrow the set to
exactly one ("cas+name"); otherwise the CID is null. Rows without a CAS stay unresolved. No CID is
chosen by hand.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
sys.path.insert(0, str(HERE))

from pubchem_bulk import cids_to_properties, resolve  # noqa: E402
import main as wf  # noqa: E402

SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files in $PUBCHEM_BULK_DIR


def row_names(r):
    names = [r["name"]] + [s.strip() for s in r["synonyms"].split(";")]
    return [n for n in names if n and not n.startswith("[")]


def main():
    comp = wf.sd14_components()
    comp = comp[~comp["is_note"] & (comp["CAS"] != "")]
    cas = sorted(set(comp["CAS"]))
    names = sorted({n for _, r in comp.iterrows() for n in row_names(r)})
    hits = resolve(names=names, cas=cas)
    # resolve() matches case-insensitively and keys its output by one spelling per normalised name.
    by_norm = {" ".join(k.lower().split()): v for k, v in hits.items()}

    def cids_of(n):
        return by_norm[" ".join(n.lower().split())]["cids"]

    lookups = {}
    for c in cas:
        cand = cids_of(c)
        rows = comp[comp["CAS"] == c]
        name_cids = sorted({x for _, r in rows.iterrows() for n in row_names(r) for x in cids_of(n)})
        entry = {"cid": None, "via": "cas", "candidates": cand}
        if len(cand) == 1:
            entry["cid"] = cand[0]
        elif len(cand) > 1:
            inter = sorted(set(cand) & set(name_cids))
            entry["via"] = "cas+name"
            entry["name_candidates"] = name_cids
            if len(inter) == 1:
                entry["cid"] = inter[0]
        # Agreement check (recorded, not used to choose): does a source name hit the CAS CID?
        entry["name_agrees"] = bool(entry["cid"] is not None and entry["cid"] in name_cids)
        entry["source_names"] = sorted({n for _, r in rows.iterrows() for n in row_names(r)})
        lookups[c] = entry

    cids = sorted({e["cid"] for e in lookups.values() if e["cid"] is not None})
    props = cids_to_properties(cids)
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": SNAPSHOT,
        "lookups": dict(sorted(lookups.items())),
        "properties": {str(c): props[c] for c in cids},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n",
                                          encoding="utf-8")
    for c, e in sorted(lookups.items()):
        print(c, e["cid"], e["via"], len(e["candidates"]), "agree" if e["name_agrees"] else "NO-NAME-MATCH",
              e["source_names"][:2])


if __name__ == "__main__":
    main()
