#!/usr/bin/env python
"""Build cids_cache.json for carey_2010 with the offline PubChem bulk resolver (tools/pubchem_bulk.py).

Run once from the repo root with PUBCHEM_BULK_DIR set and the raw files present:
    python carey_2010/build_cids_cache.py
One `resolve` call and one `cids_to_properties` call (STANDARDS §5).

Identifiers: the CAS numbers printed in Supplementary Table 1 (primary; one printed CAS corrected, see
main.CAS_FIX) and the printed odourant names of Supp. Tables 1 and 2 (cross-check only). Diluent
controls of Supp. Table 2 have no printed CAS and are looked up by name ("water", "ethanol").

Rule per CAS: exactly one CID -> that CID. Several CIDs -> keep the single CID that a printed name
also matches; otherwise null (never pick one). Name lookups never assign a CID on their own, except
for the two diluents, whose name lookup must be unambiguous.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
sys.path.insert(0, str(HERE))

import main  # noqa: E402
from pubchem_bulk import cids_to_properties, resolve  # noqa: E402

SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files in $PUBCHEM_BULK_DIR
DILUENT_QUERY = {"H2O": "water", "100% ethanol": "ethanol"}


def name_queries(row):
    """Printed names as PubChem-style queries (hyphens of Supp. Table 2 names are word separators)."""
    q = {row["name"], row["name"].replace("-", " ")}
    if row.get("name_supp_table1"):
        q.add(row["name_supp_table1"])
    return sorted(x for x in q if x)


def main_():
    main.fetch_raw()
    _, stim_names, *_ = main.read_table2()
    rows = main.stimuli_table(stim_names, main.read_table1())

    cas_q, name_q = [], []
    for r in rows:
        if r["stimulus_type"] == "odourant" and r["CAS"]:
            cas_q.append(r["CAS"])
            name_q += name_queries(r)
    mix_cas = [c for c, _ in main.MIXTURE_3M2H["components"]]
    cas_q += mix_cas
    name_q += sorted(set(DILUENT_QUERY.values()))
    hits = resolve(names=sorted(set(name_q)), cas=sorted(set(cas_q)))

    lookups, all_cids = {}, set()
    for r in rows:
        if r["stimulus_type"] != "odourant" or not r["CAS"]:
            continue
        hc = hits[r["CAS"]]
        names = name_queries(r)
        name_cids = sorted({c for n in names for c in hits[n]["cids"]})
        all_cids.update(hc["cids"])
        all_cids.update(name_cids)
        if len(hc["cids"]) == 1:
            cid, via = hc["cids"][0], "cas"
        else:
            both = sorted(set(hc["cids"]) & set(name_cids))
            cid, via = (both[0], "cas+name") if len(both) == 1 else (None, "cas")
        lookups[r["CAS"]] = {"cid": cid, "via": via, "candidates": hc["cids"], "printed_name": r["name"],
                             "name_queries": names, "name_candidates": name_cids,
                             "name_agrees": cid is not None and cid in name_cids}
    for cas, label in main.MIXTURE_3M2H["components"]:
        hc = hits[cas]
        all_cids.update(hc["cids"])
        lookups[cas] = {"cid": hc["cids"][0] if len(hc["cids"]) == 1 else None, "via": "cas",
                        "candidates": hc["cids"], "printed_name": label}
    for dil, q in DILUENT_QUERY.items():
        hn = hits[q]
        all_cids.update(hn["cids"])
        lookups["diluent:" + dil] = {"cid": hn["cids"][0] if len(hn["cids"]) == 1 else None, "via": "name",
                                     "candidates": hn["cids"], "query": q}

    props = cids_to_properties(sorted(all_cids))
    used = sorted({v["cid"] for v in lookups.values() if v["cid"] is not None})
    cache = {"resolver": "pubchem_bulk", "pubchem_snapshot": SNAPSHOT,
             "lookups": dict(sorted(lookups.items())),
             "properties": {str(c): props[c] for c in used},
             "candidate_properties": {str(c): props[c] for c in sorted(all_cids) if c in props and c not in used}}
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, ensure_ascii=False, sort_keys=True) + "\n")


if __name__ == "__main__":
    main_()
