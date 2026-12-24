#!/usr/bin/env python
"""Build cids_cache.json for lalis_2024 (M2OR) with the offline PubChem bulk resolver.

Run once from the repository root:
    PUBCHEM_BULK_DIR=~/pubchem python lalis_2024/build_cids_cache.py

Identifiers come only from the source file (M2OR_20230428.csv inside M2OR-v1.0.0.zip):
- InChIKey (M2OR's own standard molecule identifier): every single-molecule key and every
  component key of a space-separated mixture key list.
- canonicalSMILES: the one molecule M2OR identifies by SMILES only (no InChIKey).
- CAS and CID as given in the source rows are also looked up / recorded, but only to
  cross-check (qc) and to break an InChIKey ambiguity; they never override the InChIKey.

Decision rule per InChIKey (STANDARDS.md §5, never guess):
- exactly one PubChem CID has that InChIKey -> that CID (via "inchikey");
- several CIDs -> resolved only by a second source identifier: exactly one candidate equals a
  CID given by the source for that molecule (via "inchikey+source_cid"), else exactly one
  candidate is also a PubChem exact-synonym hit of a CAS given by the source for that molecule
  (via "inchikey+cas"), else exactly one candidate is also an exact PubChem synonym hit of a
  name given by the source for that molecule while no source CAS resolves in PubChem at all
  (via "inchikey+name"); otherwise null;
- none -> null.
"""
import json
import sys
from pathlib import Path


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402
sys.path.insert(0, str(HERE))
from main import read_raw  # noqa: E402  (same checksummed reader as the workflow)

SNAPSHOT = "2026-12-23"  # date the PubChem FTP Compound/Extras bulk files were downloaded


def main():
    d = read_raw()
    keys = d["InChI Key"].str.strip()
    single = sorted({k for k in keys if k and " " not in k})
    comps = sorted({c for k in keys if " " in k for c in k.split()})
    inchikeys = sorted(set(single) | set(comps))
    smiles = sorted({s.strip() for s in d.loc[keys == "", "canonicalSMILES"] if s.strip()})
    cas = sorted({c.strip() for c in d["CAS"] if c.strip()})

    res = pubchem_bulk.resolve(cas=cas, inchikeys=inchikeys, smiles=smiles)
    # source names, only for InChIKeys matching several CIDs (second identifier, never alone)
    amb = {k for k in inchikeys if len(res[k]["cids"]) > 1}
    src_names = {}
    for k, n in zip(keys, d["Name"]):
        if k in amb and n.strip():
            src_names.setdefault(k, set()).add(n.strip())
    names = sorted({n for v in src_names.values() for n in v})
    res_n = pubchem_bulk.resolve(names=names) if names else {}
    # resolve() collapses names differing only in case/whitespace; key results by normalized name
    by_norm = {pubchem_bulk._norm_name(n): r for n, r in res_n.items()}
    name_res = {n: by_norm[pubchem_bulk._norm_name(n)] for n in names}

    # source CIDs given per InChIKey (float strings in the source, e.g. "6549.0")
    src_cid = {}
    for k, c in zip(keys, d["CID"]):
        if k and c.strip():
            src_cid.setdefault(k, set()).add(int(float(c)))

    src_cas = {}
    for k, c in zip(keys, d["CAS"]):
        if k and c.strip():
            src_cas.setdefault(k, set()).add(c.strip())

    lookups = {}
    for k in inchikeys:
        r = res[k]
        cands = r["cids"]
        if len(cands) == 1:
            cid, via = cands[0], "inchikey"
        elif len(cands) > 1:
            hit = sorted(set(cands) & src_cid.get(k, set()))
            cas_hits = set()
            for c in src_cas.get(k, ()):
                cas_hits |= set(res[c]["cids"])
            hit_cas = sorted(set(cands) & cas_hits)
            name_hits = set()
            for n in src_names.get(k, ()):
                name_hits |= set(name_res[n]["cids"])
            hit_name = sorted(set(cands) & name_hits)
            if len(hit) == 1:
                cid, via = hit[0], "inchikey+source_cid"
            elif not hit and len(hit_cas) == 1:
                cid, via = hit_cas[0], "inchikey+cas"
            elif not hit and not cas_hits and len(hit_name) == 1:  # no source CAS evidence at all
                cid, via = hit_name[0], "inchikey+name"
            else:
                cid, via = None, "inchikey"
        else:
            cid, via = None, "inchikey"
        lookups[k] = {"cid": cid, "via": via, "candidates": cands}
    for s in smiles:
        r = res[s]
        cands = r["cids"]
        lookups[s] = {"cid": cands[0] if len(cands) == 1 else None, "via": "smiles",
                      "candidates": cands, "inchikey": r.get("inchikey")}
    # CAS: cross-check only (not used to assign CIDs)
    cas_lookups = {c: {"candidates": res[c]["cids"]} for c in cas}
    name_lookups = {n: {"candidates": name_res[n]["cids"]} for n in names}

    cids = sorted({v["cid"] for v in lookups.values() if v["cid"]})
    props = pubchem_bulk.cids_to_properties(cids)
    out = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": SNAPSHOT,
        "lookups": lookups,
        "cas_crosscheck": cas_lookups,
        "name_lookups_for_ambiguous_inchikeys": name_lookups,
        "properties": {str(c): props[c] for c in cids if c in props},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    n_res = sum(1 for v in lookups.values() if v["cid"])
    print(f"{len(lookups)} identifiers, {n_res} resolved, {len(out['properties'])} with properties")


if __name__ == "__main__":
    main()
