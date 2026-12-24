#!/usr/bin/env python
"""Build cids_cache.json for burns_2023 (QuantumScents) with the offline PubChem bulk resolver.

Run once (needs $PUBCHEM_BULK_DIR with the PubChem FTP bulk files, tools/pubchem_bulk.py, RDKit,
and the verified raw zip, see main.py):
    PUBCHEM_BULK_DIR=~/pubchem python burns_2023/build_cids_cache.py

Identifiers, all as given in the source zip:
- The QuantumScents molecule key (HDF5 group name = xyz file name mol<key>.xyz = xyz title
  "cid=<key>"). The authors built the set from pyrfume-data leffingwell/molecules.csv, so the key
  is a PubChem CID when positive and a pyrfume-leffingwell placeholder ID when negative (35 cases).
- The SMILES (and CAS) of each key in the copy of pyrfume leffingwell stimuli.csv bundled in the
  zip (dataset/leffingwell/stimuli.csv). That SMILES is the structure the authors converted to 3D
  with Open Babel (dataset/converttoxyz.sh), i.e. the structure that was actually computed.
  These CSVs are read only to get identifiers; they are not committed (pyrfume already has them).

Rules:
- Positive key -> cid = key (via "source_cid"), kept only if the CID exists in the PubChem bulk
  files. The SMILES -> InChIKey -> CID candidates are recorded as a cross-check (qc_report.json).
- Negative key -> SMILES -> standard InChIKey (RDKit) -> exact match in CID-InChI-Key. One
  candidate -> that CID (via "smiles"). Several candidates -> kept only if the source CAS selects
  exactly one of them (via "smiles+cas"). Otherwise cid is null. No CID is chosen by hand.
"""
import csv
import io
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
sys.path.insert(0, str(HERE))
import pubchem_bulk  # noqa: E402
from main import open_raw_zip, read_keys  # noqa: E402

PUBCHEM_SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files


def main():
    zf = open_raw_zip()
    keys = read_keys(zf)
    with zf.open("dataset/leffingwell/stimuli.csv") as fh:
        rows = {r["Stimulus"]: r for r in csv.DictReader(io.TextIOWrapper(fh, encoding="utf-8"))}
    smiles = {k: rows[k]["IsomericSMILES"].strip() for k in keys}
    cas = {k: (rows[k].get("cas") or "").strip() for k in keys}
    neg = [k for k in keys if int(k) < 0]
    hits = pubchem_bulk.resolve(cas=sorted({cas[k] for k in neg if cas[k]}),
                                smiles=sorted(set(smiles.values())))
    lookups = {}
    for k in keys:
        h = hits.get(smiles[k], {"cids": [], "via": "smiles_unparseable"})
        cands = list(h.get("cids", []))
        rec = {"smiles": smiles[k]}
        if "inchikey" in h:
            rec["inchikey"] = h["inchikey"]
        if h.get("via") == "smiles_unparseable":
            rec["note"] = "RDKit could not parse the source SMILES"
        if int(k) > 0:
            rec.update(cid=int(k), via="source_cid", candidates=[int(k)], smiles_candidates=cands)
        else:
            rec.update(cid=cands[0] if len(cands) == 1 else None, via="smiles", candidates=cands)
            if cas[k]:
                cas_cands = hits.get(cas[k], {}).get("cids", [])
                rec["second_identifier"] = {"cas": cas[k], "candidates": cas_cands}
                if len(cands) > 1:
                    both = sorted(set(cands) & set(cas_cands))
                    if len(both) == 1:
                        rec["cid"], rec["via"] = both[0], "smiles+cas"
        lookups[k] = rec
    cids = sorted({r["cid"] for r in lookups.values() if r["cid"] is not None})
    props = pubchem_bulk.cids_to_properties(cids)
    for k, r in lookups.items():
        if r["cid"] is not None and r["cid"] not in props:
            r["note"] = "CID not present in the PubChem bulk files (withdrawn?)"
            r["cid"] = None
    cids = [c for c in cids if c in props]
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": PUBCHEM_SNAPSHOT,
        "lookups": lookups,
        "properties": {str(c): props[c] for c in cids},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    n_ok = sum(r["cid"] is not None for r in lookups.values())
    print(f"{len(keys)} keys, {n_ok} with CID, {len(cids)} unique CIDs with properties")


if __name__ == "__main__":
    main()
