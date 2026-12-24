#!/usr/bin/env python
"""Build cids_cache.json for hu_2020 with the offline PubChem resolver (tools/pubchem_bulk.py).

Run once (needs $PUBCHEM_BULK_DIR with the md5-verified PubChem FTP bulk files):
    PUBCHEM_BULK_DIR=~/pubchem python hu_2020/build_cids_cache.py
main.py then runs offline from the frozen cache.

Source identifiers (Hu et al. 2020, eNeuro, Fig. 2A and Abstract): the two odorants are given by
name only (no CAS) and drawn as structures in Fig. 2A.
- "acetophenone"                            -> name lookup
- "2,5-dihydro-2,4,5-trimethylthiazoline"   -> name lookup (exact text of Fig. 2A / Abstract)
Each name lookup is confirmed by a second source identifier: the structure drawn in Fig. 2A,
transcribed below as SMILES (no stereo is drawn) and compared by InChIKey (RDKit, offline) with
the SMILES of the CID found by name. A CID is kept only if the lookup is unambiguous AND the
structure confirms it; otherwise it is null (never hand-picked).
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tools"))
import pubchem_bulk  # noqa: E402

from rdkit import Chem  # noqa: E402

# Bulk files (CID-*.gz) downloaded from ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras/ on this date
PUBCHEM_SNAPSHOT = "2026-12-23"

# name as given in the source -> SMILES transcribed from the structure drawn in Fig. 2A
SOURCE = {
    "acetophenone": "CC(=O)c1ccccc1",
    # Fig. 2A draws a 5-ring S1-C2(CH3)=N3-C4H(CH3)-C5H(CH3)-S1 (C=N between the S- and N-bound
    # carbon), i.e. 2,4,5-trimethyl-4,5-dihydrothiazole (2-thiazoline). See manifest `extra`.
    "2,5-dihydro-2,4,5-trimethylthiazoline": "CC1=NC(C)C(C)S1",
}


def inchikey(smi):
    return Chem.MolToInchiKey(Chem.MolFromSmiles(smi))


def main():
    hits = pubchem_bulk.resolve(names=list(SOURCE))
    lookups = {}
    for name, fig_smiles in SOURCE.items():
        h = hits[name]
        lookups[name] = {"cid": None, "via": "name", "candidates": h["cids"],
                         "figure_smiles": fig_smiles, "figure_inchikey": inchikey(fig_smiles)}
    cands = sorted({c for v in lookups.values() for c in v["candidates"]})
    props = pubchem_bulk.cids_to_properties(cands)
    for name, rec in lookups.items():
        if len(rec["candidates"]) != 1:
            rec["note"] = "no unique name match; left unresolved"
            continue
        cid = rec["candidates"][0]
        pk = inchikey(props[cid]["IsomericSMILES"])
        rec["pubchem_inchikey"] = pk
        if pk == rec["figure_inchikey"]:
            rec["cid"] = cid
            rec["note"] = "unique name match confirmed by InChIKey of structure drawn in Fig. 2A"
        else:
            rec["note"] = "name match contradicts Fig. 2A structure; left unresolved"
    used = sorted({r["cid"] for r in lookups.values() if r["cid"]})
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": PUBCHEM_SNAPSHOT,
        "lookups": lookups,
        "properties": {str(c): props[c] for c in used},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    print(json.dumps(lookups, indent=1))


if __name__ == "__main__":
    main()
