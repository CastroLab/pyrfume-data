#!/usr/bin/env python
"""Build cids_cache.json for chen_2025 (MORE-Q-G1) from the xyz geometries in MORE_Q_G1.hdf5.

The source HDF5 gives NO names, SMILES or CIDs for the 102 body-odour-volatilome (BOV)
molecules, only atomic numbers (atNUM) and GFN2-xTB-optimised Cartesian coordinates (atXYZ, Angstrom).
Identities are rebuilt here, once, and frozen in cids_cache.json so that main.py runs offline
without RDKit:

1. xyz -> RDKit molecule (rdDetermineBonds.DetermineBonds, total charge 0; the paper states all
   BOV molecules are neutral closed-shell species containing only H, C, N, O, S).
2. Stereo perceived from the 3D geometry (AssignStereochemistryFrom3D) -> standard InChIKey
   ("inchikey_3d"); the same molecule with all stereo removed -> "inchikey_nostereo".
3. Both keys are looked up in PubChem with tools/pubchem_bulk.py (ONE resolve call) by exact
   standard-InChIKey match.
4. Choice of CID. The paper (Chen et al. 2025, Methods; SI section 1) says the 102 molecules are the
   intersection, BY PUBCHEM CID, of the Drabinska et al. 2021 skin volatilome and the 480 molecules
   of Keller & Vosshall 2016, and that geometries were generated from those PubChem records. The
   Keller 2016 CID list (pyrfume archive keller_2016/molecules.csv, which reproduces Keller's
   supplementary table) is therefore used as the second identifier that disambiguates between the
   3D-stereo CID and the stereo-unspecified CID:
     - exactly one candidate CID (union of the two lookups) is in the Keller 2016 set -> that CID;
     - no candidate in the Keller set, the geometry has no stereo element and the InChIKey matches
       exactly one CID -> that CID (flagged, rule "inchikey_unique_not_in_keller");
     - otherwise -> null (unresolved). No CID is ever hand-picked.
   For molecules whose geometry contains a stereocentre / stereo double bond but whose Keller CID is
   stereo-unspecified, the conformer computed by the authors is one arbitrary stereoisomer of that
   record (as PubChem 3D conformers are); stimuli.csv keeps the 3D-perceived SMILES/InChIKey.
5. ONE cids_to_properties call for all candidate CIDs.

Run (needs rdkit, h5py and PUBCHEM_BULK_DIR with the PubChem bulk files):
    PUBCHEM_BULK_DIR=/home/user/pubchem python chen_2025/build_cids_cache.py
"""
import datetime as dt
import json
import os
import sys
from pathlib import Path

import h5py
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdDetermineBonds, rdMolDescriptors

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(REPO / "tools"))
import pubchem_bulk  # noqa: E402

RDLogger.DisableLog("rdApp.*")
H5 = HERE / "MORE_Q_G1.hdf5"
KELLER = REPO / "keller_2016" / "molecules.csv"
PT = Chem.GetPeriodicTable()


def om_sort_key(name):
    return int(name.split("_")[0])


def identity_from_xyz(atnum, xyz):
    block = f"{len(atnum)}\n\n" + "\n".join(
        f"{PT.GetElementSymbol(int(z))} {x:.6f} {y:.6f} {w:.6f}" for z, (x, y, w) in zip(atnum, xyz))
    mol = Chem.MolFromXYZBlock(block)
    rdDetermineBonds.DetermineBonds(mol, charge=0)
    Chem.AssignStereochemistryFrom3D(mol)
    heavy = Chem.RemoveHs(mol)
    flat = Chem.Mol(heavy)
    flat.RemoveAllConformers()
    Chem.RemoveStereochemistry(flat)
    return {
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "smiles_3d": Chem.MolToSmiles(heavy),
        "inchikey_3d": Chem.MolToInchiKey(mol),
        "smiles_nostereo": Chem.MolToSmiles(flat),
        "inchikey_nostereo": Chem.MolToInchiKey(flat),
    }


def main():
    derived = {}
    with h5py.File(H5, "r") as f:
        for om in sorted(f["OM"], key=om_sort_key):
            g = f["OM"][om]
            derived[om] = identity_from_xyz(g["atNUM"][()], g["atXYZ"][()])

    keller = set(pd.read_csv(KELLER)["CID"].astype(int))
    keys = sorted({d[k] for d in derived.values() for k in ("inchikey_3d", "inchikey_nostereo")})
    hits = pubchem_bulk.resolve(inchikeys=keys)  # ONE batched lookup

    lookups = {k: {"cid": (hits[k]["cids"][0] if len(hits[k]["cids"]) == 1 else None),
                   "via": "inchikey", "candidates": hits[k]["cids"]} for k in keys}

    assignments = {}
    for om, d in derived.items():
        c3d = lookups[d["inchikey_3d"]]["candidates"]
        cflat = lookups[d["inchikey_nostereo"]]["candidates"]
        cands = sorted(set(c3d) | set(cflat))
        in_keller = [c for c in cands if c in keller]
        has_stereo = d["inchikey_3d"] != d["inchikey_nostereo"]
        if len(in_keller) == 1:
            cid, rule = in_keller[0], ("inchikey_3d" if in_keller[0] in c3d else "inchikey_nostereo") + "+keller_2016"
        elif not in_keller and not has_stereo and len(c3d) == 1:
            cid, rule = c3d[0], "inchikey_unique_not_in_keller"
        else:
            cid, rule = None, ("ambiguous_in_keller" if in_keller else "no_unique_match")
        assignments[om] = {"cid": cid, "rule": rule, "candidates": cands, "candidates_in_keller_2016": in_keller}

    cids = sorted({c for a in assignments.values() for c in a["candidates"]})
    props = pubchem_bulk.cids_to_properties(cids)  # ONE batched lookup

    snap = dt.date.fromtimestamp(os.path.getmtime(Path(pubchem_bulk.BULK_DIR) / "CID-InChI-Key.gz")).isoformat()
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": snap,
        "identifier_note": ("Source gives geometries only; identifiers are standard InChIKeys computed with "
                            f"RDKit {Chem.rdBase.rdkitVersion} from atNUM/atXYZ (see build_cids_cache.py)."),
        "derived_identifiers": derived,
        "assignments": assignments,
        "lookups": lookups,
        "properties": {str(c): props[c] for c in sorted(props)},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True) + "\n")
    n = sum(a["cid"] is not None for a in assignments.values())
    print(f"resolved {n}/{len(assignments)}")
    for om, a in assignments.items():
        if a["cid"] is None or a["rule"] != "inchikey_nostereo+keller_2016" and a["rule"] != "inchikey_3d+keller_2016":
            print(om, derived[om]["smiles_3d"], a)


if __name__ == "__main__":
    main()
