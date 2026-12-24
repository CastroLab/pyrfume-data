#!/usr/bin/env python
"""Build cids_cache.json for comte_2026 (run once; main.py then runs offline).

Identifiers given by the source are lepidopteran pheromone abbreviations, e.g. "(Z,E)-9,11-14:OAc"
= (9Z,11E)-tetradeca-9,11-dien-1-yl acetate. This script converts each abbreviation to an isomeric
SMILES with a fixed, rule-based parser (chain length, double-bond positions and geometry, functional
group; carbon 1 carries the functional group), checks the parsed geometry with RDKit, and resolves
the SMILES by exact standard InChIKey match against PubChem's bulk files (tools/pubchem_bulk.py).

A CID is accepted only if the InChIKey matches exactly one CID. The CAS number from the panel table
of Li et al. 2023 (panel.py) is looked up in the same call as an independent check and recorded.
If the CAS synonym sits on a different CID, that CID's structure is compared: same constitution
(InChIKey first block) with other/unspecified geometry -> the stereo-specific structure CID is kept
(STANDARDS 5); CAS only on a multi-component record and the full-name lookup gives exactly the
structure CID -> structure CID kept; otherwise unresolved. Never hand-picked. Requires rdkit and
PUBCHEM_BULK_DIR.

Usage: python build_cids_cache.py   (from anywhere; repo tools/ is found relative to this file)
"""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True  # keep the archive directory free of __pycache__
sys.path.insert(0, str(HERE))
sys.path.insert(1, str(HERE.parent / "tools"))
from panel import CONTROLS, PANEL  # noqa: E402

SNAPSHOT = "2026-12-23"  # download date of the PubChem FTP bulk files used
ABBR_RE = re.compile(r"^(?:\((?P<geo>[EZ](?:,[EZ])*)\)-)?(?:(?P<pos>\d+(?:,\d+)*)-)?(?P<n>\d+):(?P<grp>OAc|OH|Al)$")


def abbr_to_smiles(abbr):
    """'(Z,E)-9,11-14:OAc' -> isomeric SMILES. Positions count from C1 (the carbon bearing O)."""
    m = ABBR_RE.match(abbr)
    if not m:
        raise ValueError(f"cannot parse {abbr!r}")
    n = int(m["n"])
    pos = [int(p) for p in m["pos"].split(",")] if m["pos"] else []
    geo = m["geo"].split(",") if m["geo"] else [None] * len(pos)
    if len(geo) != len(pos):
        raise ValueError(f"{abbr!r}: {len(pos)} double bonds but {len(geo)} geometry labels")
    double = {p: g for p, g in zip(pos, geo)}  # bond p joins C(p) and C(p+1)
    if pos and max(pos) >= n:
        raise ValueError(f"{abbr!r}: double bond beyond chain end")
    # Directional marks on the single bonds next to stereo double bonds: '/' or '\\'.
    # For C(p)=C(p+1): marks on bond p-1 and bond p+1; same mark = E (trans), different = Z (cis).
    mark = {}
    for p in sorted(double):
        g = double[p]
        if g is None:
            continue
        before = mark.setdefault(p - 1, "/")
        same = g == "E"
        mark[p + 1] = before if same else ("\\" if before == "/" else "/")
    prefix = {"OAc": "CC(=O)O", "OH": "O", "Al": "O="}[m["grp"]]
    s = prefix
    if 0 in mark:  # bond between the O / O= prefix and C1 (only for a 1,2-double bond; unused here)
        s += mark[0]
    s += "C"
    for b in range(1, n):
        s += "=" if b in double else mark.get(b, "")
        s += "C"
    return s, double, m["grp"], n


def check_geometry(smiles, double, n):
    """Confirm with RDKit that each double bond has the parsed E/Z (chain carbons outrank H)."""
    from rdkit import Chem
    mol = Chem.MolFromSmiles(smiles)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    # Chain atoms: the longest carbon path; map C1..Cn by walking from the O-bearing carbon.
    carbons = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == "C"]
    got = {}
    for bond in mol.GetBonds():
        if bond.GetBondType() == Chem.BondType.DOUBLE and {bond.GetBeginAtom().GetSymbol(), bond.GetEndAtom().GetSymbol()} == {"C"}:
            st = bond.GetStereo()
            got[bond.GetIdx()] = {Chem.BondStereo.STEREOE: "E", Chem.BondStereo.STEREOZ: "Z"}.get(st)
    want = sorted(g for g in double.values())
    have = sorted(got.values(), key=lambda x: (x is None, x))
    want = sorted(want, key=lambda x: (x is None, x))
    if want != have:
        raise AssertionError(f"{smiles}: parsed geometry {want} but RDKit sees {have}")
    return len(carbons)


def main():
    from rdkit import Chem
    from pubchem_bulk import cids_to_properties, resolve

    entries = {}  # source identifier -> info
    for code, ent in list(PANEL.items()) + list(CONTROLS.items()):
        if code == "blank":
            continue
        ident = ent.get("abbr", code)
        if "smiles" in ent:
            smi = ent["smiles"]
        else:
            smi, double, grp, n = abbr_to_smiles(ent.get("short", ent.get("abbr")))
            check_geometry(smi, double, n)
        can = Chem.MolToSmiles(Chem.MolFromSmiles(smi))
        entries[ident] = {"code": code, "smiles": smi, "canonical": can,
                          "inchikey": Chem.MolToInchiKey(Chem.MolFromSmiles(smi)),
                          "cas": ent.get("cas", ""), "full": ent.get("full", "")}

    smiles = [e["smiles"] for e in entries.values()]
    cas = [e["cas"] for e in entries.values() if e["cas"]]
    names = [e["full"] for e in entries.values() if e["full"]]
    hits = resolve(names=names, cas=cas, smiles=smiles)  # the single resolve call

    # Pass 1: structure lookups; collect CAS-candidate CIDs that disagree with the structure CID.
    pending, extra_cids = {}, set()
    for ident, e in sorted(entries.items()):
        h = hits.get(e["smiles"], {"cids": []})
        hc = hits.get(e["cas"], {"cids": []}) if e["cas"] else {"cids": []}
        hn = hits.get(e["full"], {"cids": []}) if e["full"] else {"cids": []}
        pending[ident] = (e, h["cids"], hc["cids"], hn["cids"])
        if len(h["cids"]) == 1 and hc["cids"] and h["cids"][0] not in hc["cids"]:
            extra_cids.update(hc["cids"])
    accepted = {c for _, s, _, _ in pending.values() if len(s) == 1 for c in s}
    props = cids_to_properties(sorted(accepted | extra_cids))  # the single properties call

    def skeleton(cid):
        """InChIKey first block (constitution, no stereo) of a CID, from its PubChem SMILES."""
        p = props.get(cid)
        return Chem.MolToInchiKey(Chem.MolFromSmiles(p["IsomericSMILES"]))[:14] if p else None

    lookups = {}
    for ident, (e, sc, cc, nc) in pending.items():
        cid, note, cas_info = None, "", {}
        if len(sc) == 1:
            s = sc[0]
            if not cc:
                cid, note = s, "structure match only (CAS absent or not a PubChem synonym)"
            elif s in cc:
                cid, note = s, "CAS confirms structure CID"
            else:
                cas_info = {str(c): props[c]["IsomericSMILES"] if c in props else None for c in cc}
                # A multi-component record (SMILES with '.') cannot be the single-molecule stimulus;
                # it is not a competing candidate (e.g. P21: CAS synonym on an alcohol + acetic acid record).
                single = [c for c in cc if c in props and "." not in props[c]["IsomericSMILES"]]
                if not single and nc == [s]:
                    cid, note = s, ("CAS synonym only on a multi-component record; full-name lookup confirms "
                                    "structure CID")
                elif single and all(skeleton(c) == e["inchikey"][:14] for c in single):
                    # The CAS synonym sits on a record with the same constitution but unspecified or
                    # other stereo. STANDARDS 5: stereo-specific stimuli map to the stereo-specific
                    # CID; the geometry comes from the source abbreviation itself.
                    cid, note = s, ("CAS synonym is on a same-constitution record with other/unspecified "
                                    "double-bond geometry; stereo-specific structure CID used")
                else:
                    note = "CAS lookup points to a different constitution; left unresolved"
        elif len(sc) > 1:
            common = sorted(set(sc) & set(cc))
            if len(common) == 1:
                cid, note = common[0], "structure ambiguous; resolved by CAS (second source identifier)"
            else:
                note = "structure lookup ambiguous; left unresolved"
        else:
            note = "no PubChem record for this structure; left unresolved"
        lookups[ident] = {
            "cid": cid, "via": "smiles", "candidates": sc,
            "stimulus_code": e["code"], "smiles_from_abbreviation": e["smiles"], "inchikey": e["inchikey"],
            "cas": e["cas"], "cas_candidates": cc, "name": e["full"], "name_candidates": nc,
            "note": note,
        }
        if cas_info:
            lookups[ident]["cas_candidate_smiles"] = cas_info

    cids = sorted({v["cid"] for v in lookups.values() if v["cid"]})
    cache = {
        "resolver": "pubchem_bulk",
        "pubchem_snapshot": SNAPSHOT,
        "lookups": lookups,
        "properties": {str(c): props[c] for c in cids if c in props},
    }
    (HERE / "cids_cache.json").write_text(json.dumps(cache, indent=1, sort_keys=True, ensure_ascii=False) + "\n",
                                          encoding="utf-8")
    for ident, v in sorted(lookups.items(), key=lambda kv: kv[1]["stimulus_code"]):
        print(f"{v['stimulus_code']:7s} {ident:22s} cid={v['cid']} cand={v['candidates']} cas={v['cas_candidates']} "
              f"name={v['name_candidates']} {v['note']}")
    missing = [c for c in cids if c not in props]
    if missing:
        sys.exit(f"no properties for CIDs {missing}")


if __name__ == "__main__":
    main()
