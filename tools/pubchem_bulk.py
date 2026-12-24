#!/usr/bin/env python3
"""Offline PubChem resolver built on the PubChem FTP bulk files.

Why: the PubChem REST API rate-limits or blocks some shared/cloud IPs. The bulk files at
https://ftp.ncbi.nlm.nih.gov/pubchem/Compound/Extras/ give the same data, deterministically,
and let an archive's ``cids_cache.json`` be produced without the API.

Required files in $PUBCHEM_BULK_DIR (default ~/pubchem), md5-verified against the FTP .md5 files:
    CID-SMILES.gz  CID-IUPAC.gz  CID-Mass.gz  CID-Synonym-filtered.gz  CID-InChI-Key.gz

Output columns match ``pyrfume.from_cids`` / STANDARDS.md molecules.csv:
    CID, MolecularWeight, IsomericSMILES, IUPACName, name
- IsomericSMILES: PubChem's SMILES (isomeric, as in CID-SMILES).
- MolecularWeight: computed from the PubChem molecular formula (CID-Mass) with standard atomic
  weights, rounded to 2 decimals (the same convention PubChem uses for MolecularWeight).
- name: the first PubChem synonym that is not a registry number (CAS, EINECS, UNII, ...), lowercased,
  close to pyrfume.from_cids; IUPAC name if none.
- MolecularWeight agrees with legacy archives to within 0.06 (legacy values carry PubChem's varying precision).

Usage (library):
    from pubchem_bulk import cids_to_properties, resolve
    props = cids_to_properties([702, 887])
    hits = resolve(names=["ethanol"], cas=["64-17-5"], inchikeys=[...], smiles=[...])

Usage (CLI):
    python tools/pubchem_bulk.py props 702 887
    python tools/pubchem_bulk.py resolve --name ethanol --cas 64-17-5 --smiles CCO

Results are cached in $PUBCHEM_BULK_DIR/cache.json (file-locked), so repeated lookups are free.
Name/CAS resolution returns every matching CID; the caller must handle ambiguity explicitly
(see STANDARDS.md: never guess a CID). ``best`` is the lowest CID among exact matches, which is
PubChem's usual "preferred" record, and ``ambiguous`` is True when more than one CID matched.
"""
from __future__ import annotations

import argparse
import fcntl
import json
import os
import re
import subprocess
import sys
import tempfile
from contextlib import contextmanager

BULK_DIR = os.path.expanduser(os.environ.get("PUBCHEM_BULK_DIR", "~/pubchem"))
CACHE = os.path.join(BULK_DIR, "cache.json")

# IUPAC 2013 standard atomic weights (conventional values), as used by PubChem.
_ATOMIC_WEIGHTS = None


def _weights():
    global _ATOMIC_WEIGHTS
    if _ATOMIC_WEIGHTS is None:
        from rdkit import Chem
        pt = Chem.GetPeriodicTable()
        _ATOMIC_WEIGHTS = {pt.GetElementSymbol(z): pt.GetAtomicWeight(z) for z in range(1, 119)}
        _ATOMIC_WEIGHTS["D"] = 2.014
        _ATOMIC_WEIGHTS["T"] = 3.016
    return _ATOMIC_WEIGHTS


def formula_mw(formula: str) -> float | None:
    """Average molecular weight from a PubChem formula like 'C9H18NO4+' or 'C2H6O.ClH'."""
    w = _weights()
    total = 0.0
    for part in formula.split("."):
        m = re.match(r"^(\d*)(.*)$", part)
        mult = int(m.group(1)) if m.group(1) else 1
        body = re.sub(r"[+-]\d*$", "", m.group(2))
        sub = 0.0
        for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", body):
            if el not in w:
                return None
            sub += w[el] * (int(n) if n else 1)
        total += mult * sub
    return round(total, 2)


@contextmanager
def _locked_cache():
    os.makedirs(BULK_DIR, exist_ok=True)
    lock = open(CACHE + ".lock", "w")
    fcntl.flock(lock, fcntl.LOCK_EX)
    try:
        cache = json.load(open(CACHE)) if os.path.exists(CACHE) else {}
        cache.setdefault("props", {})
        cache.setdefault("name", {})
        cache.setdefault("inchikey", {})
        yield cache
        tmp = CACHE + ".tmp"
        with open(tmp, "w") as fh:
            json.dump(cache, fh)
        os.replace(tmp, CACHE)
    finally:
        fcntl.flock(lock, fcntl.LOCK_UN)
        lock.close()


def _scan(fname: str, keys: set[str], key_col: int = 1, lower: bool = False) -> list[list[str]]:
    """Return tab-split rows of a bulk file whose key column is in ``keys`` (awk hash join)."""
    path = os.path.join(BULK_DIR, fname)
    if not os.path.exists(path):
        raise FileNotFoundError(f"{path} missing; download from PubChem FTP Compound/Extras")
    with tempfile.NamedTemporaryFile("w", delete=False, suffix=".keys") as kf:
        for k in keys:
            kf.write(k + "\n")
        kpath = kf.name
    keyexpr = f"tolower(${key_col})" if lower else f"${key_col}"
    awk = f'NR==FNR{{a[$0];next}} ({keyexpr} in a)'
    try:
        p = subprocess.run(
            f"zcat {path!s} | LC_ALL=C awk -F'\\t' '{awk}' {kpath} -",
            shell=True, check=True, capture_output=True, text=True,
        )
    finally:
        os.unlink(kpath)
    return [line.split("\t") for line in p.stdout.splitlines() if line]


def cids_to_properties(cids) -> dict[int, dict]:
    """CID -> {CID, MolecularWeight, IsomericSMILES, IUPACName, name}. Missing CIDs are omitted."""
    cids = sorted({int(c) for c in cids if c is not None and int(c) > 0})
    with _locked_cache() as cache:
        todo = {str(c) for c in cids if str(c) not in cache["props"]}
        if todo:
            rec = {c: {"CID": int(c)} for c in todo}
            for row in _scan("CID-SMILES.gz", todo):
                rec[row[0]]["IsomericSMILES"] = row[1]
            for row in _scan("CID-IUPAC.gz", todo):
                rec[row[0]]["IUPACName"] = row[1]
            for row in _scan("CID-Mass.gz", todo):
                rec[row[0]]["MolecularWeight"] = formula_mw(row[1])
            seen = set()
            for row in _scan("CID-Synonym-filtered.gz", todo):
                # first human-readable synonym per CID (file order = PubChem order); skip
                # registry numbers such as CAS, EINECS, UNII, DTXSID, CHEBI, SCHEMBL.
                if row[0] not in seen and not _REGISTRY_ID.match(row[1]):
                    seen.add(row[0])
                    rec[row[0]]["name"] = row[1].lower()
            for c, r in rec.items():
                if "IsomericSMILES" not in r:
                    cache["props"][c] = None  # CID does not exist (or was withdrawn)
                    continue
                r.setdefault("IUPACName", "")
                r.setdefault("name", r["IUPACName"].lower() if r["IUPACName"] else "")
                cache["props"][c] = r
        return {c: cache["props"][str(c)] for c in cids if cache["props"].get(str(c))}


_REGISTRY_ID = re.compile(
    r"^(\d{2,7}-\d{2}-\d|\d{3}-\d{3}-\d|EINECS|EC |UNII|DTXSID|DTXCID|CHEBI:|CHEMBL|SCHEMBL|NSC|"
    r"MFCD|AKOS|ZINC|BRN |HSDB|FEMA|CCRIS|AI3-|WLN|InChI|NCGC|BDBM|NPC\d+$|Q\d+$|[A-Za-z]+:\S+$)", re.IGNORECASE)


def _norm_name(s: str) -> str:
    return " ".join(str(s).strip().lower().split())


def resolve(names=(), cas=(), inchikeys=(), smiles=()) -> dict[str, dict]:
    """Map identifiers to CIDs. Returns {query: {"cids": [...], "best": cid|None, "ambiguous": bool, "via": str}}.

    names and CAS numbers are matched case-insensitively and exactly against PubChem filtered
    synonyms; SMILES are converted to standard InChIKeys with RDKit and matched exactly.
    """
    out: dict[str, dict] = {}
    q_names = {_norm_name(x): x for x in list(names) + list(cas) if str(x).strip()}
    q_keys = {str(k).strip().upper(): k for k in inchikeys if str(k).strip()}
    smi_to_key = {}
    if smiles:
        from rdkit import Chem
        from rdkit import RDLogger
        RDLogger.DisableLog("rdApp.*")
        for s in smiles:
            m = Chem.MolFromSmiles(str(s))
            if m is not None:
                k = Chem.MolToInchiKey(m)
                smi_to_key[s] = k
                q_keys.setdefault(k, k)
            else:
                out[s] = {"cids": [], "best": None, "ambiguous": False, "via": "smiles_unparseable"}
    with _locked_cache() as cache:
        todo = {n for n in q_names if n not in cache["name"]}
        if todo:
            hits: dict[str, set] = {n: set() for n in todo}
            for row in _scan("CID-Synonym-filtered.gz", todo, key_col=2, lower=True):
                hits[_norm_name(row[1])].add(int(row[0]))
            for n, s in hits.items():
                cache["name"][n] = sorted(s)
        todo = {k for k in q_keys if k not in cache["inchikey"]}
        if todo:
            hits = {k: set() for k in todo}
            for row in _scan("CID-InChI-Key.gz", todo, key_col=3):
                hits[row[2]].add(int(row[0]))
            for k, s in hits.items():
                cache["inchikey"][k] = sorted(s)
        for n, orig in q_names.items():
            c = cache["name"].get(n, [])
            out[orig] = {"cids": c, "best": c[0] if c else None, "ambiguous": len(c) > 1, "via": "synonym"}
        for k, orig in q_keys.items():
            c = cache["inchikey"].get(k, [])
            out[orig] = {"cids": c, "best": c[0] if c else None, "ambiguous": len(c) > 1, "via": "inchikey"}
        for s, k in smi_to_key.items():
            c = cache["inchikey"].get(k, [])
            out[s] = {"cids": c, "best": c[0] if c else None, "ambiguous": len(c) > 1,
                      "via": "smiles->inchikey", "inchikey": k}
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("props")
    p.add_argument("cids", nargs="+", type=int)
    r = sub.add_parser("resolve")
    r.add_argument("--name", action="append", default=[])
    r.add_argument("--cas", action="append", default=[])
    r.add_argument("--inchikey", action="append", default=[])
    r.add_argument("--smiles", action="append", default=[])
    a = ap.parse_args(argv)
    if a.cmd == "props":
        res = cids_to_properties(a.cids)
    else:
        res = resolve(a.name, a.cas, a.inchikey, a.smiles)
    json.dump(res, sys.stdout, indent=1, default=str)
    print()


if __name__ == "__main__":
    main()
