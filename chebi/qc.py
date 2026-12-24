#!/usr/bin/env python
"""QC for the chebi archive -> qc_report.json (STANDARDS §13). Run after main.py.

Checks are computed from the committed files; the OLS4 counts are independent expected values
(EBI OLS4 API, ontology chebi loaded from release 258, `relatedFrom` totalElements per role,
retrieved 2026-12-24, e.g. https://www.ebi.ac.uk/ols4/api/v2/ontologies/chebi/classes/
http%253A%252F%252Fpurl.obolibrary.org%252Fobo%252FCHEBI_48318/relatedFrom).
RDKit is used only here (not in main.py) to cross-check ChEBI SMILES against ChEBI InChIKeys.
"""
import json
import random
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import main as M  # noqa: E402

OLS4_RELATED_FROM = {  # role -> number of entities with an axiom pointing at the role (OLS4)
    "CHEBI:48318": 101, "CHEBI:35617": 180, "CHEBI:50505": 30, "CHEBI:26013": 72,
    "CHEBI:72575": 8, "CHEBI:83074": 44, "CHEBI:26645": 8, "CHEBI:62873": 2,
    "CHEBI:76531": 1, "CHEBI:747343": 1, "CHEBI:24850": 27, "CHEBI:71692": 17,
}
# Well-known odorants: ChEBI id -> PubChem CID expected from general knowledge of PubChem
KNOWN = {
    "CHEBI:17580": 6549,     # linalool (unspecified stereo)
    "CHEBI:4917": 3314,      # eugenol
    "CHEBI:18346": 1183,     # vanillin
    "CHEBI:17447": 637566,   # geraniol
    "CHEBI:7071": 4284,      # DEET (N,N-diethyl-m-toluamide)
    "CHEBI:3830": 6616,      # camphene
    "CHEBI:17169": 240,      # benzaldehyde
    "CHEBI:23316": 8843,     # citral (unspecified E/Z)
    "CHEBI:31832": 4133,     # methyl salicylate
    "CHEBI:32325": 638014,   # beta-ionone ((E)-isomer)
    "CHEBI:49000": 6054,     # 2-phenylethanol
    "CHEBI:73244": 8635,     # methyl anthranilate
}


def check(name, expected, observed, note=""):
    ok = expected == observed
    return {"check": name, "expected": expected, "observed": observed, "pass": bool(ok), "note": note}


def main():
    terms = M.parse_obo(M.EXTRACT)
    cache = json.loads(M.CACHE.read_text())
    stim = pd.read_csv(HERE / "stimuli.csv", dtype={"CID": "Int64"})
    beh = pd.read_csv(HERE / "behavior_1.csv")
    mol = pd.read_csv(HERE / "molecules.csv")
    roles = pd.read_csv(HERE / "roles.csv")
    out = []

    # 1. asserted has_role counts per role in the extract vs OLS4 (independent service)
    obs = {r: sum(1 for i, t in terms.items() if r in t["roles"]) for r in OLS4_RELATED_FROM}
    out.append(check("asserted has_role entities per role == OLS4 relatedFrom totals",
                     OLS4_RELATED_FROM, obs))

    # 2. every has_role row is literally asserted in the release stanza
    hr = beh[beh["relation"] == "has_role"]
    bad = [f"{s}->{r}" for s, r in zip(hr["Stimulus"], hr["role_chebi_id"]) if r not in terms[s]["roles"]]
    out.append(check("all has_role rows asserted in extract (RO:0000087)", 0, len(bad), str(bad[:5])))

    # 3. via-role rows: via sub-role asserted and is_a+ the target role
    vr = beh[beh["relation"] == "has_role_via_role_isa"]
    bad = []
    for s, r, v in zip(vr["Stimulus"], vr["role_chebi_id"], vr["via_chebi_id"]):
        for x in v.split(";"):
            if x not in terms[s]["roles"] or r not in M.ancestors_within(terms, x, {r}):
                bad.append(f"{s}:{x}->{r}")
    out.append(check("all has_role_via_role_isa rows justified", 0, len(bad), str(bad[:5])))

    # 4. via-entity rows: stimulus is_a+ via entity and via entity has the role
    ve = beh[beh["relation"] == "has_role_via_entity_isa"]
    has = {(s, r) for s, r in zip(beh["Stimulus"], beh["role_chebi_id"])}
    bad = []
    for s, r, v in zip(ve["Stimulus"], ve["role_chebi_id"], ve["via_chebi_id"]):
        for x in v.split(";"):
            if (x, r) not in has or x not in M.ancestors_within(terms, s, {x}):
                bad.append(f"{s}<{x}:{r}")
    out.append(check("all has_role_via_entity_isa rows justified", 0, len(bad), str(bad[:5])))

    # 5. excluded role never appears; sweetening-only entities absent
    sweet_only = sorted(i for i, t in terms.items()
                        if "CHEBI:50505" in t["roles"] and not (set(t["roles"]) & {r for r, v in M.ROLES.items() if v[1]}))
    out.append(check("sweetening agent rows in behavior_1", 0, int((beh["role_chebi_id"] == "CHEBI:50505").sum())))
    out.append({"check": "entities whose only candidate role is sweetening agent (excluded unless inherited otherwise)",
                "expected": None, "observed": len(sweet_only), "pass": True,
                "note": "; ".join(f"{i} {terms[i]['name']}" for i in sweet_only[:40]) + " ..."})
    out.append(check("excluded-only entities absent from stimuli", 0,
                     int(stim["Stimulus"].isin(sweet_only).sum()),
                     "unless they inherit an included role via entity is_a"))

    # 6. referential integrity and uniqueness
    out.append(check("behavior Stimulus subset of stimuli", 0, int((~beh["Stimulus"].isin(stim["Stimulus"])).sum())))
    out.append(check("stimuli without any behavior row", 0, int((~stim["Stimulus"].isin(beh["Stimulus"])).sum())))
    out.append(check("duplicate (Stimulus, role) rows", 0, int(beh.duplicated(["Stimulus", "role_chebi_id"]).sum())))
    out.append(check("molecules == distinct stimulus CIDs", sorted(stim["CID"].dropna().astype(int).unique().tolist()),
                     sorted(mol["CID"].tolist())))

    # 7. CID provenance: chosen CID is a PubChem candidate for the stimulus' own ChEBI InChIKey
    bad = []
    for s, c in zip(stim["Stimulus"], stim["CID"]):
        if pd.notna(c):
            cands = cache["lookups"][f"inchikey:{terms[s]['inchikey']}"]["candidates"]
            if int(c) not in cands:
                bad.append(s)
    out.append(check("CID among PubChem CIDs with the ChEBI InChIKey", 0, len(bad)))

    # 8. ChEBI mass vs PubChem MolecularWeight for resolved stimuli
    mass = {}
    txt = M.EXTRACT.read_text(encoding="utf-8")
    cur = None
    for line in txt.splitlines():
        if line.startswith("id: "):
            cur = line[4:].strip()
        elif line.startswith("property_value: chemrof:mass ") and cur:
            mass[cur] = float(line.split('"')[1])
    mw = dict(zip(mol["CID"], mol["MolecularWeight"]))
    diffs = []
    for s, c in zip(stim["Stimulus"], stim["CID"]):
        if pd.notna(c) and s in mass:
            d = abs(mass[s] - float(mw[int(c)]))
            if d > 0.1:
                diffs.append(f"{s} chebi={mass[s]} pubchem={mw[int(c)]}")
    out.append(check("|ChEBI mass - PubChem MW| > 0.1 for resolved stimuli", 0, len(diffs), "; ".join(diffs[:10])))

    # 9. ChEBI SMILES -> RDKit InChIKey vs ChEBI InChIKey (source self-consistency, informative)
    try:
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
        mism, n = [], 0
        for s, smi, key in zip(stim["Stimulus"], stim["chebi_smiles"], stim["inchikey"]):
            if isinstance(smi, str) and isinstance(key, str):
                m = Chem.MolFromSmiles(smi)
                if m is None:
                    continue
                n += 1
                k = Chem.MolToInchiKey(m)
                if k != key:
                    mism.append(f"{s} first-block {'same' if k[:14] == key[:14] else 'DIFF'}")
        out.append({"check": "ChEBI SMILES->InChIKey == ChEBI InChIKey (RDKit)", "expected": n,
                    "observed": n - len(mism), "pass": len([x for x in mism if 'DIFF' in x]) == 0,
                    "note": "pass = no connectivity (first-block) mismatch; " + "; ".join(mism[:15])})
    except ImportError:
        pass

    # 10. well-known CIDs
    obs = {k: (int(stim.set_index("Stimulus").loc[k, "CID"]) if k in set(stim["Stimulus"])
               and pd.notna(stim.set_index("Stimulus").loc[k, "CID"]) else None) for k in KNOWN}
    out.append(check("well-known odorant CIDs (those present)", {k: v for k, v in KNOWN.items() if obs[k] is not None},
                     {k: v for k, v in obs.items() if v is not None},
                     "absent from stimuli: " + ", ".join(k for k, v in obs.items() if v is None)))

    # 11. random spot check (seeded): ChEBI name vs PubChem name, for human review
    rng = random.Random(258)
    res = stim.dropna(subset=["CID"])
    idx = rng.sample(range(len(res)), 15)
    pn = dict(zip(mol["CID"], mol["name"]))
    spot = [f"{res.iloc[i]['Stimulus']} '{res.iloc[i]['name']}' -> CID {int(res.iloc[i]['CID'])} '{pn[int(res.iloc[i]['CID'])]}'"
            for i in sorted(idx)]
    out.append({"check": "15 random stimulus->CID pairs (ChEBI name vs PubChem name), reviewed by hand",
                "expected": None, "observed": spot, "pass": True, "note": "see PR body for review"})

    # counts
    counts = {
        "n_stimuli": int(len(stim)), "n_resolved": int(stim["CID"].notna().sum()),
        "n_molecules": int(len(mol)), "n_rows_behavior_1": int(len(beh)),
        "cid_status": stim["cid_status"].value_counts().sort_index().to_dict(),
        "relation": beh["relation"].value_counts().sort_index().to_dict(),
        "per_role": {r: {"name": n, "has_role": int(a), "total": int(t)} for r, n, a, t in
                     zip(roles["role_chebi_id"], roles["role_name"], roles["n_stimuli_has_role"], roles["n_stimuli_total"])},
    }
    # overlap with other archives in this repo (informative)
    repo = HERE.parent
    mine = set(mol["CID"])
    overlaps = {}
    for p in sorted(repo.glob("*/molecules.csv")):
        if p.parent.name == HERE.name:
            continue
        try:
            other = set(pd.read_csv(p, usecols=["CID"])["CID"].dropna().astype(int))
        except Exception:
            continue
        k = len(mine & other)
        if k:
            overlaps[p.parent.name] = k
    allother = set()
    for p in sorted(repo.glob("*/molecules.csv")):
        if p.parent.name != HERE.name:
            try:
                allother |= set(pd.read_csv(p, usecols=["CID"])["CID"].dropna().astype(int))
            except Exception:
                pass
    counts["overlap_cids_by_archive"] = dict(sorted(overlaps.items(), key=lambda kv: -kv[1]))
    counts["cids_not_in_any_other_archive"] = len(mine - allother)

    report = {"archive": HERE.name, "chebi_release": M.RELEASE, "counts": counts, "checks": out,
              "all_pass": all(c["pass"] for c in out)}
    (HERE / "qc_report.json").write_text(json.dumps(report, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    print(json.dumps({"all_pass": report["all_pass"], **{k: v for k, v in counts.items() if k != "per_role"}}, indent=1))
    for c in out:
        if not c["pass"]:
            print("FAIL", c["check"], c["observed"], c["note"][:300])


if __name__ == "__main__":
    main()
