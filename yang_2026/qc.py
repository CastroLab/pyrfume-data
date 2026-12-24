#!/usr/bin/env python
"""QC for yang_2026: counts vs the OdorNet data dictionary, spot checks against the Zenodo raw
files, CID structure checks. Writes qc_report.json. Needs the remote zip (see main.py)."""
import io
import json
import random
import zipfile
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

import main as M

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
zf = zipfile.ZipFile(M.get_zip())
pre = "OdorNet_v1.0.0/data/"
full = pd.read_csv(io.BytesIO(zf.read(pre + "processed/full_dataset.csv")))
src = pd.read_csv(io.BytesIO(zf.read(pre + "provenance/source_records.csv")), encoding="utf-8-sig")
st = pd.read_csv(HERE / "stimuli.csv")
b1 = pd.read_csv(HERE / "behavior_1.csv")
b2 = pd.read_csv(HERE / "behavior_2.csv")
mol = pd.read_csv(HERE / "molecules.csv")
dm = pd.read_csv(HERE / "descriptor_mapping.csv", keep_default_na=False)
rng = random.Random(20261223)
checks, spots = [], []


def check(name, expected, observed):
    checks.append({"check": name, "expected": expected, "observed": observed, "pass": expected == observed})


# Counts (zenodo_data_dictionary.md, "Positive Label Counts" / "Missing Label Counts")
pos = {"green&herbal": 2809, "fruity&vegetable": 1711, "floral": 1619, "odorless": 1359,
       "pungent&disagreeable": 1306, "sweety&gourmand": 1300, "woody&mossy": 1091, "spice": 662,
       "resinous&balsamic": 515, "animalic&ambery": 442, "nutty": 327, "cooked": 301}
miss = {"fruity&vegetable": 2635, "sweety&gourmand": 1945, "pungent&disagreeable": 1786,
        "animalic&ambery": 1550, "green&herbal": 1544, "woody&mossy": 1490, "spice": 1328,
        "cooked": 1101, "floral": 1066, "nutty": 590, "resinous&balsamic": 542, "odorless": 228}
check("n molecules (README: 8,892 unique SMILES)", 8892, len(st))
check("n source records (README: 23,247)", 23247, len(b2))
check("train/test split (README: 7,114 / 1,778)", {"train": 7114, "test": 1778}, st["split"].value_counts().to_dict())
check("positive label counts (data dictionary)", pos, {k: int((b1[k] == True).sum()) for k in pos})  # noqa: E712
check("blank label counts (data dictionary)", miss, {k: int(b1[k].isna().sum()) for k in miss})
check("test split has no blank labels", 0, int(b1[b1.Stimulus.isin(st[st.split == "test"].Stimulus)].iloc[:, 1:].isna().sum().sum()))
check("source record counts per archive (docs/source_catalog.md)",
      {"sharma_2021b": 5103, "goodscents": 4622, "sharma_2021a": 4006, "leffingwell": 3522, "arctander_1960": 2824,
       "ifra_2019": 1060, "aromadb": 869, "flavornet": 716, "flavordb": 525},
      b2["source_archive"].value_counts().to_dict())
check("expert mapping relations (190 listed, 2 exact repeats)", 188, int((dm.layer == "expert").sum()))
check("CIDs unique per stimulus", True, bool(st["CID"].dropna().is_unique))
check("unresolved stimuli = ambiguous (>1 CID) + no match", int(st.CID.isna().sum()),
      int(((st.n_cid_candidates > 1) | (st.n_cid_candidates == 0)).sum()))

# Structure check for every resolved CID: InChIKey of OdorNet SMILES == InChIKey of PubChem SMILES
ms = mol.set_index("CID")["IsomericSMILES"]
bad = []
for _, r in st.dropna(subset=["CID"]).iterrows():
    k1 = Chem.MolToInchiKey(Chem.MolFromSmiles(r.SMILES))
    m2 = Chem.MolFromSmiles(ms[int(r.CID)])
    k2 = Chem.MolToInchiKey(m2) if m2 is not None else None
    if k1 != k2:
        bad.append({"Stimulus": int(r.Stimulus), "CID": int(r.CID), "odornet": k1, "pubchem": k2})
check("all resolved CIDs: RDKit InChIKey(OdorNet SMILES) == InChIKey(PubChem SMILES)", 0, len(bad))
spots.append({"inchikey_mismatches_first_10": bad[:10], "n": len(bad)})

# 12 random CIDs: name + source IUPAC name, for manual review
names = src.dropna(subset=["Original_IUPACname"]).drop_duplicates("SMILES").set_index("SMILES")["Original_IUPACname"]
for _, r in st.dropna(subset=["CID"]).sample(12, random_state=7).iterrows():
    m = mol.set_index("CID").loc[int(r.CID)]
    spots.append({"cid_check": int(r.CID), "odornet_smiles": r.SMILES, "pubchem_name": m["name"],
                  "pubchem_iupac": m["IUPACName"], "source_iupac_name": names.get(r.SMILES)})

# 6 random rows of behavior_1 vs Zenodo full_dataset.csv
fz = full.drop(columns="Source").rename(columns=M.RENAME)
for sid in rng.sample(range(1, 8893), 6):
    a = b1.set_index("Stimulus").loc[sid]
    z = fz.iloc[sid - 1]
    ok = all((pd.isna(a[k]) and pd.isna(z[k])) or (not pd.isna(z[k]) and bool(a[k]) == bool(z[k])) for k in M.LABELS)
    spots.append({"behavior_1_stimulus": sid, "smiles": z.SMILES, "archive": a.to_dict(), "zenodo": z[M.LABELS].to_dict(), "pass": ok})
# 6 random rows of behavior_2 vs source_records.csv
for rec in rng.sample(range(1, 23248), 6):
    a = b2[b2.record == rec].iloc[0]
    z = src.iloc[rec - 1]
    ok = (a.source_archive == z.Source) and (st.set_index("Stimulus").loc[a.Stimulus, "SMILES"] == z.SMILES)
    spots.append({"behavior_2_record": rec, "archive": [int(a.Stimulus), a.source_archive], "zenodo": [z.SMILES, z.Source], "pass": bool(ok)})
# 5 random descriptor_mapping rows vs the JSON
ex = json.loads((HERE / "final_specialist_label_mapping.json").read_text())
ai = json.loads((HERE / "olfactory_classification_strong_weak.json").read_text())
for _, r in dm.sample(5, random_state=3).iterrows():
    key = {"expert": None}.get(r.layer, "")
    if r.layer == "expert":
        ok = r.descriptor in ex[r.category]
    else:
        k = "not any type" if r.strength == "not_any_type" else (r.category.replace("disagreeable", "disagreetable") + ("_weak" if r.strength == "weak" else ""))
        ok = r.descriptor in ai[k]
    spots.append({"mapping_row": r.to_dict(), "pass": bool(ok)})

rep = {"archive": "yang_2026", "checks": checks, "spot_checks": spots,
       "all_pass": all(c["pass"] for c in checks) and all(s.get("pass", True) for s in spots)}
(HERE / "qc_report.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False, default=str) + "\n")
print(json.dumps({"all_pass": rep["all_pass"], "failed": [c for c in checks if not c["pass"]]
                  + [s for s in spots if s.get("pass") is False]}, indent=1, default=str))
