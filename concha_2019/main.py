#!/usr/bin/env python
"""Processing workflow for concha_2019.

Concha AR, Guest CM, Harris R, Pike TW, Feugier A, Zulch H, Mills DS (2019).
Canine Olfactory Thresholds to Amyl Acetate in a Biomedical Detection Scenario.
Front. Vet. Sci. 5:345. doi:10.3389/fvets.2018.00345 (PMC6350102, CC BY 4.0).

The data exist only as tables in the article. This script parses the JATS XML from PMC
(PMC6350102.1.xml, committed as raw) and regenerates every [processed] file:

- Table 1 -> subjects.csv   (10 dogs: ID, call name, breed, age, sex as printed)
- Table 3 -> stimuli.csv / behavior_1.csv rows (4 amyl acetate dilutions tested per dog, dog pairs)
- Table 4 -> behavior_1.csv values (lowest dilution detected per dog and accuracy % at it)

Deterministic; offline (molecules.csv is built from cids_cache.json, see build_cids_cache.py).
"""
import hashlib
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RAW_XML = HERE / "PMC6350102.1.xml"
RAW_SHA256 = "afd3b2cc1db3ee92d75d1b9e7fc1ddcd936f6739d0d34876da48f6fe7929116d"
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# Odorant as given in Methods ("Odor Sample Preparation"): amyl acetate, CAS 628-63-7,
# >=99% Sigma Aldrich W504009, diluted in mineral oil (Sigma Aldrich M8410).
ODORANT_NAME = "amyl acetate"
ODORANT_CAS = "628-63-7"
SOLVENT = "mineral oil"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cell_lines(cell):
    """Text of a table cell split on <break/> elements, whitespace-normalised."""
    parts, cur = [], [cell.text or ""]
    for child in cell:
        if child.tag == "break":
            parts.append("".join(cur))
            cur = [child.tail or ""]
        else:
            cur.append("".join(child.itertext()))
            cur.append(child.tail or "")
    parts.append("".join(cur))
    return [" ".join(p.split()) for p in parts if p.strip()]


def table_rows(root, table_id):
    """Body rows of <table-wrap id=table_id> as lists of cells (each a list of lines)."""
    wrap = root.find(f".//table-wrap[@id='{table_id}']")
    if wrap is None:
        raise ValueError(f"table {table_id} not found")
    return [[cell_lines(td) for td in tr.findall("td")] for tr in wrap.find("table").find("tbody").findall("tr")]


def dog_id(text):
    m = re.fullmatch(r"Dog (\d+)", text)
    if not m:
        raise ValueError(f"unexpected dog label {text!r}")
    return int(m.group(1))


def dilution_fold(text):
    """'1: 45,000,000' -> 45000000 (the N of the printed amyl acetate:mineral oil ratio 1:N)."""
    m = re.fullmatch(r"1:\s*([\d,]+)", text)
    if not m:
        raise ValueError(f"unexpected concentration {text!r}")
    return int(m.group(1).replace(",", ""))


def parse_sex(text):
    """'Male, castrated' -> ('male', True). Neuter status as printed (castrated / spayed)."""
    m = re.fullmatch(r"(Male|Female), (not )?(castrated|spayed)", text)
    if not m:
        raise ValueError(f"unexpected sex {text!r}")
    return m.group(1).lower(), m.group(2) is None


def main():
    if sha256(RAW_XML) != RAW_SHA256:
        raise RuntimeError("PMC6350102.1.xml does not match the recorded sha256")
    root = ET.parse(RAW_XML).getroot()

    # ---- Table 1: subjects ------------------------------------------------------------
    subj = []
    for dog, breed, age, sex in table_rows(root, "T1"):
        # Dog cell is "Dog N" <break/> "(Name)"; the call name is released in the paper.
        m = re.fullmatch(r"\((.+)\)", dog[1])
        sex_, neutered = parse_sex(" ".join(sex))
        subj.append({
            "Subject": dog_id(dog[0]),
            "name": m.group(1),
            "species": "Canis lupus familiaris",
            "breed": " ".join(breed),  # breed wraps over <break/>s; rejoin with spaces
            # Kept as printed: the paper gives e.g. "6.10" and does not say whether the
            # fractional part is decimal years or months, so it is not converted.
            "age_years_as_printed": " ".join(age),
            "sex": sex_,
            "neutered": neutered,
            "raw_sex": " ".join(sex),
        })
    subjects = pd.DataFrame(subj).set_index("Subject").sort_index()

    # ---- Table 3: dilutions tested per dog (dogs tested in pairs) ----------------------
    tested = []
    for dogs, concs in table_rows(root, "T3"):
        ids = [dog_id(d) for d in dogs]
        pair = "-".join(str(i) for i in ids) if len(ids) > 1 else ""  # dogs 9 and 10 unpaired
        for i in ids:
            subjects.loc[i, "test_pair"] = pair
            for c in concs:
                tested.append({"Subject": i, "dilution_fold": dilution_fold(c), "raw_concentration": c})
    tested = pd.DataFrame(tested)
    subjects["test_pair"] = subjects["test_pair"].fillna("")

    # ---- Table 4: lowest dilution detected and accuracy -------------------------------
    t4 = []
    for dog, conc, acc in table_rows(root, "T4"):
        t4.append({"Subject": dog_id(dog[0]), "dilution_fold": dilution_fold(conc[0]),
                   "raw_concentration": conc[0], "accuracy_pct": float(acc[0])})
    t4 = pd.DataFrame(t4)

    # ---- Stimuli: one per distinct amyl acetate dilution used in testing ---------------
    cache = json.loads(CACHE.read_text())
    cid = cache["lookups"][ODORANT_CAS]["cid"]
    folds = sorted(set(tested["dilution_fold"]) | set(t4["dilution_fold"]))
    # Printed concentration string per dilution (Table 3; Table 4 uses the same strings).
    raw_conc = dict(zip(tested["dilution_fold"], tested["raw_concentration"]))
    raw_conc.update({f: r for f, r in zip(t4["dilution_fold"], t4["raw_concentration"]) if f not in raw_conc})
    stimuli = pd.DataFrame({
        "Stimulus": range(1, len(folds) + 1),
        "CID": cid,
        "name": ODORANT_NAME,
        "CAS": ODORANT_CAS,
        "dilution_fold": folds,
        "raw_concentration": [raw_conc[f] for f in folds],
        "solvent": SOLVENT,
    }).set_index("Stimulus")
    stimuli["CID"] = stimuli["CID"].astype("Int64")
    fold_to_stim = {f: s for s, f in stimuli["dilution_fold"].items()}

    # ---- Molecules (from frozen bulk lookup, offline) ---------------------------------
    p = cache["properties"][str(cid)]
    molecules = pd.DataFrame([p]).set_index("CID")[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # ---- behavior_1: every dog x tested dilution (Table 3), Table 4 values attached ----
    beh = tested.merge(t4.drop(columns="raw_concentration"), on=["Subject", "dilution_fold"], how="left", validate="one_to_one")
    unmatched = set(map(tuple, t4[["Subject", "dilution_fold"]].values)) - set(
        map(tuple, tested[["Subject", "dilution_fold"]].values))
    if unmatched:
        raise ValueError(f"Table 4 dilutions not in Table 3: {unmatched}")
    beh["Stimulus"] = beh["dilution_fold"].map(fold_to_stim)
    beh["lowest_detected"] = beh["accuracy_pct"].notna()
    beh = (beh[["Stimulus", "Subject", "dilution_fold", "lowest_detected", "accuracy_pct"]]
           .sort_values(["Subject", "dilution_fold"]).set_index("Stimulus"))

    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stimuli.to_csv(HERE / "stimuli.csv", **CSV_KW)
    beh.to_csv(HERE / "behavior_1.csv", **CSV_KW)


if __name__ == "__main__":
    main()
