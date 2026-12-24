#!/usr/bin/env python
"""Processing workflow for cong_2022 (committed open archive, GPL-3.0-only).

Cong X, Ren W, Pacalon J, et al. (2022) Large-Scale G Protein-Coupled Olfactory Receptor-Ligand
Pairing. ACS Cent Sci 8(3):379-387. doi:10.1021/acscentsci.1c01495 (PMC8949627).

Source data: the authors' GitHub repository chemosim-lab/OlfactoryReceptors at commit
9fc50b31fd0da9c496e88a9c11b363dc0a3ee013, licensed GPL-3.0 (LICENSE in this directory, byte-identical
to the repository's). The raw files in raw/ are exact copies of
Response_to_odorants/Data/{TestSet_OR-odorant_pairs/*, TrainingSet_OR-odorant_pairs/*,
odorants_CID_SMILES.csv}; main.py verifies their sha256 and, if one is missing, downloads it from
raw.githubusercontent.com pinned to that commit.

The article's supporting information (CC BY-NC-ND 4.0) holds a few things the repository does not:
Table S5 EC50s / 95% CIs, 3 extra hOR52M1 test pairs and the per-row literature references of the
training set. Those are in the sibling link-only archive cong_2022a (built locally, not committed).

Tables (all in this directory)
  molecules.csv     PubChem molecules (from cids_cache.json, no network)
  stimuli.csv       257 odorants, Stimulus = the source's PubChem CID
  subjects.csv      785 olfactory receptors (human hOR*, mouse Olfr*, incl. variants)
  physiology_1.csv  NEW in vitro test set (All_OR-odorant_pairs.csv): 438 OR x odorant pairs,
                    Dual-Glo luciferase in Hana3A cells, binary response; tested_for_models from the
                    per-model TestSet_<model>.csv files.
  physiology_2.csv  COMPILED literature training set (OR-odorant_pairs.csv): binary OR x odorant
                    responses assembled by the authors from earlier studies; not new measurements.

Deterministic: two runs give byte-identical outputs. Offline with the committed raw files and a
complete cids_cache.json (built once by build_cids_cache.py with tools/pubchem_bulk.py).
Deps: pandas (requests only if a raw file has to be re-downloaded).
"""
import hashlib
import json
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CACHE = HERE / "cids_cache.json"
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

COMMIT = "9fc50b31fd0da9c496e88a9c11b363dc0a3ee013"
BASE = f"https://raw.githubusercontent.com/chemosim-lab/OlfactoryReceptors/{COMMIT}/"
DATA = "Response_to_odorants/Data/"
RAW = {  # committed path: (path in the source repository, sha256, size_bytes), downloaded 2026-12-24
    "raw/All_OR-odorant_pairs.csv": (DATA + "TestSet_OR-odorant_pairs/All_OR-odorant_pairs.csv",
                                     "78fe49337dcf784d22ee73c29f6c5badbb97c2b3b312c58cb1ea5b85c85a6066", 6774),
    "raw/TestSet_poc17.csv": (DATA + "TestSet_OR-odorant_pairs/TestSet_poc17.csv",
                              "74164564273042a29aff1beaa8f38332609dd47fb08944c475280694fb2b6f39", 5738),
    "raw/TestSet_poc20.csv": (DATA + "TestSet_OR-odorant_pairs/TestSet_poc20.csv",
                              "ba6bcf417ecfaba8b97f7b0e0610decf3ebb9555beccf461dbf3afad4248eddf", 5436),
    "raw/TestSet_poc27.csv": (DATA + "TestSet_OR-odorant_pairs/TestSet_poc27.csv",
                              "abfcb1db821c6ae9a28f2acc3579e476eca9535c1d8efca73e59f8018014b0d1", 5060),
    "raw/TestSet_poc60.csv": (DATA + "TestSet_OR-odorant_pairs/TestSet_poc60.csv",
                              "26838d565435390ee437a2d8c81956c05914cddbb799c66fd38a2cb930faf964", 4940),
    "raw/TestSet_TM191.csv": (DATA + "TestSet_OR-odorant_pairs/TestSet_TM191.csv",
                              "57a722965357d2b0bd2db94d2ba88949829afcf8c072f24ffadcd583f52e4325", 5114),
    "raw/OR-odorant_pairs.csv": (DATA + "TrainingSet_OR-odorant_pairs/OR-odorant_pairs.csv",
                                 "02b8286a826861276d8a0ade6aae31b2edba254d4cb2d4e9e96524ad02564ff9", 298267),
    "raw/trainORs_labeled.csv": (DATA + "TrainingSet_OR-odorant_pairs/trainORs_labeled.csv",
                                 "19b46299231e5b13741dad87a6d9782b124f89ef43c4fdc9abaa196ce5c89343", 14919),
    "raw/odorants_CID_SMILES.csv": (DATA + "odorants_CID_SMILES.csv",
                                    "f25a5348e50dcda9db1935274038368ffd19cb1d381a587803cd58179e58157a", 11789),
    "LICENSE": ("LICENSE", "3972dc9744f6499f0f9b2dbf76696f2ae7ad8af9b23dde66d6af86c9dfb36986", 35149),
}
MODELS = ["poc17", "poc20", "poc27", "poc60", "TM191"]  # RF models (paper; TestSet_<model>.csv)
SPECIES = {"hOR": "Homo sapiens", "Olfr": "Mus musculus"}

# Source-CID review (STANDARDS §5). Stimuli are keyed by the source's PubChem CID;
# odorants_CID_SMILES.csv (identical in content to SI Data File S1 sheet C) also gives a name, CAS
# and SMILES. build_cids_cache.py records the CAS/SMILES candidate CIDs. Where the source NAME names
# a different compound than the CID, the CID is kept only if another source identifier (CAS or
# SMILES, or a second source table) confirms it; otherwise the CID is set null (stimulus unresolved).
CID_NAME_CONFLICT_CONFIRMED = {  # source CID kept; the source name is wrong for it
    261: "name '1-octen-3-one' (and SMILES) conflict; CAS 123-72-8 confirms CID 261 (butyraldehyde)",
    2758: "name '14-Cineole' (and SMILES, 1,4-cineole) conflict; CAS 470-82-6 confirms CID 2758 (1,8-cineole)",
    4763: "name 'helional' conflicts; CAS 11097-06-6 and SMILES confirm CID 4763 (phenobarbital)",
    6989: "name '(4-tert-butylphenoxy) acetaldehyde' (and SMILES) conflict; CAS 89-83-8 confirms CID 6989 (thymol)",
    7136: "name 'Caramel furanone' (and SMILES) conflict; CAS 93-28-7 confirms CID 7136 (eugenol acetate)",
    8369: "name 'Z-dec-4-enal' (and SMILES) conflict; CAS 118-71-8 confirms CID 8369 (maltol)",
    11515: "name '2-ethyl-fenchol' (and SMILES) conflict; CAS 589-62-8 confirms CID 11515 (4-octanol)",
    12813: "name 'Bourgeonal' (and SMILES) conflict; CAS 706-14-9 confirms CID 12813 (gamma-decalactone)",
    31251: "name '4-decadienal' (and SMILES) conflict; CAS 123-29-5 confirms CID 31251 (ethyl nonanoate)",
    105513: "name '3-phenylbutyraldehyde' (and SMILES) conflict; CAS 67634-15-5 confirms CID 105513",
    1268142: "name 'amyl laurate' conflicts; source SMILES confirms CID 1268142 (nootkatone)",
    3354132: "name '3-phenylpropionaldehyde' (and SMILES) conflict; CAS 65416-14-0 confirms CID 3354132 (maltyl isobutyrate)",
    6566020: "name '(+)-menthol' (and unspecified SMILES) conflict; CAS 20747-49-3 confirms CID 6566020 (a neomenthol)",
    22831540: "source name 'Limonene' is generic; the article's SI Data File S2 sheet A names CID 22831540 'Isolimonene' (CAS garbled)",
}
CID_REJECTED = {  # no source identifier besides the CID supports it -> CID null (stimulus unresolved)
    443157: "name '3-mercapto-2-methyloctan-1-ol' and SMILES conflict with CID 443157 ((S)-citronellal); CAS garbled ('03-05-49')",
    76951386: "name '2-ethyl-1-hexanol' and SMILES (CID 7720) conflict with CID 76951386; CAS 704-76-7 hits another CID",
}


# ---------------------------------------------------------------- raw files
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_raw():
    """Verify every committed raw file; download a missing one from the pinned commit."""
    for rel, (src, digest, size) in RAW.items():
        p = HERE / rel
        if not p.exists():
            import requests
            print(f"downloading {BASE}{src}")
            r = requests.get(BASE + src, timeout=120)
            r.raise_for_status()
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(r.content)
        got = sha256(p)
        if got != digest or p.stat().st_size != size:
            sys.exit(f"{p}: sha256 {got} / {p.stat().st_size} B != expected {digest} / {size} B")


def read_pairs(rel):
    """Gene,CID,Responsive (0/1). OR-odorant_pairs.csv has mixed CRLF/LF line ends (pandas handles both)."""
    df = pd.read_csv(HERE / rel, dtype={"Gene": str, "CID": int, "Responsive": int})
    assert list(df.columns) == ["Gene", "CID", "Responsive"], df.columns
    assert set(df["Responsive"]) <= {0, 1}
    df["Gene"] = df["Gene"].str.strip()
    return df.rename(columns={"Gene": "Subject", "Responsive": "responsive"})


def blank(v):
    """The source writes missing values as the string 'NA'; several names carry stray
    (incl. non-breaking) spaces, which are stripped."""
    v = v.strip()
    return None if v in ("", "NA") else v


def read_odorants():
    df = pd.read_csv(HERE / "raw/odorants_CID_SMILES.csv", dtype=str, keep_default_na=False, encoding="utf-8")
    assert list(df.columns) == ["Odorant", "CID", "CAS", "SMILES"], df.columns
    df.columns = ["name", "CID", "CAS", "source_smiles"]
    for c in df.columns:
        df[c] = df[c].map(blank)
    df = df.astype(object).where(df.notna(), None)
    df["CID"] = df["CID"].astype(int)
    assert df["CID"].is_unique
    return df


def cas_ok(cas):
    """True if cas is a well-formed CAS RN with a valid check digit."""
    m = re.fullmatch(r"(\d{2,7})-(\d{2})-(\d)", str(cas))
    if not m:
        return False
    digits = (m.group(1) + m.group(2))[::-1]
    return sum((i + 1) * int(d) for i, d in enumerate(digits)) % 10 == int(m.group(3))


def subject_row(name):
    """Source names: hOR<symbol>[_<variant>] (human) or Olfr<n>[_<variant>] (mouse).

    gene_symbol drops only the species prefix 'h' of human names (the paper's hOR = human OR);
    mouse names are kept as given (legacy MGI 'Olfr' symbols, not renamed to current 'Or' ones).
    variant = everything after the first '_' (amino-acid substitutions, '*' stop, 'Indel').
    """
    base, _, variant = name.partition("_")
    prefix = "hOR" if base.startswith("hOR") else "Olfr"
    assert base.startswith(prefix), name
    return {"Subject": name, "gene_symbol": base[1:] if prefix == "hOR" else base,
            "species": SPECIES[prefix], "variant": variant or None}


# ---------------------------------------------------------------- build
def load_sources():
    check_raw()
    test = read_pairs("raw/All_OR-odorant_pairs.csv")
    assert not test.duplicated(["Subject", "CID"]).any()
    models = {}
    for m in MODELS:
        t = read_pairs(f"raw/TestSet_{m}.csv")
        # every per-model pair is in the full test set with the same label
        chk = t.merge(test, on=["Subject", "CID"], how="left", suffixes=("", "_all"))
        assert chk["responsive_all"].notna().all() and (chk["responsive"] == chk["responsive_all"]).all(), m
        for key in zip(t["Subject"], t["CID"]):
            models.setdefault(key, []).append(m)
    test["tested_for_models"] = [";".join(models[k]) if k in models else None
                                 for k in zip(test["Subject"], test["CID"])]
    train = read_pairs("raw/OR-odorant_pairs.csv")
    # One exact duplicate row in the source (Olfr1465 x CID 7410, 0, rows 15536 and 15722 of the
    # file): dropped so each pair appears once. No pair has conflicting labels (asserted).
    assert (train.groupby(["Subject", "CID"])["responsive"].nunique() == 1).all()
    n0 = len(train)
    train = train.drop_duplicates(["Subject", "CID"], keep="first")
    assert n0 - len(train) == 1, n0 - len(train)
    labels = pd.read_csv(HERE / "raw/trainORs_labeled.csv", dtype=str)
    assert list(labels.columns) == ["OR", "Label"] and labels["OR"].is_unique
    assert set(labels["Label"]) == {"Orphan", "Deorphanized"}
    labels.columns = ["Subject", "training_status"]
    return test, train, labels, read_odorants()


def main():
    test, train, labels, odorants = load_sources()
    cache = json.loads(CACHE.read_text())

    # Stimuli: Stimulus = the source's PubChem CID; CID = frozen lookup (null if rejected)
    used = sorted(set(train["CID"]) | set(test["CID"]))
    stim = pd.DataFrame({"Stimulus": used}).merge(odorants, how="left", left_on="Stimulus", right_on="CID")
    lk = cache["lookups"]
    stim["CID"] = pd.array([lk[str(s)]["cid"] for s in stim["Stimulus"]], dtype="Int64")
    stim["in_test_set"] = stim["Stimulus"].isin(test["CID"])
    stim["in_training_set"] = stim["Stimulus"].isin(train["CID"])
    stim["cid_note"] = [CID_REJECTED.get(s) or CID_NAME_CONFLICT_CONFIRMED.get(s) for s in stim["Stimulus"]]
    # Some CAS cells are Excel-date-mangled ('06-12-76') or fail the CAS check digit: those move to
    # raw_CAS and CAS is left blank (never repaired by guessing).
    bad = stim["CAS"].notna() & ~stim["CAS"].map(cas_ok)
    stim["raw_CAS"] = stim["CAS"].where(bad, None)
    stim.loc[bad, "CAS"] = None
    stim = stim[["Stimulus", "CID", "name", "CAS", "raw_CAS", "source_smiles", "in_test_set",
                 "in_training_set", "cid_note"]].set_index("Stimulus")
    assert set(stim.index[stim["CID"].isna()]) == set(CID_REJECTED)

    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in sorted(stim["CID"].dropna().astype(int))],
                             columns=["CID", "MolecularWeight", "IsomericSMILES", "IUPACName", "name"]).set_index("CID")

    names = sorted(set(labels["Subject"]) | set(train["Subject"]) | set(test["Subject"]))
    subjects = pd.DataFrame([subject_row(n) for n in names]).merge(labels, how="left", on="Subject")
    subjects["in_training_set"] = subjects["Subject"].isin(train["Subject"])
    subjects["in_test_set"] = subjects["Subject"].isin(test["Subject"])
    subjects = subjects.set_index("Subject")
    assert subjects.loc[subjects["in_training_set"], "training_status"].notna().all()

    p1 = test.rename(columns={"CID": "Stimulus"})
    p1["responsive"] = p1["responsive"].astype(bool)
    p1 = (p1[["Stimulus", "Subject", "responsive", "tested_for_models"]]
          .sort_values(["Stimulus", "Subject"]).set_index("Stimulus"))
    p2 = train.rename(columns={"CID": "Stimulus"})
    p2["responsive"] = p2["responsive"].astype(bool)
    p2 = p2[["Stimulus", "Subject", "responsive"]].sort_values(["Stimulus", "Subject"]).set_index("Stimulus")

    out = {"molecules": molecules, "stimuli": stim, "subjects": subjects,
           "physiology_1": p1, "physiology_2": p2}
    for n, df in out.items():
        df.to_csv(HERE / f"{n}.csv", **CSV_KW)
        print(f"{n}.csv: {len(df)} rows")


if __name__ == "__main__":
    main()
