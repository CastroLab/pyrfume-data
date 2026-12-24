#!/usr/bin/env python
"""Processing workflow for lee_2023 (Lee et al. 2023, Science, "A principal odor map unifies
diverse tasks in olfactory perception").

Regenerates every [processed] file in manifest.toml from the committed [raw] files.
Deterministic; runs offline (molecules come from cids_cache.json, built once by
build_cids_cache.py with the PubChem bulk resolver). See STANDARDS.md §10.

Only the new human measurements of the paper are processed:
- Data_S3.csv  prospective validation panel (400 novel odorants, RATA 55 descriptors + intensity,
               pleasantness, no-odor flag, 2 replicates)       -> behavior_1.csv, behavior_2.csv
- Data_S2.csv  panelist screening pretest (20 common odorants, RATA, 3 replicates) -> behavior_3.csv
- triplets.csv explicit pairwise perceptual distance ratings within 41 triplets     -> behavior_4.csv
- Data_S1.csv  per-odorant metadata incl. dilution, GC-MS/GC-O purity QC result,
               disqualification reason                                            -> stimuli.csv
- Data_S7.csv  RedJade code -> SMILES (209 of 400; the rest were withheld by the authors)
Model predictions/embeddings (Data S4-S6, standardized_*, fig5_*, calibration_thresholds) and the
GoodScents/Leffingwell training set are intentionally not included (see manifest extra).
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
CSV_KW = dict(lineterminator="\n", encoding="utf-8")

# 55 RATA descriptors in the order of the source files (identical in Data S2 and S3).
DESCRIPTORS = [
    "Green", "Grassy", "Cucumber", "Tomato", "Hay", "Herbal", "Mint", "Woody", "Pine", "Floral",
    "Jasmine", "Rose", "Honey", "Fruity", "Citrus", "Lemon", "Orange", "Tropical", "Berry",
    "Peach", "Apple", "Sour", "Fermented", "Alcoholic", "Winey", "Rummy", "Caramellic", "Vanilla",
    "Spicy", "Coffee", "Smoky", "Roasted", "Meaty", "Nutty", "Fatty", "Coconut", "Waxy", "Dairy",
    "Buttery", "Cheesy", "Sulfurous", "Garlic", "Earthy", "Musty", "Animal", "Musk", "Powdery",
    "Sweet", "Cooling", "Sharp", "Medicinal", "Camphoreous", "Metallic", "Ozone", "Fishy",
]

# Solvent abbreviations in Data S1 "Solvent" -> STANDARDS §6 lowercase names. The raw value is
# kept in raw_solvent. "ddH20" (digit zero) is a typo of ddH2O in the source.
SOLVENTS = {
    "PG": "propylene glycol",
    "MO": "mineral oil",
    "H2O": "water",
    "water": "water",
    "ddH2O": "water",
    "ddH20": "water",
    "neat": "neat",
}

# Data S1 column -> stimuli.csv column. GC-O units are not stated in the source.
S1_COLUMNS = {
    "Solvent": "raw_solvent",
    "Final [ ]": "concentration_fraction",
    "GC-O no of beads used": "gco_n_beads",
    "GC-O incubation and extraction temperature": "gco_incubation_extraction_temperature",
    "GC-O incubation time": "gco_incubation_time",
    "GC-O extraction time": "gco_extraction_time",
    "GC-O result": "gco_result",
    "GC-O contaminant, if identified": "gco_contaminant_smiles",
    "Impact on GNN performance": "gco_impact_on_gnn_performance",
    "Disqualification reason": "disqualification_reason",
    "Selection reason": "selection_reason",
    "Sulfur": "class_sulfur",
    "Amine": "class_amine",
    "Phenyl": "class_phenyl",
    "Nitrile": "class_nitrile",
    "Ester": "class_ester",
    "Carbonyl": "class_carbonyl",
    "Carboxylic.Acid": "class_carboxylic_acid",
    "Alkyl.4.carbon.chain": "class_alkyl_4_carbon_chain",
    "8.atoms.or.fewer": "class_8_atoms_or_fewer",
    "13.atoms.or.more": "class_13_atoms_or_more",
}


def read_raw(name, **kw):
    # keep_default_na=False: only truly empty cells are missing (no "NA"/"None" coercion).
    return pd.read_csv(HERE / name, dtype=str, keep_default_na=False, na_values=[""], **kw)


def subject_key(s):
    """Sort panelist codes P1, P2, ..., P33 numerically."""
    return s.str.slice(1).astype(int)


def tidy_rata(df, stim_col):
    """Wide RATA table -> long (Stimulus, Subject, Rep, descriptor, rating_0_5)."""
    long = df.melt(id_vars=[stim_col, "SubjectCode", "Rep"], value_vars=DESCRIPTORS,
                   var_name="descriptor", value_name="rating_0_5")
    long = long.rename(columns={stim_col: "Stimulus", "SubjectCode": "Subject"})
    long["Rep"] = long["Rep"].astype(int)
    long["rating_0_5"] = long["rating_0_5"].astype(int)
    long["descriptor"] = pd.Categorical(long["descriptor"], categories=DESCRIPTORS, ordered=True)
    long["_s"] = subject_key(long["Subject"])
    long = long.sort_values(["Stimulus", "_s", "Rep", "descriptor"]).drop(columns="_s")
    long["descriptor"] = long["descriptor"].astype(str).str.lower()
    return long.set_index("Stimulus")


def main():
    s1 = read_raw("Data_S1.csv")
    s2 = read_raw("Data_S2.csv")
    s3 = read_raw("Data_S3.csv")
    s7 = read_raw("Data_S7.csv")
    tr = read_raw("triplets.csv")
    cache = json.loads((HERE / "cids_cache.json").read_text())

    # ---- Integrity checks on the raw files (fail loudly if the source changes) ----
    assert s1["RedJade Code"].is_unique and len(s1) == 400
    assert s7["RedJade Code"].is_unique and set(s7["RedJade Code"]) <= set(s1["RedJade Code"])
    assert set(s3["SampleIdentifier"]) <= set(s1["RedJade Code"])
    assert not s3.duplicated(["SubjectCode", "Rep", "SampleIdentifier"]).any()
    assert not s2.duplicated(["SubjectCode", "Rep", "SampleIdentifier"]).any()
    assert s2.groupby("SampleIdentifier")["SMILES"].nunique().eq(1).all()
    assert list(s3.columns[7:]) == DESCRIPTORS and list(s2.columns[5:]) == DESCRIPTORS
    trip_codes = set(tr["RedJade Code A"]) | set(tr["RedJade Code B"])
    s2_ids = set(s2["SampleIdentifier"])
    assert not (s2_ids & (set(s1["RedJade Code"]) | trip_codes))  # disjoint ID namespaces

    # ---- stimuli.csv ----
    # Validation odorants (Data S1), triplet odorants not in S1 (anchors etc.), screening odorants (S2).
    smiles = dict(zip(s7["RedJade Code"], s7["SMILES"].str.strip()))
    s2_meta = s2[["SampleIdentifier", "SMILES", "SampleName"]].drop_duplicates().set_index("SampleIdentifier")
    for sid, row in s2_meta.iterrows():
        smiles[sid] = row["SMILES"].strip()
    all_ids = sorted(set(s1["RedJade Code"]) | trip_codes | s2_ids)
    stim = pd.DataFrame(index=pd.Index(all_ids, name="Stimulus"))
    stim["SMILES"] = stim.index.map(smiles.get)
    lookups = cache["lookups"]
    stim["CID"] = stim["SMILES"].map(lambda s: lookups[s]["cid"] if isinstance(s, str) else None).astype("Int64")
    stim["name"] = stim.index.map(s2_meta["SampleName"].to_dict().get)
    stim["in_validation_set"] = stim.index.isin(s1["RedJade Code"])
    stim["in_triplets"] = stim.index.isin(sorted(trip_codes))
    stim["in_screening_pretest"] = stim.index.isin(sorted(s2_ids))

    meta = s1.set_index("RedJade Code")[list(S1_COLUMNS)].rename(columns=S1_COLUMNS)
    meta.insert(0, "solvent", meta["raw_solvent"].map(SOLVENTS))
    assert meta["raw_solvent"].dropna().isin(list(SOLVENTS)).all()
    for c in ["concentration_fraction", "gco_n_beads", "gco_incubation_extraction_temperature",
              "gco_incubation_time", "gco_extraction_time"]:
        meta[c] = pd.to_numeric(meta[c])
    for c in [c for c in meta if c.startswith("class_")]:
        assert meta[c].isin(["True", "False"]).all()
        meta[c] = meta[c].map({"True": True, "False": False}).astype("boolean")
    stim = stim.join(meta)
    stim = stim[["CID", "SMILES", "name", "in_validation_set", "in_triplets", "in_screening_pretest",
                 "solvent", "raw_solvent", "concentration_fraction"]
                + [c for c in meta if c not in ("solvent", "raw_solvent", "concentration_fraction")]]

    # ---- molecules.csv (offline, from the frozen cache) ----
    cids = sorted(int(c) for c in stim["CID"].dropna().unique())
    props = cache["properties"]
    molecules = pd.DataFrame([props[str(c)] for c in cids]).set_index("CID").sort_index()
    molecules = molecules[["MolecularWeight", "IsomericSMILES", "IUPACName", "name"]]

    # ---- behavior_1.csv: validation trials, scalar ratings ----
    b1 = s3[["SampleIdentifier", "SubjectCode", "Rep", "StartTime(UTC)", "Intensity",
             "Pleasantness", "NoOdor"]].copy()
    b1.columns = ["Stimulus", "Subject", "Rep", "start_time_utc", "intensity_0_10",
                  "pleasantness_0_10", "no_odor"]
    b1["Rep"] = b1["Rep"].astype(int)
    # Source timestamps are MM/DD/YYYY HH:MM:SS in UTC -> ISO 8601.
    b1["start_time_utc"] = pd.to_datetime(b1["start_time_utc"], format="%m/%d/%Y %H:%M:%S").dt.strftime("%Y-%m-%dT%H:%M:%SZ")
    b1["intensity_0_10"] = pd.to_numeric(b1["intensity_0_10"])
    b1["pleasantness_0_10"] = pd.to_numeric(b1["pleasantness_0_10"])  # blank when not collected
    assert b1["no_odor"].isin(["0", "1"]).all()
    b1["no_odor"] = b1["no_odor"].map({"0": False, "1": True})
    b1["_s"] = subject_key(b1["Subject"])
    b1 = b1.sort_values(["Stimulus", "_s", "Rep"]).drop(columns="_s").set_index("Stimulus")

    # ---- behavior_2.csv: validation RATA ratings, long form ----
    b2 = tidy_rata(s3, "SampleIdentifier")
    # ---- behavior_3.csv: screening pretest RATA ratings, long form ----
    b3 = tidy_rata(s2, "SampleIdentifier")

    # ---- behavior_4.csv: triplet pairwise perceptual distances ----
    b4 = tr.rename(columns={"RedJade Code A": "StimulusA", "RedJade Code B": "StimulusB",
                            "SubjectCode": "Subject", "Triplet": "triplet", "Roles": "roles",
                            "Perceptual Distance": "perceptual_distance",
                            "Structural Distance": "structural_distance"})
    # triplets.csv has 194 rows that are exact duplicates of another row (all columns identical,
    # perceptual distances equal to 1e-8), all in 3 triplets where each subject x rep has 5 rows
    # (anchor pairs doubled) instead of 3. Identical continuous ratings cannot be independent
    # responses, so this is treated as an export artifact and the duplicates are dropped
    # (each subject x triplet x rep then has exactly the 3 pairs). Raw file is kept unchanged.
    n_before = len(b4)
    b4 = b4.drop_duplicates()
    assert n_before - len(b4) == 194
    assert b4.groupby(["Subject", "triplet", "Rep"]).size().eq(3).all()
    b4 = b4[["StimulusA", "StimulusB", "Subject", "Rep", "triplet", "roleA", "roleB",
             "perceptual_distance", "structural_distance"]].copy()
    b4["Rep"] = b4["Rep"].astype(int)
    b4["perceptual_distance"] = pd.to_numeric(b4["perceptual_distance"])
    b4["structural_distance"] = pd.to_numeric(b4["structural_distance"])
    b4["_s"] = subject_key(b4["Subject"])
    b4 = b4.sort_values(["triplet", "_s", "Rep", "StimulusA", "StimulusB"]).drop(columns="_s").set_index("StimulusA")

    # ---- subjects.csv: only participation, as released (no demographics in the source) ----
    subj_ids = sorted(set(s3["SubjectCode"]) | set(s2["SubjectCode"]) | set(tr["SubjectCode"]),
                      key=lambda s: int(s[1:]))
    subjects = pd.DataFrame(index=pd.Index(subj_ids, name="Subject"))
    subjects["in_validation_set"] = subjects.index.isin(sorted(set(s3["SubjectCode"])))
    subjects["in_screening_pretest"] = subjects.index.isin(sorted(set(s2["SubjectCode"])))
    subjects["in_triplets"] = subjects.index.isin(sorted(set(tr["SubjectCode"])))

    molecules.to_csv(HERE / "molecules.csv", **CSV_KW)
    stim.to_csv(HERE / "stimuli.csv", **CSV_KW)
    subjects.to_csv(HERE / "subjects.csv", **CSV_KW)
    b1.to_csv(HERE / "behavior_1.csv", **CSV_KW)
    b2.to_csv(HERE / "behavior_2.csv", **CSV_KW)
    b3.to_csv(HERE / "behavior_3.csv", **CSV_KW)
    b4.to_csv(HERE / "behavior_4.csv", **CSV_KW)


if __name__ == "__main__":
    main()
